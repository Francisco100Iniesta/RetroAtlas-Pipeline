"""Normalize N-sample evidence and run the vendored population engine."""
import csv
import json
import os
import shutil
import tempfile
import subprocess
import sys
from pathlib import Path


def run(smk):
    sys.path.insert(0, str(Path(smk.input.normalizer).parent))
    sys.path.insert(0, str(Path(smk.input.config_helper).parent))
    from normalize_evidence import mapping, normalize_vcf, normalize_clips
    from configuration import cli_parameters
    from adaptive_sampling import PanelIndex
    from resume_io import atomic_json, checksum, file_identity, fingerprint, read_json, write_if_changed
    prepared = Path(smk.input.prepared).resolve()
    out = Path(smk.output.catalog).resolve().parent
    norm = out / 'Evidence'
    norm.mkdir(parents=True, exist_ok=True)
    with open(prepared / 'samples.tsv') as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    ids = list(smk.params.sample_ids)
    if [r['sample_id'] for r in rows] != ids or len(ids) < 2:
        raise ValueError('Atlas prepared manifest does not match the configured cohort order')
    for kind in ('cutesv', 'sniffles2', 'severus', 'clips'):
        if len(getattr(smk.input, kind)) != len(ids):
            raise ValueError(f'Atlas needs one {kind} input per sample')
    # Persist expensive normalization outside the rule's deletable Evidence output.
    cache_root = out / 'resume_PRIVATE' / 'normalized'
    cache_root.mkdir(parents=True, exist_ok=True)
    code = [checksum(smk.input.runner), checksum(smk.input.normalizer), checksum(smk.input.panel_helper),
            checksum(Path(smk.input.config_helper).with_name('resume_io.py'))]
    with open(norm / 'excluded_evidence.tsv', 'w') as audit_out:
        audit_out.write('FILE\tORIGINAL_CHROM\tPOS\tREASON\n')
        for i, row in enumerate(rows):
            sid = row['sample_id']
            source_clips = Path(smk.input.clips[i]) / (sid + '.softclips.detail.tsv.gz')
            mapping_path = prepared / (sid + '.mapping.tsv')
            inputs = [getattr(smk.input, c)[i] for c in ('cutesv', 'sniffles2', 'severus')]
            inputs += [source_clips, mapping_path]
            if row.get('panel_bed'):
                inputs.append(row['panel_bed'])
            key = fingerprint(dict(schema=1, code=code, inputs=[file_identity(p) for p in inputs]))
            cached = cache_root / key
            marker = read_json(cached / 'complete.json')
            names = [sid + '_' + c + '.vcf' for c in ('cutesv', 'sniffles2', 'severus')]
            names += [source_clips.name, 'excluded.tsv']
            try:
                valid = marker == {name: file_identity(cached / name) for name in names}
            except OSError:
                valid = False
            if not valid:
                temp = Path(tempfile.mkdtemp(prefix=key + '.', dir=cache_root))
                try:
                    m = mapping(mapping_path)
                    panel = PanelIndex(row['panel_bed']) if row.get('panel_bed') else None
                    with open(temp / 'excluded.tsv', 'w') as handle:
                        audit = csv.writer(handle, delimiter='\t')
                        for caller in ('cutesv', 'sniffles2', 'severus'):
                            normalize_vcf(getattr(smk.input, caller)[i], temp / (sid + '_' + caller + '.vcf'), m, audit, panel)
                        normalize_clips(source_clips, temp / source_clips.name, m, audit, panel, compresslevel=1)
                    if cached.exists():
                        shutil.rmtree(cached)
                    os.replace(temp, cached)
                    atomic_json(cached / 'complete.json', {name: file_identity(cached / name) for name in names})
                finally:
                    if temp.exists():
                        shutil.rmtree(temp)
            print(f'[ATLAS][NORMALIZE] sample={sid} reused={valid}', flush=True)
            for caller in ('cutesv', 'sniffles2', 'severus'):
                row['vcf_' + caller] = str(cached / (sid + '_' + caller + '.vcf'))
                # Preserve the Evidence/<sample>_<caller>.vcf interface used by export_atlas.
                shutil.copy2(cached / (sid + '_' + caller + '.vcf'), norm / (sid + '_' + caller + '.vcf'))
            row['softclips'] = str(cached / source_clips.name)
            with open(cached / 'excluded.tsv') as handle:
                shutil.copyfileobj(handle, audit_out)
    manifest = norm / 'samples.tsv'
    with open(manifest, 'w') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)
    softclip = norm / 'softclip_settings.json'
    write_if_changed(softclip, json.dumps(dict(smk.params.softclip), indent=2))
    cfg = dict(smk.params.settings)
    cfg.update(manifest=str(manifest), outdir=str(out), reference_build=smk.params.assembly,
               cores=smk.threads, memory_mb=int(smk.resources.mem_mb), seed=smk.params.seed, overwrite=True,
               chromosome_map=str(prepared / 'chromosomes.tsv'),
               reference_helpers=str(Path(smk.input.helpers).resolve()), softclip_config=str(softclip),
               primary_min_support=smk.params.primary_support, min_svlen=smk.params.min_svlen,
               require_pass_cover=True, require_pass_region=True,
               callable_min_depth=smk.params.min_depth, callable_max_depth_ratio=smk.params.upper_ratio,
               vcf_min_support=smk.params.support)
    cfg['io_cores'] = min(cfg['io_cores'] or smk.threads, smk.threads)
    # Auto workers are bounded; the R engine also checks memory headroom.
    cfg['clip_cores'] = min(cfg['clip_cores'] or 16, smk.threads)
    cmd = ['Rscript', str(smk.input.cli)] + cli_parameters(cfg)
    (out / 'resolved_atlas.json').write_text(json.dumps(dict(parameters=cfg, softclip=dict(smk.params.softclip), command=cmd), indent=2))
    Path(smk.log[0]).parent.mkdir(parents=True, exist_ok=True)
    with open(smk.log[0], 'w') as log:
        subprocess.run(cmd, check=True, stdout=log, stderr=subprocess.STDOUT)


if 'snakemake' in globals():
    run(snakemake)
