"""Export the de-identified catalogue, audit tables and full-VCF window backup."""
import argparse
import csv
import json
import multiprocessing
import os
from concurrent.futures import ProcessPoolExecutor
import subprocess
import sys
import time
from pathlib import Path


def normalize_sample(task):
    """Each worker streams one sample's VCFs and owns its audit file."""
    from normalize_evidence import mapping, normalize_vcf
    sid, prepared, norm, originals = task
    m = mapping(prepared / (sid + '.mapping.tsv'))
    audit_path = norm / (sid + '.excluded_chromosomes.tsv')
    with audit_path.open('w') as handle:
        audit = csv.writer(handle)
        for caller, source in originals:
            normalize_vcf(source, norm / (sid + '_' + caller + '.vcf'), m, audit)
    return audit_path


def run(smk):
    sys.path.insert(0, str(Path(smk.input.normalizer).parent.parent))
    from atlas_export_resume import signature, load_cache, restore_evidence, publish_cache
    sys.path.insert(0, str(Path(smk.input.normalizer).parent))
    private = Path(smk.input.internal).resolve().parent
    public = Path(smk.output.catalog).resolve().parent
    norm = private / 'WindowEvidence'
    norm.mkdir(parents=True, exist_ok=True)
    prepared = Path(smk.input.prepared).resolve()
    with open(prepared / 'samples.tsv') as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    ids = list(smk.params.sample_ids)
    if [r['sample_id'] for r in rows] != ids:
        raise ValueError('Window manifest sample order mismatch')
    cores = max(1, int(getattr(smk, 'threads', 1)))
    originals = {caller: getattr(smk.input, 'original_' + caller)
                 for caller in ('cutesv', 'sniffles2', 'severus')}
    if any(len(files) != len(ids) for files in originals.values()):
        raise ValueError('One original VCF per caller and sample is required')
    tasks = [(sid, prepared, norm, [(c, files[i]) for c, files in originals.items()])
             for i, sid in enumerate(ids)]
    sources = {}
    for i, sid in enumerate(ids):
        sources[sid] = [dict(path=str(norm / (sid + '_' + caller + '.vcf')),
                             caller=caller, source='original', min_support=smk.params.primary_support)
                        for caller in ('cutesv', 'sniffles2', 'severus')]
        sources[sid] += [dict(path=str(Path(smk.input.evidence).resolve() / (sid + '_' + caller + '.vcf')),
                              caller=caller, source='rescue', min_support=smk.params.rescue_support)
                         for caller in ('cutesv', 'sniffles2')]
    spec = dict(internal=str(Path(smk.input.internal).resolve()), catalog=str(Path(smk.input.catalog).resolve()),
                helpers=str(Path(smk.input.helpers).resolve()), engine=str(Path(smk.input.engine).resolve()),
                sex_module=str(Path(smk.input.sex_module).resolve()), mapping=str(prepared / 'chromosomes.tsv'),
                module=str(Path(smk.input.module).resolve()),
                assembly=smk.params.assembly, settings=dict(smk.params.settings), sources=sources, cores=cores,
                min_depth=smk.params.min_depth, upper_ratio=smk.params.upper_ratio, min_svlen=smk.params.min_svlen,
                primary_support=smk.params.primary_support, rescue_support=smk.params.rescue_support,
                private=str(private), public=str(public))
    Path(smk.log[0]).parent.mkdir(parents=True, exist_ok=True)
    started = time.monotonic()
    with open(smk.log[0], 'w') as log:
        print('[ATLAS EXPORT CACHE] Checking input content hashes', file=log, flush=True)
    key, payload = signature(spec, originals, prepared, smk.input.normalizer,
                             getattr(smk.input, 'par', None))
    cached = load_cache(private, key)
    if cached:
        restore_evidence(spec, cached)
    else:
        workers = min(cores, len(tasks))
        if workers > 1 and 'fork' in multiprocessing.get_all_start_methods():
            with ProcessPoolExecutor(max_workers=workers,
                                     mp_context=multiprocessing.get_context('fork')) as pool:
                audit_paths = list(pool.map(normalize_sample, tasks))
        else:
            audit_paths = [normalize_sample(task) for task in tasks]
        with open(norm / 'excluded_chromosomes.tsv', 'w') as handle:
            audit = csv.writer(handle, delimiter='\t')
            audit.writerow(['FILE', 'ORIGINAL_CHROM', 'POS', 'REASON'])
            for path in audit_paths:
                with path.open() as records:
                    audit.writerows(csv.reader(records))
    request = norm / 'request_PRIVATE.json'
    request.write_text(json.dumps(spec, indent=2))
    Path(smk.log[0]).parent.mkdir(parents=True, exist_ok=True)
    with open(smk.log[0], 'a') as log:
        print('[ATLAS EXPORT CACHE] validation_and_preparation_seconds=' + str(round(time.monotonic()-started, 2)), file=log, flush=True)
        print('[ATLAS EXPORT CACHE] ' + ('REUSED' if cached else 'MISS') + ' | ' + key, file=log, flush=True)
        subprocess.run(['Rscript', str(smk.input.cli), str(request)], check=True, stdout=log, stderr=subprocess.STDOUT)
    if not cached:
        publish_cache(spec, key, payload)


def refresh_existing(args):
    """Explicit migration of a completed export; never recompute windows here."""
    from atlas_export_resume import signature, publish_cache
    request = Path(args.refresh_existing)
    original_spec = json.loads(request.read_text())
    maps = [pair.split('=', 1) for pair in args.path_map]
    if any(len(pair) != 2 or not all(pair) for pair in maps):
        raise ValueError('--path-map must be OLD_PREFIX=NEW_PREFIX')

    def remap(value):
        if isinstance(value, dict):
            return {k: remap(v) for k, v in value.items()}
        if isinstance(value, list):
            return [remap(v) for v in value]
        if isinstance(value, str):
            for old, new in maps:
                if value.startswith(old):
                    return new + value[len(old):]
        return value

    spec = remap(original_spec)
    spec['path_maps'] = maps
    scripts = Path(__file__).resolve().parent
    for key, path in dict(module='atlas/atlas_outputs.R',
                          helpers='reference_helpers.R', engine='compare/RetroAtlas_compare.R',
                          sex_module='compare/RetroAtlas_sexaware_frequency.R').items():
        spec[key] = str(scripts / path)
    private, public = Path(spec['private']), Path(spec['public'])
    old_catalog = public / 'Atlas_merge.rds'
    for path in [old_catalog,
                 private / 'window_evidence_PRIVATE.tsv', private / 'window_sources_PRIVATE.tsv']:
        if not path.is_file() or path.stat().st_size == 0:
            raise ValueError('Completed export required for explicit reuse: ' + str(path))
    originals = {c: [str(Path(args.sample_root).resolve() / sid / 'VariantCalling' / 'raw' / (sid + '_' + c + '.vcf'))
                      for sid in spec['sources']] for c in ('cutesv', 'sniffles2', 'severus')}
    prepared = Path(spec['mapping']).parent
    key, payload = signature(spec, originals, prepared, scripts / 'compare/normalize_evidence.py',
                             scripts.parent / 'data/reference/T2T.PAR.bed')
    cutoff = old_catalog.stat().st_mtime_ns
    newer = [entry['path'] for entry in payload['inputs']
             if (private / entry['path']).stat().st_mtime_ns // 10**9 > cutoff // 10**9]
    if newer:
        raise ValueError('Inputs newer than the completed window backup; refusing reuse: ' + ', '.join(newer))
    spec['window_reuse_catalog'] = str(old_catalog)
    refresh_request = private / 'WindowEvidence' / 'refresh_request_PRIVATE.json'
    refresh_request.write_text(json.dumps(spec, indent=2))
    log_path = private / 'logs' / 'export_refresh.log'
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with log_path.open('w') as log:
        print('[ATLAS EXPORT CACHE] EXPLICIT_EXISTING_REUSE | ' + key, file=log, flush=True)
        subprocess.run(['Rscript', str(scripts / 'atlas/export_atlas.R'), str(refresh_request)],
                       check=True, stdout=log, stderr=subprocess.STDOUT)
    publish_cache(spec, key, payload)
    print('Export refreshed without recalculating windows. Log: ' + str(log_path))


if 'snakemake' in globals():
    run(snakemake)
elif __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Refresh a completed Atlas export without recalculating windows.')
    parser.add_argument('--refresh-existing', required=True, metavar='REQUEST_JSON')
    parser.add_argument('--sample-root', required=True, help='Run directory containing the per-sample folders')
    parser.add_argument('--path-map', action='append', default=[], metavar='OLD=NEW')
    refresh_existing(parser.parse_args())
