#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
started<-proc.time()[[3L]]
spec<-jsonlite::fromJSON(commandArgs(TRUE)[[1]],simplifyVector=FALSE)
source(spec$module)
result<-aw_run(spec)
message('[ATLAS OUTPUTS] Public catalogue and window backup complete | seconds=',
        round(proc.time()[[3L]]-started,2))
