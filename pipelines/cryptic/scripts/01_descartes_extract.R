#!/usr/bin/env Rscript
# =============================================================================
# 01_descartes_extract.R  —  tarball -> RDS cache ONLY.
#
# Decompresses each tissue's *.seurat.RDS.gz out of GSE149683_RAW.tar into
# <outdir>/rds/ for 01_descartes_pseudobulk.R to consume. It does NOT call
# peaks — the old per-cell-type binary peak-caller (grch38/ BEDs) is retired;
# pseudobulk's CPM caller is the method of record. Pure decompression, so no
# Seurat/SeuratObject load is required.
#
# Usage:
#   Rscript 01_descartes_extract.R --tarball GSE149683_RAW.tar \
#       --outdir descartes_celltype_peaks_10pct [--tissues adrenal,liver]
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)
parse_args <- function(args) {
    out <- list(tarball = NULL, outdir = "descartes_celltype_peaks", tissues = NULL)
    i <- 1
    while (i <= length(args)) {
        switch(args[i],
            "--tarball" = { out$tarball <- args[i+1]; i <- i+2 },
            "--outdir"  = { out$outdir  <- args[i+1]; i <- i+2 },
            "--tissues" = { out$tissues <- strsplit(args[i+1], ",")[[1]]; i <- i+2 },
            { cat(sprintf("[ERROR] Unknown argument: %s\n", args[i])); quit(status=1) }
        )
    }
    if (is.null(out$tarball)) { cat("[ERROR] --tarball is required\n"); quit(status=1) }
    out
}
opts <- parse_args(args)

GSM_MAP <- c(
    "GSM4508928"="adrenal","GSM4508929"="cerebellum","GSM4508930"="cerebrum",
    "GSM4508931"="eye","GSM4508932"="heart","GSM4508933"="intestine",
    "GSM4508934"="kidney","GSM4508935"="liver","GSM4508936"="lung",
    "GSM4508937"="muscle","GSM4508938"="pancreas","GSM4508939"="placenta",
    "GSM4508940"="spleen","GSM4508941"="stomach","GSM4508942"="thymus")

rds_dir <- file.path(opts$outdir, "rds")
log_dir <- file.path(opts$outdir, "logs")
dir.create(rds_dir, recursive=TRUE, showWarnings=FALSE)
dir.create(log_dir, recursive=TRUE, showWarnings=FALSE)
cat(sprintf("[INFO] RDS cache directory: %s\n", rds_dir))

all_files <- system(sprintf("tar -tf %s", shQuote(opts$tarball)), intern=TRUE)
if (!is.null(opts$tissues)) {
    pattern   <- paste(opts$tissues, collapse="|")
    all_files <- all_files[grepl(pattern, all_files, ignore.case=TRUE)]
}
if (length(all_files) == 0) { cat("[ERROR] No matching files in tarball\n"); quit(status=1) }
cat(sprintf("[INFO] %d tissue file(s) to extract\n\n", length(all_files)))

SUCCESS <- 0L; FAILED <- 0L
for (rds_file in all_files) {
    gsm    <- sub("_(.*)", "", basename(rds_file))
    tissue <- GSM_MAP[gsm]
    if (is.na(tissue)) tissue <- sub("_filtered\\.seurat\\.RDS\\.gz$", "",
                                     sub("^GSM[0-9]+_", "", basename(rds_file)))
    cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), tissue))

    rds_stem  <- sub("\\.gz$", "", basename(rds_file))   # strip outer .gz
    rds_cache <- file.path(rds_dir, rds_stem)
    if (file.exists(rds_cache) && file.size(rds_cache) > 0) {
        cat(sprintf("  [SKIP] already extracted: %s\n", basename(rds_cache)))
        SUCCESS <- SUCCESS + 1L; next
    }
    cat(sprintf("  [EXT ] -> %s\n", rds_cache))
    cmd <- sprintf("tar -xOf %s %s | gunzip -c > %s",
                   shQuote(opts$tarball), shQuote(rds_file), shQuote(rds_cache))
    ret <- system(cmd)
    if (ret != 0 || !file.exists(rds_cache) || file.size(rds_cache) == 0) {
        cat(sprintf("  [FAIL] could not extract %s\n", rds_file)); FAILED <- FAILED + 1L; next
    }
    cat(sprintf("  [OK  ] %.1f MB\n", file.size(rds_cache) / 1e6))
    SUCCESS <- SUCCESS + 1L
}
cat(sprintf("\n====\n Done: %d extracted, %d failed. RDS cache: %s/\n====\n",
            SUCCESS, FAILED, rds_dir))
