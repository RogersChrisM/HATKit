#!/usr/bin/env Rscript
# Revised 2026-11-10: HATKit v1.0 — R library paths from HATKIT_R_LIBS
# =============================================================================
# descartes_pseudobulk_cpm.R
#
# Pseudo-bulk CPM pipeline for Descartes fetal sci-ATAC-seq3 data
# (Domcke et al. 2020, Science; GSE149683).
#
# Accesses Seurat object slots directly via @ to avoid triggering full
# Seurat package loading (RcppAnnoy incompatibility in this environment).
#
# Strategy:
#   1. Load each pre-extracted tissue RDS from the cache directory
#   2. For each cell type with >= min_cells cells:
#        a. Sum raw counts across all cells of that type (pseudo-bulk)
#        b. Normalize: divide each peak sum by total counts, multiply by 1e6
#           → CPM value per peak per cell type
#        c. Call a peak "present" if CPM >= cpm_cutoff AND
#           raw pseudo-bulk count >= min_count
#        d. Write a BED3 file of present peaks for that cell type
#   3. Write a combined cross-tissue CPM matrix (peaks x cell types) as TSV
#   4. Write per-tissue cell type summaries to logs/
#
# The dual threshold (CPM + raw count floor) prevents small cell types with
# low library sizes from passing noise peaks on CPM alone. A peak with 1 raw
# count in a 60-cell pseudo-bulk can reach CPM>=1 if library size is small,
# but will fail the min_count floor.
#
# Outputs:
#   outdir/
#     beds/           per-cell-type BED3 files of peaks passing both thresholds
#     cpm_matrices/   per-tissue CPM TSV (all peaks x cell types, pre-threshold)
#     logs/
#       extraction_summary.tsv   per-cell-type stats
#       ALL_TISSUES_CPM.tsv.gz   combined cross-tissue CPM matrix
#
# Usage:
#   Rscript descartes_pseudobulk_cpm.R \
#       --rdsdir     descartes_celltype_peaks_10pct/rds \
#       --outdir     descartes_pseudobulk_cpm \
#       --min-cells  10 \
#       --cpm-cutoff 1 \
#       --min-count  5 \
#       --tissues    adrenal,liver,spleen
#
# Arguments:
#   --rdsdir      Directory containing pre-extracted RDS files
#   --outdir      Output directory (created if absent)
#   --min-cells   Minimum cells to build a pseudo-bulk for a cell type (default: 10)
#   --cpm-cutoff  CPM threshold for calling a peak present (default: 1)
#   --min-count   Minimum raw pseudo-bulk count floor (default: 5)
#                 A peak must pass BOTH cpm-cutoff AND min-count to be called present.
#                 Set to 0 to disable the raw count floor (CPM only).
#   --tissues     Comma-separated tissue names to process (default: all)
# =============================================================================

# Ensure personal R library is on the search path
# (HATKit v1.0: library dirs come from HATKIT_R_LIBS in site.config, colon-separated)
.hk_libs <- Sys.getenv("HATKIT_R_LIBS")
if (nzchar(.hk_libs)) .libPaths(strsplit(.hk_libs, ":", fixed = TRUE)[[1]])

suppressPackageStartupMessages(library(SeuratObject))
suppressPackageStartupMessages(library(Matrix))

# ---------------------------------------------------------------------------
# Argument parsing
# ---------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)

parse_args <- function(args) {
    out <- list(
        rdsdir     = NULL,
        outdir     = "descartes_pseudobulk_cpm",
        min_cells  = 10L,
        cpm_cutoff = 1.0,
        min_count  = 5L,
        tissues    = NULL
    )
    i <- 1
    while (i <= length(args)) {
        switch(args[i],
            "--rdsdir"     = { out$rdsdir     <- args[i+1]; i <- i+2 },
            "--outdir"     = { out$outdir     <- args[i+1]; i <- i+2 },
            "--min-cells"  = { out$min_cells  <- as.integer(args[i+1]); i <- i+2 },
            "--cpm-cutoff" = { out$cpm_cutoff <- as.numeric(args[i+1]); i <- i+2 },
            "--min-count"  = { out$min_count  <- as.integer(args[i+1]); i <- i+2 },
            "--tissues"    = { out$tissues    <- strsplit(args[i+1], ",")[[1]]; i <- i+2 },
            { cat(sprintf("[ERROR] Unknown argument: %s\n", args[i])); quit(status=1) }
        )
    }
    if (is.null(out$rdsdir)) {
        cat("[ERROR] --rdsdir is required\n"); quit(status=1)
    }
    if (!dir.exists(out$rdsdir)) {
        cat(sprintf("[ERROR] RDS directory not found: %s\n", out$rdsdir))
        quit(status=1)
    }
    out
}

opts <- parse_args(args)

# ---------------------------------------------------------------------------
# Setup output directories
# ---------------------------------------------------------------------------
beds_dir <- file.path(opts$outdir, "beds")
cpm_dir  <- file.path(opts$outdir, "cpm_matrices")
log_dir  <- file.path(opts$outdir, "logs")

dir.create(beds_dir, recursive=TRUE, showWarnings=FALSE)
dir.create(cpm_dir,  recursive=TRUE, showWarnings=FALSE)
dir.create(log_dir,  recursive=TRUE, showWarnings=FALSE)

log_file <- file.path(log_dir, "extraction_summary.tsv")
cat("tissue\tcell_type\tn_cells\tlib_size\tn_peaks_present\tcpm_cutoff\tmin_count\toutput_file\n",
    file=log_file)

cat(sprintf("[INFO] RDS directory  : %s\n", opts$rdsdir))
cat(sprintf("[INFO] Output directory: %s\n", opts$outdir))
cat(sprintf("[INFO] min_cells      : %d\n", opts$min_cells))
cat(sprintf("[INFO] CPM cutoff     : %.2f\n", opts$cpm_cutoff))
cat(sprintf("[INFO] min_count floor: %d%s\n", opts$min_count,
            ifelse(opts$min_count == 0, " (disabled)", "")))

# ---------------------------------------------------------------------------
# Discover RDS files
# ---------------------------------------------------------------------------
all_rds <- list.files(opts$rdsdir,
                      pattern    = "\\.RDS$",
                      full.names = TRUE)

if (!is.null(opts$tissues)) {
    pattern <- paste(opts$tissues, collapse="|")
    all_rds <- all_rds[grepl(pattern, all_rds, ignore.case=TRUE)]
}

if (length(all_rds) == 0) {
    cat(sprintf("[ERROR] No RDS files found in %s\n", opts$rdsdir))
    quit(status=1)
}

cat(sprintf("[INFO] Processing %d tissue RDS file(s)\n\n", length(all_rds)))

# ---------------------------------------------------------------------------
# Helper: parse peak rownames → BED data.frame
# Handles chr1-100-200, chr1_100_200, chr1:100-200
# ---------------------------------------------------------------------------
peaks_to_bed <- function(peak_names) {
    parts <- strsplit(peak_names, "[_:\\-]")
    rows <- lapply(parts, function(p) {
        if (length(p) < 3) return(NULL)
        chrom <- p[1]
        if (!grepl("^chr", chrom, ignore.case=TRUE)) return(NULL)
        start <- suppressWarnings(as.integer(p[2]))
        end   <- suppressWarnings(as.integer(p[3]))
        if (is.na(start) || is.na(end) || start >= end) return(NULL)
        data.frame(chrom=chrom, start=start, end=end, stringsAsFactors=FALSE)
    })
    do.call(rbind, rows[!sapply(rows, is.null)])
}

# ---------------------------------------------------------------------------
# GSM → tissue name map
# ---------------------------------------------------------------------------
GSM_MAP <- c(
    "GSM4508928" = "adrenal",    "GSM4508929" = "cerebellum",
    "GSM4508930" = "cerebrum",   "GSM4508931" = "eye",
    "GSM4508932" = "heart",      "GSM4508933" = "intestine",
    "GSM4508934" = "kidney",     "GSM4508935" = "liver",
    "GSM4508936" = "lung",       "GSM4508937" = "muscle",
    "GSM4508938" = "pancreas",   "GSM4508939" = "placenta",
    "GSM4508940" = "spleen",     "GSM4508941" = "stomach",
    "GSM4508942" = "thymus"
)

# ---------------------------------------------------------------------------
# Collect per-tissue CPM matrices for combined output
# ---------------------------------------------------------------------------
combined_cpm_list <- list()
SUCCESS <- 0L
FAILED  <- 0L

# ---------------------------------------------------------------------------
# Main loop
# ---------------------------------------------------------------------------
for (rds_path in all_rds) {

    gsm    <- sub("_(.*)", "", basename(rds_path))
    tissue <- GSM_MAP[gsm]
    if (is.na(tissue)) {
        tissue <- sub("\\.RDS$", "",
                      sub("^GSM[0-9]+_", "", basename(rds_path)))
    }

    cat(sprintf("[%s] Tissue: %s\n", format(Sys.time(), "%H:%M:%S"), tissue))
    cat(sprintf("  [INFO] Loading: %s\n", basename(rds_path)))

    obj <- tryCatch(
        readRDS(rds_path),
        error = function(e) {
            cat(sprintf("  [FAIL] readRDS failed: %s\n", conditionMessage(e)))
            NULL
        }
    )
    if (is.null(obj)) { FAILED <- FAILED + 1L; next }

    counts_mat <- obj@assays[["peaks"]]@counts
    meta       <- obj@meta.data
    peak_names <- rownames(counts_mat)
    n_peaks    <- length(peak_names)
    n_cells    <- ncol(counts_mat)

    cat(sprintf("  [INFO] %d cells, %d peaks in object\n", n_cells, n_peaks))
    cat(sprintf("  [DEBUG] First 3 peak names: %s\n",
                paste(head(peak_names, 3), collapse=" | ")))

    rm(obj); gc(verbose=FALSE)

    # Parse peak coordinates once per tissue
    bed_all <- peaks_to_bed(peak_names)
    if (is.null(bed_all) || nrow(bed_all) == 0) {
        cat("  [FAIL] Could not parse peak coordinates from rownames\n")
        FAILED <- FAILED + 1L
        next
    }
    cat(sprintf("  [INFO] Parsed %d / %d peaks to BED coordinates\n",
                nrow(bed_all), n_peaks))

    cell_types <- unique(meta$cell_type)
    n_ct       <- length(cell_types)
    tissue_cpm <- matrix(0.0, nrow=n_peaks, ncol=n_ct,
                         dimnames=list(peak_names, cell_types))

    cat(sprintf("  [INFO] Cell types (%d): %s\n",
                n_ct, paste(cell_types, collapse=", ")))

    tissue_success <- 0L

    for (ct in cell_types) {

        ct_safe <- gsub("[^A-Za-z0-9_]", "_", ct)
        ct_safe <- gsub("_+", "_", ct_safe)
        ct_safe <- gsub("^_|_$", "", ct_safe)

        ct_cells   <- rownames(meta)[meta$cell_type == ct]
        n_ct_cells <- length(ct_cells)

        if (n_ct_cells < opts$min_cells) {
            cat(sprintf("  [SKIP] %-35s %5d cells — below min_cells=%d\n",
                        ct, n_ct_cells, opts$min_cells))
            next
        }

        ct_idx    <- which(colnames(counts_mat) %in% ct_cells)
        ct_counts <- counts_mat[, ct_idx, drop=FALSE]

        # ------------------------------------------------------------------
        # Pseudo-bulk: sum raw counts across all cells of this type
        # ------------------------------------------------------------------
        pb_counts <- Matrix::rowSums(ct_counts)

        # ------------------------------------------------------------------
        # CPM normalization
        # ------------------------------------------------------------------
        lib_size <- sum(pb_counts)
        if (lib_size == 0) {
            cat(sprintf("  [SKIP] %-35s %5d cells — zero total counts\n",
                        ct, n_ct_cells))
            next
        }
        cpm_vals <- (pb_counts / lib_size) * 1e6

        # Store in tissue CPM matrix (pre-threshold, for the full matrix output)
        tissue_cpm[, ct] <- cpm_vals

        # ------------------------------------------------------------------
        # Dual threshold: CPM >= cpm_cutoff AND raw count >= min_count
        # ------------------------------------------------------------------
        pass_cpm   <- cpm_vals >= opts$cpm_cutoff
        pass_count <- if (opts$min_count > 0) pb_counts >= opts$min_count else rep(TRUE, length(pb_counts))
        present_peaks <- which(pass_cpm & pass_count)
        n_present     <- length(present_peaks)

        # Report how many fail each filter individually for transparency
        n_cpm_only   <- sum(pass_cpm & !pass_count)
        n_count_only <- sum(!pass_cpm & pass_count)

        if (n_present == 0) {
            cat(sprintf("  [SKIP] %-35s %5d cells  lib=%-12.0f → 0 peaks pass both filters\n",
                        ct, n_ct_cells, lib_size))
            next
        }

        # Write BED3
        out_bed <- file.path(
            beds_dir,
            sprintf("Fetal_%s_%s_%s_CPM%.0f_mincount%d.bed",
                    paste0(toupper(substr(tissue,1,1)),
                           substr(tissue,2,nchar(tissue))),
                    tissue, ct_safe,
                    opts$cpm_cutoff, opts$min_count)
        )
        bed_out <- bed_all[present_peaks, ]
        write.table(bed_out, out_bed,
                    sep="\t", quote=FALSE, row.names=FALSE, col.names=FALSE)

        cat(sprintf(
            "  [OK  ] %-35s %5d cells  lib=%-12.0f → %6d peaks  [CPM-only fail: %d  count-only fail: %d]\n",
            ct, n_ct_cells, lib_size, n_present, n_cpm_only, n_count_only))

        cat(sprintf("%s\t%s\t%d\t%.0f\t%d\t%.2f\t%d\t%s\n",
                    tissue, ct, n_ct_cells, lib_size, n_present,
                    opts$cpm_cutoff, opts$min_count, out_bed),
            file=log_file, append=TRUE)

        tissue_success <- tissue_success + 1L
    }

    # Write per-tissue CPM matrix (pre-threshold)
    cpm_out    <- file.path(cpm_dir,
                            sprintf("%s_pseudobulk_CPM.tsv.gz", tissue))
    cpm_df     <- as.data.frame(tissue_cpm)
    cpm_df$peak <- peak_names
    cpm_df     <- cpm_df[, c("peak", setdiff(colnames(cpm_df), "peak"))]
    write.table(cpm_df, gzfile(cpm_out),
                sep="\t", quote=FALSE, row.names=FALSE)
    cat(sprintf("  [INFO] CPM matrix written → %s\n", basename(cpm_out)))

    # Tag columns tissue::celltype for combined matrix
    colnames(tissue_cpm) <- paste0(tissue, "::", colnames(tissue_cpm))
    combined_cpm_list[[tissue]] <- tissue_cpm

    rm(counts_mat, meta, bed_all, tissue_cpm); gc(verbose=FALSE)

    if (tissue_success > 0) SUCCESS <- SUCCESS + 1L else FAILED <- FAILED + 1L
}

# ---------------------------------------------------------------------------
# Combined cross-tissue CPM matrix
# ---------------------------------------------------------------------------
if (length(combined_cpm_list) > 1) {

    cat(sprintf(
        "\n[INFO] Building combined cross-tissue CPM matrix (%d tissues)...\n",
        length(combined_cpm_list)))

    all_peaks <- Reduce(union, lapply(combined_cpm_list, rownames))
    cat(sprintf("[INFO] Union peak set: %d peaks\n", length(all_peaks)))

    combined_mat <- do.call(cbind, lapply(combined_cpm_list, function(m) {
        missing <- setdiff(all_peaks, rownames(m))
        if (length(missing) > 0) {
            extra <- matrix(0.0, nrow=length(missing), ncol=ncol(m),
                            dimnames=list(missing, colnames(m)))
            m <- rbind(m, extra)
        }
        m[all_peaks, , drop=FALSE]
    }))

    cat(sprintf("[INFO] Combined matrix: %d peaks x %d cell types\n",
                nrow(combined_mat), ncol(combined_mat)))

    combined_out      <- file.path(log_dir, "ALL_TISSUES_pseudobulk_CPM.tsv.gz")
    combined_df       <- as.data.frame(combined_mat)
    combined_df$peak  <- rownames(combined_mat)
    combined_df       <- combined_df[, c("peak",
                                         setdiff(colnames(combined_df), "peak"))]
    write.table(combined_df, gzfile(combined_out),
                sep="\t", quote=FALSE, row.names=FALSE)
    cat(sprintf("[INFO] Combined matrix written → %s\n", combined_out))
}

cat(sprintf(
    "\n========================================\n Done: %d tissues succeeded, %d failed\n BED files   : %s/\n CPM matrices: %s/\n Summary log : %s\n Combined CPM: %s\n========================================\n",
    SUCCESS, FAILED, beds_dir, cpm_dir, log_file,
    file.path(log_dir, "ALL_TISSUES_pseudobulk_CPM.tsv.gz")
))
