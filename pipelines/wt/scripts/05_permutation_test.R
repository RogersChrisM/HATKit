#!/usr/bin/env Rscript
# 05_permutation_test.R — regioneR permutation test for subclass co-occupancy
#
# For each pair of TF peak sets (BCL11A/GATA1, BCL11A/NFY, GATA1/NFY),
# tests whether the observed overlap is greater than expected by chance using
# regioneR's permTest with a custom within-ATAC shuffle (no BSgenome).
#
# Randomization universe: ATAC consensus peaks (regions shuffled within
# accessible chromatin, not genome-wide) via a custom randomize.function that
# samples distinct ATAC peaks, so regioneR never loads BSgenome.
#
# Inputs (from env):
#   RUN_DIR, INVOCATION_DIR, SAMPLES_TSV, PERMUTATION_N,
#   HG19_CHROM_SIZES, HG19_BLACKLIST
#
# Outputs -> ${RUN_DIR}/05_permutation/
#   permutation_results.tsv
#   <pair>_permutation_plot.png
#
# Depends on: 04_cooccupancy_intersections

suppressPackageStartupMessages({
    library(regioneR)
    library(GenomicRanges)
})

# ---------------------------------------------------------------------------
# Resolve paths from environment
# ---------------------------------------------------------------------------
run_dir        <- Sys.getenv("RUN_DIR")
invocation_dir <- Sys.getenv("INVOCATION_DIR")
perm_n         <- as.integer(Sys.getenv("PERMUTATION_N", unset = "1000"))
chrom_sizes    <- Sys.getenv("HG19_CHROM_SIZES")
blacklist_path <- Sys.getenv("HG19_BLACKLIST")
samples_tsv    <- Sys.getenv("SAMPLES_TSV")

if (!file.exists(samples_tsv)) {
    stop(paste("samples.tsv not found at SAMPLES_TSV:", samples_tsv))
}

out_dir <- file.path(run_dir, "05_permutation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat(sprintf("[INFO] RUN_DIR      : %s\n", run_dir))
cat(sprintf("[INFO] Permutations : %d\n", perm_n))
cat(sprintf("[INFO] Output dir   : %s\n", out_dir))

# ---------------------------------------------------------------------------
# Standard chromosomes — filter everything to these
# ---------------------------------------------------------------------------
std_chroms <- paste0("chr", c(1:22, "X", "Y"))

keep_std <- function(gr) {
    gr <- gr[as.character(seqnames(gr)) %in% std_chroms]
    seqlevels(gr, pruning.mode = "coarse") <- intersect(std_chroms, seqlevels(gr))
    gr
}

# ---------------------------------------------------------------------------
# Parse samples.tsv -> assay peak paths
# ---------------------------------------------------------------------------
samples  <- read.table(samples_tsv, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

resolve_path <- function(p) {
    if (!startsWith(p, "/")) p <- file.path(invocation_dir, p)
    p
}

peaks_df <- unique(samples[, c("assay", "consensus_peaks")])
peaks_df$consensus_peaks <- sapply(peaks_df$consensus_peaks, resolve_path)

get_peaks <- function(assay_name) {
    path <- peaks_df$consensus_peaks[peaks_df$assay == assay_name]
    if (length(path) == 0 || !file.exists(path))
        stop(sprintf("Peaks file not found for assay %s: %s", assay_name, path))
    keep_std(toGRanges(path))
}

atac_gr   <- get_peaks("ATAC")
bcl11a_gr <- get_peaks("BCL11A")
gata1_gr  <- get_peaks("GATA1")
nfy_gr    <- get_peaks("NFY")

cat(sprintf("[INFO] Peaks loaded: ATAC=%d BCL11A=%d GATA1=%d NFY=%d\n",
            length(atac_gr), length(bcl11a_gr), length(gata1_gr), length(nfy_gr)))

# ---------------------------------------------------------------------------
# Genome definition from chrom sizes (standard chroms only)
# NOTE: genome_gr / mask_gr are retained for reference and logging but are NOT
# used by the shuffle_within_atac randomizer below (which samples the ATAC
# universe directly). This is intentional and matches the validated approach.
# ---------------------------------------------------------------------------
genome_gr <- keep_std(toGRanges(chrom_sizes))
cat(sprintf("[INFO] Genome: %d standard chromosomes\n", length(genome_gr)))

# Blacklist mask
if (file.exists(blacklist_path)) {
    mask_gr <- keep_std(toGRanges(blacklist_path))
    cat(sprintf("[INFO] Blacklist: %d regions\n", length(mask_gr)))
} else {
    warning("Blacklist file not found; proceeding without masking")
    mask_gr <- GRanges()
}

# ---------------------------------------------------------------------------
# Permutation test
# Custom randomizer: shuffles each query set to a random equal-sized set of
# DISTINCT ATAC peaks (the accessible-chromatin universe). This avoids the
# BSgenome lookup that regioneR's randomizeRegions triggers, AND avoids the
# duplicate-interval NCList memory blowup that sampling-with-replacement caused.
shuffle_within_atac <- function(A, ...) {
    # Sample DISTINCT regions from the ATAC universe (no replacement), then SORT.
    #
    # Two defects are being avoided here:
    #  (1) replace=FALSE: sampling with replacement makes duplicate intervals.
    #  (2) sort(): build_NCList (the C routine behind findOverlaps/numOverlaps)
    #      fails with "memory allocation failed" when handed a GRanges whose
    #      ranges are in RANDOM ORDER, even for small inputs. Region subsetting
    #      by a random index vector produces exactly that unsorted order, so the
    #      shuffled set MUST be sorted before it is returned to permTest, or the
    #      first overlap evaluation crashes. Sorting is statistically neutral: it
    #      changes only the order of the null regions, not which regions are in
    #      it, so the permutation p-values are unaffected.
    #
    # length(A) is capped at length(atac_gr) so sampling without replacement is
    # always valid (NFY has 105397 peaks > ATAC 55595; it samples the full
    # universe as its null).
    n <- min(length(A), length(atac_gr))
    idx <- sample(length(atac_gr), n, replace = FALSE)
    sort(atac_gr[idx])
}

run_perm_test <- function(query_gr, subject_gr, label, perm_n) {
    cat(sprintf("[INFO] Running permutation test: %s (n=%d)\n", label, perm_n))

    pt <- permTest(
        A                  = query_gr,
        B                  = subject_gr,
        randomize.function = shuffle_within_atac,
        evaluate.function  = numOverlaps,
        ntimes             = perm_n,
        verbose            = FALSE,
        force.parallel     = FALSE
    )

    # Plot
    plot_path <- file.path(out_dir,
                           sprintf("%s_permutation_plot.png",
                                   gsub("[^a-zA-Z0-9_]", "_", label)))
    png(plot_path, width = 800, height = 600)
    plot(pt, main = label)
    dev.off()
    cat(sprintf("[INFO]   Plot: %s\n", plot_path))

    list(
        label     = label,
        observed  = pt$numOverlaps$observed,
        mean_perm = mean(pt$numOverlaps$permuted),
        sd_perm   = sd(pt$numOverlaps$permuted),
        zscore    = pt$numOverlaps$zscore,
        pvalue    = pt$numOverlaps$pval,
        alt       = pt$numOverlaps$alternative
    )
}

# ---------------------------------------------------------------------------
# Run all three TF pairs
# ---------------------------------------------------------------------------
pairs <- list(
    list(query = bcl11a_gr, subject = gata1_gr, label = "BCL11A_vs_GATA1"),
    list(query = bcl11a_gr, subject = nfy_gr,   label = "BCL11A_vs_NFY"),
    list(query = gata1_gr,  subject = nfy_gr,   label = "GATA1_vs_NFY")
)

results <- lapply(pairs, function(p) {
    run_perm_test(
        query_gr   = p$query,
        subject_gr = p$subject,
        label      = p$label,
        perm_n     = perm_n
    )
})

# ---------------------------------------------------------------------------
# Write summary table
# ---------------------------------------------------------------------------
results_df <- do.call(rbind, lapply(results, as.data.frame))
out_tsv    <- file.path(out_dir, "permutation_results.tsv")
write.table(results_df, out_tsv, sep = "\t", quote = FALSE, row.names = FALSE)

cat(sprintf("[INFO] Summary table: %s\n", out_tsv))
cat("\nPermutation test results:\n")
print(results_df)
cat("\n[INFO] 05_permutation_test: complete\n")
