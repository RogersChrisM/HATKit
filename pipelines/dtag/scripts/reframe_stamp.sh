#!/usr/bin/env bash
# reframe_stamp.sh — derive a stable stamp identifying the differential reframe.
# SOURCED (never executed). Used on BOTH sides of the staleness gate:
#   - producer: write_provenance.sh stamps each freeze_manifest.tsv with it
#   - consumer: the integrative config sets EXPECT_REFRAME_STAMP="$(derive_reframe_stamp)"
#
# The stamp is a short sha256 of the reframe PARAMETERS, not a hand-bumped token,
# so it cannot drift out of sync with what actually changed: if any reframe
# parameter differs between the freeze that produced an input and the run that
# consumes it, the stamps differ and 00_stage_validate hard-fails the input as
# STALE. Every pipeline must source THIS file with the SAME parameter values.
#
# The parameters ARE the reframe (spec A1/A2):
#   REFRAME_CANONICAL_FILTER  canonical-contig mask at consensus construction (on)
#   REFRAME_NORM2TOTAL        -norm2total dropped from the differential (off)
#   REFRAME_LFCSHRINK         lfcShrink estimator (apeglm | ashr)
#   REFRAME_BASEMEAN_FLOOR    baseMean floor applied to the shrunk estimate
#   REFRAME_LFC_THRESH        |LFC| threshold on the shrunk estimate (1.0)
#   REFRAME_FDR               padj threshold (0.05)
#
# Set these in pipeline.config. Defaults below encode the agreed reframe so a
# pipeline that forgets to set them still lands on the canonical stamp — but the
# floor has no safe default (it is a real analysis choice), so an unset floor is
# recorded literally as "unset" and will produce a DISTINCT stamp, surfacing the
# omission rather than silently matching.

derive_reframe_stamp() {
    local s
    s="canonical_filter=${REFRAME_CANONICAL_FILTER:-on}"
    s="${s};norm2total=${REFRAME_NORM2TOTAL:-off}"
    s="${s};lfcshrink=${REFRAME_LFCSHRINK:-apeglm}"
    s="${s};basemean_floor=${REFRAME_BASEMEAN_FLOOR:-unset}"
    s="${s};lfc_thresh=${REFRAME_LFC_THRESH:-1.0}"
    s="${s};fdr=${REFRAME_FDR:-0.05}"
    printf '%s' "${s}" | sha256sum | cut -c1-12
}

# Print the human-readable parameter string (for logs / debugging a mismatch).
reframe_param_string() {
    printf 'canonical_filter=%s;norm2total=%s;lfcshrink=%s;basemean_floor=%s;lfc_thresh=%s;fdr=%s' \
        "${REFRAME_CANONICAL_FILTER:-on}" "${REFRAME_NORM2TOTAL:-off}" \
        "${REFRAME_LFCSHRINK:-apeglm}" "${REFRAME_BASEMEAN_FLOOR:-unset}" \
        "${REFRAME_LFC_THRESH:-1.0}" "${REFRAME_FDR:-0.05}"
}
