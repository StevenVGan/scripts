#!/usr/bin/env bash
set -euo pipefail
shopt -s nullglob

###############################################################################
# 3_homer_tags.sh — HOMER tag directories for PRO-seq (RNA strand from READ1_STRAND)
#
# makeTagDirectory options
#   -sspe          PE: mate 2 is flipped onto mate 1's strand (each mate = 0.5 tag)
#   -flip          only when READ1_STRAND=antisense, so tags carry the RNA strand either way
#   -tbp N         only when HOMER_TBP is set (default: no cap — no UMIs, pause stacks are biological)
#   -fragLength 1  stored fragment estimate = 1, so annotatePeaks/makeUCSCfile do not shift nascent-RNA end
#                  tags by half a ChIP-style fragment (findPeaks -style groseq sets its own length)
# HOMER's own MAPQ floor (10) matches MIN_MAPQ's default.
#
# A tag directory is rebuilt when its BAM is newer or the options changed (.params sidecar inside it);
# directories from before 2026-12-11 have no sidecar and are rebuilt (the old ones had inverted strands).
#
# Inputs:  ${ANALYSIS_BAM_DIR}/*_sorted.bam
# Outputs: ${TAG_DIR}/${sample_name}/
###############################################################################


SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/0_config.sh"

log_start "3_homer_tags"

check_cmd makeTagDirectory

echo "=== STEP 3: HOMER makeTagDirectory from sorted BAMs ==="
echo "[INFO] ANALYSIS_BAM_DIR: $ANALYSIS_BAM_DIR"
echo "[INFO] TAG_DIR:          $TAG_DIR"
echo "[INFO] HOMER_SS_PE:      ${HOMER_SS_PE:-0}"
echo "[INFO] READ1_STRAND:     ${READ1_STRAND} ($([[ "$READ1_STRAND" == "antisense" ]] && echo "-flip" || echo "no -flip"))"
echo "[INFO] HOMER_TBP:        ${HOMER_TBP:-(none — no per-bp cap)}"

sorted_bams=( "${ANALYSIS_BAM_DIR}"/*_sorted.bam )
if (( ${#sorted_bams[@]} == 0 )); then
  echo "[ERROR] No *_sorted.bam found in $ANALYSIS_BAM_DIR"
  exit 1
fi

homer_extra=( -fragLength 1 )
if [[ -n "${HOMER_TBP:-}" ]]; then homer_extra+=( -tbp "$HOMER_TBP" ); fi
if [[ "${HOMER_SS_PE:-0}" -eq 1 ]]; then homer_extra+=( -sspe ); fi
if [[ "$READ1_STRAND" == "antisense" ]]; then homer_extra+=( -flip ); fi
HOMER_VERSION="$(grep -m1 -o 'v[0-9][0-9.]*' "$(dirname "$(command -v makeTagDirectory)")/../share/homer/config.txt" 2>/dev/null || echo unknown)"

for bam in "${sorted_bams[@]}"; do
  sample_name="$(basename "$bam" _sorted.bam)"
  outdir="${TAG_DIR}/${sample_name}"
  sc="${outdir}/.params"
  sig=$(params_sig "${homer_extra[@]}" "$HOMER_VERSION" "${bam##*/}")

  if [[ -d "$outdir" ]]; then
    if params_current "$sc" "$sig" "$bam"; then
      echo "[STEP3] Tag dir current for $sample_name, skipping: $outdir"
      continue
    fi
    echo "[REBUILD] $sample_name: tag dir predates the current BAM or options (or has no .params); rebuilding."
    rm -rf -- "$outdir"
  fi

  echo "[STEP3] Building tag dir: $sample_name (${homer_extra[*]})"
  makeTagDirectory "$outdir" "$bam" "${homer_extra[@]}"
  params_write "$sc" "$sig" "makeTagDirectory <dir> ${bam##*/} ${homer_extra[*]}" "HOMER $HOMER_VERSION"
done

echo "=== STEP 3 complete ==="
