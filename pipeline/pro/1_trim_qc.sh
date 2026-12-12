#!/usr/bin/env bash
set -euo pipefail
shopt -s nullglob

###############################################################################
# 1_trim_qc.sh — Trim Galore + FastQC
#
# Single Trim Galore call per sample:
#   --nextseq ${TRIM_QUAL}          polyG-aware quality trim (NovaSeq/NextSeq 2-colour chemistry emits G
#                                   for "no signal"); --quality ${TRIM_QUAL} when TRIM_2COLOUR=0 (HiSeq)
#   (auto-detect on R1)             Illumina Universal 3′ adapter (NEBNext/TruSeq)
#   --adapter2 ${SMALL_RNA_5P_ADAPTER}
#                                   R2 3′ adapter from LIBRARY_KIT (E3420: TruSeq Read-2; legacy NEB
#                                   small-RNA kits: small-RNA 5′ adaptor read-through)
#
# Re-trimming a sample clears its step-1.1 poly-A marker, so 1.1 trims the fresh files again.
#
# Restart-safe: a sample is skipped when it is already aligned (complete BAM in BAM_DIR; step 2 deletes the
# trimmed FASTQs after alignment) or when its trimmed FASTQs are complete (sidecar .<sample>_trim.params,
# written after Trim Galore succeeds, holds the same settings and is newer than the raw FASTQs).
# FORCE_TRIM=1 re-trims every sample. FastQC runs only on files without a report.
#
# FastQC runs on the final trimmed FASTQs; MultiQC is deferred to 5_qc.sh so
# there is only one aggregate report per project.
#
# Outputs:
#   ${TRIM_DIR}/<sample>_R{1,2}_val_{1,2}.fq.gz             (PE)
#   ${TRIM_DIR}/<sample>_trimmed.fq.gz                      (SE)
#   ${TRIM_DIR}/*_trimming_report.txt
#   ${TRIM_DIR}/fastqc/
###############################################################################

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/0_config.sh"

log_start "1_trim_qc"

check_cmd trim_galore
check_cmd cutadapt
check_cmd fastqc
check_cmd samtools

echo "=== STEP 1: Trim Galore + FastQC ==="
echo "[INFO] RAW_DIR:          $RAW_DIR"
echo "[INFO] TRIM_DIR:         $TRIM_DIR"
echo "[INFO] Mode:             $([ "${SE:-0}" -eq 1 ] && echo "single-end" || echo "paired-end")"
if [[ "${TRIM_2COLOUR:-1}" -eq 1 ]]; then
  qual_opts=( --nextseq "$TRIM_QUAL" )
  echo "[INFO] --nextseq cutoff: $TRIM_QUAL (2-colour poly-G aware quality trim)"
else
  qual_opts=( --quality "$TRIM_QUAL" )
  echo "[INFO] --quality cutoff: $TRIM_QUAL (TRIM_2COLOUR=0, 4-colour chemistry)"
fi
echo "[INFO] LIBRARY_KIT:      ${LIBRARY_KIT}"
if [[ "${SE:-0}" -ne 1 ]]; then
  echo "[INFO] --adapter2 (R2):  ${SMALL_RNA_5P_ADAPTER:-(disabled, auto-detect both mates)}"
fi

tg_extra=()
if [[ -n "${TRIM_GALORE_EXTRA:-}" ]]; then
  # shellcheck disable=SC2206
  read -r -a tg_extra <<< "$TRIM_GALORE_EXTRA"
fi

r1_files=( "${RAW_DIR}"/*_R1.fastq.gz )
if (( ${#r1_files[@]} == 0 )); then
  echo "[ERROR] No *_R1.fastq.gz files found in $RAW_DIR"
  exit 1
fi

mkdir -p "$TRIM_DIR"

a2_opts=()
if [[ "${SE:-0}" -ne 1 && -n "${SMALL_RNA_5P_ADAPTER:-}" ]]; then
  a2_opts=( --adapter2 "$SMALL_RNA_5P_ADAPTER" )
fi
TRIM_SIG_ARGS=( "trim v1" "${qual_opts[@]}" --stringency "$TRIM_STRINGENCY" --length "$TRIM_MIN_LENGTH" ${a2_opts[@]+"${a2_opts[@]}"} ${tg_extra[@]+"${tg_extra[@]}"} )

# skip_trim SAMPLE: uses raw_in[] and trim_out[] of the current sample; 0 (with a log line) when no trimming is needed
skip_trim() {
  local sample="$1"
  [[ "${FORCE_TRIM:-0}" -eq 1 ]] && return 1
  local bam="${BAM_DIR}/${sample}_sorted.bam"
  # complete BAM (it reaches its name only after sorting); a missing BAI is rebuilt by step 2
  if [[ -f "$bam" ]] && samtools quickcheck "$bam" 2>/dev/null; then
    echo "[SKIP] ${sample}: already aligned (${bam##*/}); not re-trimming (FORCE_TRIM=1 overrides)"
    return 0
  fi
  local f; for f in "${trim_out[@]}"; do [[ -s "$f" ]] || return 1; done
  local sig; sig=$(params_sig "${TRIM_SIG_ARGS[@]}" "${raw_in[@]##*/}")
  if params_current "${TRIM_DIR}/.${sample}_trim.params" "$sig" "${raw_in[@]}"; then
    echo "[SKIP] ${sample}: trimmed FASTQs complete and current"
    return 0
  fi
  return 1
}
# mark_trimmed SAMPLE: sidecar written only after Trim Galore succeeded
mark_trimmed() {
  local sample="$1"
  params_write "${TRIM_DIR}/.${sample}_trim.params" "$(params_sig "${TRIM_SIG_ARGS[@]}" "${raw_in[@]##*/}")" \
    "trim_galore ${TRIM_SIG_ARGS[*]:1}" "${raw_in[@]##*/}"
}

n_trimmed=0; n_skipped=0
if [[ "${SE:-0}" -eq 1 ]]; then
  for R1 in "${r1_files[@]}"; do
    sample="$(basename "$R1" _R1.fastq.gz)"
    raw_in=( "$R1" ); trim_out=( "${TRIM_DIR}/${sample}_R1_trimmed.fq.gz" )
    if skip_trim "$sample"; then n_skipped=$((n_skipped + 1)); continue; fi
    echo "[STEP1] Trim Galore (SE): $sample"
    trim_galore \
      --cores "$TRIM_CPU" \
      --output_dir "$TRIM_DIR" \
      "${qual_opts[@]}" \
      --phred33 \
      --stringency "$TRIM_STRINGENCY" \
      --length "$TRIM_MIN_LENGTH" \
      --gzip \
      ${tg_extra[@]+"${tg_extra[@]}"} \
      "$R1"
    # fresh trimmed file: step 1.1 must run again (its SE marker is named after the trimmed stem, <sample>_R1)
    rm -f "${TRIM_DIR}/.${sample}_R1_polya.done" "${TRIM_DIR}/.${sample}_polya.done"
    mark_trimmed "$sample"; n_trimmed=$((n_trimmed + 1))
  done
else
  for R1 in "${r1_files[@]}"; do
    R2="${R1%_R1.fastq.gz}_R2.fastq.gz"
    if [[ ! -f "$R2" ]]; then
      echo "[WARN] Missing pair for $R1 (expected $R2). Skipping."
      continue
    fi
    sample="$(basename "$R1" _R1.fastq.gz)"
    raw_in=( "$R1" "$R2" ); trim_out=( "${TRIM_DIR}/${sample}_R1_val_1.fq.gz" "${TRIM_DIR}/${sample}_R2_val_2.fq.gz" )
    if skip_trim "$sample"; then n_skipped=$((n_skipped + 1)); continue; fi
    echo "[STEP1] Trim Galore (PE): $sample"
    trim_galore \
      --paired \
      --cores "$TRIM_CPU" \
      --output_dir "$TRIM_DIR" \
      "${qual_opts[@]}" \
      --phred33 \
      --stringency "$TRIM_STRINGENCY" \
      --length "$TRIM_MIN_LENGTH" \
      --gzip \
      ${a2_opts[@]+"${a2_opts[@]}"} \
      ${tg_extra[@]+"${tg_extra[@]}"} \
      "$R1" "$R2"
    rm -f "${TRIM_DIR}/.${sample}_polya.done"   # fresh trimmed files: step 1.1 must run again
    mark_trimmed "$sample"; n_trimmed=$((n_trimmed + 1))
  done
fi
echo "[STEP1] Trimmed ${n_trimmed} sample(s); skipped ${n_skipped}."
if (( n_trimmed + n_skipped == 0 )); then
  echo "[ERROR] No sample trimmed or skipped in $RAW_DIR (missing mates?)"
  exit 1
fi

if [[ "${SE:-0}" -eq 1 ]]; then
  trimmed=( "${TRIM_DIR}"/*_trimmed.fq.gz )
else
  trimmed=( "${TRIM_DIR}"/*_val_*.fq.gz )
fi

fastqc_dir="${TRIM_DIR}/fastqc"
mkdir -p "$fastqc_dir"
# FastQC for every trimmed file whose report is missing or older (fresh trims, or a run killed during FastQC)
fq_todo=()
for f in ${trimmed[@]+"${trimmed[@]}"}; do
  rep="${fastqc_dir}/$(basename "$f" .fq.gz)_fastqc.zip"
  [[ -s "$rep" && ! "$f" -nt "$rep" ]] || fq_todo+=( "$f" )
done
if (( ${#fq_todo[@]} == 0 )); then
  echo "[STEP1] FastQC: nothing to do (reports current, or trimmed FASTQs already removed after alignment)"
else
  echo "[STEP1] FastQC on ${#fq_todo[@]} trimmed file(s)..."
  fastqc --outdir "$fastqc_dir" --threads "$TRIM_CPU" "${fq_todo[@]}"
fi

echo "=== STEP 1 complete ==="
