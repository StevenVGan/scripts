#!/usr/bin/env bash
set -euo pipefail

###############################################################################
# 0_config.sh — csRNA / nascent RNA fork (stranded tracks, optional post-trim MultiQC)
#
# Purpose
#   Central configuration file for the csRNA upstream pipeline (based on CUT&RUN cutrun).
#   This file defines all project paths, parameters, and shared helper
#   functions used by the step scripts.
#
# What it defines
#   - Project directories (RAW/TRIM/ALIGN/BAM/TRACK/TAGS/PEAKS/LOGS)
#   - Step toggles used by run_all.sh (RUN_TRIM, RUN_BOWTIE2, RUN_HOMER_TAGS, RUN_PEAK_MACS3, RUN_PEAK_HOMER, RUN_QC)
#   - Trimming parameters (Trim Galore / cutadapt)
#   - Alignment parameters (bowtie2 index, CPU threads)
#   - Track/QC parameters (bamCoverage)
#   - MACS3 parameters (groups file, q-value, broad/narrow behavior, blacklist)
#   - Helper functions:
#       * check_cmd            : verify tool exists on PATH
#       * check_cmd_string     : verify first token for compound commands (e.g. "conda run ...")
#       * log_start            : create a timestamped log file and tee stdout/stderr into it
#
# Expected environment
#   - By default this file prepends conda env "bio" to PATH (see CONDA_BIO_ENV below)
#     so trim_galore, cutadapt, fastqc, bowtie2, samtools, deeptools (bamCoverage),
#     homer (makeTagDirectory), bedtools, macs3, etc. resolve without `conda activate`.
#   - To skip: CONDA_BIO_ENV="" ./run_all.sh  — or set CONDA_BIO_ENV to another env root.
#
# Notes
#   - This script creates the required output directories if they do not exist.
#   - Edit this file first when moving the project or changing genome/index paths.
###############################################################################


# ---- Base ----
# BASE = project root, auto-derived from this file's location (the project's script/ parent).
# Robust to project rename / different home / different server. Override for out-of-tree runs:
#   BASE=/path/to/project ./run_all.sh
BASE="${BASE:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
# ---- Guard: refuse to scaffold an output tree inside the pipeline template folder ----
# A real project's BASE never contains these sibling dirs; the template root always does.
if [[ -d "$BASE/cnr" && -d "$BASE/tools" && -d "$BASE/templates" ]]; then
  echo "ERROR: BASE resolved to the pipeline template root ($BASE)." >&2
  echo "       Run from a project's script/ dir, or set BASE=/path/to/project." >&2
  return 1 2>/dev/null || exit 1
fi

# ---- Conda env "bio" (prepend to PATH when directory exists) ----
CONDA_BIO_ENV="${CONDA_BIO_ENV:-${HOME}/miniforge3/envs/bio}"
if [[ -n "${CONDA_BIO_ENV}" && -d "${CONDA_BIO_ENV}/bin" ]]; then
  export PATH="${CONDA_BIO_ENV}/bin:${PATH}"
fi
# preseq lives in its own env on glibc-2.23 nodes (genome1); APPEND so it never shadows bio's tools.
PRESEQ_ENV="${PRESEQ_ENV:-${HOME}/miniforge3/envs/preseq}"
[[ -d "${PRESEQ_ENV}/bin" ]] && export PATH="${PATH}:${PRESEQ_ENV}/bin"

# ---- Directories ----
RAW_DIR="${BASE}/data"              # 1_trim_qc input
TRIM_DIR="${BASE}/cleandata"        # 1_trim_qc out; 2_bowtie2 input
ALIGN_DIR="${BASE}/align"
BAM_DIR="${ALIGN_DIR}/bam"           # 2, 3, 4.1, 4.2, 5_qc
TRACK_DIR="${ALIGN_DIR}/track"       # 2_bowtie2 bigWigs
BAMQC_DIR="${BAM_DIR}/bamqc"        # 2 (idxstats, stats), 5_qc
TAG_DIR="${ALIGN_DIR}/tags"         # 3_homer_tags out; 4.2, 4.3 input
PEAK_DIR="${BASE}/peaks"
TSS_DIR="${BASE}/tss"                # 4.3_tss_csrna.sh out (findcsRNATSS.pl)
MACS3_DIR="${PEAK_DIR}/macs3"        # 4.1 out; 5_qc optional summary
HOMER_PEAK_DIR="${PEAK_DIR}/homer"   # 4.2 out
MULTIQC_OUT="${BASE}/multiqc"        # 5_qc
LOG_DIR="${BASE}/logs"

# Scratch for tools that write temporary files (deepTools bedGraph chunks; MACS3 --tempdir). Project-local on
# purpose: the nightly /tmp cleaner on linux01 (~/work/guard/clean_tmp.sh --apply, 04:00) deleted _deeptools_*.bg
# under a running bamCoverage on 2026-10-21. The guard now skips them while deepTools runs, but pipeline scratch
# stays off /tmp regardless. Lives under the standard, git-ignored scratch/. Override with PIPELINE_TMPDIR=/path.
TMPDIR="${PIPELINE_TMPDIR:-${BASE}/scratch/tmp}"; export TMPDIR

# ---- Single-end mode (SE=1) vs paired-end (SE=0, default) ----
# Affects: link_fastq (R2 optional), 1_trim_qc, 2_bowtie2, MACS3 format
SE="${SE:-0}"
[[ "$SE" -eq 1 ]] && MACS3_FORMAT="${MACS3_FORMAT:-BAM}" || MACS3_FORMAT="${MACS3_FORMAT:-BAMPE}"

# ---- Read-1 orientation (strand tracks) ----
# sense = R1 reads the RNA 5′→3′ (NEB E3420 / legacy NEB small-RNA csRNA; measured 2026-12-11 on SG462:
# 45S rRNA k-mers 52,018 sense vs 8). antisense = dUTP-style. Step 2 maps it to deepTools' dUTP-based
# --filterRNAstrand labels and checks it against the data (strand gate; STRAND_GATE=0 bypasses).
READ1_STRAND="${READ1_STRAND:-sense}"
case "$READ1_STRAND" in
  sense|antisense) ;;
  *) echo "ERROR: READ1_STRAND='${READ1_STRAND}' (expected sense | antisense)" >&2; return 1 2>/dev/null || exit 1 ;;
esac
STRAND_GATE="${STRAND_GATE:-1}"
MIN_MAPQ="${MIN_MAPQ:-10}"   # strand gate read filter

# ---- Step toggles (used by run_all.sh) ----
# Preset via environment before ./run_all.sh overrides these defaults, e.g. RUN_TRIM=0 RUN_BOWTIE2=0 ./run_all.sh
RUN_TRIM="${RUN_TRIM:-1}"
RUN_BOWTIE2="${RUN_BOWTIE2:-1}"
RUN_HOMER_TAGS="${RUN_HOMER_TAGS:-1}"
RUN_PEAK_MACS3="${RUN_PEAK_MACS3:-0}"
RUN_PEAK_HOMER="${RUN_PEAK_HOMER:-1}"
RUN_TSS_CSRNA="${RUN_TSS_CSRNA:-1}" # 4.3_tss_csrna.sh: HOMER findcsRNATSS.pl — csRNA-specific TSS calling
RUN_QC="${RUN_QC:-1}"              # 5_qc.sh: preseq, plotFingerprint, PCA/Correlation, optional MACS3/TSS summary, MultiQC
# 5_qc.sh preseq lc_extrap (library complexity). 0 = skip: csRNA TSS stacks are biological duplicates,
# so the extrapolation is uninterpretable and costs ~3 h per deep BAM. Default 1 for continuity.
RUN_PRESEQ="${RUN_PRESEQ:-1}"

# ---- Trimming (1_trim_qc) — csRNA / short 5′ RNAs ----
# Single Trim Galore call: auto-detects R1 3′ adapter, uses --adapter2 for R2's
# Illumina Small RNA 5′ readthrough, --nextseq for NovaSeq/NextSeq polyG tails.
# HOMER csRNA tutorial: reads shorter than ~15–20 nt are largely unusable; -min 20 fits 20–65 nt inserts.
TRIM_STRINGENCY=5
TRIM_MIN_LENGTH=20
# Quality cutoff passed via --nextseq (not -q). On NovaSeq/NextSeq 2-color chemistry, "no signal"
# is called as high-quality G; --nextseq ignores G qualities so polyG tails are trimmed like low quality.
TRIM_QUAL=25
TRIM_CPU=8
# Extra Trim Galore args (space-separated), e.g. "--clip_R1 2" — add after raw FastQC if needed
TRIM_GALORE_EXTRA="${TRIM_GALORE_EXTRA:-}"
# R2 3′ adapter, passed to Trim Galore as --adapter2 (R2 is trimmed with THIS sequence only; R1 is
# auto-detected). Default = Illumina Small RNA 5′ adaptor read-through (legacy NEB E7300/E7560 kits).
# NEB E3420 libraries carry the TruSeq Read-2 adapter instead: set AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT
# in the project's 0_config.sh (csRNA_260915: mapping collapses like a dimer failure otherwise).
SMALL_RNA_5P_ADAPTER="${SMALL_RNA_5P_ADAPTER-GATCGTCGGACTGTAGAACTCTGAAC}"   # ${-}: an empty value disables --adapter2

# ---- Alignment (2_bowtie2) ----
BT2_CPU=12
BAMCOV_CPU=8
# bowtie2 preset. csRNA reads are 20–65 nt after trimming: --very-sensitive (end-to-end) keeps the 5′
# base (= the TSS) unclipped and aligns 20–21 nt reads, which --very-sensitive-local cannot (its
# score floor 20+8·ln(L) exceeds a perfect match for L ≤ 22; measured 2026-09-24 on MCF7 E3420 reads:
# 93.4 % vs 82.9 % overall, 0 % of 20–21-nt reads aligned in local mode). The cnr fork keeps local.
BT2_PRESET="${BT2_PRESET:---very-sensitive}"
# Stranded PE orientation (required for correct strand bigWigs): set from kit chemistry, e.g. BT2_EXTRA="--fr" or BT2_EXTRA="--rf"
BT2_EXTRA="${BT2_EXTRA:-}"
# 1: emit strand-separated bigWigs (_fwd.bw / _rev.bw via bamCoverage --filterRNAstrand)
STRAND_BIGWIG="${STRAND_BIGWIG:-1}"
# When STRAND_BIGWIG=1: also emit unstranded ${sample}.bw (set 0 to save space)
COMBINED_BIGWIG="${COMBINED_BIGWIG:-1}"
# 1: HOMER makeTagDirectory -sspe (stranded PE); confirm against library prep.
# With -sspe HOMER places the mate's tag at the fragment 5′ end (pair = 1.0 tag at the TSS), so -read1 is unnecessary.
HOMER_SS_PE="${HOMER_SS_PE:-1}"
# HOMER makeTagDirectory -tbp <#> (max tags per bp). EMPTY = no cap (csRNA default): TSS stacks are the
# signal and findcsRNATSS assumes RNA-seq-like counts. -tbp 1 (the cnr default) collapsed a healthy
# csRNA library ~10× and short-RNA input masks 30–50× in the HepG2-ER3XHA run (audit 2026-09-24).
HOMER_TBP="${HOMER_TBP:-}"
# ---- Reference (hg38) ----
GENOME="hg38"
# REF_ROOT = root of shared reference data (bowtie2 indexes + genome FASTAs).
# Defaults to the NAS on this box; on a node with no NAS, export REF_ROOT (e.g. REF_ROOT=$HOME/work/ref).
REF_ROOT="${REF_ROOT:-$([ -d /mnt/share/archive/bkup/ref ] && echo /mnt/share/archive/bkup/ref || echo "$HOME/work/ref")}"
GENOME_INDEX="${GENOME_INDEX:-${REF_ROOT}/align/bowtie2/${GENOME}_noalt/${GENOME}}"

# ---- QC (5_qc) ----
QC_THREADS=8
BAMQC_REGION="chr19"           # multiBamSummary: one chr for speed; empty = whole genome

# ---- Coverage / deepTools (2_bowtie2: bamCoverage) ----
BINSIZE=10
GENOMESIZE=2913022398          # deepTools hg38 effective genome size (matches GENOME=hg38)
NORMALIZE="RPGC"               # 1× depth scaling; requires --effectiveGenomeSize (deepTools docs)
IGNORE_CHR="chrM"
# HOMER csRNA guidance: do not routinely deduplicate csRNA (dynamic range like RNA-seq). 0 = do not pass --ignoreDuplicates to bamCoverage.
BAMCOV_IGNORE_DUP="${BAMCOV_IGNORE_DUP:-0}"
# deepTools --ignoreDuplicates + RPGC reproduces the CnR (1 − dup) scaling bug (deepTools 3.5.6
# fraction_kept early exit) and collapses TSS stacks; refuse it.
if [[ "$BAMCOV_IGNORE_DUP" -ne 0 ]]; then
  echo "ERROR: BAMCOV_IGNORE_DUP=1 is not supported for csRNA (biological TSS stacks; deepTools RPGC mis-scales it)." >&2
  return 1 2>/dev/null || exit 1
fi

# ---- Space saving (2_bowtie2) ----
DELETE_TRIMMED_AFTER_ALIGN=1   # delete *_val_*.fq.gz after alignment

# ---- Peak calling (4.1 MACS3, 4.2 HOMER) ----
PEAKCALL_GROUPS_FILE="${BASE}/peakcall_groups.tsv"
# Format: ip_bam<TAB>control_bam<TAB>name<TAB>type  (control "-"/"none"/"NA" = no control; type TF|Histone)

BLACKLIST="${HOME}/work/ref/blacklist/${GENOME}/${GENOME}-blacklist.v2.bed"

# MACS3 (4.1) — BAMPE for paired-end, BAM for single-end (set above from SE)
MACS3_CMD="macs3"
MACS3_GENOMESIZE="hs"          # MACS3 human preset (use with hg38/hg19 BAMs)
MACS3_FDR=0.05
MACS3_BROAD_CUTOFF=0.10

# ---- csRNA TSS calling (4.3_tss_csrna) ----
# 4.3 reads TSS_GROUPS_FILE — 3-col TSV (ip_bam<TAB>control_bam<TAB>name).
# Strict 1:1 mapping (no pooling / merging); rows with "-"/none/NA are skipped.
TSS_GROUPS_FILE="${TSS_GROUPS_FILE:-${BASE}/tss_groups.tsv}"
# HOMER findcsRNATSS.pl minimum tag threshold (Duttke et al. 2019 default = 7).
CSRNA_NTAG_THRESHOLD="${CSRNA_NTAG_THRESHOLD:-7}"
# Optional GTF for gene-annotation context (classification of promoter-proximal vs distal).
# Leave empty to rely on -genome $GENOME (HOMER built-in annotation).
CSRNA_GTF="${CSRNA_GTF:-}"

###############################################################################
# Helpers
###############################################################################
mkdir -p "$TMPDIR" "$RAW_DIR" "$TRIM_DIR" "$ALIGN_DIR" "$BAM_DIR" "$TRACK_DIR" "$BAMQC_DIR" "$TAG_DIR" "$PEAK_DIR" "$MACS3_DIR" "$HOMER_PEAK_DIR" "$TSS_DIR" "$LOG_DIR" "$MULTIQC_OUT"

check_cmd() {
  local cmd="$1"
  if ! command -v "$cmd" >/dev/null 2>&1; then
    echo "ERROR: Required command '$cmd' not found in PATH." >&2
    exit 1
  fi
}

# For commands like: "conda run -n macs3 macs3" (not a single binary)
check_cmd_string() {
  local cmdstr="$1"
  # Check first token only (e.g., "conda")
  local first
  first="$(echo "$cmdstr" | awk '{print $1}')"
  if ! command -v "$first" >/dev/null 2>&1; then
    echo "ERROR: Required command '$first' not found in PATH (needed for: $cmdstr)" >&2
    exit 1
  fi
}

# ---- Parameter sidecars (rebuild cached outputs when their inputs or settings change) ----
params_sig() { printf '%s\n' "$@" | sha1sum | cut -c1-12; }
params_current() {
  local sc="$1" sig="$2"; shift 2
  [[ -s "$sc" ]] || return 1
  [[ "$(head -n1 "$sc")" == "$sig" ]] || return 1
  local d; for d in "$@"; do [[ -e "$d" && "$d" -nt "$sc" ]] && return 1; done
  return 0
}
params_write() { local sc="$1" sig="$2"; shift 2; { echo "$sig"; printf '%s\n' "$@"; } > "$sc"; }

log_start() {
  local step="$1"

  # Auto-prune: keep only LOG_KEEP_N most recent logs per step (default 3).
  # Logs under LOG_DIR/keep/ are exempt (glob doesn't recurse). See scripts/CONVENTIONS.md §10.
  local keep_n="${LOG_KEEP_N:-3}"
  if [[ -d "$LOG_DIR" && "$keep_n" =~ ^[0-9]+$ ]]; then
    # CWD-safe prune (2026-07-12 fix): find stays anchored to $LOG_DIR and never lists the
    # current directory even when zero logs match (unlike `ls` with a nullglob-collapsed arglist).
    local -a old=()
    mapfile -t old < <(
      find "$LOG_DIR" -maxdepth 1 -type f -name "${step}_*.log" \
        -printf '%T@\t%p\n' 2>/dev/null | sort -rn | tail -n +"$((keep_n + 1))" | cut -f2-
    )
    (( ${#old[@]} > 0 )) && rm -f "${old[@]}" || true
  fi

  local logfile="${LOG_DIR}/${step}_$(date +%Y%m%d_%H%M%S).log"
  echo "Logging to: $logfile"
  exec > >(tee -a "$logfile") 2>&1
}

# Emit ${BASE}/references.tsv recording reference paths + env lock used.
# Called from 5_qc.sh as the last step. See scripts/CONVENTIONS.md §4.
emit_references_tsv() {
  local refs_file="${BASE}/references.tsv"
  local sz mt sha fasta lock_dir latest_lock

  {
    printf "key\tpath\tsize_bytes\tmtime_iso\tsha256_or_dash\n"

    printf "genome\t%s\t-\t-\t-\n" "${GENOME:-unknown}"

    fasta="${GENOME_INDEX}.fa"
    if [[ -f "$fasta" ]]; then
      sz=$(stat -c%s "$fasta" 2>/dev/null || echo "-")
      mt=$(date -u -d "@$(stat -c%Y "$fasta" 2>/dev/null)" -Iseconds 2>/dev/null || echo "-")
      printf "genome_fasta\t%s\t%s\t%s\t-\n" "$fasta" "$sz" "$mt"
    else
      printf "genome_fasta\t%s\t-\t-\t-\n" "$fasta"
    fi

    printf "bowtie2_index\t%s\t-\t-\t-\n" "$GENOME_INDEX"

    if [[ -f "$BLACKLIST" ]]; then
      sz=$(stat -c%s "$BLACKLIST" 2>/dev/null || echo "-")
      mt=$(date -u -d "@$(stat -c%Y "$BLACKLIST" 2>/dev/null)" -Iseconds 2>/dev/null || echo "-")
      sha=$(sha256sum "$BLACKLIST" 2>/dev/null | awk '{print $1}')
      [[ -z "$sha" ]] && sha="-"
      printf "blacklist\t%s\t%s\t%s\t%s\n" "$BLACKLIST" "$sz" "$mt" "$sha"
    else
      printf "blacklist\t%s\t-\t-\t-\n" "$BLACKLIST"
    fi

    lock_dir="${HOME}/work/scripts/env/lock"
    if [[ -d "$lock_dir" ]]; then
      latest_lock=$(find "$lock_dir" -maxdepth 1 -type f -name 'bio.*.yml' -printf '%T@\t%p\n' 2>/dev/null | sort -rn | head -1 | cut -f2-)
      if [[ -n "$latest_lock" ]]; then
        sz=$(stat -c%s "$latest_lock" 2>/dev/null || echo "-")
        mt=$(date -u -d "@$(stat -c%Y "$latest_lock" 2>/dev/null)" -Iseconds 2>/dev/null || echo "-")
        printf "bio_env_lock\t%s\t%s\t%s\t-\n" "$latest_lock" "$sz" "$mt"
      fi
    fi
  } > "$refs_file"

  echo "references.tsv written: $refs_file"
}
