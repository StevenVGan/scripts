#!/usr/bin/env bash
set -euo pipefail

###############################################################################
# 0_config.sh
#
# Purpose
#   Central configuration file for the CUT&RUN upstream pipeline.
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

# ---- Directories ----
RAW_DIR="${BASE}/data"              # 1_trim_qc input
TRIM_DIR="${BASE}/cleandata"        # 1_trim_qc out; 2_bowtie2 input
ALIGN_DIR="${BASE}/align"
# BAM_DIR is env-overridable so a variant BAM set (e.g. a duplicate-capped rebuild)
# can be run through steps 2-5 without touching the canonical align/bam master.
# NB BAMQC_DIR follows BAM_DIR, so a variant run keeps its QC beside its own BAMs.
BAM_DIR="${BAM_DIR:-${ALIGN_DIR}/bam}"   # 2, 3, 4.1, 4.2, 5_qc
TRACK_DIR="${ALIGN_DIR}/track"       # 2_bowtie2 bigWigs
BAMQC_DIR="${BAM_DIR}/bamqc"        # 2 (idxstats, stats), 5_qc
TAG_DIR="${TAG_DIR:-${ALIGN_DIR}/tags}"   # 3_homer_tags out; 4.2 input (env-overridable for a variant tag set)
PEAK_DIR="${PEAK_DIR:-${BASE}/peaks}"   # env-overridable: PEAK_DIR=$BASE/peaks_keepdupall MACS3_KEEPDUP=all ... for a variant call
                                        # (run variants with RUN_QC=0: MULTIQC_OUT is not variant-aware)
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

# ---- Step toggles (used by run_all.sh) ----
# Preset via environment before ./run_all.sh overrides these defaults, e.g. RUN_TRIM=0 RUN_BOWTIE2=0 ./run_all.sh
RUN_TRIM="${RUN_TRIM:-1}"
RUN_BOWTIE2="${RUN_BOWTIE2:-1}"
RUN_HOMER_TAGS="${RUN_HOMER_TAGS:-1}"
RUN_PEAK_MACS3="${RUN_PEAK_MACS3:-0}"
RUN_PEAK_HOMER="${RUN_PEAK_HOMER:-1}"
RUN_QC="${RUN_QC:-1}"              # 5_qc.sh: preseq, plotFingerprint (+ per-control JSD), bamPEFragmentSize, estimateReadFiltering, PCA/Correlation, optional run_spp.R (RUN_SPP=1) + MACS3 summary, MultiQC


# ---- Trimming (1_trim_qc) ----
# Stringency = the shortest adapter overlap cutadapt trims. 1 since 2026-11-01 (was 5, origin unrecorded): at 5 a fragment 1–4 bp
# shorter than the read keeps 1–4 bp of adapter on both reads, the mates overshoot each other, and the library shows a hole at
# read length − 4 … − 1 with a spike just above it. Tested on all 16 libraries of a PE101 batch (seq/cnr/CnR_261006_…/analysis/
# trim_stringency_effect_v1): hole closed, pairs at MAPQ >= 30 in place, long-fragment tracks and all-fragment peaks unchanged.
# Cost: any read ending in A (or the adapter's first base) loses that base. 1_trim_qc.sh therefore uses TRIM_STRINGENCY_FALLBACK
# for single-end runs and for libraries whose shorter mate is under TRIM_STRINGENCY_MIN_READ bp (to --length, 36-bp reads lost
# 77 % of pairs at 1 against 36 % at 5; 50-bp reads, no difference). 5_qc.sh reports the hole per library (frag_hole_check). Do not use 1 where the
# read's 3' end is the biological end (small RNA, RNA 3' ends); the csrna / pro / atac / rna forks keep 5.
TRIM_STRINGENCY=1
TRIM_STRINGENCY_FALLBACK=5
TRIM_STRINGENCY_MIN_READ=50
TRIM_MIN_LENGTH=36
TRIM_QUAL=25
TRIM_CPU=4                     # Trim Galore --cores: 4 ≈ 15 threads for PE (its own "sweet spot"); 8 ≈ 27, over the 16-CPU cap (2026-10-20)
FASTQC_THREADS=8               # FastQC: one thread per file
# 2-colour chemistry (NovaSeq, NextSeq, NovaSeq X): --2colour <Q> trims poly-G tails together with low quality; set 0 for 4-colour
# instruments (HiSeq/MiSeq) to fall back to plain -q <Q>. Trim Galore 0.6.x does not auto-detect this.
TRIM_2COLOUR="${TRIM_2COLOUR:-1}"

# ---- Alignment (2_bowtie2) ----
BT2_CPU=12
SORT_CPU=4                     # samtools sort -@ = ADDITIONAL threads; 12 + 4 keeps the bowtie2|sort pipe at the 16-CPU cap
SORT_MEM=2G                    # samtools sort -m per thread
# Pairing policy (2026-10-20): concordant pairs only, the Henikoff / EpiCypher / nf-core-cutandrun CUT&RUN recipe.
# MACS3 BAMPE always used proper pairs only; with these flags HOMER tags, bigWigs and FRiP see the same fragment set,
# --dovetail keeps sub-read-length fragments with 1–4 bp adapter remnants (rare since TRIM_STRINGENCY=1; kept as the backstop), and -X 700 keeps 500–700 bp di-nucleosome pairs
# that the bowtie2 default (-X 500) made discordant. Projects before 2026-10-20 ran bare --very-sensitive = BT2_PAIR_FLAGS="".
# NB "-" not ":-": an EMPTY value means the permissive legacy behaviour, not the default.
BT2_PAIR_FLAGS="${BT2_PAIR_FLAGS-"--no-mixed --no-discordant --dovetail -I 10 -X 700"}"
BAMCOV_CPU=8
GENOME="hg38"
# REF_ROOT = root of shared reference data (bowtie2 indexes + genome FASTAs).
# Defaults to the NAS on this box; on a node with no NAS, export REF_ROOT (e.g. REF_ROOT=$HOME/work/ref).
REF_ROOT="${REF_ROOT:-$([ -d /mnt/share/archive/bkup/ref ] && echo /mnt/share/archive/bkup/ref || echo "$HOME/work/ref")}"
GENOME_INDEX="${GENOME_INDEX:-${REF_ROOT}/align/bowtie2/${GENOME}_noalt/${GENOME}}"

# ---- QC (5_qc) ----
QC_THREADS=8
BAMQC_REGION=""                # multiBamSummary: empty = genome-wide spaced bins (below); a chromosome name = that chromosome only (pre-2026-10 default chr19)
BAMQC_BINSIZE=10000            # bin size for the PCA / correlation matrix
BAMQC_DISTANCE=90000           # distance between bins (genome-wide mode): ~31k bins on hg38
RUN_SPP="${RUN_SPP:-0}"        # phantompeakqualtools: 0 since 2026-10-20 — on paired-end CUT&RUN BAMs NSC/RSC are tautological (both mates present) and it costs hours; 1 = legacy behaviour

# ---- Coverage / deepTools (2_bowtie2: bamCoverage) ----
BINSIZE=10
GENOMESIZE=2913022398          # hg38 effective genome size
NORMALIZE="RPGC"
IGNORE_CHR="chrM"

# ---- Space saving (2_bowtie2) ----
DELETE_TRIMMED_AFTER_ALIGN=1   # delete *_val_*.fq.gz after alignment

# ---- Positional-duplicate handling (2_bowtie2 tracks, 3_homer_tags, 4.1_peak_macs3) ----
# CUT&RUN/CUT&Tag cut at defined positions flanking the bound factor, so independent
# molecules legitimately share fragment ends. A hard cap of 1 can therefore discard a
# large fraction of real signal, and it does so unevenly across libraries (the cap bites
# hardest in the lowest-complexity samples). These three knobs set the cap per tool.
# DEFAULTS REPRODUCE THE HISTORICAL BEHAVIOUR (cap = 1) — existing projects are unchanged.
#   BAMCOV_IGNOREDUP : 1 = pass --ignoreDuplicates to bamCoverage (cap 1); 0 = keep all
#                      (with 1, 2_bowtie2 also passes --samFlagExclude 4 --exactScaling so the RPGC scale
#                      factor counts the removed duplicates — deepTools 3.5.6 does not otherwise; fixed 2026-12-10)
#   HOMER_TBP        : makeTagDirectory max tags per bp; EMPTY = no cap (HOMER's own default)
#   MACS3_KEEPDUP    : MACS3 --keep-dup value: "1", "3", ..., "all", or "auto"
# If BAM_DIR already points at a PRE-CAPPED BAM set, set all three to their no-cap values
# (0 / empty / all) or the cap is applied twice.
# PE note: HOMER stores each mate as a 0.5-weight tag, so -tbp 1 = TWO identical 5'-ends per bp per strand, and findPeaks
# re-caps at its own -tbp auto (= 1.0 at typical depth). HOMER_TBP="" alone therefore does NOT give an uncapped HOMER call;
# an uncapped variant needs HOMER_TBP="" + a separate TAG_DIR + FINDPEAKS_FACTOR_EXTRA="-tbp 0 -C 0".
BAMCOV_IGNOREDUP="${BAMCOV_IGNOREDUP:-1}"
HOMER_TBP="${HOMER_TBP-1}"     # NB "-" not ":-" so HOMER_TBP="" means "no cap", not "1"
MACS3_KEEPDUP="${MACS3_KEEPDUP:-1}"

# ---- Peak calling (4.1 MACS3, 4.2 HOMER) ----
PEAKCALL_GROUPS_FILE="${BASE}/peakcall_groups.tsv"
# Format: ip_bam<TAB>control_bam<TAB>name<TAB>type  (control "-"/"none"/"NA" = no control; type TF|Histone)

BLACKLIST="${HOME}/work/ref/blacklist/${GENOME}/${GENOME}-blacklist.v2.bed"

# MACS3 (4.1) — BAMPE for paired-end, BAM for single-end (set above from SE)
MACS3_CMD="macs3"
MACS3_GENOMESIZE="hs"
MACS3_FDR=0.05
MACS3_BROAD_CUTOFF=0.10

# HOMER (4.2) — extra findPeaks arguments for -style factor rows only (e.g. "-size 200" for a fixed TF window, "-tbp 0 -C 0" for an
# uncapped variant); empty = HOMER defaults (-size auto). -style histone rows are never touched.
FINDPEAKS_FACTOR_EXTRA="${FINDPEAKS_FACTOR_EXTRA:-}"
# HOMER (3) — makeTagDirectory -genome <GENOME> -checkGC: per-library tag-GC vs genome-GC tables (MultiQC HOMER module draws them;
# the one post-alignment contamination readout). 0 to skip.
HOMER_CHECKGC="${HOMER_CHECKGC:-1}"

###############################################################################
# Helpers
###############################################################################
mkdir -p "$TMPDIR" "$RAW_DIR" "$TRIM_DIR" "$ALIGN_DIR" "$BAM_DIR" "$TRACK_DIR" "$BAMQC_DIR" "$TAG_DIR" "$PEAK_DIR" "$MACS3_DIR" "$HOMER_PEAK_DIR" "$LOG_DIR" "$MULTIQC_OUT"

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
