#!/usr/bin/env bash
set -euo pipefail

###############################################################################
# 0_config.sh — PRO-seq / GRO-seq pipeline (declared read orientation, RNA 3′-end tracks, pausing index)
#
# Purpose
#   Central configuration file for the PRO-seq upstream pipeline (forked from scripts/pipeline/csrna/).
#   PRO-specific parts:
#     1. READ1_STRAND (default sense) — the library's read-1 orientation relative to the RNA. Every
#        strand-aware tool (bigWig labels, HOMER -flip, RNA 3′-end tracks, pausing counts) derives its
#        setting from this one value; step 2 checks it against the data (strand gate) and stops on a
#        mismatch. Replaces PROSEQ_FLIP_STRAND, which drove the tools in opposite senses (review
#        2026-12-11: no value of it was correct).
#     2. LIBRARY_KIT — adapter preset (e3420 | neb_small_rna | polya_se | custom).
#     3. RNA 3′-end tracks (Pol II active site, single nucleotide, CPM) next to the RPGC browsing tracks.
#     4. HOMER_STYLE=groseq transcript calls; step 4.3 = pausing index + divergent pairs.
#     5. No de-duplication by default (no UMIs); PRO_DEDUP=fragment is an opt-in PE sensitivity mode.
#
# Expected environment
#   - Prepends conda env "bio" to PATH when available (trim_galore, cutadapt,
#     fastqc, bowtie2, samtools, deeptools, homer, bedtools, macs3).
#   - Skip: CONDA_BIO_ENV="" ./run_all.sh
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
# preseq does not solve inside bio on glibc-2.23 nodes (genome1); it lives in its own env. APPEND, so the
# env's other tools never shadow bio's.
PRESEQ_ENV="${PRESEQ_ENV:-${HOME}/miniforge3/envs/preseq}"
[[ -d "${PRESEQ_ENV}/bin" ]] && export PATH="${PATH}:${PRESEQ_ENV}/bin"

# ---- Directories ----
RAW_DIR="${BASE}/data"              # 1_trim_qc input
TRIM_DIR="${BASE}/cleandata"        # 1_trim_qc out; 2_bowtie2 input
ALIGN_DIR="${BASE}/align"
BAM_DIR="${ALIGN_DIR}/bam"           # 2, 3, 4.1, 4.2, 5_qc
TRACK_DIR="${ALIGN_DIR}/track"       # 2_bowtie2 bigWigs
BAMQC_DIR="${BAM_DIR}/bamqc"        # 2, 5_qc
TAG_DIR="${ALIGN_DIR}/tags"         # 3_homer_tags out; 4.2, 4.3 input
PEAK_DIR="${BASE}/peaks"
MACS3_DIR="${PEAK_DIR}/macs3"        # 4.1 out
HOMER_PEAK_DIR="${PEAK_DIR}/homer"   # 4.2 out (findPeaks -style groseq)
PAUSING_DIR="${BASE}/pausing"        # 4.3 out (pausing index + divergent pairs)
MULTIQC_OUT="${BASE}/multiqc"        # 5_qc
LOG_DIR="${BASE}/logs"

# Scratch for tools that write temporary files (deepTools bedGraph chunks; MACS3 --tempdir). Project-local on
# purpose: the nightly /tmp cleaner on linux01 (~/work/guard/clean_tmp.sh --apply, 04:00) deleted _deeptools_*.bg
# under a running bamCoverage on 2026-10-21. The guard now skips them while deepTools runs, but pipeline scratch
# stays off /tmp regardless. Lives under the standard, git-ignored scratch/. Override with PIPELINE_TMPDIR=/path.
TMPDIR="${PIPELINE_TMPDIR:-${BASE}/scratch/tmp}"; export TMPDIR

# cleanup_tmp_on_exit: step scripts name their temp files <tag>_<PID>... (or ....<PID>....) under TMPDIR. Called after
# log_start, it removes this shell's leftovers when the step exits, on success or on an error. No INT/TERM trap on
# purpose (bash would then wait for the running tool before reacting to `kill`), so a killed step can leave files:
# the step reports them at its next start; delete scratch/tmp/* when nothing is running.
cleanup_tmp_on_exit() {
  mkdir -p "$TMPDIR"
  local left=( "${TMPDIR}"/* )
  if [[ -e "${left[0]:-}" ]]; then
    echo "[INFO] ${TMPDIR} holds ${#left[@]} file(s) left by an earlier (killed?) run; safe to delete when nothing is running."
  fi
  trap 'rm -rf "${TMPDIR}"/*_"$$".* "${TMPDIR}"/*_"$$"_* "${TMPDIR}"/*."$$".* 2>/dev/null || true' EXIT
}

# ---- Library chemistry: kit preset + read-1 orientation -------------------
# LIBRARY_KIT sets the adapter defaults (and SE / poly-A defaults for the 2015 chemistry):
#   e3420          NEB E3420 Low-bias Small RNA (2025-): R1 auto-detected (TruSeq AGATCGGAAGAGC...),
#                  R2 3′ adapter = TruSeq Read-2 AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT. The small-RNA 5′
#                  adapter left 57 % of HEK293T R2 untrimmed and dropped concordant pairs 94 → 67 %.
#   neb_small_rna  legacy NEB small-RNA kits (E7300/E7330/E7560; PRO 2023-24): R2 3′ adapter = Illumina
#                  small-RNA 5′ adaptor read-through GATCGTCGGACTGTAGAACTCTGAAC.
#   polya_se       2015 poly-A-tailed single-end GRO/PRO (e.g. PRO_151113): SE=1, the poly-A tail is the
#                  3′ adapter → RUN_POLYA_TRIM=1 by default; consider TRIM_2COLOUR=0 for HiSeq-era runs.
#   custom         nothing preset; set SMALL_RNA_5P_ADAPTER (and SE) yourself.
LIBRARY_KIT="${LIBRARY_KIT:-e3420}"
case "$LIBRARY_KIT" in
  e3420)         _KIT_R2_ADAPTER="AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"; _KIT_SE=0; _KIT_POLYA=0 ;;
  neb_small_rna) _KIT_R2_ADAPTER="GATCGTCGGACTGTAGAACTCTGAAC";        _KIT_SE=0; _KIT_POLYA=0 ;;
  polya_se)      _KIT_R2_ADAPTER="";                                  _KIT_SE=1; _KIT_POLYA=1 ;;
  custom)        _KIT_R2_ADAPTER="";                                  _KIT_SE=0; _KIT_POLYA=0 ;;
  *) echo "ERROR: LIBRARY_KIT='${LIBRARY_KIT}' (expected e3420 | neb_small_rna | polya_se | custom)" >&2
     return 1 2>/dev/null || exit 1 ;;
esac

# READ1_STRAND: orientation of read 1 relative to the RNA.
#   sense      R1 reads the RNA 5′→3′ (standard small-RNA kits: E3420, legacy NEB, poly-A-tailed 2015).
#              Measured 2026-12-11 on every lab PRO library (2015 SE, 2023, 2024, 2026 HEK293T) and csRNA:
#              45S rRNA k-mers 119,304 sense vs 15 antisense (HEK), similar in all others. In PE the RNA
#              3′ end (Pol II active site) is the R2 5′ base.
#   antisense  Kwak 2013 / Mahat 2016 adapter layout (R1 = reverse complement, R1 5′ base = RNA 3′ end).
# Every strand-aware output derives from this value; step 2's strand gate measures it per BAM and stops
# the run if the data disagree (STRAND_GATE=0 to bypass, e.g. a genome without the rDNA contig).
READ1_STRAND="${READ1_STRAND:-sense}"
case "$READ1_STRAND" in
  sense|antisense) ;;
  *) echo "ERROR: READ1_STRAND='${READ1_STRAND}' (expected sense | antisense)" >&2; return 1 2>/dev/null || exit 1 ;;
esac
if [[ -n "${PROSEQ_FLIP_STRAND:-}" ]]; then
  echo "ERROR: PROSEQ_FLIP_STRAND is retired (it inverted the HOMER tags and the single-end pausing index at" >&2
  echo "       its default, and the bigWigs at 0). Unset it and declare READ1_STRAND=sense|antisense instead." >&2
  return 1 2>/dev/null || exit 1
fi
STRAND_GATE="${STRAND_GATE:-1}"

# ---- Single-end mode (SE=1) vs paired-end (SE=0) ----
SE="${SE:-$_KIT_SE}"
[[ "$SE" -eq 1 ]] && MACS3_FORMAT="${MACS3_FORMAT:-BAM}" || MACS3_FORMAT="${MACS3_FORMAT:-BAMPE}"

# ---- Duplicates -----------------------------------------------------------
# No de-duplication by default: these libraries have no UMIs, and position duplicates at pause sites are
# biological (review 2026-12-11; PEPPRO, proseq2.0, nf-core/nascent and HOMER's nascent-RNA guidance agree).
# PRO_DEDUP=fragment (PE only) removes pairs with identical both ends (samtools markdup -r) as a sensitivity
# analysis. It writes a parallel output tree (align/bam/fdedup, align/track_fdedup, align/tags_fdedup,
# peaks/homer_fdedup, pausing_fdedup, multiqc_fdedup) so both versions can be compared; every output and
# every normalisation in that mode uses the de-duplicated reads.
PRO_DEDUP="${PRO_DEDUP:-none}"
case "$PRO_DEDUP" in
  none) ;;
  fragment) if [[ "$SE" -eq 1 ]]; then
              echo "ERROR: PRO_DEDUP=fragment needs paired-end data (SE dedup can only be by position, which collapses pause stacks)" >&2
              return 1 2>/dev/null || exit 1
            fi ;;
  *) echo "ERROR: PRO_DEDUP='${PRO_DEDUP}' (expected none | fragment)" >&2; return 1 2>/dev/null || exit 1 ;;
esac

# ---- Step toggles (used by run_all.sh) ----
RUN_TRIM="${RUN_TRIM:-1}"
RUN_POLYA_TRIM="${RUN_POLYA_TRIM:-$_KIT_POLYA}"  # 1.1_polya_trim.sh — on for LIBRARY_KIT=polya_se; else enable when FastQC flags poly-A
RUN_BOWTIE2="${RUN_BOWTIE2:-1}"
RUN_HOMER_TAGS="${RUN_HOMER_TAGS:-1}"
RUN_PEAK_MACS3="${RUN_PEAK_MACS3:-0}"  # rarely appropriate for nascent RNA
RUN_PEAK_HOMER="${RUN_PEAK_HOMER:-1}"  # findPeaks -style groseq (transcript calls)
RUN_PAUSING="${RUN_PAUSING:-1}"        # 4.3_pausing_divergent.sh
RUN_QC="${RUN_QC:-1}"
# 5_qc.sh preseq lc_extrap (-P for PE). Off by default: pause stacks make position-level complexity
# uninterpretable, and it takes hours per deep BAM. The fragment-level duplicate rate (RUN_DUP_QC) is the
# complexity readout for PE PRO libraries.
RUN_PRESEQ="${RUN_PRESEQ:-0}"
RUN_DUP_QC="${RUN_DUP_QC:-1}"   # 5_qc.sh: samtools markdup stats (fragment level, PE only; nothing removed)

# ---- Poly-A / poly-T trim (1.1) ------------------------------------------
# Only consulted when RUN_POLYA_TRIM=1. Defaults match cutadapt's usual.
POLYA_MIN_STRETCH="${POLYA_MIN_STRETCH:-10}"    # minimum A/T run length to trim
POLYA_ERROR_RATE="${POLYA_ERROR_RATE:-0.1}"     # cutadapt -e

# ---- Trimming (1_trim_qc) — PRO-seq small-RNA chemistry ------------------
# PRO-seq inserts ~20–100 nt; min length 20 avoids garbage.
TRIM_STRINGENCY=5
TRIM_MIN_LENGTH=20
TRIM_QUAL=25
TRIM_CPU=8
# 1: --nextseq (2-colour NextSeq/NovaSeq poly-G aware quality trim); 0: --quality (4-colour HiSeq-era runs,
# where --nextseq strips genuine trailing G bases).
TRIM_2COLOUR="${TRIM_2COLOUR:-1}"
TRIM_GALORE_EXTRA="${TRIM_GALORE_EXTRA:-}"
# R2 3′ adapter, passed to Trim Galore as --adapter2 (R2 is trimmed with THIS sequence only; R1 is
# auto-detected). Default comes from LIBRARY_KIT. `${VAR-default}` on purpose: SMALL_RNA_5P_ADAPTER=""
# disables --adapter2 (both mates auto-detected). The name is historical; for E3420 it is the TruSeq R2 adapter.
SMALL_RNA_5P_ADAPTER="${SMALL_RNA_5P_ADAPTER-$_KIT_R2_ADAPTER}"

# ---- Alignment (2_bowtie2) -----------------------------------------------
BT2_CPU=12
BAMCOV_CPU=8
# bowtie2 preset. End-to-end (--very-sensitive) keeps 20–22 nt inserts (local mode's score floor exceeds a
# perfect match for L ≤ 22: 0 % of 20–21-nt reads aligned) and does not soft-clip the RNA ends.
# --dovetail tolerates mates that overshoot each other by residual adapter bases. Measured on 500k HEK293T
# E3420 pairs (2026-12-11): concordant 93.5 % local, 94.5 % end-to-end, 96.3 % end-to-end + --dovetail.
# Needs the right R2 adapter (LIBRARY_KIT): with adapter left in R2, end-to-end pairing collapses.
BT2_PRESET="${BT2_PRESET:---very-sensitive}"
BT2_PE_FLAGS="${BT2_PE_FLAGS---dovetail}"
# Extra bowtie2 args. Mate orientation (--fr, bowtie2's default) has no bearing on strand: strand comes
# from READ1_STRAND only.
BT2_EXTRA="${BT2_EXTRA:-}"
# 1: emit strand-separated bigWigs (_fwd.bw = RNA on +, _rev.bw = RNA on −).
STRAND_BIGWIG="${STRAND_BIGWIG:-1}"
# When STRAND_BIGWIG=1: also emit unstranded ${sample}.bw.
COMBINED_BIGWIG="${COMBINED_BIGWIG:-1}"
# 1: single-nucleotide RNA 3′-end tracks (Pol II active site): ${sample}_3p_{fwd,rev}.cpm.bw (CPM) and
# .raw.bw (counts; dREG/PINTS-style input, and the source of step 4.3's pausing counts).
RNA3P_TRACKS="${RNA3P_TRACKS:-1}"
# 1: HOMER makeTagDirectory -sspe (stranded PE). Forced off for SE.
HOMER_SS_PE="${HOMER_SS_PE:-1}"
[[ "$SE" -eq 1 ]] && HOMER_SS_PE=0
# HOMER makeTagDirectory -tbp <#> (max tags per bp). EMPTY = no cap (default): without UMIs, pause stacks
# are biological, and in PE -sspe tag dirs -tbp 1 collapses identical short fragments exactly where paused
# RNAs are. HOMER_TBP=3 reproduces the lab's 2017–2023 published GRO/PRO convention when comparability matters.
HOMER_TBP="${HOMER_TBP:-}"
# Mapping-quality floor for every read-counting output (tracks, 3′-end tracks, pausing counts); HOMER's own
# default is also 10. The read sets still differ in other filters: HOMER tag dirs keep non-proper pairs and
# blacklisted/unplaced reads, while the tracks and pausing counts use proper pairs with TRACK_BLACKLIST removed.
MIN_MAPQ="${MIN_MAPQ:-10}"

# ---- Reference (hg38) ----
GENOME="${GENOME:-hg38}"
# REF_ROOT = root of shared reference data (bowtie2 indexes + genome FASTAs).
# Defaults to the NAS on this box; on a node with no NAS, export REF_ROOT (e.g. REF_ROOT=$HOME/work/ref).
REF_ROOT="${REF_ROOT:-$([ -d /mnt/share/archive/bkup/ref ] && echo /mnt/share/archive/bkup/ref || echo "$HOME/work/ref")}"
GENOME_INDEX="${GENOME_INDEX:-${REF_ROOT}/align/bowtie2/${GENOME}_noalt/${GENOME}}"

# ---- QC (5_qc) ----
QC_THREADS=8
BAMQC_REGION="chr19"

# ---- Coverage / deepTools (2_bowtie2: bamCoverage) -----------------------
# The RPGC tracks are whole-read coverage for browsing (their unit scales as 1/read length, so compare
# libraries on the CPM RNA 3′-end tracks). Both families drop MAPQ < MIN_MAPQ, read pairs that are not
# proper pairs (PE), and everything in TRACK_BLACKLIST (default adds chrM and the unplaced contigs, which
# hold the rDNA arrays: rDNA/chrM/unplaced reads were 72–80 % of single-base spikes, 2026-12-11), and those
# reads leave the normalisation denominator too.
BINSIZE=10
GENOMESIZE=2913022398          # deepTools hg38 effective genome size
NORMALIZE="RPGC"
IGNORE_CHR="chrM"
# BAMCOV_IGNORE_DUP is retired for PRO (deepTools position dedup collapses pause stacks, and with RPGC it
# reproduced the CnR (1 − dup) scaling bug). Use PRO_DEDUP=fragment for a de-duplicated sensitivity run.
if [[ "${BAMCOV_IGNORE_DUP:-0}" -ne 0 ]]; then
  echo "ERROR: BAMCOV_IGNORE_DUP is retired for PRO-seq; use PRO_DEDUP=fragment (PE) instead." >&2
  return 1 2>/dev/null || exit 1
fi

# ---- Space saving (2_bowtie2) --------------------------------------------
DELETE_TRIMMED_AFTER_ALIGN=1

# ---- Peak calling (4.1 MACS3, 4.2 HOMER) ---------------------------------
# Groups file format: ip_bam<TAB>control_bam<TAB>name<TAB>type
#   (control "-"/"none"/"NA" = no control; type TF|Histone — ignored by -style groseq)
PEAKCALL_GROUPS_FILE="${PEAKCALL_GROUPS_FILE:-${BASE}/peakcall_groups.tsv}"
# BLACKLIST="none" opts out explicitly; a path that does not exist is an error (a silently dropped
# blacklist shifted the RPGC factor 10–20 % and drew the chr21 rDNA).
BLACKLIST="${BLACKLIST:-${HOME}/work/ref/blacklist/${GENOME}/${GENOME}-blacklist.v2.bed}"
# Tracks, 3′-end tracks and their denominators: ENCODE blacklist + chrM + unplaced/random contigs.
# That BED's own header says "peak filtering only; NOT the bamCoverage blacklist": that is the CnR policy.
# PRO/csRNA use it for tracks on purpose. Without the file this falls back to ENCODE-only, and step 2 warns.
TRACK_BLACKLIST="${TRACK_BLACKLIST:-$( [[ -f "${BLACKLIST%.bed}.plus_chrM_unplaced.bed" ]] && echo "${BLACKLIST%.bed}.plus_chrM_unplaced.bed" || echo "$BLACKLIST")}"
# HOMER transcripts are dropped only when >= PEAK_BLACKLIST_FRAC of their length is blacklisted.
PEAK_BLACKLIST="${PEAK_BLACKLIST:-$TRACK_BLACKLIST}"
PEAK_BLACKLIST_FRAC="${PEAK_BLACKLIST_FRAC:-0.5}"

# MACS3 (4.1) — off by default; kept available for specific analyses.
MACS3_CMD="macs3"
MACS3_GENOMESIZE="hs"
MACS3_FDR=0.05
MACS3_BROAD_CUTOFF=0.10

# HOMER findPeaks (4.2) — groseq style for PRO-seq nascent transcript calling.
# Other valid styles: factor, histone, tss, mRNA, super, etc.
HOMER_STYLE="${HOMER_STYLE:-groseq}"

# ---- Pausing index + divergent TSS (4.3) ---------------------------------
# One TSS per gene: the Ensembl_canonical transcript of every protein_coding / lncRNA gene on the primary
# chromosomes of PI_GTF. Counts are RNA 3′ ends (Pol II active sites, from the raw 3′-end tracks), so each
# fragment counts once, on its own strand.
PI_GTF="${PI_GTF:-${HOME}/work/ref/annot/${GENOME}/gencode.v45.primary_assembly.annotation.gtf.gz}"
PI_GENE_TYPES="${PI_GENE_TYPES:-protein_coding,lncRNA}"
PI_PROM_UP="${PI_PROM_UP:-50}"          # promoter-proximal window: TSS − PI_PROM_UP ..
PI_PROM_DOWN="${PI_PROM_DOWN:-300}"     #                           .. TSS + PI_PROM_DOWN
PI_GB_START="${PI_GB_START:-500}"       # gene body: TSS + PI_GB_START ..
PI_GB_END_TRIM="${PI_GB_END_TRIM:-500}" #            .. TES − PI_GB_END_TRIM
PI_GB_MIN_LEN="${PI_GB_MIN_LEN:-1000}"  # minimum gene-body window length (bp)
PI_EXCLUDE_OVERLAP="${PI_EXCLUDE_OVERLAP:-1}"  # drop genes whose TSS−UP..TES overlaps another selected gene on the same strand
# Summary (MultiQC median/quartiles): genes with promoter + gene-body counts >= PI_MIN_COUNT and gene body > 0
# in EVERY sample (one common gene set), after binomial thinning of every sample to the smallest library's
# 3′-end total when PI_DEPTH_MATCH=1 (the median PI rose 23 % at half depth without it). Per-gene tables keep
# raw counts; pausing/pi_counts_matrix.tsv is the input for a count model (README: DESeq2 region × condition).
PI_MIN_COUNT="${PI_MIN_COUNT:-20}"
PI_DEPTH_MATCH="${PI_DEPTH_MATCH:-1}"
PI_SEED="${PI_SEED:-20261211}"
# Divergent eRNA detection: max distance (bp) upstream of a + transcript's 5′
# end to accept an antisense (- strand) call from findPeaks as its divergent pair.
DIVERGENT_WINDOW="${DIVERGENT_WINDOW:-1000}"

# ---- Analysis read set + output trees -------------------------------------
# PRO_DEDUP=none: downstream steps read align/bam. PRO_DEDUP=fragment: they read align/bam/fdedup and
# write to parallel *_fdedup trees (never mixed with the default outputs).
if [[ "$PRO_DEDUP" == "fragment" ]]; then
  ANALYSIS_BAM_DIR="${BAM_DIR}/fdedup"
  TRACK_DIR="${ALIGN_DIR}/track_fdedup"
  TAG_DIR="${ALIGN_DIR}/tags_fdedup"
  MACS3_DIR="${PEAK_DIR}/macs3_fdedup"
  HOMER_PEAK_DIR="${PEAK_DIR}/homer_fdedup"
  PAUSING_DIR="${BASE}/pausing_fdedup"
  MULTIQC_OUT="${BASE}/multiqc_fdedup"
  # PEAKCALL_GROUPS_FILE is shared: 4.1/4.2 resolve BAM names against ANALYSIS_BAM_DIR and find tag dirs
  # by sample name, so the same rows address the de-duplicated set.
else
  ANALYSIS_BAM_DIR="${BAM_DIR}"
fi
ANALYSIS_BAMQC_DIR="${ANALYSIS_BAM_DIR}/bamqc"

###############################################################################
# Helpers
###############################################################################
mkdir -p "$TMPDIR" "$RAW_DIR" "$TRIM_DIR" "$ALIGN_DIR" "$BAM_DIR" "$TRACK_DIR" "$BAMQC_DIR" "$TAG_DIR" "$PEAK_DIR" "$MACS3_DIR" "$HOMER_PEAK_DIR" "$PAUSING_DIR" "$LOG_DIR" "$MULTIQC_OUT" "$ANALYSIS_BAM_DIR" "$ANALYSIS_BAMQC_DIR"

check_cmd() {
  local cmd="$1"
  if ! command -v "$cmd" >/dev/null 2>&1; then
    echo "ERROR: Required command '$cmd' not found in PATH." >&2
    exit 1
  fi
}

check_cmd_string() {
  local cmdstr="$1"
  local first
  first="$(echo "$cmdstr" | awk '{print $1}')"
  if ! command -v "$first" >/dev/null 2>&1; then
    echo "ERROR: Required command '$first' not found in PATH (needed for: $cmdstr)" >&2
    exit 1
  fi
}

# ---- Parameter sidecars (rebuild cached outputs when their inputs or settings change) ----
# params_sig ARG... -> short hash of the arguments (one per line).
params_sig() { printf '%s\n' "$@" | sha1sum | cut -c1-12; }
# params_current SIDECAR SIG [DEP...] -> 0 when SIDECAR exists, holds SIG on its first line, and no DEP is newer.
params_current() {
  local sc="$1" sig="$2"; shift 2
  [[ -s "$sc" ]] || return 1
  [[ "$(head -n1 "$sc")" == "$sig" ]] || return 1
  local d; for d in "$@"; do [[ -e "$d" && "$d" -nt "$sc" ]] && return 1; done
  return 0
}
# params_write SIDECAR SIG ARG... -> SIG on line 1, then the human-readable arguments.
params_write() { local sc="$1" sig="$2"; shift 2; { echo "$sig"; printf '%s\n' "$@"; } > "$sc"; }

# require_blacklist PATH -> exits unless PATH exists or is "none" (explicit opt-out).
require_blacklist() {
  local bl="$1"
  [[ "$bl" == "none" || -f "$bl" ]] && return 0
  echo "ERROR: blacklist not found: $bl (set BLACKLIST/TRACK_BLACKLIST=none to run without one)" >&2
  exit 1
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
