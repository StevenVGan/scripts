#!/usr/bin/env bash
set -euo pipefail
shopt -s nullglob

###############################################################################
# 5_qc.sh — PRO-seq QC + MultiQC
#
# Run after alignment (steps 1–4). Reads the analysis BAMs (ANALYSIS_BAM_DIR: align/bam, or
# align/bam/fdedup with PRO_DEDUP=fragment).
#
# Steps:
#   1) Per-BAM library complexity:
#      - fragment-level duplicate rate (RUN_DUP_QC=1, PE): samtools markdup stats, nothing removed. Without
#        UMIs this is an upper bound on PCR duplication (identical both ends); position-level duplicates are
#        not reported because pause stacks make them biological.
#      - preseq lc_extrap (RUN_PRESEQ=1; -P for PE), off by default.
#      phantompeakqualtools is intentionally omitted (ChIP-style cross-correlation).
#   1b) Strand gate table (from step 2) → strand_check_mqc.tsv.
#   2) deepTools: plotFingerprint (all reads; no de-duplication), multiBamSummary → plotPCA / plotCorrelation.
#   3) MACS3 summary (optional). Pausing-index summary (optional; produced by
#      step 4.3 as pausing_index_summary_mqc.tsv).
#   4) multiqc_config.yaml (sample-name merges, column order/visibility).
#   5) Run multiqc.
###############################################################################

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/0_config.sh"

log_start "5_multiqc"
cleanup_tmp_on_exit

for c in samtools plotFingerprint plotPCA plotCorrelation multiBamSummary multiqc; do
  check_cmd "$c"
done
if [[ "${RUN_PRESEQ:-0}" -eq 1 ]]; then check_cmd preseq; fi

THREADS="${QC_THREADS:-8}"

echo "=== PRO-seq QC + MultiQC ==="

###############################################################################
# Inputs: sorted BAMs
###############################################################################

sorted_bams=( "${ANALYSIS_BAM_DIR}"/*_sorted.bam )

if (( ${#sorted_bams[@]} == 0 )); then
  echo "[WARN] No *_sorted.bam in $ANALYSIS_BAM_DIR. Exiting."
  exit 0
fi
QC_DIR="$ANALYSIS_BAMQC_DIR"
# Multi-sample outputs (fingerprint, multiBamSummary/PCA/correlation) are rebuilt when the BAM set or any BAM
# changes (a new sample used to leave a stale PCA labelled with the old samples).
bam_names=(); for bam in "${sorted_bams[@]}"; do bam_names+=( "${bam##*/}" ); done
BAMSET_SIG=$(params_sig "${bam_names[@]}" "region=${BAMQC_REGION:-}")
labels=(); for bam in "${sorted_bams[@]}"; do labels+=( "$(basename "$bam" _sorted.bam)" ); done
# Sample count: a sample lost upstream would otherwise just be missing from every table.
raw_r1=( "${RAW_DIR}"/*_R1.fastq.gz )
if (( ${#raw_r1[@]} > 0 && ${#raw_r1[@]} != ${#sorted_bams[@]} )); then
  echo "[WARN] ${#raw_r1[@]} raw sample(s) in ${RAW_DIR} but ${#sorted_bams[@]} BAM(s) in ${ANALYSIS_BAM_DIR}."
fi

###############################################################################
# STEP 1: preseq
###############################################################################

echo "=== STEP 1: library complexity — RUN_DUP_QC=${RUN_DUP_QC:-1} (fragment duplicates, PE), RUN_PRESEQ=${RUN_PRESEQ:-0} ==="

DUP_SUMMARY="${QC_DIR}/fragment_duplicates_mqc.tsv"
rm -f "$DUP_SUMMARY"
if [[ "${SE:-0}" -ne 1 && "${RUN_DUP_QC:-1}" -eq 1 ]]; then
  echo -e "Sample\tFragment_dup_pct\tPaired_reads_examined" > "$DUP_SUMMARY"
fi

for bam in "${sorted_bams[@]}"; do
  sample=$(basename "$bam" _sorted.bam)
  echo "[STEP1] $sample"

  if [[ "${SE:-0}" -ne 1 && "${RUN_DUP_QC:-1}" -eq 1 ]]; then
    # PRO_DEDUP=fragment: step 2 already wrote the stats of the original BAM next to the de-duplicated one.
    md_file="${QC_DIR}/${sample}.markdup.txt"
    src_bam="$bam"
    [[ "$PRO_DEDUP" == "fragment" ]] && src_bam="${BAM_DIR}/${sample}_sorted.bam"
    if [[ ! -s "$md_file" || "$src_bam" -nt "$md_file" ]]; then
      echo "  - samtools markdup (stats only) -> $md_file"
      t="${TMPDIR}/dupqc_${sample}_$$"
      mt=$(( THREADS / 4 )); (( mt >= 1 )) || mt=1   # the four samtools stages share QC_THREADS
      samtools collate -@ "$mt" -O -u "$src_bam" "${t}_collate" \
        | samtools fixmate -@ "$mt" -m -u - - \
        | samtools sort -@ "$mt" -m 2G -u -T "${t}_sort" - \
        | samtools markdup -@ "$mt" -s -f "${md_file}.tmp" -T "${t}_md" -u - /dev/null
      mv "${md_file}.tmp" "$md_file"
    fi
    awk -F': ' -v s="$sample" '$1=="PAIRED"{p=$2} $1=="DUPLICATE PAIR"{d=$2} END{ if (p>0) printf "%s\t%.2f\t%d\n", s, 100*d/p, p }' "$md_file" >> "$DUP_SUMMARY"
  fi

  preseq_file="${QC_DIR}/${sample}.preseq.txt"
  if [[ "${RUN_PRESEQ:-0}" -eq 1 ]]; then
    preseq_opts=( -B )
    [[ "${SE:-0}" -eq 1 ]] || preseq_opts+=( -P -l 1000 )
    preseq_sig=$(params_sig "${preseq_opts[@]}" "${bam##*/}")
    if [[ ! -s "$preseq_file" ]] || ! params_current "${preseq_file}.params" "$preseq_sig" "$bam"; then
      echo "  - preseq lc_extrap ${preseq_opts[*]} -> $preseq_file"
      if preseq lc_extrap "${preseq_opts[@]}" "$bam" -o "$preseq_file" -v; then
        params_write "${preseq_file}.params" "$preseq_sig" "preseq lc_extrap ${preseq_opts[*]} ${bam##*/}"
      else
        echo "  [WARN] preseq failed for $sample (continuing)"; rm -f "$preseq_file" "${preseq_file}.params"
      fi
    fi
  fi
done

# Strand gate results (step 2 writes one row per raw BAM)
STRAND_SUMMARY="${QC_DIR}/strand_check_mqc.tsv"
strand_files=( "${BAMQC_DIR}"/*.strand_check.tsv )
if (( ${#strand_files[@]} > 0 )); then
  { head -n1 "${strand_files[0]}"; for f in "${strand_files[@]}"; do tail -n +2 "$f"; done; } > "$STRAND_SUMMARY"
  echo "=== STEP 1b: strand gate table → $STRAND_SUMMARY ==="
fi

###############################################################################
# STEP 2: deepTools — plotFingerprint, multiBamSummary, PCA/Correlation
###############################################################################

echo "=== STEP 2: deepTools ==="

fp_extra=()   # no --ignoreDuplicates: without UMIs, PRO duplicates at pause sites are largely biological

FINGERPRINT_RAW="${QC_DIR}/fingerprint_rawcounts.txt"
FINGERPRINT_PNG="${QC_DIR}/fingerprint.png"
FP_SIG=$(params_sig "$BAMSET_SIG" "fingerprint --labels")
if [[ ! -f "$FINGERPRINT_RAW" ]] || ! params_current "${FINGERPRINT_RAW}.params" "$FP_SIG" "${sorted_bams[@]}"; then
  echo "[STEP2] plotFingerprint (SE=${SE:-0}${fp_extra[*]:+, }${fp_extra[*]:-})"
  plotFingerprint -b "${sorted_bams[@]}" --labels "${labels[@]}" -o "$FINGERPRINT_PNG" \
    --outRawCounts "$FINGERPRINT_RAW" ${fp_extra[@]+"${fp_extra[@]}"} -p "$THREADS"
  params_write "${FINGERPRINT_RAW}.params" "$FP_SIG" "${bam_names[@]}"
fi

PCA_PNG="${QC_DIR}/deeptools_PCA.png"
PCA_DATA="${QC_DIR}/deeptools_PCA.tab"
CORR_PNG="${QC_DIR}/deeptools_correlation_heatmap.png"
CORR_MATRIX="${QC_DIR}/deeptools_correlation_matrix.tab"
NPZ="${QC_DIR}/multiBamSummary.npz"
if (( ${#sorted_bams[@]} < 2 )); then
  echo "[STEP2] One BAM only: multiBamSummary / PCA / correlation skipped (need >= 2 samples)"
elif ! params_current "${NPZ}.params" "$BAMSET_SIG" "${sorted_bams[@]}" || [[ ! -f "$NPZ" ]]; then
  echo "[STEP2] multiBamSummary -> $NPZ"
  rm -f "$PCA_PNG" "$PCA_DATA" "$CORR_PNG" "$CORR_MATRIX"
  if [[ -n "${BAMQC_REGION:-}" ]]; then
    multiBamSummary bins -b "${sorted_bams[@]}" --region "$BAMQC_REGION" --outFileName "$NPZ" -p "$THREADS"
  else
    multiBamSummary bins -b "${sorted_bams[@]}" --outFileName "$NPZ" -p "$THREADS"
  fi
  params_write "${NPZ}.params" "$BAMSET_SIG" "${bam_names[@]}"
fi

PCA_PNG="${QC_DIR}/deeptools_PCA.png"
PCA_DATA="${QC_DIR}/deeptools_PCA.tab"
CORR_PNG="${QC_DIR}/deeptools_correlation_heatmap.png"
CORR_MATRIX="${QC_DIR}/deeptools_correlation_matrix.tab"
if (( ${#sorted_bams[@]} >= 2 )) && [[ ! -f "$PCA_PNG" || ! -f "$PCA_DATA" || "$NPZ" -nt "$PCA_PNG" ]]; then
  echo "[STEP2] plotPCA"
  plotPCA -in "$NPZ" --labels "${labels[@]}" -o "$PCA_PNG" --outFileNameData "$PCA_DATA"
fi
if (( ${#sorted_bams[@]} >= 2 )) && [[ ! -f "$CORR_PNG" || ! -f "$CORR_MATRIX" || "$NPZ" -nt "$CORR_PNG" ]]; then
  echo "[STEP2] plotCorrelation"
  plotCorrelation -in "$NPZ" --corMethod spearman --skipZeros \
    --whatToPlot heatmap --plotNumbers --labels "${labels[@]}" -o "$CORR_PNG" \
    --outFileCorMatrix "$CORR_MATRIX"
fi

###############################################################################
# STEP 3: MACS3 summary (optional — only if MACS3_DIR has content)
###############################################################################

MACS_SUMMARY="${MACS3_DIR}/custom_macs_stats_mqc.tsv"
macs_has_peaks=0
for bed in "${MACS3_DIR}"/*_filtered.bed; do
  [[ -f "$bed" ]] && { macs_has_peaks=1; break; }
done

if [[ "$macs_has_peaks" -eq 1 ]]; then
  echo "=== STEP 3: MACS3 summary ==="
  echo -e "Sample\tNum_Peaks\tPeak_Type\tFRiP\tFrag_Len" > "$MACS_SUMMARY"
  for bed in "${MACS3_DIR}"/*_filtered.bed; do
    [[ -f "$bed" ]] || continue
    name=$(basename "$bed" _filtered.bed)

    peak_type="Unknown"
    [[ -f "${MACS3_DIR}/${name}_peaks.narrowPeak" ]] && peak_type="Narrow"
    [[ -f "${MACS3_DIR}/${name}_peaks.broadPeak"  ]] && peak_type="Broad"

    n_peaks=$(wc -l < "$bed" | tr -d ' ')

    frag_len="NA"
    xls_file="${MACS3_DIR}/${name}_peaks.xls"
    if [[ -f "$xls_file" ]]; then
      d_val=$(grep -m 1 "# d = " "$xls_file" 2>/dev/null | sed 's/.*# d = //')
      [[ -n "${d_val:-}" ]] && frag_len="$d_val"
    fi

    frip="NA"
    ip_bam="${ANALYSIS_BAM_DIR}/${name}_sorted.bam"
    if [[ -f "$ip_bam" ]]; then
      if [[ -f "${ip_bam}.bai" || -f "${ip_bam%.bam}.bai" ]]; then
        total_mapped=$(samtools view -c -F 260 "$ip_bam")
        reads_in_peaks=$(samtools view -c -F 260 -L "$bed" "$ip_bam")
        frip=$(awk -v inpeaks="$reads_in_peaks" -v total="$total_mapped" \
          'BEGIN { if (total > 0) printf "%.4f", inpeaks/total; else print "0.0000" }')
      fi
    fi

    echo -e "${name}\t${n_peaks}\t${peak_type}\t${frip}\t${frag_len}" >> "$MACS_SUMMARY"
  done
else
  echo "=== STEP 3: MACS3 dir empty or no *_filtered.bed; skipping MACS3 summary ==="
fi

###############################################################################
# STEP 3b: Pausing-index summary (optional — produced by step 4.3; one common gene set, depth-matched)
###############################################################################

PI_QUART_SUMMARY="${PAUSING_DIR}/pausing_index_quartiles_mqc.tsv"
PI_NGENES_SUMMARY="${PAUSING_DIR}/pausing_index_ngenes_mqc.tsv"
if [[ -s "$PI_QUART_SUMMARY" || -s "$PI_NGENES_SUMMARY" ]]; then
  echo "=== STEP 3b: Pausing-index summary present (quartiles + N_genes split) ==="
else
  echo "=== STEP 3b: No pausing_index_*_mqc.tsv (step 4.3 not run); skipping ==="
fi

###############################################################################
# STEP 3c: HOMER transcript summary (step 4.2 findPeaks -style groseq output)
#
# Built-in MultiQC homer_findpeaks module can miss -style groseq outputs, so we
# emit an explicit per-sample summary here. Columns:
#   Sample, N_transcripts (blacklist-filtered), total_peaks (raw findPeaks
#   header), approx_IP_efficiency (from findPeaks header).
###############################################################################

HOMER_SUMMARY="${HOMER_PEAK_DIR}/custom_homer_transcripts_mqc.tsv"
homer_has_output=0
for ann in "${HOMER_PEAK_DIR}"/*.annotatePeaks.txt; do
  [[ -f "$ann" ]] && { homer_has_output=1; break; }
done

if [[ "$homer_has_output" -eq 1 ]]; then
  echo "=== STEP 3c: HOMER transcript summary ==="
  echo -e "Sample\tN_transcripts\tTotal_peaks\tApprox_IP_efficiency" > "$HOMER_SUMMARY"
  for ann in "${HOMER_PEAK_DIR}"/*.annotatePeaks.txt; do
    [[ -f "$ann" ]] || continue
    name=$(basename "$ann" .annotatePeaks.txt)

    # Validated transcript count = non-header lines in blacklist-filtered annotatePeaks
    n_tx=$(tail -n +2 "$ann" | wc -l | tr -d ' ')

    # findPeaks headers preserved from 4.2 (either *_transcripts_stats.txt or others)
    stats_file=""
    for cand in "${HOMER_PEAK_DIR}/${name}_transcripts_stats.txt" \
                "${HOMER_PEAK_DIR}/${name}_peaks_stats.txt" \
                "${HOMER_PEAK_DIR}/${name}_regions_stats.txt"; do
      [[ -f "$cand" ]] && { stats_file="$cand"; break; }
    done

    total_peaks="NA"; ip_eff="NA"
    if [[ -n "$stats_file" ]]; then
      # findPeaks writes "# total peaks = N" (factor/histone) or "# total transcripts = N" (groseq).
      # `|| true` keeps set -euo pipefail from killing the script when the pattern is absent.
      tp=$(grep -m1 -E "^# total (peaks|transcripts) = " "$stats_file" 2>/dev/null | sed 's/.*= //' || true)
      [[ -n "$tp" ]] && total_peaks="$tp"
      # Approximate IP efficiency is only emitted when -i control is supplied; absent for groseq.
      eff=$(grep -m1 -iE "^# approximate IP efficiency = " "$stats_file" 2>/dev/null | sed 's/.*= //; s/%$//' || true)
      [[ -n "$eff" ]] && ip_eff="$eff"
    fi

    echo -e "${name}\t${n_tx}\t${total_peaks}\t${ip_eff}" >> "$HOMER_SUMMARY"
  done
else
  echo "=== STEP 3c: No HOMER annotatePeaks output; skipping transcript summary ==="
fi

###############################################################################
# STEP 4: multiqc_config.yaml
###############################################################################

echo "=== STEP 4: Writing multiqc_config.yaml ==="

# logs/ and run_all*.out copy Trim Galore's cutadapt output: MultiQC parsed them as extra cutadapt reports
# (overwriting the real ones, and a log from an earlier trim could win), so neither is searched.
# Each mode reports only its own tree: default runs ignore the *_fdedup outputs, and vice versa. MultiQC 1.33
# applies fn_ignore_paths to directories (pathlib match), so the patterns name the directories themselves.
# Fragment mode also drops the default align/bam/bamqc (its fingerprint/PCA/custom tables would collide); the
# raw-alignment numbers stay available through the bowtie2 logs.
if [[ "$PRO_DEDUP" == "fragment" ]]; then
  FN_IGNORE_PATHS="fn_ignore_paths:
  - \"*/align/track\"
  - \"*/align/tags\"
  - \"*/align/bam/bamqc\"
  - \"*/peaks/homer\"
  - \"*/peaks/macs3\"
  - \"*/pausing\"
  - \"*/multiqc\"
  - \"*/scratch\"
  - \"*/analysis\"
  - \"*/logs\""
else
  FN_IGNORE_PATHS="fn_ignore_paths:
  - \"*_fdedup\"
  - \"*/fdedup\"
  - \"*/scratch\"
  - \"*/analysis\"
  - \"*/logs\""
fi
# preseq curves are reported only when RUN_PRESEQ=1 (old position-level curves from before 2026-12-11 stay on disk
# but out of the report).
PRESEQ_IGNORE=""
[[ "${RUN_PRESEQ:-0}" -eq 1 ]] || PRESEQ_IGNORE='  - "*.preseq.txt"'

CUSTOM_DATA_BLOCK=""
CUSTOM_HEADER="custom_data:"
if [[ -f "$MACS_SUMMARY" && -s "$MACS_SUMMARY" ]]; then
  CUSTOM_DATA_BLOCK+="
  custom_macs_stats:
    file: \"peaks/macs3/custom_macs_stats_mqc.tsv\"
    section_name: \"MACS Peak Summary\"
    plot_type: \"table\"
    pconfig:
      id: \"custom_macs_stats\"
      title: \"MACS Peak Metrics\"
"
fi
if [[ -f "$PI_QUART_SUMMARY" && -s "$PI_QUART_SUMMARY" ]]; then
  # PI quartile table: Median, Q1, Q3 share an axis (shared_key) so per-sample
  # bars are directly comparable across the three columns.
  CUSTOM_DATA_BLOCK+="
  pausing_index_quartiles:
    file: \"pausing/pausing_index_quartiles_mqc.tsv\"
    section_name: \"PRO-seq Pausing Index — quartiles\"
    description: \"Per-sample median, Q1 and Q3 of the per-gene pausing index (RNA 3′-end density TSS−${PI_PROM_UP}..+${PI_PROM_DOWN} / density TSS+${PI_GB_START}..TES−${PI_GB_END_TRIM}), one canonical TSS per gene. One common gene set (≥${PI_MIN_COUNT} counts and gene body > 0 in every sample), counts thinned to the smallest library when PI_DEPTH_MATCH=1, so samples are comparable.\"
    plot_type: \"table\"
    pconfig:
      id: \"pausing_index_quartiles\"
      title: \"Pausing Index — quartile summary\"
    headers:
      Median_PI:
        title: \"Median PI\"
        description: \"Median pausing index across genes\"
        format: \"{:,.2f}\"
        shared_key: \"pausing_index\"
      Q1_PI:
        title: \"Q1 PI\"
        format: \"{:,.2f}\"
        shared_key: \"pausing_index\"
      Q3_PI:
        title: \"Q3 PI\"
        format: \"{:,.2f}\"
        shared_key: \"pausing_index\"
"
fi
if [[ -f "$PI_NGENES_SUMMARY" && -s "$PI_NGENES_SUMMARY" ]]; then
  # Gene-count table is split off so its 10^5 magnitude doesn't crush the
  # PI quartile bars in a shared MultiQC violin/beeswarm view.
  CUSTOM_DATA_BLOCK+="
  pausing_index_ngenes:
    file: \"pausing/pausing_index_ngenes_mqc.tsv\"
    section_name: \"PRO-seq Pausing Index — gene count\"
    description: \"Genes in the common pausing-index set, and the RNA 3′ ends per sample (total; used after depth matching).\"
    plot_type: \"table\"
    pconfig:
      id: \"pausing_index_ngenes\"
      title: \"Genes evaluated for pausing index\"
    headers:
      N_genes:
        title: \"N genes\"
        description: \"Genes in the common summary set\"
        format: \"{:,.0f}\"
      RNA3p_ends_used:
        title: \"3′ ends used\"
        description: \"RNA 3′ ends after depth matching\"
        format: \"{:,.0f}\"
      RNA3p_ends_total:
        title: \"3′ ends\"
        description: \"RNA 3′ ends passing MAPQ / proper-pair / blacklist filters (the CPM denominator)\"
        format: \"{:,.0f}\"
"
fi
if [[ -f "$STRAND_SUMMARY" && -s "$STRAND_SUMMARY" ]]; then
  CUSTOM_DATA_BLOCK+="
  strand_check:
    section_name: \"Strand gate (read-1 orientation)\"
    description: \"Fraction of read 1 on the RNA sense strand over the 45S rDNA (or GAPDH/ACTB/MALAT1/EEF1A1). ≥ 0.9 = sense, ≤ 0.1 = antisense; step 2 stops when this disagrees with READ1_STRAND.\"
    plot_type: \"table\"
    pconfig:
      id: \"strand_check\"
      title: \"Strand gate\"
    headers:
      R1_sense_fraction:
        title: \"R1 sense fraction\"
        format: \"{:,.3f}\"
"
fi
if [[ -f "$DUP_SUMMARY" && -s "$DUP_SUMMARY" ]]; then
  CUSTOM_DATA_BLOCK+="
  fragment_duplicates:
    section_name: \"Fragment-level duplicates (PE)\"
    description: \"Read pairs whose both ends match another pair, in the ORIGINAL BAM (samtools markdup; with PRO_DEDUP=fragment these are the pairs that were removed, so the analysed BAM has none). Without UMIs this is an upper bound on PCR duplication. Position-level duplicates are not shown: pause stacks make them largely biological.\"
    plot_type: \"table\"
    pconfig:
      id: \"fragment_duplicates\"
      title: \"Fragment-level duplicates\"
    headers:
      Fragment_dup_pct:
        title: \"Fragment dup %\"
        format: \"{:,.1f}\"
      Paired_reads_examined:
        title: \"Paired reads\"
        format: \"{:,.0f}\"
"
fi
DIV_SUMMARY="${PAUSING_DIR}/divergent_pairs_mqc.tsv"
if [[ -f "$DIV_SUMMARY" && -s "$DIV_SUMMARY" ]]; then
  CUSTOM_DATA_BLOCK+="
  divergent_pairs:
    section_name: \"Divergent vs convergent transcript pairs\"
    description: \"groseq transcript pairs within DIVERGENT_WINDOW: divergent (− 5′ end upstream of + 5′ end) vs convergent (facing). Ratio = (divergent + 1) / (convergent + 1). Correctly stranded data give a ratio > 1 (about 2–3 in the 2026-12-11 tests); a ratio far below 1 points to inverted strands.\"
    plot_type: \"table\"
    pconfig:
      id: \"divergent_pairs\"
      title: \"Divergent / convergent pairs\"
"
fi
if [[ -f "$HOMER_SUMMARY" && -s "$HOMER_SUMMARY" ]]; then
  CUSTOM_DATA_BLOCK+="
  custom_homer_transcripts:
    file: \"peaks/homer/custom_homer_transcripts_mqc.tsv\"
    section_name: \"HOMER findPeaks (step 4.2) — nascent transcripts\"
    description: \"Per-sample nascent-transcript counts from findPeaks -style ${HOMER_STYLE}; total_peaks and approx IP efficiency parsed from the findPeaks header block.\"
    plot_type: \"table\"
    pconfig:
      id: \"custom_homer_transcripts\"
      title: \"HOMER Transcript Metrics (findPeaks -style ${HOMER_STYLE})\"
    headers:
      N_transcripts:
        title: \"N transcripts\"
        description: \"Blacklist-filtered transcript count from annotatePeaks.txt\"
        format: \"{:,.0f}\"
      Total_peaks:
        title: \"Raw peaks\"
        description: \"# total peaks from findPeaks header (before annotation + blacklist filter)\"
        format: \"{:,.0f}\"
      Approx_IP_efficiency:
        title: \"IP efficiency %\"
        description: \"Approximate IP efficiency from findPeaks header\"
        format: \"{:,.2f}\"
"
fi
CUSTOM_BLOCK=""
if [[ -n "$CUSTOM_DATA_BLOCK" ]]; then
  CUSTOM_BLOCK="${CUSTOM_HEADER}${CUSTOM_DATA_BLOCK}"
fi

cat > "${BASE}/multiqc_config.yaml" <<EOF
# Sample names: <s>_sorted, <s>_bowtie2 ... -> <s>. Read-level modules (FastQC, Cutadapt) keep <s>_R1 / <s>_R2
# apart (merging them made MultiQC overwrite one mate with the other) and General Stats groups them under <s>.
sample_names_replace_regex: true
sample_names_replace:
  '_R1_val_1(\\.fq\\.gz)?$': "_R1"
  '_R2_val_2(\\.fq\\.gz)?$': "_R2"
  '_sorted$': ""
  '_bowtie2$': ""
  '\\.bam$': ""
  '_vs_.*\$': ""

table_sample_merge:
  "R1": "_R1"
  "R2": "_R2"

fn_ignore_files:
  - "*.sh"
  - "run_all*.out"
  - "*multiqc_config.yaml"
  - "*.bam"
  - "*.bai"
${PRESEQ_IGNORE}
${FN_IGNORE_PATHS}
report_section_order:
  general_stats:
    order: 1000
  fastqc:
    order: 900
  cutadapt:
    order: 850
  bowtie2:
    order: 800
  samtools:
    order: 750
  deeptools:
    order: 700
  homer:
    order: 600
  preseq:
    order: 500
  custom_content:
    order: 400

table_columns_placement:
  fastqc:
    total_sequences: 100
    percent_duplicates: 200
    percent_gc: 300
  cutadapt:
    percent_trimmed: 400
  bowtie_2_hisat2:
    overall_alignment_rate: 500
  homer:
    averageTagLength: 600
    peakSizeEstimate: 700
    fragmentLengthEstimate: 800
  homer_findpeaks:
    total_peaks: 900
    approximate_ip_efficiency: 1000

table_columns_visible:
  fastqc:
    total_sequences: true
    percent_duplicates: false   # sequence-level duplicates of short reads; biological for PRO without UMIs
    percent_gc: true
  cutadapt:
    percent_trimmed: true
  bowtie_2_hisat2:
    overall_alignment_rate: true
  homer:
    averageTagLength: true
    peakSizeEstimate: true
    fragmentLengthEstimate: true
    tagsPerBP: false
    averageFragmentGCcontent: false
  homer_findpeaks:
    total_peaks: true
    approximate_ip_efficiency: true
    expected_tags_per_peak: false
  samtools_stats: false
  'Samtools: stats': false
  samtools_stats-reads_mapped_percent: false
  samtools_stats-reads_properly_paired_percent: false
  samtools_stats-reads_mapped: false
  samtools_stats-error_rate: false
  samtools_stats-non_primary_alignments: false
  samtools_stats-reads_MQ0_percent: false
  samtools_stats-insert_size_average: false
  samtools_stats-raw_total_sequences: false
  'homer_findpeaks-expected_tags_per_peak': false
${CUSTOM_BLOCK}
EOF

###############################################################################
# STEP 5: Run MultiQC
###############################################################################

echo "=== STEP 5: Running MultiQC ==="
multiqc "$BASE" -o "$MULTIQC_OUT" -c "${BASE}/multiqc_config.yaml" -f

# Reference manifest — record genome/blacklist/bio_env_lock for reproducibility.
# See scripts/CONVENTIONS.md §4 + §9.
emit_references_tsv

echo "=== 5_qc (PRO-seq) finished successfully ==="
