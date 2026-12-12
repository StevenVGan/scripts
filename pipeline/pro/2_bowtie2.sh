#!/usr/bin/env bash
set -euo pipefail
shopt -s nullglob

###############################################################################
# 2_bowtie2.sh — PRO-seq alignment, strand gate, optional fragment dedup, tracks
#
# Passes
#   1. Alignment (FASTQ-driven): bowtie2 ${BT2_PRESET} → sorted BAM, idxstats/stats, and the STRAND GATE:
#      R1 orientation is measured on the 45S rDNA (chrUn_GL000220v1, 45S on +) or, when that has too few
#      reads, on GAPDH/ACTB/MALAT1/EEF1A1 (hg38); the run stops if it contradicts READ1_STRAND.
#      Samples whose BAM already exists are not re-aligned; with no trimmed FASTQs but existing BAMs the
#      pass is skipped, so tracks can be rebuilt from BAMs alone.
#   2. PRO_DEDUP=fragment only: samtools markdup -r (both ends identical) → align/bam/fdedup/.
#   3. Tracks, looping over the analysis BAMs (align/bam, or align/bam/fdedup):
#      - RPGC whole-read coverage for browsing: ${sample}.bw, ${sample}_fwd.bw (RNA on +), _rev.bw (RNA on −).
#        Strand tracks reuse the unstranded scale factor, so _fwd + _rev = unstranded.
#      - RNA 3′-end tracks (RNA3P_TRACKS=1), 1 nt: ${sample}_3p_{fwd,rev}.raw.bw (counts) and .cpm.bw.
#      Both families: MAPQ >= MIN_MAPQ, proper pairs (PE), TRACK_BLACKLIST removed from signal and from the
#      denominator. A parameter sidecar per family rebuilds the tracks when the BAM or any setting changes.
#
# Strand mapping (from READ1_STRAND)
#   deepTools --filterRNAstrand assumes dUTP libraries (R1 antisense): "forward" keeps fragments whose R1 is
#   on − (RNA on +). So READ1_STRAND=sense → _fwd.bw uses "reverse"; antisense → "forward".
#   RNA 3′ end: PE sense = R2 5′ base (RNA strand = opposite of R2); PE/SE antisense = R1 5′ base (opposite
#   of R1); SE sense = R1 3′ base (same strand), counting only reads shorter than the full read length (the
#   ones that reached the adapter / poly-A; full-length reads carry no RNA 3′ end).
#
# Inputs
#   - Trimmed FASTQs in ${TRIM_DIR} (PE: *_R1_val_1.fq.gz + *_R2_val_2.fq.gz; SE: *_trimmed.fq.gz), or
#     existing ${BAM_DIR}/*_sorted.bam
#   - Bowtie2 genome index: ${GENOME_INDEX}
#
# Outputs
#   - ${BAM_DIR}/*_sorted.bam + .bai, *_bowtie2.log; ${BAMQC_DIR}/*.idxstats.txt, *.stats, *.strand_check.tsv
#   - PRO_DEDUP=fragment: ${ANALYSIS_BAM_DIR}/*_sorted.bam + ${ANALYSIS_BAMQC_DIR}/*.markdup.txt
#   - ${TRACK_DIR}/${sample}{,_fwd,_rev}.bw, ${sample}.scale_factor, ${sample}.tracks.params
#   - ${TRACK_DIR}/${sample}_3p_{fwd,rev}.{raw,cpm}.bw, ${sample}_3p.n (3′ ends used), ${sample}.3p.params
###############################################################################


SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/0_config.sh"

log_start "2_bowtie2"
cleanup_tmp_on_exit

check_cmd bowtie2
check_cmd samtools
check_cmd bamCoverage
check_cmd bedtools
check_cmd python3

echo "=== STEP 2: Bowtie2 -> sorted BAM + strand gate + tracks ==="
echo "[INFO] GENOME_INDEX:     $GENOME_INDEX"
echo "[INFO] TRIM_DIR:         $TRIM_DIR"
echo "[INFO] BAM_DIR:          $BAM_DIR"
echo "[INFO] ANALYSIS_BAM_DIR: $ANALYSIS_BAM_DIR (PRO_DEDUP=${PRO_DEDUP})"
echo "[INFO] TRACK_DIR:        $TRACK_DIR"
echo "[INFO] Mode:             $([ "${SE:-0}" -eq 1 ] && echo "single-end" || echo "paired-end")"
echo "[INFO] READ1_STRAND:     $READ1_STRAND   (STRAND_GATE=${STRAND_GATE})"
echo "[INFO] BT2_PRESET:       $BT2_PRESET   BT2_PE_FLAGS: ${BT2_PE_FLAGS:-}   BT2_EXTRA: ${BT2_EXTRA:-}"
echo "[INFO] STRAND_BIGWIG:    ${STRAND_BIGWIG:-0}  COMBINED_BIGWIG: ${COMBINED_BIGWIG:-1}  RNA3P_TRACKS: ${RNA3P_TRACKS:-1}"
echo "[INFO] MIN_MAPQ:         $MIN_MAPQ   TRACK_BLACKLIST: $TRACK_BLACKLIST"

require_blacklist "$TRACK_BLACKLIST"
if [[ "$TRACK_BLACKLIST" != "none" && "$TRACK_BLACKLIST" == "$BLACKLIST" ]]; then
  echo "[WARN] TRACK_BLACKLIST is the ENCODE-only list (${BLACKLIST%.bed}.plus_chrM_unplaced.bed not found):"
  echo "[WARN]   chrM, rDNA and unplaced-contig reads stay in the tracks and in the RPGC/CPM denominators."
fi

# deepTools strand labels for _fwd (RNA on +) / _rev (RNA on −); see header.
if [[ "$READ1_STRAND" == "sense" ]]; then
  DT_STRAND_FWD="reverse"; DT_STRAND_REV="forward"
else
  DT_STRAND_FWD="forward"; DT_STRAND_REV="reverse"
fi
BAMCOV_VERSION="$(bamCoverage --version 2>&1 | head -n1)"
SAMTOOLS_VERSION="$(samtools --version | head -n1)"

# sig_args ARG... -> the arguments with every existing file replaced by "basename:md5" (so a moved project or
# reference does not invalidate caches, but an edited blacklist does). Never pass BAMs here (too big to hash).
sig_args() {
  local a; for a in "$@"; do
    if [[ -f "$a" ]]; then printf '%s:%s\n' "${a##*/}" "$(md5sum < "$a" | cut -c1-12)"; else printf '%s\n' "$a"; fi
  done
}

###############################################################################
# Strand gate
###############################################################################

# Built-in probes (hg38). 45S rDNA: chrUn_GL000220v1 and chr22_KI270733v1_random both carry the 45S unit on +.
# rDNA reads multimap between the two copies (MAPQ 0-1 with end-to-end alignment), but placement does not change
# the strand, so this probe counts primary alignments at any MAPQ (2026-12-11: R1 on + was 99.98 % (HEK E3420,
# 199,411 R1) and 99.99 % (2015 SE)). Fallback: GAPDH/ACTB/MALAT1/EEF1A1 at MAPQ >= MIN_MAPQ (noisier, ~0.92-0.94
# sense because of antisense transcription at these genes).
STRAND_GATE_RDNA=( chrUn_GL000220v1 chr22_KI270733v1_random )   # 45S on +
STRAND_GATE_GENES=( "chr12:6534512-6538374 +" "chr7:5527148-5530601 -" "chr11:65497688-65506516 +" "chr6:73515750-73523797 -" )  # GAPDH ACTB MALAT1 EEF1A1
STRAND_GATE_MIN_READS="${STRAND_GATE_MIN_READS:-100}"

# r1_counts BAM MAPQ REGION... -> "<R1 on +> <R1 on −>" (primary, mapped; R1 only for PE)
r1_counts() {
  local bam="$1" q="$2"; shift 2
  local r1=() plus minus
  [[ "${SE:-0}" -eq 1 ]] || r1=( -f 64 )
  plus=$(samtools view -c -q "$q" ${r1[@]+"${r1[@]}"} -F 0x914 "$bam" "$@")
  if [[ "${SE:-0}" -eq 1 ]]; then
    minus=$(samtools view -c -q "$q" -f 16 -F 0x904 "$bam" "$@")
  else
    minus=$(samtools view -c -q "$q" -f 80 -F 0x904 "$bam" "$@")
  fi
  echo "$plus $minus"
}

strand_gate() {
  local sample="$1" bam="$2" out="${BAMQC_DIR}/${1}.strand_check.tsv"
  local probe="" sense=0 anti=0 p m line reg str
  local hdr rdna=() c
  hdr=$(samtools view -H "$bam")
  for c in "${STRAND_GATE_RDNA[@]}"; do
    if grep -q -F $'@SQ\tSN:'"${c}"$'\t' <<< "$hdr"; then rdna+=( "$c" ); fi
  done
  if (( ${#rdna[@]} > 0 )); then
    read -r p m < <(r1_counts "$bam" 0 "${rdna[@]}")
    sense=$p; anti=$m; probe="45S_rDNA"
  fi
  if (( sense + anti < STRAND_GATE_MIN_READS )) && [[ "$GENOME" == "hg38" ]]; then
    sense=0; anti=0; probe="GAPDH,ACTB,MALAT1,EEF1A1"
    for line in "${STRAND_GATE_GENES[@]}"; do
      reg="${line% *}"; str="${line#* }"
      read -r p m < <(r1_counts "$bam" "$MIN_MAPQ" "$reg")
      if [[ "$str" == "+" ]]; then sense=$((sense + p)); anti=$((anti + m)); else sense=$((sense + m)); anti=$((anti + p)); fi
    done
  fi
  local n=$((sense + anti)) frac="NA" measured="insufficient"
  if (( n >= STRAND_GATE_MIN_READS )); then
    frac=$(awk -v s="$sense" -v n="$n" 'BEGIN{printf "%.4f", s/n}')
    measured=$(awk -v f="$frac" 'BEGIN{ if (f >= 0.9) print "sense"; else if (f <= 0.1) print "antisense"; else print "ambiguous" }')
  fi
  printf 'Sample\tProbe\tR1_reads\tR1_sense_fraction\tMeasured\tDeclared\n%s\t%s\t%d\t%s\t%s\t%s\n' \
    "$sample" "${probe:-none}" "$n" "$frac" "$measured" "$READ1_STRAND" > "$out"
  echo "[GATE] ${sample}: probe=${probe:-none} R1 reads=${n} R1 sense fraction=${frac} → measured ${measured}, declared ${READ1_STRAND}"
  if [[ "$measured" == "sense" || "$measured" == "antisense" ]]; then
    if [[ "$measured" != "$READ1_STRAND" ]]; then
      if [[ "${STRAND_GATE}" -eq 1 ]]; then
        echo "[ERROR] Strand gate: ${sample} reads as READ1_STRAND=${measured}, but ${READ1_STRAND} is declared." >&2
        echo "        Fix READ1_STRAND (or LIBRARY_KIT) in 0_config.sh; STRAND_GATE=0 bypasses this check." >&2
        exit 1
      fi
      echo "[WARN] Strand gate disabled (STRAND_GATE=0): ${sample} disagrees with READ1_STRAND=${READ1_STRAND}."
    fi
  else
    echo "[WARN] Strand gate: ${sample} orientation not decided (${measured}); outputs follow READ1_STRAND=${READ1_STRAND}."
  fi
}

###############################################################################
# Fragment-level dedup (PRO_DEDUP=fragment)
###############################################################################

dedup_fragment() {
  local sample="$1" src="$2"
  local dst="${ANALYSIS_BAM_DIR}/${sample}_sorted.bam" stats="${ANALYSIS_BAMQC_DIR}/${sample}.markdup.txt"
  local sc="${ANALYSIS_BAM_DIR}/${sample}.dedup.params"
  local sig; sig=$(params_sig "markdup -r (template)" "$SAMTOOLS_VERSION" "${src##*/}")
  if [[ -f "$dst" && -f "${dst}.bai" ]] && params_current "$sc" "$sig" "$src"; then
    echo "[DEDUP] ${sample}: current, skipping"; return
  fi
  echo "[DEDUP] ${sample}: samtools collate | fixmate -m | sort | markdup -r → $dst"
  local t="${TMPDIR}/dedup_${sample}_$$"
  local mt=$(( BAMCOV_CPU / 4 )); (( mt >= 1 )) || mt=1   # the four samtools stages share BAMCOV_CPU
  rm -f "$dst" "${dst}.bai"
  samtools collate -@ "$mt" -O -u "$src" "${t}_collate" \
    | samtools fixmate -@ "$mt" -m -u - - \
    | samtools sort -@ "$mt" -m 2G -u -T "${t}_sort" - \
    | samtools markdup -@ "$mt" -r -s -f "$stats" -T "${t}_md" - "${dst}.tmp.bam"
  samtools index "${dst}.tmp.bam" "${dst}.tmp.bam.bai"
  mv "${dst}.tmp.bam.bai" "${dst}.bai"; mv "${dst}.tmp.bam" "$dst"
  params_write "$sc" "$sig" "samtools markdup -r (template mode)" "$SAMTOOLS_VERSION" "source: $src"
  grep -E "^(READ|PAIRED|DUPLICATE PAIR|DUPLICATE TOTAL):" "$stats" | sed "s/^/[DEDUP] ${sample}: /"
}

###############################################################################
# RPGC browsing tracks
###############################################################################

# Scale factor of the UNSTRANDED track from deepTools' own calculation (bamCoverage --verbose prints "Final
# scaling factor"). Both strand files reuse it: with --normalizeUsing, deepTools would compute the factor on
# each strand's own reads and put + and − on different scales. Reads `common` from the caller.
unstranded_scale_factor() {
  local sample_name="$1"
  local sf_file="${TRACK_DIR}/${sample_name}.scale_factor"
  local bw_file="${TRACK_DIR}/${sample_name}.bw"
  local want_combined=0
  [[ "${COMBINED_BIGWIG:-1}" -eq 1 && ! -f "$bw_file" ]] && want_combined=1
  if [[ -z "${NORMALIZE:-}" || "$NORMALIZE" == "None" ]]; then
    if (( want_combined )); then
      bamCoverage "${common[@]}" -o "$bw_file" >&2 || { echo "[ERROR] bamCoverage failed for ${sample_name}" >&2; rm -f "$bw_file"; return 1; }
    fi
    echo 1; return
  fi
  if [[ -s "$sf_file" ]] && (( ! want_combined )); then
    cat "$sf_file"; return
  fi
  # Build the combined track if wanted; otherwise a throwaway probe on the shortest contig >= 10 Mb (deepTools
  # derives the factor from whole-BAM counts before any region work; the probe lands in TMPDIR).
  local out="$bw_file" probe=0 region=() contig=""
  if (( ! want_combined )); then
    out="${TMPDIR:-/tmp}/${sample_name}.sf_probe.$$.bw"; probe=1
    contig="$(samtools view -H "${common[1]}" | awk -F'\t' '$1=="@SQ"{n="";l=0; for(i=2;i<=NF;i++){if($i~/^SN:/)n=substr($i,4); if($i~/^LN:/)l=substr($i,4)+0}; if(l>=10000000 && (best==""||l<bl)){best=n;bl=l}} END{print best}')"
    if [[ -n "$contig" ]]; then region=( --region "$contig" ); fi
  fi
  local vlog="${TRACK_DIR}/${sample_name}.bamCoverage_verbose.log"
  if ! bamCoverage "${common[@]}" ${region[@]+"${region[@]}"} --verbose -o "$out" > "$vlog" 2>&1; then
    echo "[ERROR] bamCoverage failed for ${sample_name} — see $vlog" >&2
    rm -f "$out"
    return 1
  fi
  local sf
  sf=$(awk -F': ' '/^Final scaling factor:/{v=$2} END{print v}' "$vlog")
  if [[ -z "$sf" ]]; then
    echo "[ERROR] no 'Final scaling factor' in $vlog" >&2
    rm -f "$out"
    return 1
  fi
  grep -v -E "[Pp]rocessing" "$vlog" | tail -n 40 >&2 || true   # deepTools' own counts/warnings into the step log
  rm -f "$vlog"
  (( probe )) && rm -f "$out"
  echo "$sf" > "$sf_file"
  echo "[INFO] ${sample_name}: unstranded ${NORMALIZE} scale factor ${sf} (applied to both strand tracks)" >&2
  echo "$sf"
}

run_bamcoverage_tracks() {
  local sample_name="$1"
  local sorted_bam="$2"
  local common=( -b "$sorted_bam" -p "$BAMCOV_CPU" -bs "$BINSIZE" --effectiveGenomeSize "$GENOMESIZE"
                 --normalizeUsing "$NORMALIZE" --ignoreForNormalization "$IGNORE_CHR"
                 --minMappingQuality "$MIN_MAPQ" --samFlagExclude 2308 )
  # No --exactScaling: deepTools' sampled kept-fraction gave a factor within 0.54 % of the exact one (HEK E3420,
  # 6.2M reads), while exact counting added ~7 min per 6M reads (hours at full depth). The CPM 3′-end tracks
  # are counted exactly.
  if [[ "${SE:-0}" -ne 1 ]]; then common+=( --samFlagInclude 2 ); fi   # proper pairs: drops R1 singletons that --filterRNAstrand mislabels
  if [[ "$TRACK_BLACKLIST" != "none" ]]; then common+=( --blackListFileName "$TRACK_BLACKLIST" ); fi

  local bw_file="${TRACK_DIR}/${sample_name}.bw"
  local bw_fwd="${TRACK_DIR}/${sample_name}_fwd.bw"
  local bw_rev="${TRACK_DIR}/${sample_name}_rev.bw"
  local sf_file="${TRACK_DIR}/${sample_name}.scale_factor"
  local sc="${TRACK_DIR}/${sample_name}.tracks.params"
  # Signature: everything after "-b BAM -p N" (the thread count does not change the output).
  local sig_tail=( "STRAND_BIGWIG=${STRAND_BIGWIG}" "COMBINED_BIGWIG=${COMBINED_BIGWIG}" "READ1_STRAND=${READ1_STRAND}" "$BAMCOV_VERSION" )
  local sig; sig=$(params_sig "${sorted_bam##*/}" $(sig_args "${common[@]:4}") "${sig_tail[@]}")
  # Sidecars written before 2026-12-12 included "-p N"; one that matches with the current N is upgraded in place.
  local sig_v1; sig_v1=$(params_sig "${sorted_bam##*/}" $(sig_args "${common[@]:2}") "${sig_tail[@]}")
  if params_current "$sc" "$sig_v1" "$sorted_bam"; then sed -i "1s/.*/${sig}/" "$sc"; fi
  if ! params_current "$sc" "$sig" "$sorted_bam"; then
    if [[ -e "$bw_file" || -e "$bw_fwd" || -e "$bw_rev" || -e "$sf_file" ]]; then
      echo "[REBUILD] ${sample_name}: RPGC tracks predate the current BAM or settings (or have no ${sc##*/}); rebuilding all of them."
    fi
    rm -f "$bw_file" "$bw_fwd" "$bw_rev" "$sf_file" "$sc"
  fi

  if [[ "${STRAND_BIGWIG:-0}" -ne 1 ]]; then
    if [[ ! -f "$bw_file" ]]; then
      bamCoverage "${common[@]}" -o "$bw_file"
    fi
    params_write "$sc" "$sig" "${common[@]}" "$BAMCOV_VERSION"
    return
  fi

  if [[ ( "${COMBINED_BIGWIG:-1}" -ne 1 || -f "$bw_file" ) && -f "$bw_fwd" && -f "$bw_rev" ]]; then
    return                                   # every requested track exists and is current
  fi
  local sf
  sf=$(unstranded_scale_factor "$sample_name") || exit 1
  # strand tracks: same filters/blacklist as `common`, but ONE shared (all-reads) scale factor
  local stranded=( "${common[@]}" )
  stranded[${#stranded[@]}]=--scaleFactor; stranded[${#stranded[@]}]="$sf"
  local i; for i in "${!stranded[@]}"; do
    [[ "${stranded[$i]}" == "--normalizeUsing" ]] && stranded[$((i + 1))]=None
  done
  if [[ ! -f "$bw_fwd" ]]; then bamCoverage "${stranded[@]}" --filterRNAstrand "$DT_STRAND_FWD" -o "$bw_fwd"; fi
  if [[ ! -f "$bw_rev" ]]; then bamCoverage "${stranded[@]}" --filterRNAstrand "$DT_STRAND_REV" -o "$bw_rev"; fi
  params_write "$sc" "$sig" "${common[@]}" "strand: _fwd=--filterRNAstrand ${DT_STRAND_FWD}, _rev=${DT_STRAND_REV}" "scale factor: $sf" "$BAMCOV_VERSION"
}

###############################################################################
# RNA 3′-end tracks (single nucleotide; raw counts + CPM)
###############################################################################

# bedGraph -> bigWig with pyBigWig (bio env); chromosome sizes from the BAM header.
bedgraph_to_bigwig() {
  local bg="$1" bam="$2" out="$3" scale="$4"
  samtools view -H "$bam" | awk -F'\t' '$1=="@SQ"{n="";l="";for(i=2;i<=NF;i++){if($i~/^SN:/)n=substr($i,4);if($i~/^LN:/)l=substr($i,4)} print n"\t"l}' > "${out}.chromsizes"
  python3 - "$bg" "${out}.chromsizes" "${out}.tmp" "$scale" <<'PY'
import sys, pyBigWig
bg, cs, out, scale = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
sizes = [(l.split('\t')[0], int(l.split('\t')[1])) for l in open(cs) if l.strip()]
bw = pyBigWig.open(out, 'w'); bw.addHeader(sizes)
chroms, starts, ends, vals = [], [], [], []
def flush():
    if chroms:
        bw.addEntries(chroms, starts, ends=ends, values=vals)
        chroms.clear(); starts.clear(); ends.clear(); vals.clear()
for line in open(bg):
    c, s, e, v = line.rstrip('\n').split('\t')
    if chroms and c != chroms[-1]:
        flush()
    chroms.append(c); starts.append(int(s)); ends.append(int(e)); vals.append(float(v) * scale)
    if len(chroms) >= 500000:
        flush()
flush(); bw.close()
PY
  mv "${out}.tmp" "$out"
  rm -f "${out}.chromsizes"
}

run_rna3p_tracks() {
  local sample_name="$1" bam="$2"
  local raw_f="${TRACK_DIR}/${sample_name}_3p_fwd.raw.bw" raw_r="${TRACK_DIR}/${sample_name}_3p_rev.raw.bw"
  local cpm_f="${TRACK_DIR}/${sample_name}_3p_fwd.cpm.bw" cpm_r="${TRACK_DIR}/${sample_name}_3p_rev.cpm.bw"
  local nfile="${TRACK_DIR}/${sample_name}_3p.n" sc="${TRACK_DIR}/${sample_name}.3p.params"

  # Which read carries the RNA 3′ end, and which end of it (see header).
  local sel=( -q "$MIN_MAPQ" -F 0x904 ) end_opt="-5" flip=1 desc
  if [[ "${SE:-0}" -eq 1 ]]; then
    if [[ "$READ1_STRAND" == "sense" ]]; then
      end_opt="-3"; flip=0
      # Only reads shorter than the full read length reached the adapter / poly-A, so only their 3′ base is the
      # RNA 3′ end. Full-length reads would put a false peak at 5′ end + (read length − 1): in the 2015 SE50
      # library 81 % of reads are full length and made a spike at TSS+48/49 (true pause mode +38).
      local maxlen
      maxlen=$(awk -F'\t' '$1=="SN" && $2=="maximum length:"{print $3}' "${BAMQC_DIR}/${sample_name}.stats" 2>/dev/null || true)
      if [[ -z "$maxlen" ]]; then
        maxlen=$(samtools stats "$bam" | awk -F'\t' '$1=="SN" && $2=="maximum length:"{print $3}')
      fi
      # At least SE3P_MIN_TRIM bases must have been cut (default TRIM_STRINGENCY = Trim Galore's minimum adapter
      # overlap; poly-A trimming cuts >= POLYA_MIN_STRETCH): reads that lost only 1-4 nt to quality trimming
      # still made a bump at TSS+46..48.
      local maxq=$(( maxlen - ${SE3P_MIN_TRIM:-$TRIM_STRINGENCY} ))
      sel+=( -e "qlen <= ${maxq}" )
      desc="SE R1 3′ base, same strand; only reads <= ${maxq} nt (full length ${maxlen}; adapter/poly-A reached)"
    else desc="SE R1 5′ base, opposite strand"; fi
  else
    if [[ "$READ1_STRAND" == "sense" ]]; then sel+=( -f 130 ); desc="PE R2 5′ base, opposite strand (proper pairs)"
    else sel+=( -f 66 ); desc="PE R1 5′ base, opposite strand (proper pairs)"; fi
  fi
  local bl_sig="none"; [[ "$TRACK_BLACKLIST" != "none" ]] && bl_sig="${TRACK_BLACKLIST##*/}:$(md5sum < "$TRACK_BLACKLIST" | cut -c1-12)"
  local sig; sig=$(params_sig "${sel[@]}" "$end_opt" "flip=$flip" "$bl_sig" "$SAMTOOLS_VERSION" "rna3p v2")
  if [[ -f "$raw_f" && -f "$raw_r" && -f "$cpm_f" && -f "$cpm_r" && -s "$nfile" ]] && params_current "$sc" "$sig" "$bam"; then
    return
  fi
  if [[ -e "$raw_f" || -e "$cpm_f" ]]; then echo "[REBUILD] ${sample_name}: RNA 3′-end tracks predate the current BAM or settings; rebuilding."; fi
  rm -f "$raw_f" "$raw_r" "$cpm_f" "$cpm_r" "$nfile" "$sc"
  echo "[3P] ${sample_name}: ${desc}; MAPQ>=${MIN_MAPQ}; minus ${TRACK_BLACKLIST##*/}"

  local t="${TMPDIR}/rna3p_${sample_name}_$$"
  local keep=()
  if [[ "$TRACK_BLACKLIST" != "none" ]]; then
    samtools view -H "$bam" | awk -F'\t' -v OFS='\t' '$1=="@SQ"{n="";l="";for(i=2;i<=NF;i++){if($i~/^SN:/)n=substr($i,4);if($i~/^LN:/)l=substr($i,4)} print n,l}' > "${t}.genome"
    # complement needs the BED in the genome file's (BAM header) contig order, not lexicographic order
    cut -f1-3 "$TRACK_BLACKLIST" | awk 'NR==FNR{ok[$1]=1;next} ($1 in ok)' "${t}.genome" - | sort -k1,1 -k2,2n \
      | bedtools merge -i - | bedtools sort -g "${t}.genome" -i - > "${t}.bl.bed"
    bedtools complement -i "${t}.bl.bed" -g "${t}.genome" > "${t}.keep.bed"
    keep=( -L "${t}.keep.bed" )
  fi
  local s rs bg
  for s in + -; do
    # read strand s → RNA strand: flipped unless SE-sense
    if (( flip )); then [[ "$s" == "+" ]] && rs=rev || rs=fwd; else [[ "$s" == "+" ]] && rs=fwd || rs=rev; fi
    bg="${t}.${rs}.bg"
    samtools view -u "${sel[@]}" ${keep[@]+"${keep[@]}"} "$bam" \
      | bedtools genomecov -ibam stdin -bg "$end_opt" -strand "$s" > "${bg}.all"
    if [[ "$TRACK_BLACKLIST" != "none" ]]; then
      bedtools subtract -a "${bg}.all" -b "${t}.bl.bed" > "$bg"; rm -f "${bg}.all"
    else
      mv "${bg}.all" "$bg"
    fi
  done
  local n
  n=$(cat "${t}.fwd.bg" "${t}.rev.bg" | awk '{s += ($3-$2)*$4} END{printf "%d", s}')
  if (( n == 0 )); then echo "[ERROR] ${sample_name}: no RNA 3′ ends passed the filters" >&2; exit 1; fi
  local cpm; cpm=$(awk -v n="$n" 'BEGIN{printf "%.10g", 1e6/n}')
  bedgraph_to_bigwig "${t}.fwd.bg" "$bam" "$raw_f" 1
  bedgraph_to_bigwig "${t}.rev.bg" "$bam" "$raw_r" 1
  bedgraph_to_bigwig "${t}.fwd.bg" "$bam" "$cpm_f" "$cpm"
  bedgraph_to_bigwig "${t}.rev.bg" "$bam" "$cpm_r" "$cpm"
  echo "$n" > "$nfile"
  rm -f "${t}".*
  params_write "$sc" "$sig" "${sel[@]}" "genomecov $end_opt" "$desc" "blacklist: $bl_sig" "N (3′ ends used) = $n; CPM factor = $cpm" "$SAMTOOLS_VERSION"
  echo "[3P] ${sample_name}: ${n} RNA 3′ ends; CPM factor ${cpm}"
}

###############################################################################
# Pass 1: alignment (FASTQ-driven)
###############################################################################

if ! compgen -G "${GENOME_INDEX}.1.bt2*" > /dev/null; then
  echo "[ERROR] bowtie2 index not found at ${GENOME_INDEX}(.1.bt2) — is the NAS mounted / REF_ROOT set for a no-NAS node? (REF_ROOT=${REF_ROOT})" >&2
  exit 1
fi

bt2_opts=()
read -r -a _tmp <<< "$BT2_PRESET"; bt2_opts+=( "${_tmp[@]}" )
if [[ "${SE:-0}" -ne 1 && -n "${BT2_PE_FLAGS:-}" ]]; then read -r -a _tmp <<< "$BT2_PE_FLAGS"; bt2_opts+=( "${_tmp[@]}" ); fi
if [[ -n "${BT2_EXTRA:-}" ]]; then read -r -a _tmp <<< "$BT2_EXTRA"; bt2_opts+=( "${_tmp[@]}" ); fi

post_align_qc() {
  local sample_name="$1" sorted_bam="$2"
  local ix="${BAMQC_DIR}/${sample_name}.idxstats.txt" st="${BAMQC_DIR}/${sample_name}.stats"
  # written to .tmp and moved: a run killed mid-way must not leave a truncated file that looks current
  if [[ ! -s "$ix" || "$sorted_bam" -nt "$ix" ]]; then samtools idxstats "$sorted_bam" > "${ix}.tmp"; mv "${ix}.tmp" "$ix"; fi
  if [[ ! -s "$st" || "$sorted_bam" -nt "$st" ]]; then samtools stats "$sorted_bam" > "${st}.tmp"; mv "${st}.tmp" "$st"; fi
  strand_gate "$sample_name" "$sorted_bam"
}

if [[ "${SE:-0}" -eq 1 ]]; then
  fq_inputs=( "${TRIM_DIR}"/*_trimmed.fq.gz )
else
  fq_inputs=( "${TRIM_DIR}"/*_R1_val_1.fq.gz )
fi
existing_bams=( "${BAM_DIR}"/*_sorted.bam )
# A BAM reaches its final name only complete (.tmp.bam + mv), so a BAM without a BAI just needs indexing.
for b in ${existing_bams[@]+"${existing_bams[@]}"}; do
  if [[ ! -f "${b}.bai" ]] && samtools quickcheck "$b"; then
    echo "[STEP2] ${b##*/}: present without index; indexing."
    samtools index "$b"
  fi
done

if (( ${#fq_inputs[@]} == 0 )); then
  if (( ${#existing_bams[@]} == 0 )); then
    echo "[ERROR] No trimmed FASTQs in $TRIM_DIR and no *_sorted.bam in $BAM_DIR" >&2
    exit 1
  fi
  echo "[STEP2] No trimmed FASTQs in $TRIM_DIR; using the ${#existing_bams[@]} existing BAM(s) (tracks only)."
  for sorted_bam in "${existing_bams[@]}"; do
    post_align_qc "$(basename "$sorted_bam" _sorted.bam)" "$sorted_bam"
  done
else
  for R1 in "${fq_inputs[@]}"; do
    if [[ "${SE:-0}" -eq 1 ]]; then
      base="$(basename "$R1" .fq.gz)"
      if [[ "$base" == *_R1_trimmed ]]; then sample_name="${base%_R1_trimmed}"; else sample_name="${base%_trimmed}"; fi
      reads=( -U "$R1" )
    else
      R2="${R1%_R1_val_1.fq.gz}_R2_val_2.fq.gz"
      if [[ ! -f "$R2" ]]; then
        echo "[WARN] Missing pair for $R1 (expected $R2). Skipping."
        continue
      fi
      sample_name="$(basename "$R1" _R1_val_1.fq.gz)"
      reads=( -1 "$R1" -2 "$R2" )
    fi
    sorted_bam="${BAM_DIR}/${sample_name}_sorted.bam"
    bt2_log="${BAM_DIR}/${sample_name}_bowtie2.log"

    if [[ -f "$sorted_bam" && -f "${sorted_bam}.bai" ]]; then
      echo "[STEP2] Found existing BAM+BAI for $sample_name, skipping alignment."
    else
      echo "[STEP2] Aligning: $sample_name (${bt2_opts[*]})"
      bowtie2 -x "$GENOME_INDEX" "${reads[@]}" "${bt2_opts[@]}" -p "$BT2_CPU" 2> "$bt2_log" \
        | samtools sort -@ "$BT2_CPU" -T "${TMPDIR}/sort_${sample_name}_$$" -o "${sorted_bam}.tmp.bam" -
      # index the .tmp first, then BAI and BAM into place (BAI first: a kill in between leaves no BAM, so it re-aligns)
      samtools index "${sorted_bam}.tmp.bam" "${sorted_bam}.tmp.bam.bai"
      mv "${sorted_bam}.tmp.bam.bai" "${sorted_bam}.bai"
      mv "${sorted_bam}.tmp.bam" "$sorted_bam"
    fi
    post_align_qc "$sample_name" "$sorted_bam"
  done

  if [[ "$DELETE_TRIMMED_AFTER_ALIGN" -eq 1 ]]; then
    if [[ "${SE:-0}" -eq 1 ]]; then rm -f "${TRIM_DIR}"/*_trimmed.fq.gz; else rm -f "${TRIM_DIR}"/*_val_*.fq.gz; fi
  fi
fi

# Every raw sample should have a BAM by now; a missing one would silently drop out of PI, PCA and MultiQC.
raw_r1=( "${RAW_DIR}"/*_R1.fastq.gz ); bams_now=( "${BAM_DIR}"/*_sorted.bam )
if (( ${#raw_r1[@]} > 0 && ${#bams_now[@]} != ${#raw_r1[@]} )); then
  echo "[WARN] ${#raw_r1[@]} raw sample(s) in ${RAW_DIR} but ${#bams_now[@]} BAM(s) in ${BAM_DIR}; check the trim/alignment logs."
fi

###############################################################################
# Pass 2: fragment-level dedup (opt-in)
###############################################################################

if [[ "$PRO_DEDUP" == "fragment" ]]; then
  echo "=== STEP 2 (dedup): PRO_DEDUP=fragment → ${ANALYSIS_BAM_DIR} ==="
  for sorted_bam in "${BAM_DIR}"/*_sorted.bam; do
    dedup_fragment "$(basename "$sorted_bam" _sorted.bam)" "$sorted_bam"
  done
fi

###############################################################################
# Pass 3: tracks from the analysis BAMs
###############################################################################

analysis_bams=( "${ANALYSIS_BAM_DIR}"/*_sorted.bam )
if (( ${#analysis_bams[@]} == 0 )); then
  echo "[ERROR] No *_sorted.bam in $ANALYSIS_BAM_DIR" >&2
  exit 1
fi
for bam in "${analysis_bams[@]}"; do
  sample_name="$(basename "$bam" _sorted.bam)"
  echo "[TRACKS] ${sample_name}"
  run_bamcoverage_tracks "$sample_name" "$bam"
  if [[ "${RNA3P_TRACKS:-1}" -eq 1 ]]; then run_rna3p_tracks "$sample_name" "$bam"; fi
done

echo "=== STEP 2 complete ==="
