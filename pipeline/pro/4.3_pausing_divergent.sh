#!/usr/bin/env bash
set -euo pipefail
shopt -s nullglob

###############################################################################
# 4.3_pausing_divergent.sh — PRO-seq pausing index + divergent eRNA pairs
#
# Pausing index (PI)
#   PI = (promoter-proximal RNA 3′ ends / window length) / (gene-body RNA 3′ ends / window length)
#   - One TSS per gene: the Ensembl_canonical transcript of each PI_GENE_TYPES gene (default protein_coding,
#     lncRNA) on the primary chromosomes of PI_GTF. With PI_EXCLUDE_OVERLAP=1, genes whose
#     TSS−PI_PROM_UP..TES span overlaps another selected gene on the same strand are dropped.
#   - Windows: promoter TSS−PI_PROM_UP .. TSS+PI_PROM_DOWN (default −50..+300);
#     gene body TSS+PI_GB_START .. TES−PI_GB_END_TRIM (default +500..TES−500), at least PI_GB_MIN_LEN bp.
#   - Counts = RNA 3′ ends (Pol II active sites) on the gene's strand, from step 2's raw 3′-end tracks
#     (${sample}_3p_{fwd,rev}.raw.bw): one count per fragment, MAPQ >= MIN_MAPQ, blacklist removed.
#     (Before 2026-12-11: bedtools multicov counted the wrong strand for SE and both strands for PE.)
#   - Per-gene PI = NA when the gene body has no counts (no epsilon).
#   - Summary (MultiQC): one common gene set — promoter + gene body >= PI_MIN_COUNT and gene body > 0 in
#     every sample — after binomial thinning of every sample to the smallest library's 3′-end total
#     (PI_DEPTH_MATCH=1). Medians of per-sample filtered gene sets drift with depth (+23 % at half depth).
#   - pi_counts_matrix.tsv: raw promoter and gene-body counts for a count model (README: DESeq2 with a
#     region × condition interaction tests pause release).
#
# Divergent pairs (from step 4.2 groseq transcripts)
#   A + transcript whose 5′ end is p pairs with the closest − transcript whose 5′ end m lies upstream
#   (m <= p, p − m <= DIVERGENT_WINDOW). Convergent pairs (− transcript 5′ end downstream, facing the +
#   transcript) are counted with the same window as a strand sanity check: correctly stranded data give a
#   divergent/convergent ratio > 1 (2026-12-11 tests: 2.05 HEK E3420, 2.73 2015 SE); inverted tags (old default) gave 3 divergent vs 65
#   convergent on the same HEK reads (ratio 0.05). The ratio is (divergent + 1) / (convergent + 1), so a sample
#   with no convergent pair still gets a number (it was NA; 10 vs 0 at 1M pairs in the 2026-12-11 smoke test).
#
# Outputs (in ${PAUSING_DIR}/)
#   pi_features.tsv (+ .params)                gene set and windows
#   ${sample}_pausing_index.tsv                per-gene counts, densities, PI (raw depth)
#   pi_counts_matrix.tsv                       gene × {sample}_prom/{sample}_gb raw counts
#   pi_summary_genes.txt                       genes in the summary set
#   pausing_index_quartiles_mqc.tsv, pausing_index_ngenes_mqc.tsv   MultiQC tables
#   ${sample}_divergent_pairs.tsv, divergent_pairs_mqc.tsv
###############################################################################

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/0_config.sh"

log_start "4.3_pausing_divergent"
cleanup_tmp_on_exit

check_cmd bedtools
check_cmd python3

echo "=== STEP 4.3: Pausing index + divergent eRNA ==="
echo "[INFO] ANALYSIS_BAM_DIR:   $ANALYSIS_BAM_DIR"
echo "[INFO] TRACK_DIR:          $TRACK_DIR (RNA 3′-end raw tracks)"
echo "[INFO] PAUSING_DIR:        $PAUSING_DIR"
echo "[INFO] PI_GTF:             $PI_GTF ($PI_GENE_TYPES, Ensembl_canonical)"
echo "[INFO] Windows:            promoter TSS-${PI_PROM_UP}..TSS+${PI_PROM_DOWN}; gene body TSS+${PI_GB_START}..TES-${PI_GB_END_TRIM} (>= ${PI_GB_MIN_LEN} bp)"
echo "[INFO] Summary:            >= ${PI_MIN_COUNT} counts and gene body > 0 in every sample; PI_DEPTH_MATCH=${PI_DEPTH_MATCH}"
echo "[INFO] DIVERGENT_WINDOW:   $DIVERGENT_WINDOW"

if [[ ! -f "$PI_GTF" ]]; then
  echo "[ERROR] PI_GTF not found: $PI_GTF" >&2
  exit 1
fi
mkdir -p "$PAUSING_DIR"

###############################################################################
# 1. Gene set and windows (cached; rebuilt when the GTF or any window setting changes)
###############################################################################

FEAT="${PAUSING_DIR}/pi_features.tsv"
FEAT_SC="${PAUSING_DIR}/pi_features.params"
gtf_md5="$(md5sum < "$PI_GTF" | cut -c1-12)"
feat_sig=$(params_sig "${PI_GTF##*/}:${gtf_md5}" "$PI_GENE_TYPES" "$PI_PROM_UP" "$PI_PROM_DOWN" "$PI_GB_START" "$PI_GB_END_TRIM" "$PI_GB_MIN_LEN" "$PI_EXCLUDE_OVERLAP" "features v1")
if [[ -s "$FEAT" ]] && params_current "$FEAT_SC" "$feat_sig"; then
  echo "[STEP4.3] Gene set current: $FEAT ($(( $(wc -l < "$FEAT") - 1 )) genes)"
else
  echo "[STEP4.3] Building gene set → $FEAT"
  canon_gtf="${TMPDIR}/pi_canonical_$$.gtf"
  zcat -f "$PI_GTF" | awk -F'\t' '$3=="transcript" && $9 ~ /tag "Ensembl_canonical"/' > "$canon_gtf"
  # (the heredoc is python's stdin, so the GTF goes in as a file argument)
  python3 - "$FEAT" "$PI_GENE_TYPES" "$PI_PROM_UP" "$PI_PROM_DOWN" "$PI_GB_START" "$PI_GB_END_TRIM" "$PI_GB_MIN_LEN" "$PI_EXCLUDE_OVERLAP" "$canon_gtf" <<'PY'
import sys, re, collections
out, types = sys.argv[1], set(sys.argv[2].split(','))
up, down, gbs, gbe, gbmin, excl = (int(x) for x in sys.argv[3:9])
gtf = sys.argv[9]
primary = re.compile(r'^chr([0-9]+|X|Y)$')
def attr(a, k):
    m = re.search(k + r' "([^"]+)"', a); return m.group(1) if m else ''
genes = []
for line in open(gtf):
    f = line.rstrip('\n').split('\t')
    if not primary.match(f[0]): continue
    a = f[8]; gt = attr(a, 'gene_type')
    if gt not in types: continue
    s1, e1, strand = int(f[3]), int(f[4]), f[6]          # GTF 1-based inclusive
    if strand == '+':
        tss = s1 - 1; tes = e1                            # 0-based TSS base; TES = end (exclusive)
        prom = (tss - up, tss + down + 1); gb = (tss + gbs, tes - gbe); span = (tss - up, tes)
    else:
        tss = e1 - 1; tes = s1 - 1                        # TSS = rightmost base; TES = leftmost base
        prom = (tss - down, tss + up + 1); gb = (tes + gbe, tss - gbs + 1); span = (tes, tss + up + 1)
    if prom[0] < 0 or gb[1] - gb[0] < gbmin: continue
    genes.append([f[0], strand, tss, attr(a, 'gene_id'), attr(a, 'gene_name'), gt, prom, gb, span])
n0 = len(genes); drop = set()
if excl:
    by = collections.defaultdict(list)
    for i, g in enumerate(genes): by[(g[0], g[1])].append(i)
    for idx in by.values():
        idx.sort(key=lambda i: genes[i][8][0])
        maxend, maxi = -1, None
        for i in idx:
            s, e = genes[i][8]
            if s < maxend:
                drop.add(i); drop.add(maxi)
            if e > maxend: maxend, maxi = e, i
with open(out, 'w') as o:
    o.write('gene_id\tgene_name\tgene_type\tchr\tstrand\ttss\tprom_start\tprom_end\tgb_start\tgb_end\n')
    for i, g in enumerate(genes):
        if i in drop: continue
        o.write('\t'.join(map(str, [g[3], g[4], g[5], g[0], g[1], g[2], g[6][0], g[6][1], g[7][0], g[7][1]])) + '\n')
print(f"[STEP4.3] canonical {sorted(types)} genes with windows: {n0}; dropped for same-strand overlap: {len(drop)}; kept: {n0 - len(drop)}")
PY
  rm -f "$canon_gtf"
  if (( $(wc -l < "$FEAT") < 2 )); then echo "[ERROR] No genes selected from $PI_GTF" >&2; rm -f "$FEAT"; exit 1; fi
  params_write "$FEAT_SC" "$feat_sig" "GTF ${PI_GTF} md5 ${gtf_md5}" "types ${PI_GENE_TYPES}" \
    "promoter TSS-${PI_PROM_UP}..+${PI_PROM_DOWN}" "gene body TSS+${PI_GB_START}..TES-${PI_GB_END_TRIM} (min ${PI_GB_MIN_LEN})" \
    "exclude same-strand overlaps: ${PI_EXCLUDE_OVERLAP}"
fi

###############################################################################
# 2. Pausing index from the raw RNA 3′-end tracks
###############################################################################

samples=()
for bam in "${ANALYSIS_BAM_DIR}"/*_sorted.bam; do
  s="$(basename "$bam" _sorted.bam)"
  for f in "${TRACK_DIR}/${s}_3p_fwd.raw.bw" "${TRACK_DIR}/${s}_3p_rev.raw.bw" "${TRACK_DIR}/${s}_3p.n"; do
    if [[ ! -s "$f" ]]; then
      echo "[ERROR] Missing $f — run step 2 with RNA3P_TRACKS=1 (it builds tracks from existing BAMs)." >&2
      exit 1
    fi
  done
  if [[ "${TRACK_DIR}/${s}_3p_fwd.raw.bw" -ot "$bam" ]]; then
    echo "[ERROR] ${s}: RNA 3′-end tracks are older than its BAM — re-run step 2 first." >&2
    exit 1
  fi
  samples+=( "$s" )
done
if (( ${#samples[@]} == 0 )); then
  echo "[WARN] No *_sorted.bam in $ANALYSIS_BAM_DIR — nothing to do."
  exit 0
fi

rm -f "${PAUSING_DIR}/pausing_index_summary_mqc.tsv" "${PAUSING_DIR}"/*_promoter_counts.bed "${PAUSING_DIR}"/*_genebody_counts.bed \
      "${PAUSING_DIR}/promoter.bed" "${PAUSING_DIR}/genebody.bed"   # pre-2026-12-11 multicov outputs

python3 - "$FEAT" "$TRACK_DIR" "$PAUSING_DIR" "$PI_MIN_COUNT" "$PI_DEPTH_MATCH" "$PI_SEED" "${samples[@]}" <<'PY'
import sys, numpy as np, pyBigWig
feat, tdir, pdir, minc, dmatch, seed = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
samples = sys.argv[7:]
rows = [l.rstrip('\n').split('\t') for l in open(feat)]
hdr, rows = rows[0], rows[1:]
G = len(rows)
plen = np.array([int(r[7]) - int(r[6]) for r in rows]); glen = np.array([int(r[9]) - int(r[8]) for r in rows])

def wsum(bw, c, s, e):
    cs = sizes[id(bw)]
    if c not in cs: return 0
    e = min(e, cs[c])
    if e <= s: return 0
    v = bw.stats(c, s, e, type='sum', exact=True)[0]
    return int(round(v)) if v is not None else 0

P = np.zeros((len(samples), G), dtype=np.int64); B = np.zeros_like(P); N = np.zeros(len(samples), dtype=np.int64)
for k, s in enumerate(samples):
    fw = pyBigWig.open(f"{tdir}/{s}_3p_fwd.raw.bw"); rv = pyBigWig.open(f"{tdir}/{s}_3p_rev.raw.bw")
    sizes = {id(fw): fw.chroms(), id(rv): rv.chroms()}
    for i, r in enumerate(rows):
        bw = fw if r[4] == '+' else rv
        P[k, i] = wsum(bw, r[3], int(r[6]), int(r[7])); B[k, i] = wsum(bw, r[3], int(r[8]), int(r[9]))
    fw.close(); rv.close()
    N[k] = int(open(f"{tdir}/{s}_3p.n").read().split()[0])
    with open(f"{pdir}/{s}_pausing_index.tsv", 'w') as o:
        o.write('gene_id\tgene_name\tgene_type\tchr\tstrand\ttss\tprom_len\tprom_count\tprom_density\tgb_len\tgb_count\tgb_density\tpausing_index\n')
        for i, r in enumerate(rows):
            pd, gd = P[k, i] / plen[i], B[k, i] / glen[i]
            pi = f"{pd / gd:.4f}" if B[k, i] > 0 else 'NA'
            o.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]}\t{r[5]}\t{plen[i]}\t{P[k,i]}\t{pd:.6g}\t{glen[i]}\t{B[k,i]}\t{gd:.6g}\t{pi}\n")
    print(f"[STEP4.3] {s}: {N[k]} RNA 3′ ends; promoter total {P[k].sum()}, gene-body total {B[k].sum()}")

with open(f"{pdir}/pi_counts_matrix.tsv", 'w') as o:
    o.write('gene_id\tgene_name\tchr\tstrand\tprom_len\tgb_len\t' + '\t'.join(f"{s}_prom\t{s}_gb" for s in samples) + '\n')
    for i, r in enumerate(rows):
        o.write(f"{r[0]}\t{r[1]}\t{r[3]}\t{r[4]}\t{plen[i]}\t{glen[i]}\t" + '\t'.join(f"{P[k,i]}\t{B[k,i]}" for k in range(len(samples))) + '\n')

# Summary: depth-matched counts, one common gene set
rng = np.random.default_rng(seed)
Pm, Bm, used = P.copy(), B.copy(), N.copy()
if dmatch and len(samples) > 1:
    nmin = N.min()
    for k in range(len(samples)):
        p = nmin / N[k]
        if p < 1:
            Pm[k] = rng.binomial(P[k], p); Bm[k] = rng.binomial(B[k], p); used[k] = nmin
keep = np.all((Pm + Bm >= minc) & (Bm > 0), axis=0)
with open(f"{pdir}/pi_summary_genes.txt", 'w') as o:
    o.write('\n'.join(rows[i][0] for i in np.flatnonzero(keep)) + ('\n' if keep.any() else ''))
with open(f"{pdir}/pausing_index_quartiles_mqc.tsv", 'w') as q, open(f"{pdir}/pausing_index_ngenes_mqc.tsv", 'w') as n:
    q.write('Sample\tMedian_PI\tQ1_PI\tQ3_PI\n'); n.write('Sample\tN_genes\tRNA3p_ends_used\tRNA3p_ends_total\n')
    for k, s in enumerate(samples):
        if keep.any():
            pi = (Pm[k, keep] / plen[keep]) / (Bm[k, keep] / glen[keep])
            q1, med, q3 = np.percentile(pi, [25, 50, 75])
            q.write(f"{s}\t{med:.4f}\t{q1:.4f}\t{q3:.4f}\n")
        else:
            q.write(f"{s}\tNA\tNA\tNA\n"); med = float('nan')
        n.write(f"{s}\t{int(keep.sum())}\t{used[k]}\t{N[k]}\n")
        print(f"[STEP4.3] {s}: summary genes {int(keep.sum())} (common set, depth {used[k]}), median PI {med:.4f}")
PY

###############################################################################
# 3. Divergent eRNA pairs — from step 4.2 annotatePeaks output (groseq style)
###############################################################################

echo "[STEP4.3] Divergent / convergent transcript pairs (DIVERGENT_WINDOW=${DIVERGENT_WINDOW} bp)"

# annotatePeaks.txt: col1=PeakID, col2=Chr, col3=Start (1-based), col4=End (1-based, inclusive), col5=Strand.
# 5′ end as a 1-bp BED feature: + → [Start−1, Start); − → [End−1, End).
extract_5p_bed_from_annotate() {
  tail -n +2 "$1" \
    | awk -v OFS='\t' 'NF>=5 && $2 != "" {
        if ($5=="+") print $2, $3-1, $3, $1, ".", $5
        else if ($5=="-") print $2, $4-1, $4, $1, ".", $5
      }'
}

DIV_SUMMARY="${PAUSING_DIR}/divergent_pairs_mqc.tsv"
echo -e "Sample\tDivergent_pairs\tConvergent_pairs\tDivergent_to_convergent" > "$DIV_SUMMARY"
n_ann=0
for ann in "${HOMER_PEAK_DIR}"/*.annotatePeaks.txt; do
  [[ -f "$ann" ]] || continue
  n_ann=$((n_ann + 1))
  name="$(basename "$ann" .annotatePeaks.txt)"
  out="${PAUSING_DIR}/${name}_divergent_pairs.tsv"
  t="${TMPDIR}/div_${name}_$$"
  extract_5p_bed_from_annotate "$ann" | sort -k1,1 -k2,2n > "${t}.bed"
  awk '$6=="+"' "${t}.bed" > "${t}.plus.bed"
  awk '$6=="-"' "${t}.bed" > "${t}.minus.bed"

  echo -e "plus_id\tplus_chr\tplus_5p\tminus_id\tminus_chr\tminus_5p\tdistance_bp" > "$out"
  n_conv=0
  if [[ -s "${t}.plus.bed" && -s "${t}.minus.bed" ]]; then
    # divergent: − 5′ end upstream of (or at) the + 5′ end, within the window; closest per + transcript
    bedtools window -a "${t}.plus.bed" -b "${t}.minus.bed" -l "$DIVERGENT_WINDOW" -r 0 \
      | awk -v OFS='\t' '{ d = $2 - $8; if (d >= 0) print $4, $1, $3, $10, $7, $9, d }' \
      | sort -k1,1 -k7,7n | awk -v OFS='\t' '!seen[$1]++' >> "$out"
    # convergent: − 5′ end downstream of the + 5′ end, within the window
    n_conv=$(bedtools window -a "${t}.plus.bed" -b "${t}.minus.bed" -l 0 -r "$DIVERGENT_WINDOW" \
      | awk '{ d = $8 - $2; if (d > 0) print $4 }' | sort -u | wc -l | tr -d ' ')
  fi
  rm -f "${t}".*
  n_div=$(( $(wc -l < "$out") - 1 ))
  ratio=$(awk -v a="$n_div" -v b="$n_conv" 'BEGIN{ printf "%.2f", (a + 1) / (b + 1) }')
  echo -e "${name}\t${n_div}\t${n_conv}\t${ratio}" >> "$DIV_SUMMARY"
  echo "    ${name}: divergent ${n_div}, convergent ${n_conv} (ratio (d+1)/(c+1) ${ratio}; > 1 expected, << 1 means inverted strands)"
done
(( n_ann > 0 )) || { echo "[INFO] No groseq annotatePeaks output in ${HOMER_PEAK_DIR}; divergent detection skipped."; rm -f "$DIV_SUMMARY"; }

echo "=== STEP 4.3 (pausing + divergent) complete ==="
