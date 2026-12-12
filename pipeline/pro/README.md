# PRO-seq / GRO-seq upstream pipeline

Fork of [`../csrna`](../csrna) for PRO-seq. Redesigned 2026-12-11 after a pipeline review (`work_brain/plan/PRO_PIPELINE_REVIEW_2026-12-11.md`), in four ways:

1. **Read orientation is declared once.** `READ1_STRAND` (default `sense`) sets the orientation, and every strand-aware output derives from it. Step 2 measures the orientation on each BAM and stops the run if it disagrees.
2. **Single-nucleotide RNA 3′-end tracks.** These mark the Pol II active site and are scaled to CPM. The whole-read RPGC tracks remain for browsing.
3. **No de-duplication without UMIs.** `PRO_DEDUP=fragment` is an opt-in paired-end sensitivity run.
4. **A pausing index you can compare across samples.** It uses one canonical TSS per gene, RNA 3′ ends on the gene's strand, and a common gene set with depth matching. It also writes a count matrix for DESeq2.

## Workflow

```
data/ → 1_trim_qc → 1.1_polya_trim (optional) → 2_bowtie2 → 3_homer_tags → 4.1 / 4.2 / 4.3 → 5_qc
```

## Library chemistry

| `LIBRARY_KIT` | Libraries | R2 3′ adapter (`SMALL_RNA_5P_ADAPTER`) | Other defaults |
|---|---|---|---|
| `e3420` (default) | NEB E3420 Low-bias Small RNA (2025–, e.g. HEK293T 261130) | TruSeq Read-2 `AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT` | — |
| `neb_small_rna` | legacy NEB small-RNA kits (PRO 2023–24, e.g. 230222, 241021) | `GATCGTCGGACTGTAGAACTCTGAAC` | — |
| `polya_se` | 2015 poly-A-tailed single-end (e.g. 151113) | — | `SE=1`, `RUN_POLYA_TRIM=1`; also set `TRIM_2COLOUR=0` for HiSeq runs |
| `custom` | anything else | set it yourself | — |

**Read 1 is the RNA sense strand in every lab library.** The 2026-12-11 check covered 2015 SE, 2023, 2024 and 2026 HEK293T, plus csRNA. On 45S rRNA k-mers, HEK gave 119,304 sense vs 15 antisense, and the others were similar.
- For PE, the RNA 3′ end (Pol II active site) is the **R2 5′ base**.
- For SE R1-sense libraries, it is the R1 3′ base, and only reads trimmed by at least `SE3P_MIN_TRIM` nt (default `TRIM_STRINGENCY` = 5; the ones that reached the poly-A or adapter) carry it. The SE 3′-end tracks and pausing counts use only those reads; full-length reads made a false peak at TSS+48/49 in 151113, where 81 % of reads are full length.
- `READ1_STRAND=antisense` covers the Kwak 2013 / Mahat 2016 adapter layout, where the R1 5′ base is the RNA 3′ end.

## How each output gets its strand

| Output | `READ1_STRAND=sense` | `antisense` |
|---|---|---|
| `_fwd.bw` / `_rev.bw` (deepTools `--filterRNAstrand`, which assumes dUTP: `forward` = R1 on −) | `_fwd` = `reverse`, `_rev` = `forward` | `_fwd` = `forward` |
| `_3p_{fwd,rev}.*.bw` | PE: R2 5′ base, opposite strand · SE: R1 3′ base, same strand | R1 5′ base, opposite strand |
| HOMER tag dirs | no `-flip` | `-flip` |
| Pausing counts (4.3) | from the 3′-end tracks | same |

**Strand gate (step 2).** For each BAM, step 2 measures the fraction of R1 on the RNA-sense strand. It uses the 45S rDNA (`chrUn_GL000220v1`, 45S on +), or GAPDH/ACTB/MALAT1/EEF1A1 when the rDNA has fewer than 100 reads (hg38).
- A fraction ≥ 0.9 means sense; ≤ 0.1 means antisense.
- The run stops if the measured orientation contradicts `READ1_STRAND`. `STRAND_GATE=0` bypasses this.
- Results go to `align/bam/bamqc/<s>.strand_check.tsv` and a MultiQC table.
- **Second check (step 4.3):** the ratio (divergent + 1) / (convergent + 1) of groseq transcript pairs should be > 1 (2.05 HEK, 2.73 2015 SE in the 2026-12-11 tests). The old inverted HEK tags gave 3 divergent vs 65 convergent (ratio 0.06). The +1 keeps a number when a shallow library has no convergent pair.

`PROSEQ_FLIP_STRAND` is retired; setting it is an error. It drove the bigWigs and the HOMER/multicov outputs in opposite senses. At its default (1), the tags, transcripts, divergent pairs and the SE pausing index were inverted, while the bigWigs were right only through a double flip. At 0, the bigWigs were inverted. Setting `BT2_EXTRA=--fr/--rf` only changes mate orientation, never strand.

## Tracks (step 2)

| File | What | Units |
|---|---|---|
| `<s>.bw`, `<s>_fwd.bw`, `<s>_rev.bw` | whole-read coverage, 10-bp bins, for browsing; strand files share the unstranded factor (`_fwd + _rev` = unstranded) | RPGC. The unit scales as 1/read length, and deepTools' read-length estimate put the factor 1.4–3.8 % above an exact recount in the tests, so do not compare libraries on these. |
| `<s>_3p_fwd.cpm.bw`, `<s>_3p_rev.cpm.bw` | RNA 3′ ends (Pol II active sites), 1 nt | CPM of the 3′ ends that pass the filters (`<s>_3p.n`) |
| `<s>_3p_fwd.raw.bw`, `<s>_3p_rev.raw.bw` | same, raw counts (dREG/PINTS-style input; source of the pausing counts) | counts |

**Filters shared by both track families:**
- MAPQ ≥ `MIN_MAPQ` (10, the same as HOMER).
- Proper pairs only (PE). This drops R1 singletons, which deepTools' strand filter put in the forward file whatever their strand.
- `TRACK_BLACKLIST` (ENCODE blacklist + chrM + unplaced/random contigs) is removed from the signal *and* from the normalization denominator. These loci hold the rDNA arrays: rDNA, chrM, unplaced contigs and multimappers made up 80–90 % of the reads in single-base spikes (2026-12-11).
- A missing blacklist is an error; set `BLACKLIST=none` / `TRACK_BLACKLIST=none` to opt out.

**Profile plots:** use `plotProfile --averageType median` (or a trimmed mean) so that a few loci cannot spike an average.

## Duplicates

- **Default: nothing is de-duplicated.** There are no UMIs, and position duplicates at pause sites are biological.
  - This matches the method pipelines: PEPPRO, proseq2.0, nf-core/nascent, Nascent-Flow, NRSA/PINTS.
  - It also matches HOMER's nascent-RNA guidance.
  - At full HEK depth, position-level dedup would have cut the pausing index about 37 % (6 % at 4M pairs).
- **`HOMER_TBP`** is empty by default (no per-bp cap). The former hard-coded `-tbp 1` removed about 55 % of HEK tags at full depth. In PE tag dirs it collapsed identical short fragments, which is exactly where paused RNAs are. `HOMER_TBP=3` reproduces the lab's 2017–2023 published GRO/PRO convention when comparability matters.
- **`PRO_DEDUP=fragment`** (PE only) removes pairs whose two ends both match another pair (`samtools markdup -r`), and is meant as a sensitivity check.
  - In our libraries these duplicates are spread evenly (not promoter-enriched), so they behave like PCR copies. They change the pausing index by about 3 %.
  - The run reads `align/bam/fdedup/` and writes a parallel tree: `align/track_fdedup`, `align/tags_fdedup`, `peaks/homer_fdedup`, `pausing_fdedup`, `multiqc_fdedup`. Every output and every normalization in that tree uses the de-duplicated reads.
  - Example: `PRO_DEDUP=fragment RUN_TRIM=0 ./run_all.sh` after a default run.
- **QC:** step 5 reports the fragment-level duplicate rate (`RUN_DUP_QC=1`, PE; nothing removed). preseq is off by default (`RUN_PRESEQ=1` turns it on, with `-P` for PE).
- `BAMCOV_IGNORE_DUP` is retired. deepTools position dedup collapses pause stacks, and with RPGC it reproduces the CnR (1 − dup) scaling bug.
- **Future libraries:** UMI adapters are the only way to tell PCR copies from real collisions.

## Pausing index (step 4.3)

```
PI = (RNA 3′ ends in TSS−PI_PROM_UP..TSS+PI_PROM_DOWN / length) / (RNA 3′ ends in TSS+PI_GB_START..TES−PI_GB_END_TRIM / length)
```

- **Genes:** the Ensembl_canonical transcript of each `PI_GENE_TYPES` gene (protein_coding, lncRNA) on the primary chromosomes of `PI_GTF` (GENCODE v45).
  - Genes overlapping another selected gene on the same strand are dropped (`PI_EXCLUDE_OVERLAP=1`).
  - The gene body must be at least `PI_GB_MIN_LEN` bp.
  - Default windows: promoter −50..+300, gene body +500..TES−500.
- **Counts:** RNA 3′ ends on the gene's strand, one per fragment. The old `bedtools multicov` counted the antisense strand (SE) or both strands (PE).
- **`<s>_pausing_index.tsv`:** raw counts, densities, PI. PI is `NA` when the gene body has no counts.
- **MultiQC summary:** median/Q1/Q3 over one **common gene set**, where promoter + gene body ≥ `PI_MIN_COUNT` (20) and gene body > 0 in every sample.
  - Counts are first thinned binomially to the smallest library's 3′-end total (`PI_DEPTH_MATCH=1`).
  - Without that, the median rose 23 % at half depth.
- **`pi_counts_matrix.tsv`:** raw promoter and gene-body counts for testing pause release with a count model. DESeq2 template for samples nested in conditions:

```r
library(DESeq2)
m   <- read.delim("pausing/pi_counts_matrix.tsv", check.names = FALSE)
cnt <- as.matrix(m[, grep("_(prom|gb)$", names(m))]); rownames(cnt) <- m$gene_id
cd  <- data.frame(row.names = colnames(cnt), sample = sub("_(prom|gb)$", "", colnames(cnt)),
                  region = factor(sub(".*_", "", colnames(cnt)), levels = c("gb", "prom")))
cond <- c(SG516 = "Veh", SG518 = "TNF")                     # <- fill in per sample
cd$condition <- factor(cond[cd$sample], levels = c("Veh", "TNF"))
cd$rep <- factor(ave(seq_len(nrow(cd)), cd$condition, cd$region, FUN = seq_along))   # replicate index within condition
dds <- DESeqDataSetFromMatrix(cnt, cd, ~ condition + condition:rep + condition:region)
sizeFactors(dds) <- 1                                       # per-sample depth is absorbed by condition:rep
dds <- DESeq(dds)
res <- results(dds, contrast = list("conditionTNF.regionprom", "conditionVeh.regionprom"))
# log2FoldChange = change of the promoter/gene-body ratio, TNF vs Veh (negative = pause release)
```

**Divergent pairs.** A + transcript pairs with the closest − transcript whose 5′ end lies up to `DIVERGENT_WINDOW` upstream. Output is `<name>_divergent_pairs.tsv`, with `divergent_pairs_mqc.tsv` giving divergent/convergent counts as a strand check.

## Key variables (`0_config.sh` or env)

| Variable | Default | Meaning |
|---|---|---|
| `LIBRARY_KIT` | `e3420` | Adapter preset (table above) |
| `READ1_STRAND` | `sense` | R1 orientation relative to the RNA |
| `STRAND_GATE` | `1` | Stop when the measured orientation disagrees |
| `SE` | from kit (`0`) | `1` for single-end |
| `TRIM_2COLOUR` | `1` | `--nextseq` (2-colour); `0` → `--quality` for 4-colour HiSeq |
| `RUN_POLYA_TRIM` | from kit | Step 1.1 poly-A/T trim |
| `BT2_PRESET` / `BT2_PE_FLAGS` | `--very-sensitive` / `--dovetail` | End-to-end. On 500k HEK E3420 pairs, concordant 96.3 % vs 93.5 % in local mode; local could not align 20–22 nt inserts. |
| `MIN_MAPQ` | `10` | Tracks, 3′-end tracks, pausing counts (HOMER's own floor is 10) |
| `STRAND_BIGWIG` / `COMBINED_BIGWIG` | `1` / `1` | RPGC strand / unstranded tracks |
| `RNA3P_TRACKS` | `1` | RNA 3′-end tracks (needed by 4.3) |
| `TRACK_BLACKLIST` | blacklist + chrM + unplaced | Removed from tracks and denominators |
| `PRO_DEDUP` | `none` | `fragment` = PE sensitivity run (parallel `*_fdedup` outputs) |
| `HOMER_TBP` | empty | HOMER per-bp cap (`3` = lab's older convention) |
| `HOMER_STYLE` | `groseq` | `findPeaks -style` |
| `PEAK_BLACKLIST` / `PEAK_BLACKLIST_FRAC` | track blacklist / `0.5` | Drop transcripts with ≥ half their length blacklisted |
| `PI_*` | see above | Pausing-index gene set, windows, summary |
| `DIVERGENT_WINDOW` | `1000` | bp |
| `RUN_DUP_QC` / `RUN_PRESEQ` | `1` / `0` | Fragment-duplicate QC / preseq |
| `TMPDIR` (`PIPELINE_TMPDIR`) | `$BASE/scratch/tmp` | Kept off /tmp (the nightly cleaner deleted deepTools chunks on 2026-10-21) |

## Re-running and rebuilding

- **Caches check their inputs.** Each cached output carries a parameter sidecar: `<s>.tracks.params` and `<s>.3p.params` (tracks), `tags/<s>/.params` (tags), `pi_features.params` (gene set). An output is rebuilt when its BAM is newer or a setting changed, and the run logs `[REBUILD]`.
- **Outputs without a sidecar are rebuilt automatically.** That covers everything made before 2026-12-11. 4.2 and 4.3 always recompute.
- **Step 2 can work from BAMs alone.** Trimmed FASTQs are deleted after alignment; with none present, step 2 skips alignment, runs the strand gate on the existing BAMs and builds the tracks. To force a fresh alignment, delete the sample's BAM.
- **Restarting after a failure or a kill: run `./run_all.sh` again.**
  - Step 1 skips samples that are already aligned (complete BAM) or whose trimmed FASTQs are complete (`cleandata/.<s>_trim.params`); `FORCE_TRIM=1` re-trims everything. FastQC runs only for files without a current report.
  - BAMs, BAIs, samtools stats/idxstats, 3′-end bigWigs and dup-QC stats reach their final names only when complete, so a kill never leaves a truncated file that looks current. A BAM without a BAI is just indexed.
  - Thread counts (`BT2_CPU`, `BAMCOV_CPU`, `QC_THREADS`) can change between runs; they are not part of any cache signature.
  - Each step deletes its own temp files when it exits. A killed step can leave some in `scratch/tmp`; the next step says so, and they can be deleted when nothing is running.
  - Step 2 warns when a raw sample has no BAM; step 5 warns when the BAM count differs from the raw sample count.
- **Old projects (151113, 230222, 241021).** Copy these scripts into the project's `script/` and set `LIBRARY_KIT` (and `TRIM_2COLOUR=0` for 151113). Then run `RUN_TRIM=0 RUN_POLYA_TRIM=0 ./run_all.sh`. The BAMs are kept; tracks, tags, transcripts, pausing and QC are rebuilt.
  - The old local-mode BAMs stay usable.
  - Re-align (delete the BAMs, keep or restore `data/`) only if you want end-to-end alignment.
  - Reconcile with any linux01-only edits first.

## Out of scope

- dREG / PINTS enhancer calling. The raw 3′-end bigWigs are the right kind of input; check the tool's expected sign convention for minus-strand values.
- Differential transcription on gene-body counts (per-project `analysis/`).
- Spike-in normalization: not wired in, and the HEK293T TNFα run (261130) has no spike-in (Steven, 2026-12-11). Its TNF vs vehicle comparisons are therefore relative: CPM tracks and DESeq2 size factors assume total transcription is unchanged, so a global up- or down-shift cannot be detected. If a future run has a *Drosophila* spike-in, add a combined index and pass `--scaleFactor` (review I-19).
