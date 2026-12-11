# `~/work/` conventions

Single source of truth for layout, gitignore rules, file templates, and
workflows in `~/work/`. **AI agents and human collaborators: read this doc
before answering "where does X go?" or "how do I structure Y?"**

`~/work/CLAUDE.md` describes what `~/work/` *is* (a wet-lab analysis
filesystem tree, not a single repo). This doc describes how it's
*organized*.

---

## §1 — Quick reference (decision table)

| If you want to… | Do this |
|---|---|
| Set up a new sequencing project | Run `scripts/setup/new_project.sh <pipeline> <name>` (§setup) — it stamps the flat `script/`, `.gitignore`, and template TSVs. Then fill `samples.tsv` / `peakcall_groups.tsv` (§4); `references.tsv` auto-emits from `5_qc.sh`. |
| Add a one-off analysis script to project P | Put it in `seq/.../P/script/local/` and commit. |
| Same script needed in 2+ projects | Promote to `scripts/pipeline/tools/`. See §5. |
| New analysis spanning ≥2 projects | New repo under `seq/_joint/<name>/`. See §6. |
| Add a wet-lab experiment derived from a project (qPCR panel, knockdown, validation) | New dir under `seq/.../P/experiments/<name>/`. Wet-lab work generates *new* data — keep it out of `analysis/` (which is in-silico re-analysis of the deposit). See §experiments. |
| Add a bench experiment with **no** sequencing deposit behind it (qPCR, packaging, pull-down, construct design, nuclei prep) | Dated dir in the top-level `~/work/experiments/` repo: `<YYMMDD>_<slug>_v<N>/`. Sequencing it produces graduates to `seq/<assay>/`; the run dir stays the bench record (hub-and-spoke). See §experiments. |
| Register a primer or plasmid for lab-wide reuse | Add a row to the TSVs in `~/work/reagents/` (toolkit in the `primer` env). Per-assay `primers.tsv` panels stay inside the experiment. |
| Look at bigWigs in the UCSC browser | Hub dir `~/work/trackhub/<genome>_<subject>/`: symlinked inputs, hand-authored `hub/hub.txt`, allow-list upload. See §trackhub. |
| Set up a bulk RNA-seq project | There is no `scripts/pipeline/rna/` yet. Reference implementation: the one `seq/rna/` project that carries a full `script/` (`ls seq/rna/*/script/2_star.sh`; Trim Galore → STAR → counts → tracks, `rna` env). The next RNA-seq project promotes those steps to `scripts/pipeline/rna/` and adds `rna` to `new_project.sh` before use (§5, §setup). |
| Run a pipeline that may outlive the session | Detach it: `setsid nohup flock -n <lock> … &`, then poll the lock from a *separate* waiter. See §13. |
| Start a multi-step in-silico analysis of a project | New dir under `seq/.../P/analysis/<topic>_v1/` with numbered Python steps. See §11. |
| Materially change an analysis approach (feature set, model, label space) | Bump version: copy `<topic>_v1/` → `<topic>_v2/` (without its `figures/`), add `Supersedes:` line to v2's README and `Superseded by:` to v1's, and untrack v1's figures. See §11. |
| Hand an artifact from one analysis to another | Pin the producer path in the consumer's `00_config.sh` via env var (e.g. `FOOTPRINT_TSV=...`). See §11. |
| Set up a multiome or scRNA project | Different toolchain (scanpy/SnapATAC2 in the `sc` env, not `bio`). See §12. |
| Add a figure to a project repo | Drop in `figures/`, add a row to `figures/manifest.md`. Milestone-only — see §gitignore-rules. |
| Snapshot a final MultiQC report | Copy `multiqc/multiqc_report.html` → `figures/multiqc_YYYY-MM-DD.html`, add manifest row. |
| Track which env / refs were used | `scripts/env/lock/` for env snapshots; per-project `references.tsv` (auto-emitted) records which were active. |
| Use PWM motif analysis outputs in a seq project | Add a `dependencies.tsv` row in the seq project. See §7. |
| Change any tracked conda env | Export-kind env (`bio`, `rna`, `primer`, `pwm2*`): re-export its yml; `vienna`, `globus` and `contam` with `conda env export --no-builds` (drop the `prefix:` line). Spec-kind (`sc`, `meth`): hand-edit it — never export over it. Snapshot `lock/<env>.<date>.yml` before a major upgrade. See §8. |
| Run an existing project's pipeline | `cd seq/.../<project>/script && ./run_all.sh`. Toggles via env (e.g. `RUN_TRIM=0 ./run_all.sh`). |
| Compare fragment lengths, or tracks built from fragments, across sequencing batches | Re-trim and re-align every batch with one recipe first (the current `cnr` defaults), beside the originals (`script_r2/` and `*_r2/` outputs; old BAMs stay until sign-off), and read each library's `bamqc/frag_hole_check_mqc.tsv`. The `cnr` recipe changed on 2026-10-20 (pairing flags) and 2026-11-01 (trim stringency 5 → 1), and both changes show in fragment lengths. Peaks and motifs within one batch need no re-run unless the analysis reads fragment lengths. |
| Make a change to a pipeline (`scripts/pipeline/<assay>/`) | Edit the source here. Per-project copies are stale by design until they're refreshed. |
| Find what's uncommitted across all repos | `scripts/setup/gitall.sh` — read-only, one line per repo up to two levels below `~/work`: clean/DIRTY + ahead/behind vs upstream. Its `find -maxdepth 3` does not reach `seq/<assay>/<project>/` repos yet; those still need their own `git status`. |
| Check a node's health (envs, refs, Drive/GitHub access, raw-data coverage, free space, group-writable files) | `scripts/setup/node_check.sh` — read-only; `--quick` skips network calls and slow scans; exit 1 on any FAIL, 3 when the worst is a WARN, 0 when all OK. |
| Move a project's data to the other node | `scripts/setup/handback.sh <project> --to <host>` (dry run), then `--execute`: manifest + md5, `rsync --checksum`, `md5sum -c` on the receiver, then the sender gets a `.mirror` marker (treat that copy as read-only) and the receiver's copy is the active one. Git carries code; the script carries untracked data and refuses unpushed or uncommitted work, nested repos and unsafe path names. `--refs` reports `ref/` differences without copying. |

---

## §2 — Repo layout map

```
~/work/
├── scripts/                # GIT REPO (source-of-truth pipelines + tools)
│   ├── env/                # conda env tracking: bio rna sc meth primer pwm2 pwm2-pb vienna globus contam (+ lock/<env>.<date>.yml) — §8
│   ├── setup/              # new_project.sh scaffolder, gitall.sh, check_env_drift.sh, clone_all.sh, sync_brain.sh, bootstrap.md,
│   │                       # node_check.sh, handback.sh, mirror_from_drive.sh, push_run_to_drive.sh
│   ├── CONVENTIONS.md      # this file
│   ├── pipeline/
│   │   ├── cnr/            # standard CUT&RUN: 0_config.sh + numbered steps
│   │   ├── csrna/          # csRNA fork (post-trim MultiQC gate, strand)
│   │   ├── pro/            # PRO-seq fork (strand flip, pausing index)
│   │   ├── atac/           # ATAC-seq pipeline
│   │   ├── multiome/        # single-cell / multiome scaffold
│   │   ├── templates/      # canonical scaffolding templates (gitignore, TSVs, README)
│   │   └── tools/          # standalone utilities (heatmap.sh, peak_ops.sh,
│   │       │               # go_enrichr.py, annotation_pie.py, etc.)
│   │       ├── prep/       # FASTQ download (IGM via Globus; legacy FTP; ENA) / lane-merge / link_fastq helpers
│   │       └── viz/        # _figure_style.py + _profile_plot.py — shared matplotlib style
│   ├── maintenance/        # archive_inactive.sh (BAM→CRAM for `projects.tsv` rows with status=cleanup) + dedup/dupescan.py; inventory/audit TSVs are gitignored run outputs
│   ├── docs/               # GitHub Pages tutorial source (Jekyll / Minima)
│   ├── experimental/       # WIP — peak-caller comparisons etc.
│   ├── legacy/             # older MACS2 single-file pipeline; reference only
│   └── project_archive/    # one-off scripts from finished projects
│
├── seq/<assay>/<project>/  # GIT REPO per active project
│                           # assay ∈ cnr cnt chip csrna pro atac rna endseq lrrna methylome multiome scrna
│                           # (endseq / lrrna / methylome re-analyse released tables: no numbered pipeline steps — see §setup)
│                           # CUT&RUN whose every library is crosslinked: folder XCnR_<...>, file names XCnR / X10CnR
│                           # (mixed native + crosslinked keeps CnR_; rule approved by Steven 2026-11-07)
│   ├── README.md           # follows template (§4)
│   ├── peakcall_groups.tsv # tracked: ip/control/name/type pairing
│   ├── samples.tsv         # tracked: sample sheet (§4)
│   ├── references.tsv      # tracked: auto-emitted by 5_qc.sh (§4)
│   ├── link_sample.tsv     # tracked: link_fastq MAP_FILE — data provenance
│   ├── multiqc_config.yaml # tracked: project-specific MultiQC config
│   ├── script/             # FLAT (no script/pipeline/ subfolder — see §3 lean note)
│   │   ├── 0_config.sh     # tracked: project-tuned
│   │   ├── run_all.sh      # tracked: project-tweaked driver
│   │   ├── link_fastq.sh   # tracked: project wrapper around scripts/pipeline/tools/prep/link_fastq.sh
│   │   ├── 1_trim_qc.sh    # NOT tracked — copy of scripts/pipeline/<assay>/1_trim_qc.sh
│   │   ├── 2_bowtie2.sh    # NOT tracked — copy
│   │   ├── 3_homer_tags.sh # NOT tracked — copy
│   │   ├── 4.1_*.sh, 4.2_*.sh, 4.3_*.sh   # NOT tracked — copies
│   │   ├── 5_qc.sh         # NOT tracked — copy
│   │   └── local/          # tracked: project-specific bespoke scripts
│   ├── analysis/<name>/    # tracked: within-project deeper analyses of the deposit (heavy outputs ignored — see §3)
│   ├── experiments/<name>/ # tracked: wet-lab experiments derived from the analysis (qPCR/knockdown/validation) — panel/protocol/small results; raw data ignored (see §3, §experiments)
│   ├── qc/summary.tsv      # tracked (when emitted)
│   ├── figures/
│   │   ├── manifest.md     # tracked
│   │   └── *.pdf|*.png|multiqc_<date>.html  # tracked: MILESTONE only
│   ├── data/, cleandata/, align/, peaks/, multiqc/, logs/, scratch/   # IGNORED
│
├── seq/_joint/<name>/      # GIT REPO per joint analysis (any source mix)
│   ├── README.md           # research question + which projects feed in
│   ├── sources.tsv         # tracked: source projects + pinned SHAs (§6)
│   ├── script/local/
│   ├── inputs/             # symlinks into source projects' outputs
│   ├── figures/manifest.md
│   ├── data/, scratch/     # IGNORED
│
├── experiments/            # GIT REPO (PRIVATE) — bench experiments with no deposit behind them, one dated dir each (§experiments)
│   ├── _lib/               # qpcr/ (design-agnostic qPCR machine), md2pdf.sh + print.{css,html}
│   └── <YYMMDD>_<slug>_v<N>/
├── reagents/               # GIT REPO (PRIVATE) — lab-wide primer + plasmid registries; TSV is the source of truth (`primer` env)
├── trackhub/               # GIT REPO (PRIVATE) — UCSC hubs, one <genome>_<subject>/ each (§trackhub)
├── work_brain/             # GIT REPO (PRIVATE) — plan/ (ROADMAP, DASHBOARD, NOW) + node-carry config; private remote only (sync_brain.sh), never to shared destinations
├── tf_atlas/  IDR_analysis/  PWM_motif_analysis_v2/   # standalone repos (tf_atlas is the §5 graduation exemplar); `ls ~/work` for the current set
├── lab_forms/              # NOT tracked (private): IGM submitter defaults read by pipeline/tools/igm_manifest.py
├── PWM motif analysis/     # EXISTING independent git repo (notebooks/PWM tooling)
│
├── ref/                    # NOT tracked: genomes, blacklists, indexes (huge)
└── raw_seq/                # NOT tracked: raw FASTQs from IGM/ENA
```

---

## §3 — Gitignore rules

> **Lean-track note (Phase C, 2026-04-28):** The original plan called for
> moving numbered step scripts into `script/pipeline/` (a subfolder) and
> gitignoring the subfolder. In practice we kept `script/` flat and use
> a glob rule to ignore the numbered scripts in place. Same principle
> ("pipeline copies aren't tracked"), zero edits to sourcing paths,
> smaller per-project diff. All 12 active projects use this layout.

**Standard `.gitignore` (per project repo)** — canonical source is
`scripts/pipeline/templates/gitignore` (stamped by `new_project.sh`).
**One pattern per line**: git treats a line with unescaped spaces as a *single*
literal pattern, so multi-pattern lines silently match nothing.

```gitignore
# Data + intermediates (regenerable from raw FASTQ + tracked code + bio env lock)
data/
cleandata/
align/
peaks/
multiqc/
logs/
scratch/

# Common project-specific intermediate dirs (varies; extend per project)
plot/
old_heatmap/
oridata/
pausing/
tss/
analysis/inputs/

# Heavy intermediate dirs INSIDE analysis/ at any depth (regenerable)
analysis/**/bigwig/
analysis/**/matrices/
analysis/**/motif/
analysis/**/qc/
analysis/**/seq/
analysis/**/tables/
analysis/**/regions/
analysis/**/bed/
analysis/**/tracks_mean/
analysis/**/macs/
analysis/**/homer/
analysis/**/data/
analysis/**/heatmap/
analysis/**/merged_bw/
analysis/**/bw_farm/
analysis/**/peaks/
analysis/**/logs/
analysis/**/classify/

# Heavy raw data inside experiments/ (qPCR exports, instrument files, gel/microscopy images)
experiments/**/data/
experiments/**/raw/
experiments/**/logs/

# HOMER tag directories (large per-chr .tags.tsv files; regenerable)
**/*_tagdir/
**/pooled_*_tagdir/
**/tagdirs/
*.tags.tsv

# Binary outputs (anywhere) — ONE PER LINE
*.bam
*.bai
*.bigwig
*.bw
*.bedgraph
*.bg
*.fastq.gz
*.fq.gz
*.npz

# Compressed matrices
*.mat.gz
*.matrix.gz
matrix_*.gz

# HOMER motif outputs (numerous, regenerable)
*.motif
*.motifs
*.motifs8
*.motifs10
*.motifs12
*.svg
*.html
**/homerResults/
**/knownResults/

# MACS pileup intermediates
*_treat_pileup.bdg
*_control_lambda.bdg
*_peaks.xls

# Figures are tracked, in subfolders too (the `!` line re-includes figures/qc/ etc.); a superseded analysis's figures
# are not (§11). Large per-item batches are ignored case by case, by a line below the `!` line.
!analysis/**/figures/**/
analysis/_archive/**/figures/

# Caches + per-analysis run logs
**/bed_cache/
analysis/**/*.log
*.log.tsv

# Pipeline copies (truth in scripts/pipeline/<assay>/ — scripts/ repo)
script/[1-9]*.sh
script/[1-9]*.py
script/README.md
script/.lintr

# Node handback (setup/handback.sh): manifests, bundle and the mirror marker stay out of git
HANDBACK.*
.mirror
.rsync-partial/

# Editor / OS / Python — ONE PER LINE
.DS_Store
*.swp
__pycache__/
*.pyc
.ipynb_checkpoints/
```

**Always tracked** (do not ignore):
- `0_config.sh`, `run_all.sh`, `link_fastq.sh` (project wrappers)
- `peakcall_groups.tsv`, `samples.tsv`, `references.tsv`, `link_sample.tsv`,
  `multiqc_config.yaml` (project metadata)
- `README.md`
- `script/local/*` (project-specific bespoke scripts)
- `analysis/` script files (.sh, .py, .R) and small-text outputs
- `qc/summary.tsv` (when emitted)
- `figures/manifest.md` and milestone figures (PDF/PNG/MultiQC HTML snapshots)
- `analysis/<topic>_v<N>/figures/` of a current analysis: every figure, PDF and PNG (Steven, 2026-11-05), in subfolders
  too (`figures/qc/`, `figures/heatmap/`: the `!analysis/**/figures/**/` line re-includes them past the heavy-dir rules).
  A superseded version's figures are untracked (§11). Analysis-level `qc/` and `heatmap/` stay ignored: they hold
  tables and intermediates (some over 100 MB), so a figure goes in `figures/`.

**Rationale:**
- Code, config, and small text manifests → tracked. They're the
  reproducibility surface.
- Sequencing data and intermediates → ignored. They're huge and
  regenerable from raw FASTQ + tracked code + the env lock.
- `scratch/` → ignored. It's the exploratory dumping ground; if something
  there proves out, it graduates to `script/local/` and `figures/` with a
  manifest entry.
- `script/[1-9]*.sh` → ignored at the project level; the source of truth
  is the `scripts/` repo. Per-project copies match upstream by convention.
- `analysis/**/<heavy-dir>/` → ignored to prevent gigabytes of derived
  outputs (HOMER tagdirs, matrices, motif/, bigwigs, etc.) from bloating
  per-project repos.

**Per-project extras** are common — e.g. `analysis/**/dinucleotide_conservation_long.tsv`,
`analysis/**/refFlat*.txt.gz`, etc. Add these to a project's `.gitignore`
when the standard rules let through unwanted files. Audit with
`git ls-files | xargs ls -la | sort -k5n -r | head` after first commit.

**Non-standard layouts (rare):** project #9 (`240216_240701_csRNA`) uses
`scripts/csRNA/` instead of `script/`. Its gitignore reflects this with
`scripts/csRNA/[1-9]*.sh`. Document any such deviation in the project's
`README.md`.

---

## §4 — File templates

### `samples.tsv` (per project, tracked)

The sample sheet — one row per sample; the human-authored record of sample
metadata + raw-FASTQ provenance. Distinct from `link_sample.tsv` (below), the
terse `prefix→newname` map that `link_fastq` actually consumes.

```
sample_id            target    condition    replicate    raw_fastq_R1                          raw_fastq_R2                          sequencing_run    notes
MCF7_ERa_DMSO_rep1   ERa       DMSO         1            raw_seq/260401_IGM/SG13_S1_R1.fq.gz   raw_seq/260401_IGM/SG13_S1_R2.fq.gz   260401_IGM        <owner> submission
MCF7_ERa_E2_rep1     ERa       E2_1h        1            raw_seq/260401_IGM/SG14_S2_R1.fq.gz   raw_seq/260401_IGM/SG14_S2_R2.fq.gz   260401_IGM        <owner> submission
```

Use `-` for `raw_fastq_R2` on single-end and for any column that doesn't
apply. Use `notes` to flag pre-publication or external-collaborator data
(prefix `EMBARGO:` so a pre-push scan can catch it).

### `peakcall_groups.tsv` (per project, tracked)

Peak-calling jobs, one per row. Read by `4.1_peak_macs3.sh` + `4.2_peak_homer.sh`.
TAB-separated, **no header row**; blank and `#`-comment lines are skipped.

```
# ip_bam                      control_bam              name              type
SG01_ERa_E2_rep1_sorted.bam   SG02_IgG_E2_sorted.bam   SG01_ERa_E2_rep1  TF
SG05_H3K27ac_rep1_sorted.bam  -                        H3K27ac_rep1      Histone
```

`control_bam` = `-`/`none`/`NA` for no control; `type` = `TF` (narrow) | `Histone`
(broad). The csRNA fork additionally uses `tss_groups.tsv` (same shape minus the
`type` column), read by `4.3_tss_csrna.sh` → `findcsRNATSS.pl`; the PRO fork
replaces that step with `4.3_pausing_divergent.sh` and uses no groups file.

### `link_sample.tsv` (per **project root**, tracked)

The `link_fastq` `MAP_FILE`: raw FASTQ prefix → canonical sample name. Canonical
location is the project root. TAB-separated, no header.

```
SG_273   SG273_CnR_ERa_MCF7_Ctrl_E2_rep1
SG_274   SG274_CnR_ERa_MCF7_Ctrl_E2_rep2
```

### `references.tsv` (per project, tracked, auto-emitted)

Records which reference files (and which env lock) the pipeline run used.
Auto-emitted at the end of `5_qc.sh`. You don't author this by hand.

```
key             path                                                                       size_bytes    mtime_iso             sha256_or_dash
genome_fasta    /mnt/share/archive/bkup/ref/align/bowtie2/hg38_noalt/hg38.fa               3209286105    2024-08-12T10:13:42   -
bowtie2_index   /mnt/share/archive/bkup/ref/align/bowtie2/hg38_noalt/hg38                  -             -                     -
blacklist       /mnt/home/digan/work/ref/blacklist/hg38/hg38-blacklist.v2.bed              1234567       2023-04-01T00:00:00   abc123def456…
bio_env_lock    /mnt/home/digan/work/scripts/env/lock/bio.2026-04-28.yml                    23048         2026-04-28T05:08:00   -
```

`sha256` only for files **< 10 MB** (blacklists, custom BEDs). Larger files get
size+mtime — catches "someone replaced the file" without minutes of hashing.

### `sources.tsv` (per joint repo, tracked)

Records source projects + pinned SHAs. Authored manually when the joint
is created; refresh SHAs when you re-pull from a source.

```
name              path                                              git_sha   role
ERa_OGG1_KD       ../../cnr/CnR_260115_ERa_MCF7_OGG1-KD_<owner>    abc1234   knockdown
ERa_OGG1_nonKD    ../../cnr/CnR_260401_ERa_MCF7_OGG1-inhi_<owner>  def5678   control
```

### `dependencies.tsv` (cross-project / external-artifact ledger, tracked)

The workspace dependency graph: any time a project or analysis consumes another
project's artifact (an external repo like PWM, a produced h5ad / DEG table /
signature, or a shared helper), record it — one row per artifact, fixed schema
`name / path / git_sha / used_for`. **Fill `git_sha`** with the producer's commit
(use `-` only when the source isn't git-init'd, and say so in `used_for`).
sc/multiome analyses never run `5_qc.sh`, so they get no auto `references.tsv`;
give each one a `sc_env_lock` row pinning the `scripts/env/lock/sc.<date>.yml` it
ran under, so the analysis still records its environment.

Paths are relative to the project root where `dependencies.tsv` lives:
`~/work`-level repos (`PWM motif analysis`, `scripts`) are three `../` up; a
sibling seq project is `../../<assay>/...`.

```
name                  path                                                       git_sha   used_for
pwm_motif_analysis    ../../../PWM motif analysis                                6c75a25   cleavage-site motif scoring
shared_signature      ../../scrna/<project>/analysis/<name>_v1/sig.tsv           b7e912d   score cells against a shared signature
sc_env_lock           ../../../scripts/env/lock/sc.2026-05-30.yml               -         sc env lock (dated filename is the pin)
```

### `figures/manifest.md`

```
# Milestone figures

| File | Generated by | Date | Notes |
|---|---|---|---|
| er_p65_cobinding_heatmap.pdf | script/local/cobinding_heatmap.sh | 2026-04-15 | for Apr lab meeting |
| multiqc_2026-04-28.html      | scripts/pipeline/cnr/5_qc.sh    | 2026-04-28 | post-restructure final QC |
```

### Per-project `README.md`

```markdown
# <project-name>

**Assay:** <CUT&RUN | ChIPseq | PRO-seq | csRNA | CnT | ATAC | multiome | scRNA | …>
**Genome:** <hg38 | hg19 | mm10 | …>
**SE/PE:** <SE | PE>
**Owner / submitter:** <name>
**Date received / batch:** <YYYY-MM-DD or batch id>
**Status:** <active | analysis-complete | published | paused>
**Upstream source:** <GEO accession / IGM submission / collaborator>

## What this project is
<2–3 sentences: biological question, IP target(s), comparison being made>

## Key analyses
- `analysis/<name>_v<N>/` — <one-line description> [+ `Supersedes:`/`Superseded by:` if relevant]
- `experiments/<name>/` — <wet-lab experiment, if any>
- joint repos this project feeds: <`seq/_joint/<name>/` or "none">
- joint repos this project consumes: <list or "none">

## Run
- Pipeline: `scripts/pipeline/<assay>/` (see `references.tsv` `bio_env_lock`) — bulk-seq only
- Standard invocation: `cd script && ./run_all.sh`
- Multiome / scRNA: no project-level pipeline. Analyses are self-driving under `analysis/<name>/script/run_all.sh`. See §11.
```

### Per-analysis `README.md` (inside `analysis/<name>/`)

```markdown
# <topic>_v<N>

**Supersedes:** [v<N-1>](../<topic>_v<N-1>/)         <!-- omit if v1 -->
**Superseded by:** [v<N+1>](../<topic>_v<N+1>/)       <!-- add when bumped -->
**Status:** <pending | running | complete | abandoned>
**Headline result:** <one sentence; numbers if you have them>

## Pipeline summary
<one-paragraph "binarize → TF-IDF → SVD → GMM" style description; the
authoritative source of truth is the numbered scripts in `script/`>

## Inputs
- `<env-var>=<default-path>` — <what it points at, which producer version>

## Outputs
- `processed/<key-table>.tsv` — <consumed by which downstream analysis>
- `figures/<key-figure>.pdf` — <appears in REPORT.md / manifest>
```

### `RESUME.md` (per-analysis, when handing off mid-state)

```markdown
# Resume state — <topic>_v<N>

**Last touched:** <YYYY-MM-DD>
**Currently in:** <step NN — what's running / blocked / waiting on>
**Next action:** <single concrete step the next session should take>

## What's done
- [x] 01–<NN-1> — <one-line summary>

## What's running
- step <NN> launched at <time> as `nohup … &`, PID <pid>, log `logs/<step>_<ts>.log`

## What's blocked / decisions pending
- <e.g. "the v3.3 cohort split dropped 14% of cells at QC — need Steven's call on filter strictness">
```

### `CHANGELOG.md` (per-analysis, append-only)

```markdown
# Changelog — <topic>

## v<N> (YYYY-MM-DD)
- <one-line summary of the change>
- **Supersedes** v<N-1> because <reason>

## v<N-1> (YYYY-MM-DD)
- …
```

---

## §5 — Promotion path (project local → shared tools)

When a `script/local/` script gets copy-pasted into a 2nd project (or is
clearly general-purpose), promote it.

```
project script/local/  →  scripts/pipeline/tools/   (or scripts/pipeline/<assay>/ if it's a numbered pipeline step)
```

**Mechanics:**
1. In `scripts/`: `git mv` (or copy + delete) the script to its new home.
   Adjust shebang/paths if needed. Commit with message
   `promote <name> from <originating_project>`.
2. In the originating project's `script/local/`: replace with a one-line
   wrapper that `exec`s the promoted version, **or** delete and update
   callers to use the shared path. The wrapper pattern (used by existing
   `link_fastq.sh` per-project wrappers) keeps invocation paths stable.

**Topic subfolders inside `tools/`** are encouraged when a methodology
involves multiple related scripts that belong together. Examples:

```
scripts/pipeline/tools/
├── cleavage/         # cleavage-site methodology (BAM→cut bigwig, motif cutoff sweeps, footprint plots)
├── cobinding/        # ChIP/CUT&RUN cobinding consensus + downstream
├── heatmap.sh        # generic deepTools heatmap (flat tool — fine to leave at top)
├── go_enrichr.py     # generic Enrichr GO (flat tool)
└── ...
```

Create a topic subfolder the moment you'd otherwise be putting ≥2 related
scripts side-by-side at the top of `tools/`. Keep flat single-script
utilities at the top level.

The `scripts/experimental/` middle tier exists for things that are
"promoted but not yet stable enough for `tools/`" — use sparingly. Most
promotions go straight to `tools/` for solo work.

### Repo-level graduation (rare, for tool families that outgrow `tools/`)

When a tool family grows into its own ontology + API + frozen release
bundle, it can graduate to its own **top-level repo** under `~/work/`,
alongside `PWM motif analysis/`. Trigger: a tool that started in
`analysis/<name>/` of a single project but is now generic across tissues
and consumed by ≥2 downstream analyses.

`tf_atlas/` is the exemplar: extracted May 2026 from a per-project
`analysis/tf_atlas/` when it ceased to be tissue-specific. Consumers import via

```python
sys.path.insert(0, '/mnt/home/digan/work/tf_atlas/script')
from atlas_api import TFAtlas
```

and depend on a frozen `RELEASE_v<N>.<M>/` bundle inside the tool repo so
consumers can pin a known-good snapshot independent of `main`. Layout:

```
~/work/<toolname>/
├── README.md
├── docs/RELEASE_v<N>_plan.md
├── script/
│   ├── atlas_api.py        # public entry point
│   ├── _utils.py           # shared helpers (see §11)
│   ├── pipeline/           # batch build steps
│   ├── orchestrate/        # wiring across phases
│   ├── api/                # F1/F2/F3-style query interfaces
│   ├── diagnostics/        # null-perm tests, regression suites
│   └── legacy/             # frozen old versions
├── data/atlas_artifacts/RELEASE_v<N>.<M>/   # frozen snapshot
└── tests / regression suite
```

A `RELEASE_v<N>.<M>/` bundle is **frozen and self-describing**: alongside the
data it carries its own `MANIFEST.tsv` (files + shas), `METHODS.md`,
`CHANGELOG.md`, and `NEGATIVE_RESULTS.md`, so it can be audited without the build
tree (tf_atlas's is the exemplar). **Consumers must pin to the bundle dir** and
record the tool's commit SHA in their `dependencies.tsv` — not float on live
`main` with only a soft version string, or the "known-good snapshot independent
of `main`" guarantee is lost.

Don't graduate prematurely. The bar is: ≥2 downstream consumers, an
internal versioning convention (§11) already needed, and a release-bundle
discipline mature enough to commit to.

---

## §6 — Joint analyses

When an analysis depends heavily on data from ≥2 projects, it gets its
own home: `seq/_joint/<name>/`. The leading `_` sorts joint dirs apart
from per-project dirs in `ls`.

**Naming — recurring analysis families share a prefix.** Lead with the
analysis subject (e.g. `cleavage_sites_*`, `cobinding_*`,
`motif_density_*`), then the dataset combo or biological focus
(`_ERa_OGG1_KD_combined`, `_MCF7_ER_p65`, etc.). Why:

- Related joints cluster alphabetically — `ls seq/_joint/cleavage_sites_*`
  shows the whole family.
- Greppable across `sources.tsv` files when asking "what other joints
  consume project X?"
- Triggers the natural promotion path: when ≥2 joints in a family share
  scripts, those scripts belong in `scripts/pipeline/tools/<family>/`
  (see §5 topic subfolders).

**One convention covers all joints**, regardless of whether sources are
same-assay or cross-assay. (No separate `_integrated/` directory.) The
README documents what assays are involved.

**Setup:**
1. `mkdir -p seq/_joint/<name>/{script/local,inputs,figures,data,scratch}`
2. `git init` in the new dir.
3. Drop in the standard project `.gitignore` (§3).
4. Author `sources.tsv` (§4) listing source projects + their current SHAs.
5. Populate `inputs/` with symlinks into source projects' outputs:
   `ln -s ../../<assay>/<source-project>/peaks/macs3/<file>.bed inputs/<role>_peaks.bed`
6. Author `README.md` (research question, what's inside).
7. Move analysis scripts into `script/local/`.
8. First commit, push to GitHub.

**When sources update:** bump SHAs in `sources.tsv`, decide whether to
re-run analysis, commit. (No automation today; manual is fine for now.)

**What the newest joints actually do (Jul–Sep 2026).** Analyses live under
`analysis/<topic>_v<N>/` (§11 layout, numbered steps, `PREREG.md` where
pre-registered) rather than in `script/local/`; `dependencies.tsv` pins tool
repos; `inputs/` may be ignored with a README manifest instead of committed
symlinks; `sources.tsv` is present only when `seq/` projects feed in (a joint
over public external data alone has none); repo-level `PLAN.md`,
`DEVIATIONS.md` and `BACKLOG.md` are common. Treat the 8 steps above as the
minimum and the §11 layout as the shape for anything beyond a few scripts.

---

## §experiments — Wet-lab experiments derived from a project

`analysis/` holds **in-silico re-analysis of a project's deposited data**.
When a finding motivates a **wet-lab experiment** (qPCR validation, knockdown,
luciferase, etc.), it generates *new* experimental data and belongs in a
sibling **`experiments/<name>/`** dir, not in `analysis/`. Keeping the two
apart preserves the meaning of `analysis/` (dry, regenerable from the deposit)
vs. `experiments/` (wet, new primary data).

**Layout:**

```
seq/<assay>/<project>/experiments/<name>/
├── README.md      # hypothesis, design, data provenance (which analysis/ dirs it derives from), caveats, status
├── panel.tsv      # tracked: gene/primer panel, protocol params, or design table
├── primers.tsv    # tracked: primer sequences (when designed)
├── results/       # tracked: small results tables, summary stats
├── figures/       # tracked: bench figures are primary records (the §11 untrack rule is for analyses only)
├── data/, raw/    # IGNORED (§3) — qPCR exports, instrument files, images
```

**Conventions:**
- It lives **inside** the project whose analysis motivated it — provenance
  stays local (the README points at the `analysis/<name>/` tables it derives
  from via `../../analysis/...`).
- Same name-with-version discipline as analyses (`<topic>_v1`, `_v2`).
- Tracked: README, design/panel/primer/results text tables. Ignored: raw
  instrument data and heavy outputs (`experiments/**/{data,raw,logs}/` — §3).
- **Graduation:** if the wet-lab line grows its own sequencing (RNA-seq,
  CUT&RUN, etc.), it graduates to its own `seq/<assay>/<project>/`. A single
  qPCR/validation experiment does not — it stays a project-local experiment.

**Two homes, by provenance.** The above is for an experiment that derives from a
project's deposit — it lives *inside* that project. An experiment with **no**
sequencing deposit behind it (a standalone bench assay) instead goes in the
top-level **`~/work/experiments/`** repo as a dated sibling dir
(`<YYMMDD>_<slug>_v<N>/`), with shared qPCR helpers factored into
`experiments/_lib/` on their 2nd use. Routing test: "does this derive from a
deposit?" — yes → project-local; no → the top-level repo.

First instance (project-local): a `seq/<assay>/<project>/experiments/<name>_v1/`
qPCR validation panel derived from that project's `analysis/` finding.

**Top-level repo layout (`~/work/experiments/`).** `experiments/README.md` is
the index of every experiment and owns the file-level layout; the rules are
here. Two shapes coexist, and one run may carry both. An *analysis experiment*
(qPCR) commits its reports (`README.md`, `REPORT.md`, `QC_REPORT.md` /
`VALIDATION_REPORT.md`), its `panel.tsv` / `primers.tsv`, numbered `script/`
steps behind a `run_all.sh` (from the second qPCR experiment on; the first
predates it) and `figures/`. A *bench record* (packaging, pull-down, nuclei
prep, a validation run) commits `README.md` + `PROTOCOL.md` (rendered to PDF
with `md2pdf.sh` since 2026-08-20), `samples.tsv` and `results/`. Raw
instrument exports and regenerable intermediates are ignored — the list is
`experiments/.gitignore`, one pattern per line (§3). Design-only experiments
may add `plasmids/` (SnapGene maps) and `reviews/` (independent review notes).
Figures in qPCR and gel analyses follow the on-screen standard in `experiments/_lib/README.md`
(§ Figure standard), with the mechanics in `_lib/qpcr/style.py` and `_lib/gel/`.

Shared code lives in `_lib/`: `qpcr/` must not know any experiment's arms,
treatments or sample-name grammar; `md2pdf.sh` + `print.{css,html}` render
Markdown to print-ready PDF (pandoc from `bio` → WeasyPrint from `mdpdf`). A
collaborator's table never enters this repo, even though it is private — keep
the authoritative copy in its own repo and ignore the file here.

**One run, several readouts — hub and spokes.** A bench run often produces more
than one readout, and they do not share a home: sequencing graduates to
`seq/<assay>/<project>/` while a qPCR or flow readout has nowhere else to go. Do
**not** nest the second readout inside the first folder, and do not rename the
run folder to chase whichever readout is currently largest. Keep the run's own
dated dir as the **bench record** — protocol, samples, cell/treatment history —
and give each readout the home that fits it, cross-referenced in prose from the
run README. `~/work/experiments/` is organised by **dated bench events**, so a
readout run weeks after the harvest is its own dated sibling, named for the date
that readout was generated.

Shape: `experiments/<YYMMDD>_<run>_v<N>/` is the run record and points at
`experiments/<YYMMDD>_<run>_qpcr_v<N>/` (dated by its own plate run, typically
weeks later) and at `seq/<assay>/<project>/` once the sequencing returns. Each
readout README points back at the run record, so the run is reachable from any
spoke.

---

## §trackhub — UCSC track hubs

When you need to *look at* bigWigs in the genome browser — for yourself, a
collaborator, or a figure — the hub text that wires them into UCSC is a tracked
artifact. It lives in the top-level **`~/work/trackhub/`** repo, a category dir
(peer to `experiments/`, `reagents/`), **not** a `seq/_joint/`. A hub isn't an
analysis of a deposit and isn't cross-project *code* — it's a viewing surface,
often over data the lab didn't generate (a collaborator's read-only bigWigs).

**Flat tree, genome-prefixed hub subdirs.** One self-contained subdir per hub, its
name leading with the genome so `ls` clusters by assembly; project/thrust is a
`REGISTRY.tsv` column, never a folder.

```
~/work/trackhub/                    # GIT REPO — keep PRIVATE (READMEs/REGISTRY/sources name internal analyses)
├── README.md  REGISTRY.tsv         # runbook; multi-axis index of every hub
├── bin/{build_hub.sh,upload_hub.sh,hubtools}   # shared machinery (hubtools vendored, pure-python)
├── ref/<genome>.chrom.sizes
└── <genome>_<subject>/             # a hub, e.g. hg38_<subject>/
    ├── README.md  sources.tsv  tracks.tsv        # provenance + source->TRUE-label build map
    ├── hub/hub.txt                 # tracked (KB): single useOneFile composite hub
    ├── inputs/                     # symlinks to source bigWigs (gitignored; never copied)
    └── upload_stage/               # hub.txt + bigWig symlinks ONLY (gitignored; clean upload set)
```

**Never copy the bigWigs** — symlink them and upload from the source in place (the
1–2 GB never lands in the repo). **Hand-author `hub/hub.txt`** (a plain composite +
per-subtrack `priority`/`color`); do not rely on `hubtools make` for a hub of record
— it derives labels/grouping from filenames, which can be mislabeled. Any
source->TRUE-condition correction lives once in `tracks.tsv`.

**hubSpace + hygiene.** Hubs upload to UCSC hubSpace (`hubtools up`, needs
`~/.hubtools.conf` with **UNQUOTED** `apiKey` + `tusUrl=https://hubspace.soe.ucsc.edu/files`
— the default `gi.ucsc.edu` fails TLS on linux01, and quoted values break parseConf).
`upload_hub.sh` is **allow-list** (only the hub's bigWigs + `hub.txt`), so
READMEs/notes never ride along. Uploaded `hub.txt` labels stay **descriptive-only**
(no thrust IDs/hypotheses — the share link is unlisted, not access-controlled). No
upload without Steven's sign-off; the API key is his secret, kept in `$HOME`.

**Gitignore + graduation.** bigWigs ignored (incl. `*.bigWig` capital-W casing on its
own line per §3); `**/inputs/*` + `!**/inputs/README.md`; `upload_stage/`, `*.conf`.
The `bin/` scripts are config-at-top with the hub dir as arg → graduate to
`scripts/pipeline/tools/trackhub/` on the 2nd hub that reuses them (§5).
The second hub (Jul 2026) added hub-local `bin/`
(`make_universe_bb.py`), `derived/` (built bigBeds) and vendored
`bedToBigBed` / `hubCheck` via `bin/fetch_ucsc_tools.sh`, so that trigger has
fired: the shared `bin/` scripts are due to move.

---

## §7 — PWM motif analysis usage

`PWM motif analysis/` is an independent git repo
(github.com/StevenVGan/PWM-motif-analysis). It is *not* a sequencing
project and does not consume the standard pipelines. Several seq projects
consume its outputs or scripts.

**To use PWM in a seq project:** add a `dependencies.tsv` row (§4) recording the
PWM commit SHA you built against; update it when you re-pull. `dependencies.tsv`
is in fact the general ledger for *any* cross-project or external-repo
consumption (§4), not just PWM — one row per consumed artifact, `git_sha` filled.

**If a PWM utility matures into a generally-useful seq tool:** promote it
into `scripts/pipeline/tools/` per §5. Commit message:
`promote <name> from PWM motif analysis @ <sha>`.

---

## §8 — Conda envs

The envs the shared pipelines and tools depend on are tracked in
`scripts/env/`; the full rules (three yml kinds, rebuild routes, pip on glibc 2.23) are in
`scripts/env/README.md`. `bio` is the workhorse for the bulk pipelines and
`tools/`; the others each serve one line of work:

| env | serves | yml kind |
|---|---|---|
| `bio` | cnr / csrna / pro / atac pipelines, HOMER, MACS3, deepTools, `tools/` | export |
| `rna` | bulk RNA-seq (STAR, subread, trim-galore) — `seq/rna/` | export |
| `sc` | scanpy / SnapATAC2 single-cell (§12); also the `experiments/` qPCR parse/QC/stats/figure steps (primer validation there runs in `primer`) | spec |
| `meth` | snmC methylome (`seq/methylome/`) | spec |
| `emseq` | EM-seq / WGBS upstream: fastp, bwa-meth, MethylDackel, samtools (`seq/methylome/` EM-seq projects; project-local steps until promotion) | spec |
| `primer` | `reagents/` toolkit + primer design | export |
| `pwm2`, `pwm2-pb` | PWM motif analysis | export |
| `vienna` | ViennaRNA folding | export (`--no-builds`) |
| `globus` | globus-cli behind `tools/prep/download_igm_fastq_globus.sh` (IGM deliveries) | export (`--no-builds`) |
| `contam` | contamination screens: Kraken2 + Bracken (PlusPF-16 DB in `~/work/ref/kraken2/`), BLAST, minimap2, seqkit; used by `seq/cnr/CnR_261006_…/analysis/contam_extensive_v1` | export (`--no-builds`) |

Analysis-local envs are not tracked here: `mdpdf` (WeasyPrint behind
`experiments/_lib/md2pdf.sh`), `erenh_ml` / `ml` / `idr` (joint-analysis
envs) and `footprint` have no yml anywhere; `idrlab` is tracked in
`IDR_analysis/env/`. `ml` and `footprint` already have more than one consumer
and are the first to add; track an env here (or in its owning repo) before a
second place relies on it.

**Spec vs export — tell them apart before touching the file.** An *export*
(`conda env export`: every dependency pinned `name=version=build`) is
re-exported after any install. A *spec* (hand-written, grouped, commented,
loosely pinned) is hand-edited — **a `conda env export` over a spec destroys
it.** Either way, snapshot `lock/<env>.YYYY-MM-DD.yml` (always a full export)
before a major upgrade and commit both files together. Locks are append-only,
never edited or re-dated: per-project `references.tsv` rows pin them (the
cnr-family `5_qc.sh` records path + size + mtime with `-` in the sha256 column;
the RNA-seq `5_qc.sh` records a real sha256), so re-dating or regenerating one
breaks a committed reproducibility pin.
`scripts/setup/check_env_drift.sh` flags an env whose `conda-meta/` is newer
than its yml, plus pip packages missing from an export or unable to import.

**linux01 is glibc 2.23.** Prefer `mamba install -c conda-forge`; pip only for
pure-python packages, and import-test in a fresh process right after
(`$HOME/miniforge3/envs/<env>/bin/python -c "import <pkg>"`). A wheel that
installs but cannot import is not harmless — it can leave `ld.so` half-loaded
and segfault unrelated calls minutes later. Never use
`CONDA_OVERRIDE_GLIBC=2.28` to push a single package into an existing env (it
silences only the solver; `ld.so` still enforces the symbol at runtime) —
whole-env creates from a spec have needed it on this box (`sc`, `mdpdf`), so
import-test every compiled package afterwards. Upgrade MultiQC through
bioconda, never pip.

**Pipelines never `conda activate`.** `0_config.sh` prepends the env's `bin/`
to `PATH` (`CONDA_BIO_ENV` for the bulk pipelines, `CONDA_RNA_ENV` for
RNA-seq; `tools/prep/download_igm_fastq_globus.sh` does the same with `CONDA_GLOBUS_ENV`); set the variable to `""` to skip, or point it at another env root.

---

## §9 — Reference data (`ref/`)

`~/work/ref/` holds genomes, bowtie2 indexes, blacklists, ER enhancer
BEDs, etc. Too big to track in git. Symlinked / shared via filesystem.

Per-project `references.tsv` (§4, auto-emitted by `5_qc.sh`) records the
*paths*, *sizes*, *mtimes*, and (for small files) *sha256* of the
references that were active when the pipeline ran. This is the drift
detector: if a blacklist file gets replaced silently, the next
`references.tsv` regeneration will show a different sha256 / mtime.

**Bowtie2 index path convention:** `${REF_ROOT}/align/bowtie2/<genome>_noalt/<genome>`,
where `REF_ROOT` defaults to the NAS (`/mnt/share/archive/bkup/ref`) and is overridable
per node — export `REF_ROOT=$HOME/work/ref` on a box with no NAS. Genome FASTAs /
chrom.sizes live under `${REF_ROOT}/genome/<genome>/`.

---

## §10 — Logs

Pipeline logs go to `<project>/logs/<step>_<timestamp>.log` via `log_start`
in `0_config.sh`. The `logs/` dir is always gitignored.

**Auto-prune:** `log_start` keeps the **3 most recent** logs per step
(`LOG_KEEP_N=3`, override per-invocation if needed). Older logs auto-delete.
Tight cap because pipeline reruns are common during debugging.

**Exempt from auto-prune:** anything under `<project>/logs/keep/`. Move a
log there manually if you want to preserve it (failed-run diagnosis,
benchmark, etc.). Auto-prune does not touch `logs/keep/`.

**Exploration vs. canonical runs:** `<project>/scratch/` is gitignored and
*not* subject to log auto-prune. Send exploratory commands' stdout/stderr
there so the 3-most-recent cap on `logs/` only counts canonical pipeline
runs.

---

## §setup — Setting up a new sequencing project

**Preferred — one command:**

```bash
scripts/setup/new_project.sh <pipeline> <project_name>   # pipeline = cnr | csrna | pro | atac
#   --dest <subdir>   place under seq/<subdir>/  (default = pipeline; e.g. --dest cnt or --dest chip)
#   --genome hg19 --se --owner <name> --upstream <accession>
```

It stamps the full skeleton — the dir tree, the pipeline scripts (flat in
`script/`, git-ignored copies), the one-per-line `.gitignore`, the header
template TSVs, a token-filled `README.md`, and a `link_fastq.sh` that `exec`s
the shared prep script — then `git init` + stages (it does **not** commit).
`BASE` auto-derives from the project root, so `0_config.sh` needs no edit;
non-default `GENOME`/`SE` are baked in by the flags.

Then supply the biology the scaffolder can't:
1. `link_sample.tsv` — raw prefix → sample name; set `RAW_DIR` in `script/link_fastq.sh`.
2. `samples.tsv` — one row per sample (§4).
3. `peakcall_groups.tsv` — IP/control pairings + `TF`/`Histone` (§4).
4. `README.md` — fill "What this project is" + any remaining header TODOs.
5. `cd script && ./link_fastq.sh && ./run_all.sh` — `references.tsv` auto-emits from `5_qc.sh`.
6. Review (`git status`), commit, add remote (`gh repo create`), push.

**Assays without a `scripts/pipeline/` dir.** `cnt` and `chip` reuse `cnr`
(`--dest cnt`). Bulk RNA-seq has no pipeline dir yet: the reference
implementation is the one `seq/rna/` project with a full `script/`
(`ls seq/rna/*/script/2_star.sh`):
`0_config.sh`, `1_trim_qc.sh`, `2_star.sh`, `3_counts.sh`, `4_track.sh`,
`5_qc.sh` (`rna` env; `RUN_STAR` / `RUN_COUNTS` / `RUN_TRACK` toggles). The
next project that needs the STAR steps promotes them to `scripts/pipeline/rna/`
(§5) and adds `rna` to `new_project.sh`'s pipeline list in the same commit —
do not hand-copy them a second time. `endseq`, `lrrna` and `methylome` projects
re-analyse released tables. Build the tree by hand: README + `samples.tsv`
from `scripts/pipeline/templates/`, hand-authored `references.tsv`,
`sources.tsv` and `dependencies.tsv` (with an `<env>_env_lock` row), the
`.gitignore` of the newest analysis-only project (no analysis-only template
exists yet — the bulk one ignores what these projects track), the download /
manifest / QC steps plus `00_config.sh` in `script/local/`, and the analyses
under `analysis/` (§11). `seq/lrrna/` is the reference instance;
`seq/methylome/` (Jun 2026) still lacks `references.tsv`, `sources.tsv` and
`dependencies.tsv`; `endseq` predates the rule and keeps a root-level
`get_data.sh` with no `script/`.

---

## §11 — Per-project deep analyses (`analysis/<name>/`)

Per-project `analysis/<name>/` dirs hold *in-silico re-analyses of the
deposit* (vs `experiments/<name>/` which is wet-lab; §experiments). When
an analysis grows beyond a handful of scripts, it follows the same
config-driven + numbered-step discipline as the bash pipeline — but in
Python, not bash.

### Versioning

When an analysis approach changes materially (different feature set,
different statistical model, different label space), **bump the version
and keep the old one**:

```
analysis/
├── clustering_v3/            # canonical
├── clustering_v4/            # generalization test (kept; weaker but informative)
├── clustering_v5/            # ML feature ranking (kept; complementary)
├── clustering_v3.3_cohortB/  # cohort split of v3.3
└── de_analysis_v3/           # supersedes v2 (see README)
```

- `<topic>_vN` for major versions — a **new feature set, statistical model,
  label space, or input cohort** (the result could legitimately differ).
  `<topic>_vN_M` (`v3_5`, `v1.1_pooled`) for incremental tweaks that leave the
  method identity intact (a threshold, a seed, a plotting change).
- Suffix sub-variants with a context tag: `clustering_v3.3_cohortB/`
  vs `clustering_v3.3/` (cohort split), not `_v3.3a/_v3.3b/`.
- **Never delete a superseded version** without first folding a `REPORT.md`
  summary into the parent project's `CHANGELOG.md` or `docs/`. Old
  versions document the paths that didn't work.
- When v2 supersedes v1, add `**Supersedes:** [v1](../<topic>_v1/)` at
  the top of v2's README, and `**Superseded by:** [v2](../<topic>_v2/)`
  at the top of v1's README — visible without clicking through.
- **Retire, don't delete.** Move a superseded version into `analysis/_archive/`
  (the leading `_` sorts it aside, like `seq/_joint/`) and add a row to
  `analysis/_archive/ARCHIVE.md` naming the dir, what replaced it, and one line
  on why. Keeps the live `analysis/` listing readable while preserving the
  dead-end for the record; the `ARCHIVE.md` row also substitutes for a
  `Superseded by:` pointer when the retired dir has no README.
- **Untrack a superseded version's figures** (Steven, 2026-11-05). Figures are tracked while an analysis is
  current. When it is superseded, `git rm -r --cached analysis/<topic>_v<N>/figures` and add
  `analysis/<topic>_v<N>/figures/` to `.gitignore`; once it is retired to `analysis/_archive/`, the template's
  `analysis/_archive/**/figures/` line covers it (still `git rm --cached` first: ignoring never untracks).
  The files stay on disk, and in history; record the last commit that holds them (the parent of the
  untracking commit) in the `Superseded by:` line or the `ARCHIVE.md` row. When an in-place version later
  moves to `_archive/`, delete its own ignore line. This stops a repo growing with re-renders of dead versions; it does not shrink it.
  Purging them from history (`git filter-repo`, force-push) is a separate call, for a repo nearing GitHub's
  1 GB guideline. Commit milestone renders of a current analysis, not every re-run; large per-item batches
  (one plot per gene or site) are ignored case by case, by a line below the template's `!analysis/**/figures/**/`
  line (a later line wins).

### Doc set inside `analysis/<name>/`

| File | When to use |
|---|---|
| `README.md` | Always. Headline result, status, pipeline summary, supersedes pointer. |
| `PLAN.md` | When the analysis spans ≥5 steps or multiple sessions. Living design doc. |
| `RESUME.md` | When handing off mid-state (own future-self after a break, or a subagent). |
| `REPORT.md` | Long-form writeup of the final result. May graduate to parent project's `docs/`. |
| `CHANGELOG.md` | Append-only history of version bumps and what changed. |
| `BACKLOG.md` | Open follow-ups that aren't urgent enough to block. |

Only `README.md` is required. Add the others when they earn their keep.
Templates in §4.

### Script layout

```
analysis/<topic>_v<N>/
├── script/
│   ├── 00_config.sh           # paths, env vars, producer toggles (mirrors 0_config.sh idiom)
│   ├── 01_<name>.py           # numbered steps, executable directly
│   ├── 02_<name>.py
│   ├── ...
│   ├── _utils.py              # shared helpers — underscore prefix, never numbered
│   ├── _figure_style.py
│   ├── _profile_plot.py
│   └── run_all.sh             # drives the numbered steps
├── data/                      # ignored — intermediate matrices, h5ads
├── processed/                 # tracked: small text outputs (TSVs, signatures, BEDs)
├── figures/                   # tracked: every figure, PDF + PNG; untracked once superseded (below)
├── qc/                        # tracked: QC tables for the analysis
└── logs/                      # ignored
```

- Numbered steps are **Python by default** for `analysis/` work (vs
  bash for the bulk-seq pipeline), but `00_config.sh` stays bash so it
  can be `source`d by `run_all.sh` and inherited as env vars by step
  scripts.
- `_underscore.py` files are local helpers — never numbered, never executed
  standalone. Promotion has **two tiers**: a helper imported by ≥2 sibling
  analyses **within one project** lifts to the project's `script/local/`
  (shared project-wide but still deposit-specific — e.g. Reed's `_resources.py` /
  `_donor_qc.py` / `_marker_library.py`); only a helper genuinely general
  **across projects** graduates to `scripts/pipeline/tools/<topic>/` (§5).

### Standard Python prelude (numbered steps)

```python
"""NN_<name>.py — <one-line purpose>."""
from __future__ import annotations
import os, sys
from pathlib import Path

PROJ_ROOT = Path(os.environ.get("PROJ_ROOT",
                                 Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(PROJ_ROOT / "script"))
from _utils import ...  # noqa: E402
```

`PROJ_ROOT` env override lets a step be run from anywhere (cron, subagent
worktree, parent driver script) without breaking imports.

### Producer / consumer artifact handoff

When `analysis/A/` produces a table that `analysis/B/` and `analysis/C/`
consume, route through an **env var pinned in B's and C's `00_config.sh`**,
not a hardcoded path:

```bash
# analysis/tf_programs_v2/script/00_config.sh
export FOOTPRINT_TSV="${FOOTPRINT_TSV:-$PROJ_ROOT/../footprint_v2/processed/footprints.tsv}"
```

Lets the consumer flip between producer versions (`footprint/`
vs `_v2/`) by setting `FOOTPRINT_TSV=...` at invocation, without
rewriting paths inside the numbered steps. Pattern in use:
`FOOTPRINT_TSV`, `SKIP_ACTIVE_TF_FILTER`, `PROJ_ROOT`.

### Report and reproducibility hygiene

Each rule below was added after it produced a wrong number in a shipped
report. The first five are structural requirements of every analysis. The
reference form, in use across `seq/` analyses since 2026-09:
`processed/numbers_of_record.tsv` (key, value, source — value already the
exact string the report shows), a `NN_report_gate.py` as the **last** step in
`run_all.sh`, and `REPORT.md` markers `<!-- num:KEY -->VALUE<!-- /num -->`
that the gate checks (exit 1 on any mismatch) and `--fill` rewrites while
drafting. Pre-registered analyses fix hypotheses and endpoints in a
`PREREG.md` before the run and log changes as numbered amendments; generator
corrections go in `DEVIATIONS.md`.

- **Every number in prose has a producer.** Emit a generated *numbers-of-record*
  table — one row per quantity the report may cite, computed from `processed/` —
  and a gate step, run **last** after every producer, that searches the prose
  for each quantity's textual form and fails on disagreement (silence is fine;
  disagreement is not). Hand-patching a report after a re-run is the operation
  that causes drift, not the fix for it.
- **A generated report with typed digits is worse than a hand-written one.** In
  a generator, every number in a sentence, figure caption or axis annotation is
  an f-string over the same variable the table used. A digit typed into a
  generated file is the bug — nobody re-checks a file whose header says it
  regenerates.
- **Reuse gates on freshness, not existence.** `if [ -s "$out" ]` reuses a
  stale derivative whenever its inputs were regenerated. Compare the output's
  mtime against every input, or delete everything downstream of the step being
  re-run. Consistency gates that only compare outputs to each other will pass.
- **Variant runs suffix every write path.** When `NAME_SUFFIX=_x ./run_all.sh`
  is supported, grep every writer *and* every reader for the suffix; suffixing
  figures but not TSVs lets a variant silently overwrite the default results.
  Default `NAME_SUFFIX=""` keeps historic paths intact.
- **Figures are deterministic or they are not reproducible.** Pass `iter_lim` to
  adjustText (its default is a wall-clock budget, so label positions depend on
  machine load); sort sets before iterating; seed sampling on item identity
  (e.g. an md5 of the row key), not on row index. Check by re-running several
  times under load and diffing checksums.

### Analysis pitfalls (each learned once)

- **Join on the identity key.** Per-site values join on (transcript, position)
  or (chrom, pos, strand) — never on gene or transcript name, which is a
  grouping; `drop_duplicates` on it picks a silent winner for every site.
- **Synthetic controls own their identity.** A shuffled or simulated control
  stored under its source row's key is rebuilt as a copy of the source by any
  step that regenerates from the key — and then looks like a clean null. Give it
  its own key and check, at least once, that it differs from its source on
  the analysed statistic before using it.
- **Do not condition controls on an outcome.** Compute criterion rates over the
  whole set (`% of all windows meeting A and B`); subsetting cases and controls
  to a property that differs between them keeps only the atypical controls and
  can flip a sign.
- **Match the test to the data's shape.** Signed-rank on ranks of a mostly-zero
  metric is zero-bounded and right-skewed and rejects far above nominal; build
  the exact exchangeability null instead (pool item + controls, leave-one-out
  ranks, draw uniformly).
- **Enumerate a vocabulary before writing tier tests over it.**
  `grep -o 'tag "[^"]*"' file.gtf | sort | uniq -c` first; match tag families by
  prefix (`startswith`), not exact membership, and expect the vocabulary to
  change between annotation releases.

---

## §12 — Single-cell / multiome conventions

`seq/multiome/`, `seq/scrna/`, `seq/atac/` (when it's single-cell) use a
different toolchain from the bulk-seq pipelines and need extra discipline
to stay stable on NFS.

### Env

Use the **`sc`** env, not `bio`. `sc` has scanpy, anndata, SnapATAC2,
scrublet, scvi-tools, pyDESeq2, harmonypy; `bio` does not. `sc.yml` is a hand-edited
spec (§8): never `conda env export` over it; snapshots go in
`scripts/env/lock/sc.<date>.yml`.

### h5ad / NFS rules

`~/work/` is NFS, and HDF5 file locking on NFS is unreliable:

- Always `export HDF5_USE_FILE_LOCKING=FALSE` before any anndata I/O.
- Stage h5ad > 1 GB to local `/tmp` for writing, then `mv` back.
- **Never write the same NFS h5ad from two processes** — silent
  corruption. Check for orphan subagents before re-running a write step.
- SnapATAC2 per-donor reads: open with `backed='r'` (string, not bool);
  CSR row-slice is ~150× faster than column-slice; barcodes are plain
  (no donor prefix).

### Naming discipline

- Cell-state / subtype labels must not collide with established vocabulary from a
  **different** concept (e.g. immune-cell polarization terms); a collision
  misleads readers. Pick project-specific names that don't overload standard terms.
- Each project's README defines its canonical label space; downstream analyses
  **read** those labels, never re-fit them. The specific per-cohort label
  conventions live with the project (and in the private lab notes), not here.

### Statistical defaults

- **No per-cell Mann-Whitney p-values for inference.** Cells are
  pseudoreplicates of donors; per-cell tests p-hack via N inflation
  (10k cells from 40 donors are not 10k independent observations). Use
  **donor-stratified bootstrap CI on a per-donor summary** (mean log1p
  expression, fraction expressing, AUCell median) instead. Generalizes
  to any pseudoreplicated data, but in practice this is where it bites.
- **Cell-weighted primary, donor-weighted sanity.** Report the
  cell-weighted statistic as the primary result; show the donor-weighted
  version alongside as a sanity check. Discrepancy = composition
  confound; investigate before publishing.
- **Dotplots default to absolute scale.** `sc.pl.dotplot(standard_scale=None, cmap="Reds")`.
  `standard_scale="var"` column-z-scores; broadly-expressed markers
  look "hollow" because 1.1× differences get stretched to full-range contrast.

### Parallel compute (joblib / sklearn / pyDESeq2)

BLAS thread caps set after `import numpy` are no-ops. Two rules:

- Export `OMP_NUM_THREADS` / `OPENBLAS_NUM_THREADS` / `MKL_NUM_THREADS`
  in the shell *before* launching the Python step (or set them at the
  very top of the script, before any scientific imports).
- Inside joblib workers, use `threadpoolctl.threadpool_limits(N)`
  explicitly — worker processes inherit a fresh BLAS that ignores the
  parent's env vars.

`pyDESeq2 n_cpus=4` whenever ≥2 chains run in parallel (combined with the
16-core system cap; §13).

---

## §13 — System compute cap and long-running jobs

linux01 has **16 CPU cores**. Cap *total* concurrent CPU usage across all
parallel jobs (pyDESeq2 `n_cpus`, joblib `n_jobs`, BLAS thread pools,
parallel chains, subagents doing heavy work) at 16. Monitor with
`uptime`; kill stale long-running jobs proactively when load goes above
nominal.

**Detach anything that may outlive the session.** Harness-tracked background
tasks die with the session that started them (a pipeline was killed mid-step this
way on 2026-09-12). For long runs:

```bash
cd seq/<assay>/<project>/script            # logs/ lives at the project root
LOCK=../logs/run_all.lock                  # partial run: insert RUN_*=… after env
setsid nohup flock -n "$LOCK" env bash ./run_all.sh \
  > ../logs/run_all.nohup 2>&1 < /dev/null &
flock -n "$LOCK" true || echo "job is up"      # lock held ⇒ running
```

Poll the lock from a *separate* waiter (`until flock -n "$LOCK" true; do sleep
60; done`) purely for the completion notice; the waiter may die with the
session, the job will not. The lock also blocks a duplicate launch from another
session. On resume, check outputs before trusting them — `samtools quickcheck`,
index newer than BAM, the aligner log's final summary line present — and delete
any partial bigWig: the cnr steps skip outputs that merely exist (see §11
"Reuse gates on freshness").

Node-specific shell gotchas (the grep implementation, symlink redirects) live
in the node's `CLAUDE.md`, not here.
