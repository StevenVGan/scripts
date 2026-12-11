# bootstrap.md — stand up a new analysis node

Self-contained runbook for the new box. Assumes internet + a shell. Companion to
the private `work_brain/PROVISION.md` (fuller rationale + Phase 2 references + §5 sync).

## 1. Base tooling
1. **miniforge** at `$HOME/miniforge3` (default location — keeps
   `CONDA_BIO_ENV=${HOME}/miniforge3/envs/bio` valid). Install `mamba`.
2. **gh** — install fresh (do NOT copy the primary box's binary; it's
   glibc-2.23-linked). Then:
   ```bash
   gh auth login --hostname github.com --git-protocol https   # account StevenVGan
   gh auth setup-git            # points git's credential helper at the new gh
   gh config set git_protocol https
   git config --global user.name 'Steven Gan'
   git config --global user.email you@example.edu       # your institutional address
   ```

## 2. Clone the spine
```bash
# copy clone_all.sh over (or clone scripts first, then use scripts/setup/clone_all.sh)
WORK=$HOME/work bash clone_all.sh            # scripts/ (public) + work_brain/ (private brain)
#   add --all / --tf-atlas / --pwm / --idr to also clone the standalone tool repos
```

## 3. Rebuild envs (bio + sc)
```bash
mamba env create -f $HOME/work/scripts/env/bio.yml
mamba env create -f $HOME/work/scripts/env/sc.yml
```
Fresh solve, NOT conda-pack. On a newer-glibc box you should NOT need
`CONDA_OVERRIDE_GLIBC`. If a full-pin solve fails, retry with `--no-builds`, then
re-freeze. Watch `ucsc-liftover` / `bismark` (historic zlib pin conflicts).

On a box where your files belong to a group shared with other accounts, run
`chmod -R g-w $HOME/miniforge3` after every env create, install or update: conda keeps
each package's file modes and ignores your umask, so group members could otherwise
overwrite programs in your envs. `setup/node_check.sh` reports any that remain.

## 3b. IGM deliveries via Globus (optional, if this node will pull sequencing runs)
`mamba env create -f $HOME/work/scripts/env/globus.yml`, then the one-time steps in
`pipeline/tools/prep/README.md` → "IGM via Globus" (login, Globus Connect Personal under `$HOME`,
endpoint registration, `start_gcp.sh`). Each node is its own endpoint; nothing is shared between nodes.
`download_igm_fastq_globus.sh` starts the endpoint itself, so it need not run between deliveries.

## 3c. Raw-data mirror from Drive (optional, backup node)
Needs an rclone remote `gdrive_ro:` (`drive.readonly` scope), the `_gdrive_backup` registry cloned to
`~/work/_gdrive_backup`, and an existing `~/work/raw_seq/` (mode 700; may be a symlink to a bigger local
disk). `setup/mirror_from_drive.sh` copies every run of `gdrive_ro:raw_seq` (newest first) into it and
verifies each file against the registry md5; it stops while the disk has under 1000 GB free
(`MIN_FREE_GB`). A run downloaded here from IGM gets its off-site copy with
`setup/push_run_to_drive.sh <RUN_ID>` (remote `gdrive_up:`, `drive.file` scope). Override the remotes with
`REMOTE=<name>:<path>`; each script's header lists its other overrides.

## 4. Drop in the carry-bundle (durable Claude brain + config)
```bash
CARRY=$HOME/work/work_brain                                    # the private brain repo (cloned above)
MEMDIR=$HOME/.claude/projects/$(printf '%s' "$HOME/work" | sed 's#/#-#g')/memory
mkdir -p "$MEMDIR"; cp "$CARRY"/memory/*.md "$MEMDIR"/          # 29 durable memories + MEMORY.md
mkdir -p $HOME/work/.claude; cp "$CARRY"/settings.local.json $HOME/work/.claude/
cp "$CARRY"/CLAUDE.md.template $HOME/work/CLAUDE.md            # then edit: fill <WORK_ROOT>/<REF_ROOT>/<N>, drop the .template line
```
Consider writing 1–2 explicit `user`-type memories (there are none yet).

## 5. Verify
```bash
gh auth status                                   # logged in to StevenVGan over https
git -C $HOME/work/scripts ls-remote origin >/dev/null && echo "git auth OK"
$HOME/work/scripts/setup/new_project.sh --help   # scaffolder present
$HOME/work/scripts/setup/node_check.sh           # envs, refs, gh, rclone, free space, group-writable files
# ref-free smoke test: peak_ops.sh on two BEDs with --genome-sizes supplied
```

## 6. First project
```bash
scripts/setup/new_project.sh cnr <Assay_date_target_cell_person>
# fill link_sample.tsv / samples.tsv / peakcall_groups.tsv, then:
cd seq/cnr/<name>/script && ./link_fastq.sh && ./run_all.sh
```
Running a pipeline end-to-end needs references — that's **Phase 2** (work_brain/PROVISION.md §4):
copy the former-NAS bowtie2 indexes + FASTAs under `$HOME/work/ref` and set `REF_ROOT`.

## Ongoing
- Pull convention/tool updates: `git -C scripts pull`.
- Before pushing `scripts/` (PUBLIC): `scripts/setup/audit_public_tree.sh`; optionally
  `ln -s ../../setup/audit_public_tree.sh scripts/.git/hooks/pre-commit` (hooks are per clone).
- Pull durable memory updates: `scripts/setup/sync_brain.sh pull`.
- See work_brain/PROVISION.md §5 for the two-node sync discipline.
