# Running on the clusters (Kuma, Jed)

Kuma (EPFL SCITAS) is the GPU cluster for sorting; Jed is a CPU cluster (paid per core-hour) that can run the
CPU-only steps. Both use SLURM and Apptainer. Data live on the lab NAS and are copied in and out with rclone.

## One-time setup (per account)

1. **Code**: `git clone https://github.com/LSENS-BMI-EPFL/ephys_preprocessing ~/code/ephys_preprocessing`
2. **Image**: pull or build it into `/work/lsens/$USER/containers/` ([container/README.md](../container/README.md)).
3. **Site file**: `cp hpc/sites/kuma.env.example hpc/sites/kuma.env`, edit the lines marked `EDIT` (NAS folder,
   mail), keep it out of git (it is ignored).
4. **Probe table**: copy `joint_probe_insertion_info.xlsx` (or `probe_insertion_info.xlsx`) to `EPHYS_MICE_INFO`
   and keep it current: probes missing from it are skipped.
5. **rclone remote to the NAS** (`module load rclone/1.65.2`, then `rclone config`):

   ```ini
   [nas-sv]
   type = smb
   host = sv-nas1.rcp.epfl.ch
   user = <gaspar user>
   pass = <obscured by rclone config>
   domain = INTRANET.EPFL.CH
   spn = sv-nas1.rcp.epfl.ch
   ```

   Check it: `rclone lsd nas-sv:Petersen-Lab/analysis/`.
6. **Optional, for the light commands on the login node** (`ephys-check`): `python3 -m venv ~/venvs/ephys &&
   ~/venvs/ephys/bin/pip install -e ~/code/ephys_preprocessing`. Otherwise run them inside the image
   (`apptainer exec $EPHYS_SIF ephys-check ...`), as `hpc/status.sh` does.

## A batch, end to end

```bash
cd ~/code/ephys_preprocessing && git pull
source hpc/sites/kuma.env

# 1. which sessions: one row per session (or per probe group), see docs/configuration.md#inputs-file
vim my_batch.txt

# 2. submit: copy in -> array -> check + copy out, as one dependency chain
hpc/submit.sh --config config/default.yaml --inputs my_batch.txt --sync-in raw --sync-out
#    re-sort existing CatGT output instead:  --config config/examples/resort_only.yaml --sync-in processed
#    always try first with --dry-run (prints the sbatch commands, checks the config and the session folders)

# 3. follow it
squeue -u $USER
hpc/status.sh $EPHYS_LOG_DIR/runs/<time>_<config>

# 4. rerun what failed (after looking at the error; move partial kilosort4/ folders away first)
hpc/submit.sh --config config/default.yaml --inputs $EPHYS_LOG_DIR/runs/<...>/failed_inputs.txt --sync-out
```

What `submit.sh` does: freezes the config tree and the inputs (comments removed) in a run folder, checks
the config loads inside the image, checks the sessions exist (unless `--sync-in`), records the git version and
the image hash, and submits:

| job | partition | when |
|---|---|---|
| `ephys-in` (with `--sync-in`) | `EPHYS_SYNC_PARTITION` (Kuma: a MIG slice) | first |
| `ephys` array, one task per row | `EPHYS_PARTITION` | after `ephys-in` succeeded |
| `ephys-post` array (with `--two-stage`) | `EPHYS_POST_PARTITION` | task i after task i of `ephys` succeeded |
| `ephys-out` (with `--sync-out`) | `EPHYS_SYNC_PARTITION` | after the arrays, whatever their outcome: output check, then copies complete sessions only |

Logs: `<run folder>/logs/<session>[_imec<probes>]_<job>_<task>.out/.err`. Every processed session also gets
`Ephys/pipeline_provenance/run_<time>.yaml`.

## Data transfers

`hpc/sync_in.sh` and `hpc/sync_out.sh` can also be run by hand (dry run unless `--apply`):

```bash
hpc/sync_in.sh my_batch.txt --source raw            # NAS raw  -> EPHYS_DATA_ROOT  (whole SpikeGLX session)
hpc/sync_in.sh my_batch.txt --source processed      # NAS CatGT output -> EPHYS_DATA_ROOT  (for re-sorting)
hpc/sync_out.sh my_batch.txt                        # results -> EPHYS_NAS_OUT
```

- `processed` copies one AP binary per probe (the artefact-corrected `*corrected*` one when the NAS has it),
  LF binaries, `.meta`, `.txt` (events, sync edges) and the anatomy tracks. It never copies sorter folders or
  `preprocess/` (cached drift-corrected traces): in 2026 many cached traces on the NAS predated the sorting
  they sat next to, so reusing them would silently mix versions.
- `sync_out` copies `catgt_*` and `pipeline_provenance/` (not raw data, not `preprocess/` or `temp_wh.dat`
  unless `--with-preprocess` / `--with-whitened`). It never deletes on the NAS; a file it would replace (an
  older sorting) is moved to `<NAS out>/../_replaced/<time>/` first.
- Both verify sizes with `rclone check --one-way --size-only` after copying.
- Throughput NAS -> Kuma is about 250 MB/s; one 1-h NP1 session with 4 probes is ~200 GB raw.

## Resources and cost

| | Kuma `h100` | Kuma `l40s` | Kuma `mig12gb` / `mig24gb` | Jed `standard` |
|---|---|---|---|---|
| use | sorting (default) | sorting, cheaper | transfers, CPU steps (`--two-stage`) | CPU steps only |
| limits | default walltime is short: always set `--time` (normal QOS max 3 days; `--qos=long` 7 days) | MaxMemPerCPU 5900 MB, <= 8 CPUs per GPU | <= 2 CPUs | ~7 GB per core, `--account=lsens` |

Kuma and Jed are billed: `sbatch` prints a CHF estimate on Kuma. Estimate a batch before submitting
(tasks x walltime actually used, not requested) and agree on large batches first. For reference, the 777
pipeline tasks that completed on Kuma H100 nodes between August and December 2026 (one probe or one session
each, full runs and partial reruns mixed, tasks under 15 min excluded) took a median 0.4 h; 75% finished
within 1.9 h, 90% within 4.7 h, the longest took 54 h. NP1 AP data are ~80 GB per probe-hour of recording.

## Kuma quirks

- **Login prompt eats stdin**: the login script asks for an SMB password in every session, so `scp` and
  `ssh kuma 'cat > f' < f` fail. Use `git pull` for code, rclone for data; for a small file:
  `ssh kuma "echo <base64> | base64 -d > f" </dev/null`.
- **Home quota is small**: keep logs (`EPHYS_LOG_DIR`), images, the Apptainer cache
  (`APPTAINER_CACHEDIR`) and uv/pip caches on `/work/lsens/$USER`.
- **`/tmp` on login nodes holds other users' `.py` files** (e.g. `inspect.py`) that shadow the standard
  library: never run Python from `/tmp`.
- **Bombcell cache**: `import bombcell` walks `~/.bombcell` (joblib); with ~800k cached entries on GPFS a job
  stalled 20-45 min before its first log line. The SLURM script gives each job an empty, job-local HOME.
- **Driver**: CUDA 12.6 driver; the image's torch is built for CUDA 12.1 (compatible). Newer torch wheels
  (cu13x) fail with "driver too old".

## Running the 2026 image

The image used in 2026 (`ephys-pipeline_latest.sif`) lacks iblapps and the build-time Bombcell fix. To run it
with the new scripts, bind both:

```bash
export EPHYS_SIF=/home/$USER/code/ephys_preprocessing/singularity/ephys-pipeline_latest.sif
export IBLAPPS_PATH=/opt/iblapps
export EPHYS_EXTRA_BINDS="$HOME/code/iblapps:/opt/iblapps:ro $PWD/legacy/patches/quality_metrics_patched.py:/usr/local/lib/python3.11/dist-packages/bombcell/quality_metrics.py:ro"
```
