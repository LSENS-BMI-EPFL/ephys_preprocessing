# Configuration

A run is defined by one YAML file. Start from `config/default.yaml` (every step on) and write small files
that change only what differs:

```yaml
# config/local/my_batch.yaml   (config/local/ is git-ignored; commit shared variants in config/examples/)
base: ../default.yaml
sorters:
  kilosort4:
    sorter_params:
      Th_learned: 7
```

`base:` is resolved relative to the file; nested sections are merged key by key, lists are replaced.
Check what a file resolves to with a dry run:

```bash
ephys-preprocess --session <mouse>/<session>/Ephys --config config/local/my_batch.yaml --dry-run
```

and after a run in `<session>/Ephys/pipeline_provenance/run_<time>.yaml` (full resolved config).

## Paths come from the environment

`${VAR}` in any value is replaced by the environment variable; `${VAR:-fallback}` uses the fallback when
it is unset. An unset variable without fallback stops the run at start. A site file
(`hpc/sites/<site>.env`) sets them for each machine:

| variable | used for |
|---|---|
| `EPHYS_DATA_ROOT` | `raw_data_path`: sessions are `<root>/<mouse>/<session>/Ephys` (relative `--session` paths start here) |
| `EPHYS_OUTPUT_ROOT` | `output_path`: results go to `<root>/<mouse>/<session>/Ephys/catgt_<run>/...` |
| `EPHYS_MICE_INFO` | `mice_info_path`: folder with `joint_probe_insertion_info.xlsx` (AB/MH mice) or `probe_insertion_info.xlsx` |
| `SLURM_CPUS_PER_TASK` | `sorters.job_kwargs.n_jobs` (fallback 8) |
| `IBLAPPS_PATH` | iblapps clone, outside the container only (the image has `/opt/iblapps`) |
| `EPHYS_PROBES` | probes to process (set by `--probes` or the inputs file; empty = all) |

## Probe validity

Every step reads the probe insertion table in `mice_info_path` and skips probes that are missing or
marked `valid = 0` for that mouse, probe and date. Update the table before processing a new batch.

## Keys

| key | default | notes |
|---|---|---|
| `data_dir_rewrites`, `motion_output_rewrites` | `[]` | `{mouse_regex, from, to}` substring rewrites of the processed folder / motion output folder, for mice stored under another user's folder (`config/examples/ssl_nas.yaml`) |
| `band_extractor.do` | `true` | NP2 only; NP1 probes are skipped |
| `catgt.do` | `true` | off when the input is already CatGT output (re-sorting) |
| `catgt.args` | full set | every argument except `-dir/-run/-g/-dest`. Default: `-lf`, `-lffilter=butter,12,1,500`, `-apfilter=butter,12,300,10000`, `-gblcar`, NIDQ extractors for sync, trial start, auditory, whisker, valve/context (on and off), two cameras, piezo. Adjust the `-xa/-xia` lines to the rig wiring. |
| `catgt.overwrite` | `true` | `false`: skip CatGT when its output folder is not empty |
| `overstrike.do`, `overstrike.timespans` | `true`, 7 mice | `{<mouse or session>: [[start_s, end_s], ...]}`; sessions not listed are skipped |
| `artifact_correction` | on, linear, 1 ms before / 1 ms after | stimulation-coil artefact at whisker-stimulus times (TPrime-aligned), SpikeInterface `remove_artifacts` |
| `motion.do`, `motion.preset` | `true`, `dredge` | estimation only, saved to `<probe>/<preset>/motion` |
| `drift_correction.do`, `.preset` | `true`, `dredge` | SpikeInterface `correct_motion` (estimate + interpolate) before sorting |
| `sorters.sorter_list` | `[kilosort4]` | each needs a section with `sorter_params` |
| `sorters.kilosort4.sorter_params` | `do_CAR: false`, **`do_correction: false`**, `save_preprocessed_copy: true` | any Kilosort 4 parameter. `do_correction: true` adds KS4's own drift correction on top of step `drift_correction` (2026 Kuma runs) |
| `sorters.overwrite_preprocessed` | `true` | recompute the cached drift-corrected traces (`<probe>/preprocess/`) |
| `sorters.job_kwargs` | `n_jobs` from SLURM, `chunk_duration: 3s` | SpikeInterface job settings |
| `bombcell.do` | `true` | parameters are set in `run_py_bombcell.py` (KS4 defaults + raw waveforms, drift, distance metrics) |
| `tprime.syncperiod`, `.default_tostream_probe` | `1`, `0` | reference clock: this probe (the next one if it is absent) |
| `cwaves.*` | 82 samples, 30 pre, 1000 spikes, SNR radius 8 | C_Waves settings |
| `ibl_conversion.do`, `.overwrite` | `true`, `true` | needs LF data and the anatomy tracks in `<session>/Anatomy/fused/registered/segmentation/atlas_space/tracks/imec<N>.npy` |

## Examples (`config/examples/`)

| file | use |
|---|---|
| `kuma_as_run_2026.yaml` | settings of the 2026 Kuma runs: no CatGT / motion step, KS4 `do_correction: true` |
| `resort_only.yaml` | re-sort existing CatGT output and redo everything downstream |
| `ssl_nas.yaml` | reprocess in place on the NAS with the SSL dataset's MH*/AB* folder layout |
| `inputs_example.txt` | inputs file format |

## Inputs file

One row per array task: the session's `Ephys` folder (absolute, or relative to `EPHYS_DATA_ROOT`) and,
optionally, comma-separated probe ids. `#` comments and blank lines are ignored.

```
AB131/AB131_20240905_120000/Ephys
MH070/MH070_20260121_140848/Ephys 0,2
MH070/MH070_20260121_140848/Ephys 1
```

Splitting probes of one session over several rows runs them in parallel (one GPU each).
