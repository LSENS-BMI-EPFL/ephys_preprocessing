# Troubleshooting

Start with `hpc/status.sh <run folder>`: SLURM state counts, the last error lines of each failed task, and
the missing outputs per session and probe.

| symptom | cause | fix |
|---|---|---|
| Job runs but writes no log line for 20+ min; Python in `D` state | Bombcell import walking a huge `~/.bombcell` joblib cache on GPFS | The SLURM script uses a job-local HOME. When running by hand: `mv ~/.bombcell ~/.bombcell_old` (renaming inside it does not help) |
| `Expected one .ap.bin at the top level of ...` | Probe folder has two AP binaries (e.g. `tcat` and `tcat_corrected`) or extra copies | Keep one (the corrected one if artefact correction was done offline); `hpc/sync_in.sh --source processed` copies only one |
| `Sorter output already exists for probe N ... Skipping sorting` | The sorter never overwrites a `kilosort4/` folder | Move it away (e.g. `kilosort4_old_<date>/`) to re-sort |
| `No probe insertion info for mouse ... Update probe insertion table` | Probe missing from the insertion table, or date format | Add the row (date `DD.MM.YYYY`), check `EPHYS_MICE_INFO` |
| `No catgt_* folder in ...` | CatGT not run, or `output_path` points elsewhere | Run with `catgt.do: true`, or check `EPHYS_OUTPUT_ROOT` and the rewrites |
| Peak detection divides by zero in drift correction | Dead (flat) channels have zero noise | Handled: flat channels are floored at the median noise for motion estimation |
| KS4 drift correction hangs on the cluster | Known with KS4's internal correction on some nodes | Default is drift correction before sorting (`drift_correction.do`) and `do_correction: false` |
| `driver too old` from torch | torch wheel built for a newer CUDA than the node driver | Use the image (torch cu121); for venvs on Kuma install torch from `https://download.pytorch.org/whl/cu126` |
| An event file (e.g. piezo) has 0 events | Extractor threshold or wiring | Check the `-xa` line in `catgt.args` against the rig; the NWB converter detects licks itself |
| Unexpected units around whisker stimuli | Stimulation-coil artefact (20-35 ms amplifier recovery in some sessions) | `artifact_correction` window; sessions with long gaps were excluded from analyses |
| `ERROR: config ... does not load` at submit | Unset path variable or YAML error | `source hpc/sites/<site>.env`; run the dry run to see the message |
| `rclone` fails with SMB errors | NAS credentials expired / remote misconfigured | `rclone lsd nas-sv:Petersen-Lab/` to test; `rclone config reconnect` |
| Split session (two SpikeGLX runs on one day) | Two `_g` runs | Concatenate with CatGT supercat (`-supercat={g0}{g1} -supercat_trim_edges`) first, then process the joined folder like one session |
