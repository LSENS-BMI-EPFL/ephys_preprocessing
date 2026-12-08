# legacy/

Superseded entry points, SLURM scripts and configs, kept for reference only. Nothing in the
package imports them, and they are not maintained. They used hard-coded paths (Windows
`C:\Users\...`, `/home/<user>/...`) and older pipeline layouts.

| folder | what | replaced by |
|---|---|---|
| `scripts/` | Windows batch runners, `preprocess_spikesort_si.py` / `preprocess_sync_si.py` (Docker entry points: sorting and sync as two separate passes) | `ephys-preprocess` (one pass, `ephys_preprocessing/pipeline.py`) |
| `preprocessing/` | KS2 / MATLAB-era entry points (`preprocess_spikesort.py`, `preprocess_sync.py`, `run_kilosort.py`, MATLAB `run_bombcell.py`) | `run_sorter.py`, `run_py_bombcell.py` |
| `matlab/` | MATLAB Kilosort 2 / Bombcell wrappers | Kilosort 4 + Python Bombcell |
| `slurm/` | per-cluster SLURM array scripts (`*_kuma*`, `*_jed*`, sync arrays) and status checks | `hpc/` |
| `config/` | per-iteration configs and input lists | `config/default.yaml` + `hpc/sites/*.env` |

Delete this folder once nobody needs these files any more (git history keeps them).
