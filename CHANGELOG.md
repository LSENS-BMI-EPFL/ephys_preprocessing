# Changelog

All notable changes to this pipeline. Format: [Keep a Changelog](https://keepachangelog.com/en/1.1.0/);
versions follow [Semantic Versioning](https://semver.org/) (MAJOR: outputs or config format change
incompatibly; MINOR: new steps/options; PATCH: fixes). Each release has a git tag `vX.Y.Z` and a container
image `ghcr.io/lsens-bmi-epfl/ephys-pipeline:X.Y.Z`.

Add a line under *Unreleased* in every pull request that changes behaviour, outputs, configs or the image.

## [Unreleased]

## [0.2.0] - 2026-12-XX

Consolidation of the GitHub `spikeinterface` branch, the local working copy and the copy that ran on
Kuma in 2026, then cleanup for the next batch of experiments.

### Added
- `ephys-preprocess`: one entry point for one session; `--steps`, `--skip`, `--probes`, `--dry-run`.
- `pipeline_provenance/run_<time>.yaml` in every processed session: git version, package versions,
  image and its sha256, SLURM job, resolved config.
- `config/default.yaml` (every step on) with `base:` inheritance and `${VAR}` paths;
  examples for the 2026 Kuma settings, the SSL NAS layout and re-sorting.
- `hpc/`: site files (Kuma, Jed, workstation), `submit.sh` (frozen run folders, array sizing, optional
  NAS transfer jobs before/after), `sync_in.sh` / `sync_out.sh` (rclone with size checks, no deletion
  on the NAS, replaced files kept), `status.sh` (SLURM states, error tails, output check, failed list).
- `ephys-check`: list sessions to process, check expected outputs per probe.
- Reproducible image: `container/Dockerfile` with pinned packages (`requirements.lock.txt`), Bombcell
  fix applied at build, pinned iblapps; GitHub Actions publishes it to ghcr.io on version tags.
- CI (ruff errors, pytest, shellcheck), PR and issue templates, `.gitattributes` (LF for scripts).
- Probe selection per task (`EPHYS_PROBES`, second column of the inputs file), from the Kuma copy.

### Changed
- **Default: Kilosort 4 `do_correction: false`** (drift is corrected before sorting); the 2026 Kuma runs
  used `true` (`config/examples/kuma_as_run_2026.yaml`).
- **CatGT arguments come from the config** (`catgt.args`). The default is the full set (LF, filters,
  NIDQ event extractors, `-gblcar`), which had been commented out in the code since 2026-06-05.
- OverStrike time spans and MH*/Myriam_Hamon path rewrites moved from code to config.
- Sorter: reads only the top-level `.ap.bin`, never re-sorts over an existing sorter folder, floors
  zero-noise channels before motion correction (from the Kuma copy).
- A CatGT failure now stops the session (it was only logged).
- Superseded scripts, configs, SLURM files and environment exports moved to `legacy/`.

### Fixed
- Mouse id read from the session name; it was taken from the folder two levels up, correct only
  when the data root is named `data`.
- Package `__version__` reported the SpikeInterface version.
- Hard-coded probe-4-only filters (temporary) replaced by probe selection in every step.

## [0.1.0] - 2026-06-05

State of the `spikeinterface` branch before the consolidation (DREDge motion correction, Kilosort 4,
Python Bombcell, TPrime, C_Waves, IBL export on Kuma/Jed via Singularity).
