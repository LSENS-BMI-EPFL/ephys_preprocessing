# ephys_preprocessing

Preprocessing of Neuropixels recordings acquired with SpikeGLX, from raw binaries to sorted, curated and
synchronised units ready for NWB conversion. One command processes one session; on a SLURM cluster one
array task processes one session (or some of its probes) inside a container.

```mermaid
graph LR
    A[CatGT<br/>filter, CAR, events] --> B[OverStrike<br/>optional blanking]
    B --> C[Motion estimation<br/>DREDge]
    C --> D[Artefact removal +<br/>drift correction]
    D --> E[Kilosort 4]
    E --> F[Bombcell]
    F --> G[TPrime<br/>common clock]
    G --> H[C_Waves +<br/>waveform metrics]
    H --> I[IBL alignment<br/>files]
```

| step (`--steps` name) | what | tool |
|---|---|---|
| `band_extractor` | LFP band / shank split (NP2 only) | ibl-neuropixel |
| `catgt` | band-pass filters, global CAR, NIDQ event extraction | CatGT |
| `overstrike` | zero bad time spans (sessions listed in the config) | OverStrike |
| `motion` | motion estimation, saved per probe for QC and drift tests | SpikeInterface (DREDge) |
| `sorter` | stimulation-artefact removal, drift correction, spike sorting | SpikeInterface, Kilosort 4 |
| `bombcell` | quality metrics and unit labels | Bombcell |
| `tprime` | events and spike times on one clock | TPrime |
| `cwaves`, `waveform_metrics` | mean waveforms and their metrics | C_Waves |
| `ibl_conversion` | files for the IBL ephys-histology alignment GUI | iblapps |

## Quick start

**On a cluster (Kuma)**, once per account: clone the repo, get the image, write your site file
([docs/hpc.md](docs/hpc.md)). Then for each batch:

```bash
source hpc/sites/kuma.env
ephys-check sessions $EPHYS_DATA_ROOT -o my_batch.txt        # or write the list by hand
hpc/submit.sh --config config/default.yaml --inputs my_batch.txt --sync-in raw --sync-out
hpc/status.sh <run folder printed by submit.sh>
```

**On a workstation with a GPU**:

```bash
pip install -e ".[pipeline]"            # or use the container: container/README.md
export EPHYS_DATA_ROOT=... EPHYS_OUTPUT_ROOT=... EPHYS_MICE_INFO=... IBLAPPS_PATH=...
ephys-preprocess --session AB131/AB131_20240905_120000/Ephys --config config/default.yaml --dry-run
ephys-preprocess --session AB131/AB131_20240905_120000/Ephys --config config/default.yaml
```

## Documentation

| page | contents |
|---|---|
| [docs/configuration.md](docs/configuration.md) | config keys, defaults, inheritance, paths from the environment |
| [docs/hpc.md](docs/hpc.md) | Kuma / Jed setup, submitting, monitoring, rerunning, data transfers, costs |
| [docs/outputs.md](docs/outputs.md) | output layout, provenance, what downstream code (NWB conversion) reads |
| [docs/troubleshooting.md](docs/troubleshooting.md) | known failures and fixes |
| [docs/maintenance.md](docs/maintenance.md) | branches, releases, changelog, CI, updating the image |
| [docs/nextflow.md](docs/nextflow.md) | whether a workflow manager (Nextflow) would help |
| [container/README.md](container/README.md) | the image: contents, building, pulling |
| [CHANGELOG.md](CHANGELOG.md) | what changed in each version |

## Repository layout

```
ephys_preprocessing/   the package: pipeline.py (entry point), config.py, checks.py, preprocessing/ (one module per step), utils/
config/                default.yaml + examples/ (configs that inherit from it)
hpc/                   submit / sync / status scripts, SLURM array script, site templates
container/             Dockerfile, pinned requirements, Bombcell patch
tests/                 fast tests (no data, no GPU), run by CI
tools/                 interactive drift / motion QC tools
legacy/                superseded scripts and configs, kept for reference
```

## Contributing

Work on a branch, open a pull request into `main`, describe the change in `CHANGELOG.md` under
*Unreleased*, and get a review from another user of the pipeline. See [docs/maintenance.md](docs/maintenance.md).

## Credits

Built on [SpikeGLX tools](https://billkarsh.github.io/SpikeGLX/) (CatGT, TPrime, C_Waves, OverStrike),
[SpikeInterface](https://spikeinterface.readthedocs.io/), [Kilosort 4](https://github.com/MouseLand/Kilosort),
[Bombcell](https://github.com/Julie-Fabre/bombcell) and the [IBL](https://github.com/int-brain-lab) tools;
mean-waveform code adapted from [ecephys_spike_sorting](https://github.com/jenniferColonell/ecephys_spike_sorting).
Outputs feed the [NWB_converter](https://github.com/LSENS-BMI-EPFL/NWB_converter).
