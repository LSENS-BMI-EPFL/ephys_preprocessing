# Pipeline container

One image runs every step: Python 3.11, CUDA 12.1 runtime, torch 2.3.1+cu121, SpikeInterface 0.104.3,
Kilosort 4.1.7, Bombcell 0.89 (patched at build time), the IBL tools with a pinned `iblapps`, and the SpikeGLX
command-line tools (CatGT, TPrime, C_Waves, OverStrike). The clusters run it with Apptainer (Singularity).

| file | role |
|---|---|
| `Dockerfile` | the recipe (build context = repository root) |
| `requirements.lock.txt` | exact Python package versions (taken from the image of the 2026 runs) |
| `patch_bombcell.py` | Bombcell fix applied during the build; the build fails if it no longer applies |
| `compose.yml` | run with Docker on a GPU workstation |

## Get the image on a cluster

**Option 1: pull the published image (no Docker needed).** GitHub Actions builds and publishes the image
for every version tag (`.github/workflows/container.yml`):

```bash
mkdir -p /work/lsens/$USER/containers && cd /work/lsens/$USER/containers
export APPTAINER_CACHEDIR=/work/lsens/$USER/.apptainer_cache   # not $HOME: the layers are several GB
apptainer pull ephys-pipeline_0.2.0.sif docker://ghcr.io/lsens-bmi-epfl/ephys-pipeline:0.2.0
```

If the package is private, log in first: `apptainer remote login -u <github user> docker://ghcr.io`
with a GitHub token that has `read:packages`.

**Option 2: build with Docker yourself (any Linux machine with Docker), then convert.**

```bash
docker build -f container/Dockerfile -t ephys-pipeline:0.2.0 .
docker save ephys-pipeline:0.2.0 -o ephys-pipeline_0.2.0.tar
apptainer build ephys-pipeline_0.2.0.sif docker-archive://ephys-pipeline_0.2.0.tar   # where apptainer is installed
```

Then set `EPHYS_SIF` in your `hpc/sites/<site>.env`.

## Code changes do not need a rebuild

The image holds a copy of the package, but `hpc/slurm/pipeline_array.sbatch` binds the checkout's
`ephys_preprocessing/` over it (`EPHYS_BIND_CODE=1`, default), so jobs run the code of the repository you
submit from. Rebuild only when a dependency, the Bombcell patch or a tool changes.

## Check a new image (before using it for a batch)

```bash
apptainer exec ephys-pipeline_0.2.0.sif ephys-preprocess --help
apptainer exec ephys-pipeline_0.2.0.sif python3.11 -m pip freeze > freeze_new.txt
diff <(grep -v '^#' container/requirements.lock.txt | sort) <(grep -v -E '^(torch|triton|nvidia-)' freeze_new.txt | sort)
apptainer exec --nv ephys-pipeline_0.2.0.sif python3.11 -c "import torch; print(torch.cuda.is_available())"   # on a GPU node
```

Then sort one reference session with the old and the new image and compare unit counts (see
`docs/maintenance.md`).

## Update a dependency

1. Change the pin in `requirements.lock.txt` (and in `pyproject.toml` `[pipeline]` if it is listed there).
2. Build, run the checks above, sort a reference session.
3. Add a line to `CHANGELOG.md`, bump the version, tag (`v0.2.1`): the workflow publishes the image.

Known limitation: the SpikeGLX tools are downloaded from their current release URL at build time; the
versions inside an image are listed in the build log (`ls /opt/tools`).

## The 2026 image

`ephys-pipeline_latest.sif` (Kuma, built 2026-05-11 from `axbsi/ephys-pipeline:latest`) had the same
Python packages but no iblapps (read from `$HOME/code/iblapps`) and an unpatched Bombcell (the fixed file
was bind-mounted at run time, now `legacy/patches/quality_metrics_patched.py`). To run it with the new SLURM
script, add both through `EPHYS_EXTRA_BINDS` (see `docs/hpc.md`).
