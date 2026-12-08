"""
Unified ephys preprocessing pipeline for one session: CatGT -> sorting -> quality metrics -> sync -> exports.

Step order (each step is switched on/off by `<step>.do` in the config, or chosen with --steps):

    band_extractor   NP2 LFP band / shank split
    catgt            CatGT (filters, global CAR, NIDQ event extraction)
    overstrike       blank bad time spans (only sessions listed in overstrike.timespans)
    motion           DREDge motion estimation, saved per probe (QC, drift tests)
    sorter           artefact removal + drift correction + Kilosort 4
    bombcell         Bombcell quality metrics and unit labels
    tprime           TPrime: events and spike times on a common clock
    cwaves           C_Waves mean waveforms
    waveform_metrics mean-waveform metrics
    ibl_conversion   IBL alignment-GUI files

Command line (installed as `ephys-preprocess`):

    ephys-preprocess --session /data/AB131/AB131_20240905_120000/Ephys --config config/default.yaml
    ephys-preprocess --session AB131/AB131_20240905_120000/Ephys --config my.yaml --probes 0,2 --steps bombcell,tprime
    ephys-preprocess ... --dry-run        # resolve paths and print the plan, run nothing
"""
from __future__ import annotations

import datetime as _dt
import os
import platform
import subprocess
import time
from importlib import metadata
from pathlib import Path

import click
import yaml
from loguru import logger

from ephys_preprocessing.config import load_config, overstrike_timespans, rewrite_path

STEPS = [
    # (name, config section)
    ("band_extractor", "band_extractor"),
    ("catgt", "catgt"),
    ("overstrike", "overstrike"),
    ("motion", "motion"),
    ("sorter", "sorters"),
    ("bombcell", "bombcell"),
    ("tprime", "tprime"),
    ("cwaves", "cwaves"),
    ("waveform_metrics", "mean_waveform_metrics"),
    ("ibl_conversion", "ibl_conversion"),
]
STEP_NAMES = [s for s, _ in STEPS]


# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------

def resolve_processed_dir(input_dir: Path, config: dict) -> Path:
    """Output session folder <output_path>/<mouse>/<session>/Ephys for a raw .../<mouse>/[Recording/]<session>/Ephys."""
    input_dir = Path(input_dir)
    session_name = input_dir.parent.name if input_dir.name == "Ephys" else input_dir.name
    # Session folders are named <mouse>_<YYYYMMDD>_<HHMMSS> (the layout above them varies:
    # <mouse>/<session> or <mouse>/Recording/<session>)
    mouse_name = session_name.split("_")[0]
    processed_dir = Path(config["output_path"]) / mouse_name / session_name / "Ephys"
    return Path(rewrite_path(processed_dir, mouse_name, config.get("data_dir_rewrites")))


def find_catgt_folder(ephys_path: Path) -> Path:
    """Return the catgt_* folder of an Ephys output folder.

    With several catgt_* folders, use the one whose suffix matches a sibling run folder
    (catgt_MH036_g2 next to MH036_g2); otherwise the first one, with a warning.
    """
    catgt_folders = sorted(Path(ephys_path).glob("catgt_*"))
    if not catgt_folders:
        raise FileNotFoundError(f"No catgt_* folder in {ephys_path} (run CatGT first, or check output_path)")
    if len(catgt_folders) == 1:
        return catgt_folders[0]
    matches = [f for f in catgt_folders if (Path(ephys_path) / f.name.removeprefix("catgt_")).is_dir()]
    if len(matches) == 1:
        logger.info(f"Several catgt folders in {ephys_path}; using {matches[0].name} (matches a run folder)")
        return matches[0]
    logger.warning(f"Several catgt folders in {ephys_path} and no unique match; using {catgt_folders[0].name}")
    return catgt_folders[0]


# ---------------------------------------------------------------------------
# Provenance
# ---------------------------------------------------------------------------

def _git_describe() -> str | None:
    repo = Path(__file__).resolve().parents[1]
    try:
        out = subprocess.run(["git", "-C", str(repo), "describe", "--always", "--dirty", "--tags"],
                             capture_output=True, text=True, timeout=10)
        return out.stdout.strip() or None
    except Exception:
        return None


def _versions() -> dict:
    out = {}
    for pkg in ["ephys-preprocessing", "spikeinterface", "kilosort", "bombcell", "torch", "numpy", "probeinterface", "neo"]:
        try:
            out[pkg] = metadata.version(pkg)
        except metadata.PackageNotFoundError:
            pass
    return out


def write_provenance(processed_dir: Path, input_dir: Path, config: dict, steps: list[str]) -> Path:
    """Save what ran, on which code / container / config, next to the outputs."""
    stamp = _dt.datetime.now().strftime("%Y%m%d_%H%M%S")
    folder = Path(processed_dir) / "pipeline_provenance"
    folder.mkdir(parents=True, exist_ok=True)
    record = {
        "timestamp": stamp,
        "input_dir": str(input_dir),
        "processed_dir": str(processed_dir),
        "steps": steps,
        "probes": os.environ.get("EPHYS_PROBES") or "all",
        "git": _git_describe(),
        "versions": _versions(),
        "container": os.environ.get("APPTAINER_CONTAINER") or os.environ.get("SINGULARITY_CONTAINER"),
        "container_digest": os.environ.get("EPHYS_IMAGE_DIGEST"),
        "host": platform.node(),
        "slurm_job": os.environ.get("SLURM_JOB_ID"),
        "config_source": config.get("_source"),
        "config": {k: v for k, v in config.items() if not k.startswith("_")},
    }
    path = folder / f"run_{stamp}.yaml"
    with open(path, "w", encoding="utf-8") as f:
        yaml.safe_dump(record, f, sort_keys=False)
    return path


# ---------------------------------------------------------------------------
# Pipeline
# ---------------------------------------------------------------------------

def selected_steps(config: dict, steps: list[str] | None, skip: list[str] | None) -> list[str]:
    if steps:
        unknown = set(steps) - set(STEP_NAMES)
        if unknown:
            raise click.BadParameter(f"Unknown step(s) {sorted(unknown)}; choose from {STEP_NAMES}")
        chosen = [s for s in STEP_NAMES if s in steps]
    else:
        chosen = [name for name, section in STEPS if config.get(section, {}).get("do", False)]
    return [s for s in chosen if s not in (skip or [])]


@logger.catch(reraise=True)  # a crash gives a non-zero exit status (SLURM: FAILED)
def run(input_dir: Path, config: dict, steps: list[str] | None = None, skip: list[str] | None = None,
        dry_run: bool = False) -> Path:
    """Run the selected steps for one session; return the processed session folder."""
    input_dir = Path(input_dir)
    t0 = time.time()

    def elapsed():
        return time.strftime("%H:%M:%S", time.gmtime(time.time() - t0))

    todo = selected_steps(config, steps, skip)
    processed_dir = resolve_processed_dir(input_dir, config)
    mouse_name = processed_dir.parents[1].name
    session_name = processed_dir.parents[0].name
    bin_files = sorted(input_dir.rglob("*.imec*.ap.bin"))

    logger.info(f"Session      : {input_dir}")
    logger.info(f"Output       : {processed_dir}")
    logger.info(f"Probes found : {len(bin_files)} ({[b.name for b in bin_files]})")
    logger.info(f"Probes run   : {os.environ.get('EPHYS_PROBES') or 'all'}")
    logger.info(f"Steps        : {todo}")
    if dry_run:
        logger.info("Dry run: nothing executed.")
        return processed_dir

    # Step modules import spikeinterface / torch / bombcell: imported here so --help and --dry-run stay fast
    from ephys_preprocessing.preprocessing import (
        run_band_extractor, run_catgt, run_cwaves, run_ibl_ephys_atlas_format, run_mean_waveform_metrics,
        run_motion_estimation, run_overstrike, run_py_bombcell, run_sorter, run_tprime,
    )

    processed_dir.mkdir(parents=True, exist_ok=True)
    prov = write_provenance(processed_dir, input_dir, config, todo)
    logger.info(f"Provenance   : {prov}")

    def catgt_dir():
        return find_catgt_folder(processed_dir)

    for step in todo:
        logger.info(f"Starting {step}.")
        if step == "band_extractor":
            run_band_extractor.main(input_dir, config)
        elif step == "catgt":
            run_catgt.main(input_dir, processed_dir, config["catgt"])
        elif step == "overstrike":
            spans = overstrike_timespans(config, mouse_name, session_name)
            if not spans:
                logger.info(f"No OverStrike time spans configured for {mouse_name} / {session_name}; skipped.")
                continue
            run_overstrike.main(processed_dir, config["overstrike"], timespans_list=spans)
        elif step == "motion":
            run_motion_estimation.main(catgt_dir(), config)
        elif step == "sorter":
            run_sorter.main(processed_dir, config)
        elif step == "bombcell":
            run_py_bombcell.main(catgt_dir(), config)
        elif step == "tprime":
            run_tprime.main(catgt_dir(), config)
        elif step == "cwaves":
            run_cwaves.main(catgt_dir(), config["cwaves"])
        elif step == "waveform_metrics":
            run_mean_waveform_metrics.main(catgt_dir())
        elif step == "ibl_conversion":
            run_ibl_ephys_atlas_format.main(catgt_dir(), config)
        logger.info(f"Finished {step} at {elapsed()}.")

    logger.success(f"Pipeline complete in {elapsed()} for {input_dir}.")
    return processed_dir


def main(input_dir, config_path):
    """Backwards-compatible entry point: run every step switched on in the config file."""
    return run(Path(input_dir), load_config(config_path))


# ---------------------------------------------------------------------------
# Command line
# ---------------------------------------------------------------------------

def _csv(_ctx, _param, value):
    return [v.strip() for v in value.split(",") if v.strip()] if value else None


@click.command(context_settings={"help_option_names": ["-h", "--help"]})
@click.option("--session", required=True,
              help="Session Ephys folder: absolute, or relative to raw_data_path (<mouse>/<session>/Ephys).")
@click.option("--config", "config_path", required=True, type=click.Path(exists=True, dir_okay=False, path_type=Path),
              help="YAML config (e.g. config/default.yaml or a file with `base: default.yaml`).")
@click.option("--probes", default=None, help="Comma-separated probe ids to process (default: all). Sets EPHYS_PROBES.")
@click.option("--steps", default=None, callback=_csv,
              help=f"Comma-separated steps to run, ignoring the config's `do` flags. Steps: {','.join(STEP_NAMES)}")
@click.option("--skip", default=None, callback=_csv, help="Comma-separated steps to skip.")
@click.option("--dry-run", is_flag=True, help="Resolve paths and print the plan without running anything.")
def cli(session, config_path, probes, steps, skip, dry_run):
    """Run the ephys preprocessing pipeline for one session (one SLURM array task = one session or probe)."""
    config = load_config(config_path)
    if probes is not None:
        os.environ["EPHYS_PROBES"] = probes
    input_path = Path(session)
    if not input_path.is_absolute():
        input_path = Path(config["raw_data_path"]) / input_path
    if not input_path.exists():
        raise click.BadParameter(f"Session folder not found: {input_path}", param_hint="--session")
    run(input_path, config, steps=steps, skip=skip, dry_run=dry_run)


if __name__ == "__main__":
    cli()
