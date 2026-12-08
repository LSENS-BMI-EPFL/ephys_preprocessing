"""
Session discovery and output checks (command `ephys-check`).

    ephys-check sessions <root> [-o inputs.txt] [--missing --config cfg.yaml]
        List <mouse>/[Recording/]<session>/Ephys folders under <root> that contain *.ap.bin files,
        as rows for an inputs file. With --missing, only sessions whose outputs are incomplete.

    ephys-check outputs <inputs.txt> --config cfg.yaml [--tsv report.tsv]
        For each row (session [probes]), check the expected outputs of every step switched on
        in the config, per probe. Exit status 1 if anything is missing.

Expected outputs per probe folder <output>/<mouse>/<session>/Ephys/catgt_<run>/<run>_imec<N>/:
    sorter        kilosort4/sorter_output/{spike_times,spike_clusters}.npy
    bombcell      kilosort4/sorter_output/cluster_bc_unitType.tsv, .../bombcell/*qMetrics*
    tprime        *spike_times_sec_sync.npy (anywhere in the probe folder)
    cwaves        kilosort4/sorter_output/cwaves/waveform_metrics*
    motion        <motion preset>/motion/ (non-empty)
    ibl_conversion kilosort4/ibl_format/ (non-empty)
and per run: catgt_<run>/sync_event_times/ (tprime).
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import click

from ephys_preprocessing.config import load_config
from ephys_preprocessing.pipeline import resolve_processed_dir, selected_steps

PROBE_RE = re.compile(r"_imec(\d+)$")


def find_sessions(root: Path) -> list[Path]:
    """Ephys folders under root that contain at least one *.ap.bin (any depth below Ephys)."""
    root = Path(root)
    out = set()
    for ephys in root.glob("**/Ephys"):
        if ephys.is_dir() and next(ephys.rglob("*.ap.bin"), None) is not None:
            out.add(ephys)
    return sorted(out)


def _nonempty(p: Path) -> bool:
    return p.is_dir() and any(p.iterdir())


def _any(folder: Path, pattern: str) -> bool:
    return folder.is_dir() and next(folder.glob(pattern), None) is not None


def probe_checks(probe_dir: Path, steps: list[str], config: dict, sorter: str = "kilosort4") -> dict[str, bool]:
    so = probe_dir / sorter / "sorter_output"
    checks: dict[str, bool] = {}
    if "motion" in steps:
        checks["motion"] = _nonempty(probe_dir / config["motion"]["preset"] / "motion")
    if "sorter" in steps:
        checks["sorter"] = (so / "spike_times.npy").exists() and (so / "spike_clusters.npy").exists()
    if "bombcell" in steps:
        checks["bombcell"] = (so / "cluster_bc_unitType.tsv").exists() and _any(so / "bombcell", "*qMetrics*")
    if "tprime" in steps:
        checks["tprime"] = next(probe_dir.rglob("*spike_times_sec_sync.npy"), None) is not None
    if "cwaves" in steps:
        checks["cwaves"] = _any(so / "cwaves", "waveform_metrics*")
    if "ibl_conversion" in steps:
        checks["ibl_conversion"] = _nonempty(probe_dir / sorter / "ibl_format")
    return checks


def read_inputs(path: Path) -> list[tuple[str, set[int] | None]]:
    rows = []
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        probes = {int(p) for p in parts[1].split(",") if p} if len(parts) > 1 else None
        rows.append((parts[0].rstrip("/"), probes))
    return rows


def check_session(session: str, probes: set[int] | None, config: dict) -> list[dict]:
    """One record per (session, probe, check); probe -1 for run-level checks."""
    steps = selected_steps(config, None, None)
    raw = Path(session)
    if not raw.is_absolute():
        raw = Path(config["raw_data_path"]) / raw
    processed = resolve_processed_dir(raw, config)
    records = []
    catgt = sorted(processed.glob("catgt_*"))
    if not catgt:
        return [{"session": session, "probe": -1, "check": "catgt", "ok": False, "path": str(processed)}]
    run_dir = catgt[0]
    if "tprime" in steps:
        records.append({"session": session, "probe": -1, "check": "sync_event_times",
                        "ok": _nonempty(run_dir / "sync_event_times"), "path": str(run_dir)})
    probe_dirs = {int(m.group(1)): d for d in run_dir.iterdir() if d.is_dir() and (m := PROBE_RE.search(d.name))}
    for pid in sorted(probe_dirs):
        if probes is not None and pid not in probes:
            continue
        for name, ok in probe_checks(probe_dirs[pid], steps, config).items():
            records.append({"session": session, "probe": pid, "check": name, "ok": ok, "path": str(probe_dirs[pid])})
    if probes:
        for pid in sorted(probes - set(probe_dirs)):
            records.append({"session": session, "probe": pid, "check": "probe_folder", "ok": False, "path": str(run_dir)})
    return records


@click.group(context_settings={"help_option_names": ["-h", "--help"]})
def cli():
    """Find sessions to process and check pipeline outputs."""


@cli.command()
@click.argument("root", type=click.Path(exists=True, file_okay=False, path_type=Path))
@click.option("-o", "--out", type=click.Path(dir_okay=False, path_type=Path), help="Write an inputs file here.")
@click.option("--missing", is_flag=True, help="Only sessions with incomplete outputs (needs --config).")
@click.option("--config", "config_path", type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option("--relative/--absolute", default=True, help="Rows relative to ROOT (default) or absolute.")
def sessions(root, out, missing, config_path, relative):
    """List session Ephys folders under ROOT that contain raw .ap.bin files."""
    found = find_sessions(root)
    if missing:
        if not config_path:
            raise click.UsageError("--missing needs --config")
        cfg = load_config(config_path)
        found = [s for s in found if not all(r["ok"] for r in check_session(str(s), None, cfg))]
    rows = [str(s.relative_to(root)).replace("\\", "/") if relative else str(s) for s in found]
    text = "# <session Ephys folder> [probe ids]\n" + "\n".join(rows) + "\n"
    if out:
        Path(out).write_text(text, encoding="utf-8")
        click.echo(f"{len(rows)} sessions -> {out}")
    else:
        click.echo(text, nl=False)


@cli.command()
@click.argument("inputs", type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option("--config", "config_path", required=True, type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option("--tsv", type=click.Path(dir_okay=False, path_type=Path), help="Write every check to a TSV file.")
@click.option("--split", "split_dir", type=click.Path(file_okay=False, path_type=Path),
              help="Write complete_inputs.txt and failed_inputs.txt (rows of INPUTS) into this folder.")
def outputs(inputs, config_path, tsv, split_dir):
    """Check expected outputs for every row of INPUTS (exit 1 if anything is missing)."""
    cfg = load_config(config_path)
    rows = read_inputs(inputs)
    per_row = [check_session(s, p, cfg) for s, p in rows]
    records = [r for rec in per_row for r in rec]
    if split_dir:
        split_dir.mkdir(parents=True, exist_ok=True)
        fmt = [s + (" " + ",".join(map(str, sorted(p))) if p else "") for s, p in rows]
        ok = [all(r["ok"] for r in rec) for rec in per_row]
        (split_dir / "complete_inputs.txt").write_text("".join(f"{f}\n" for f, k in zip(fmt, ok) if k), encoding="utf-8")
        (split_dir / "failed_inputs.txt").write_text("".join(f"{f}\n" for f, k in zip(fmt, ok) if not k), encoding="utf-8")
    bad = [r for r in records if not r["ok"]]
    if tsv:
        with open(tsv, "w", encoding="utf-8") as f:
            f.write("session\tprobe\tcheck\tok\tpath\n")
            for r in records:
                f.write(f"{r['session']}\t{r['probe']}\t{r['check']}\t{int(r['ok'])}\t{r['path']}\n")
    sessions_bad = sorted({r["session"] for r in bad})
    click.echo(f"{len(records) - len(bad)}/{len(records)} checks ok; {len(sessions_bad)} session(s) incomplete")
    for r in bad:
        probe = "run" if r["probe"] < 0 else f"imec{r['probe']}"
        click.echo(f"  MISSING {r['check']:<16} {probe:<6} {r['session']}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    cli()
