"""Output checks on a fake session tree."""
from pathlib import Path

from click.testing import CliRunner

from ephys_preprocessing.checks import cli, find_sessions

ROOT = Path(__file__).resolve().parents[1]


def _touch(p: Path):
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_bytes(b"x")


def test_sessions_and_outputs(monkeypatch, tmp_path):
    raw, out = tmp_path / "raw", tmp_path / "out"
    monkeypatch.setenv("EPHYS_DATA_ROOT", str(raw))
    monkeypatch.setenv("EPHYS_OUTPUT_ROOT", str(out))
    monkeypatch.setenv("EPHYS_MICE_INFO", str(tmp_path))
    _touch(raw / "AB001/AB001_20250101_100000/Ephys/AB001_g0/AB001_g0_imec0/AB001_g0_t0.imec0.ap.bin")
    assert [s.parent.name for s in find_sessions(raw)] == ["AB001_20250101_100000"]

    probe = out / "AB001/AB001_20250101_100000/Ephys/catgt_AB001_g0/AB001_g0_imec0"
    so = probe / "kilosort4/sorter_output"
    for f in ["spike_times.npy", "spike_clusters.npy", "cluster_bc_unitType.tsv",
              "bombcell/templates._bc_qMetrics.parquet", "cwaves/waveform_metrics.csv"]:
        _touch(so / f)
    _touch(probe / "dredge/motion/motion.npy")
    _touch(probe / "AB001_g0_imec0_kilosort4_spike_times_sec_sync.npy")
    _touch(probe.parent / "sync_event_times/trial_start_times.txt")

    inputs = tmp_path / "inputs.txt"
    inputs.write_text("# comment\nAB001/AB001_20250101_100000/Ephys\n")
    cfg = str(ROOT / "config/default.yaml")
    res = CliRunner().invoke(cli, ["outputs", str(inputs), "--config", cfg])
    assert res.exit_code == 1 and "ibl_conversion" in res.output  # only the IBL export is missing

    _touch(probe / "kilosort4/ibl_format/channels.localCoordinates.npy")
    res = CliRunner().invoke(cli, ["outputs", str(inputs), "--config", cfg])
    assert res.exit_code == 0, res.output

    inputs.write_text("AB001/AB001_20250101_100000/Ephys 0\nAB002/AB002_20250101_100000/Ephys\n")
    res = CliRunner().invoke(cli, ["outputs", str(inputs), "--config", cfg, "--split", str(tmp_path / "split")])
    assert res.exit_code == 1  # AB002 has no output at all
    assert (tmp_path / "split/complete_inputs.txt").read_text() == "AB001/AB001_20250101_100000/Ephys 0\n"
    assert (tmp_path / "split/failed_inputs.txt").read_text() == "AB002/AB002_20250101_100000/Ephys\n"

    res = CliRunner().invoke(cli, ["sessions", str(raw), "--missing", "--config", cfg])
    assert "AB001" not in res.output.splitlines()[-1]
