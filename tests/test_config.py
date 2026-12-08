"""Fast checks without data or GPU: config loading, inheritance, env expansion, path helpers, CLI."""
from pathlib import Path

import pytest
from click.testing import CliRunner

from ephys_preprocessing.config import ConfigError, load_config, overstrike_timespans, rewrite_path
from ephys_preprocessing.pipeline import STEP_NAMES, cli, resolve_processed_dir, selected_steps

ROOT = Path(__file__).resolve().parents[1]
CONFIGS = sorted((ROOT / "config").glob("*.yaml")) + sorted((ROOT / "config" / "examples").glob("*.yaml"))


@pytest.fixture
def site_env(monkeypatch, tmp_path):
    monkeypatch.setenv("EPHYS_DATA_ROOT", str(tmp_path / "raw"))
    monkeypatch.setenv("EPHYS_OUTPUT_ROOT", str(tmp_path / "out"))
    monkeypatch.setenv("EPHYS_MICE_INFO", str(tmp_path / "mice_info"))
    monkeypatch.delenv("SLURM_CPUS_PER_TASK", raising=False)
    return tmp_path


@pytest.mark.parametrize("path", CONFIGS, ids=lambda p: p.name)
def test_shipped_configs_load(site_env, path):
    cfg = load_config(path)
    assert cfg["raw_data_path"] == str(site_env / "raw")


def test_default_all_on_except_ks4_correction(site_env):
    cfg = load_config(ROOT / "config" / "default.yaml")
    assert selected_steps(cfg, None, None) == STEP_NAMES
    assert cfg["sorters"]["kilosort4"]["sorter_params"]["do_correction"] is False
    assert cfg["sorters"]["job_kwargs"]["n_jobs"] == 8  # typed fallback


def test_typed_expansion(site_env, monkeypatch):
    monkeypatch.setenv("SLURM_CPUS_PER_TASK", "16")
    assert load_config(ROOT / "config" / "default.yaml")["sorters"]["job_kwargs"]["n_jobs"] == 16


def test_missing_env_fails(monkeypatch):
    monkeypatch.delenv("EPHYS_DATA_ROOT", raising=False)
    with pytest.raises(ConfigError, match="EPHYS_DATA_ROOT"):
        load_config(ROOT / "config" / "default.yaml")


def test_base_inheritance(site_env):
    cfg = load_config(ROOT / "config" / "examples" / "kuma_as_run_2026.yaml")
    assert cfg["catgt"]["do"] is False
    assert cfg["sorters"]["kilosort4"]["sorter_params"]["do_correction"] is True
    assert cfg["sorters"]["kilosort4"]["sorter_params"]["do_CAR"] is False  # inherited


def test_rewrites_and_processed_dir(site_env):
    cfg = load_config(ROOT / "config" / "examples" / "ssl_nas.yaml")
    rules = cfg["data_dir_rewrites"]
    assert rewrite_path("/nas/Axel_Bisi/data/MH070", "MH070", rules) == "/nas/Myriam_Hamon/data/MH070"
    assert rewrite_path("/nas/Axel_Bisi/data/AB131", "AB131", rules) == "/nas/Axel_Bisi/data/AB131"
    raw = Path("/x/data/AB131/AB131_20240905_120000/Ephys")
    assert resolve_processed_dir(raw, cfg) == Path(cfg["output_path"]) / "AB131" / "AB131_20240905_120000" / "Ephys"
    raw = Path("/x/AB131/Recording/AB131_20240905_120000/Ephys")
    assert resolve_processed_dir(raw, cfg).parents[1].name == "AB131"


def test_overstrike_timespans(site_env):
    cfg = load_config(ROOT / "config" / "default.yaml")
    assert overstrike_timespans(cfg, "AB142") == [(3474.0, 3892.0)]
    assert overstrike_timespans(cfg, "ZZ999") == []


def test_cli_dry_run(site_env):
    session = site_env / "raw" / "AB131" / "AB131_20240905_120000" / "Ephys"
    session.mkdir(parents=True)
    res = CliRunner().invoke(cli, ["--session", "AB131/AB131_20240905_120000/Ephys",
                                   "--config", str(ROOT / "config" / "default.yaml"),
                                   "--steps", "bombcell,tprime", "--dry-run"])
    assert res.exit_code == 0, res.output
    assert not (site_env / "out").exists()  # dry run writes nothing


def test_cli_rejects_unknown_step(site_env):
    session = site_env / "raw" / "AB131" / "AB131_20240905_120000" / "Ephys"
    session.mkdir(parents=True)
    res = CliRunner().invoke(cli, ["--session", str(session), "--config", str(ROOT / "config" / "default.yaml"),
                                   "--steps", "kilosort", "--dry-run"])
    assert res.exit_code != 0
