"""
Pipeline configuration: loading, inheritance, environment-variable expansion and checks.

A config file is YAML. Two features on top of plain YAML:

- ``base: <path>``: inherit from another config (path relative to this file). The file's
  own keys are deep-merged over the base, so an experiment config only lists what it
  changes, e.g. ``base: default.yaml`` + ``sorters: {kilosort4: {sorter_params: {Th_learned: 7}}}``.
- ``${VAR}`` / ``${VAR:-fallback}`` in any string value: replaced by the environment
  variable (see ``hpc/sites/*.env.example`` for the variables a site defines). An unset
  variable without a fallback is an error, so a missing path fails at start, not hours
  into a job.
"""
from __future__ import annotations

import copy
import os
import re
from pathlib import Path

import yaml

_VAR = re.compile(r"\$\{([A-Za-z_][A-Za-z0-9_]*)(?::-([^}]*))?\}")

# Sections every config must define (after inheritance), with the keys the steps read.
REQUIRED = {
    "raw_data_path": None,
    "output_path": None,
    "mice_info_path": None,
    "catgt": ["do"],
    "overstrike": ["do"],
    "artifact_correction": ["do"],
    "motion": ["do", "preset"],
    "drift_correction": ["do", "preset"],
    "sorters": ["do", "sorter_list", "job_kwargs"],
    "bombcell": ["do"],
    "tprime": ["do"],
    "cwaves": ["do"],
    "mean_waveform_metrics": ["do"],
    "ibl_conversion": ["do"],
}


class ConfigError(ValueError):
    pass


def deep_merge(base: dict, override: dict) -> dict:
    """Return base updated with override, recursively for nested dicts (lists are replaced)."""
    out = copy.deepcopy(base)
    for k, v in override.items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = deep_merge(out[k], v)
        else:
            out[k] = copy.deepcopy(v)
    return out


def expand_env(value, where="config"):
    """Expand ${VAR} and ${VAR:-fallback} in all strings of a nested structure."""
    if isinstance(value, dict):
        return {k: expand_env(v, f"{where}.{k}") for k, v in value.items()}
    if isinstance(value, list):
        return [expand_env(v, f"{where}[{i}]") for i, v in enumerate(value)]
    if not isinstance(value, str):
        return value

    def repl(m):
        name, fallback = m.group(1), m.group(2)
        if name in os.environ and os.environ[name] != "":
            return os.environ[name]
        if fallback is not None:
            return fallback
        raise ConfigError(f"{where}: environment variable {name} is not set (and has no fallback). "
                          f"Source your site file, e.g. `source hpc/sites/kuma.env`.")

    out = _VAR.sub(repl, value)
    # A value that is only a variable reference takes the YAML type of its expansion ("16" -> 16, "true" -> True)
    if out != value and _VAR.fullmatch(value):
        try:
            return yaml.safe_load(out)
        except yaml.YAMLError:
            return out
    return out


def _read(path: Path, seen: tuple = ()) -> dict:
    path = Path(path).resolve()
    if path in seen:
        raise ConfigError(f"Circular 'base:' chain: {' -> '.join(map(str, seen + (path,)))}")
    with open(path, "r", encoding="utf-8") as f:
        cfg = yaml.safe_load(f) or {}
    base = cfg.pop("base", None)
    if base:
        cfg = deep_merge(_read(path.parent / base, seen + (path,)), cfg)
    return cfg


def validate(cfg: dict) -> None:
    missing = []
    for section, keys in REQUIRED.items():
        if section not in cfg:
            missing.append(section)
            continue
        for k in keys or []:
            if not isinstance(cfg[section], dict) or k not in cfg[section]:
                missing.append(f"{section}.{k}")
    if missing:
        raise ConfigError(f"Config is missing: {', '.join(missing)}")
    if cfg["sorters"]["do"]:
        for s in cfg["sorters"]["sorter_list"]:
            if s not in cfg["sorters"]:
                raise ConfigError(f"sorters.sorter_list names {s!r} but there is no sorters.{s} section")


def load_config(path) -> dict:
    """Read a config file: resolve `base:` inheritance, expand environment variables, check required keys."""
    cfg = expand_env(_read(Path(path)))
    validate(cfg)
    cfg["_source"] = str(Path(path).resolve())
    return cfg


# ---------------------------------------------------------------------------
# Lab-specific helpers driven by the config (formerly hard-coded in the steps)
# ---------------------------------------------------------------------------

def rewrite_path(path, mouse_id: str, rules) -> str:
    """Apply `{mouse_regex, from, to}` substring rewrites to a path (first matching rule wins).

    Used where some mice's data live under another user's folder (e.g. MH* sessions under
    Myriam_Hamon/ instead of Axel_Bisi/ on the NAS). Empty or missing rules = no change.
    """
    path = str(path)
    for rule in rules or []:
        if re.search(rule["mouse_regex"], mouse_id):
            return path.replace(rule["from"], rule["to"])
    return path


def overstrike_timespans(cfg: dict, mouse_id: str, session_name: str | None = None):
    """Time spans (s, from recording start) to blank with OverStrike for this session, or []."""
    spans = cfg.get("overstrike", {}).get("timespans") or {}
    key = session_name if session_name in spans else mouse_id
    return [tuple(float(x) for x in s) for s in spans.get(key, [])]
