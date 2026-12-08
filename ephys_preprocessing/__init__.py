"""Neuropixels preprocessing pipeline (see ephys_preprocessing.pipeline)."""
from importlib import metadata as _metadata

try:
    __version__ = _metadata.version("ephys-preprocessing")
except _metadata.PackageNotFoundError:  # running from a source tree that is not installed
    __version__ = "unknown"
