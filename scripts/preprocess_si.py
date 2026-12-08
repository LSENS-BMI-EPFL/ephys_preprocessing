"""
Backwards-compatible shim: the pipeline now lives in ephys_preprocessing/pipeline.py
(command `ephys-preprocess`). Kept so that existing SLURM scripts doing
`from scripts.preprocess_si import main` keep working.
"""
from ephys_preprocessing.pipeline import cli, find_catgt_folder, main, resolve_processed_dir, run  # noqa: F401

if __name__ == "__main__":
    cli()
