import os
import shutil
import re
import tempfile
from pathlib import Path
from loguru import logger
import numpy as np
import yaml
import spikeinterface.extractors as se
import spikeinterface.full as si

import spikeinterface.preprocessing as spre
from spikeinterface.exporters import export_to_ibl_gui, export_to_phy
from spikeinterface.core import ChannelSparsity
from spikeinterface.extractors import read_kilosort_as_analyzer

from ephys_preprocessing.utils.ephys_utils import check_if_valid_recording, get_exp_datetime, probe_selected
from ephys_preprocessing.preprocessing.get_artifact_times import run_tprime_alignment
from ephys_preprocessing.preprocessing.spikeinterface_modules.artifact_correction import artifact_correction


def read_spikeglx_top_level(probe_path, stream_id):
    """
    Read the probe recording from the top level of the probe folder only.
    neo scans folders recursively, so old .ap.bin/.meta files in subfolders (e.g. _archive) are read as
    extra segments or duplicate streams. The top-level .ap.bin and its .meta are symlinked into a temporary
    folder and read from there.
    """
    probe_path = Path(probe_path)
    bin_files = sorted(probe_path.glob('*.ap.bin'))
    if len(bin_files) != 1:
        raise RuntimeError(f'Expected one .ap.bin at the top level of {probe_path}, found {[f.name for f in bin_files]}')
    bin_file = bin_files[0]
    meta_file = bin_file.with_suffix('.meta')
    if not meta_file.exists():
        raise FileNotFoundError(f'No .meta file for {bin_file}')
    link_dir = Path(tempfile.mkdtemp(prefix='sglx_'))
    for f in (bin_file, meta_file):
        (link_dir / f.name).symlink_to(f)
    logger.info(f'Reading {bin_file.name} (top level only) via {link_dir}')
    return se.read_spikeglx(link_dir, stream_id=stream_id)


def main(input_dir, config):
    # epoch_name = os.listdir(input_dir)[0]
    input_dir = Path(input_dir)
    date = get_exp_datetime(input_dir)
    epoch_name = list(input_dir.glob('catgt*'))[0].name

    # Get epoch number and run name
    epoch_names = [
        e for e in os.listdir(input_dir)
        if not (
                e.startswith(".")
                or e.endswith("log")
        )
        and 'catgt_' in e
    ]

    if not epoch_names:
        raise FileNotFoundError(f"No epoch directory found in {input_dir}")

    epoch_name = epoch_names[0]

    probe_folders = (input_dir / epoch_name).glob("*imec*")
    probe_folders = [str(p) for p in probe_folders]
    logger.info('Data to spike-sort: {}'.format(probe_folders))
    n_probes = len(probe_folders)

    sorter_configs = config['sorters']

    if 'kilosort2' in sorter_configs['sorter_list']:
        si.Kilosort2Sorter.set_kilosort2_path(sorter_configs['kilosort2']['sorter_path'])

    for probe_id in range(n_probes):

        if not probe_selected(probe_id):
            continue

        # Check if probe recording is valid
        mouse_id = next(
            p for p in epoch_name.split("_")
            if re.fullmatch(r"[A-Za-z]{2}\d{3}", p)
        )
        if not check_if_valid_recording(config, mouse_id, probe_id, date):
            print(mouse_id, probe_id, date, 'skipped')
            continue


        probe_folder = '{}_imec{}'.format(epoch_name.replace('catgt_', ''), probe_id)
        #probe_folder = '{}_imec{}'.format(epoch_name, probe_id)
        probe_path = os.path.join(input_dir, epoch_name, probe_folder)
        preprocessed_path = Path(probe_path) / 'preprocess'
        overwrite_preprocessed = config['sorters']['overwrite_preprocessed']

        # Never re-sort over existing sorter output: move it out of the probe folder first to re-sort
        existing_sorter_folders = [Path(probe_path) / s for s in sorter_configs['sorter_list'] if (Path(probe_path) / s).exists()]
        if existing_sorter_folders:
            logger.warning(f'Sorter output already exists for probe {probe_id}: {existing_sorter_folders}. Skipping sorting.')
            continue

        if preprocessed_path.exists() and any(preprocessed_path.iterdir()) and not overwrite_preprocessed:
            recording = si.load_extractor(preprocessed_path) #TODO: this throws an error
        else:
            # Get recording
            recording = read_spikeglx_top_level(probe_path, stream_id=f'imec{probe_id}.ap')

            # Preprocessing steps before spike sorting
            # --------------------------------------
            if config['artifact_correction']['do']:
                logger.info('Correcting magnetic artifact before sorting...')

                artifact_times = run_tprime_alignment(
                    input_dir=input_dir,
                    probe_id=probe_id,
                    force_rerun=True,
                    tprime_config=config['tprime'],
                )
                #recording = artifact_correction(
                #    recording=recording,
                #    artifact_times=artifact_times,
                #    window_ms=config['artifact_correction']['window_ms'],
                #)

                artifact_times_frame = artifact_times * recording.sampling_frequency
                recording = si.remove_artifacts(
                    recording, 
                    list_triggers=artifact_times_frame,
                    ms_before=config['artifact_correction']['ms_before'],
                    ms_after=config['artifact_correction']['ms_after'],
                    mode=config['artifact_correction']['mode'],
                )

            # Drift correction before sorting to avoid problem on the clusters
            # where drift correction hangs forever (kilosort4)
            if config['drift_correction']['do']:
                logger.info('Correcting drift before sorting...')
                # Dead (flat) channels have a zero noise level, i.e. a zero detection threshold, which makes peak
                # detection divide by zero. Floor them at the median noise level in the cached noise levels that
                # correct_motion reuses: they then yield no peaks. The traces are unchanged.
                noise_levels = si.get_noise_levels(recording, return_in_uV=False)
                flat = noise_levels <= 0
                if flat.any():
                    logger.warning(f'Probe {probe_id}: {flat.sum()} channel(s) with zero noise level '
                                   f'{list(recording.channel_ids[flat])}, floored at the median for motion estimation.')
                    noise_levels = noise_levels.copy()
                    noise_levels[flat] = np.median(noise_levels[~flat])
                    recording.set_property('noise_level_mad_raw', noise_levels)
                recording = si.correct_motion(
                    recording=recording,
                    preset=config['drift_correction']['preset'],
                    **config['sorters']['job_kwargs']
                )

            logger.info('Saving artifact/drift preprocessed recording raw data')
            recording = recording.save(
                folder = preprocessed_path,
                format='binary',
                overwrite=True,
                **config['sorters']['job_kwargs'],
            )


        # Run spike sorting
        for sorter in sorter_configs['sorter_list']:


            folder = Path(probe_path) / sorter

            logger.info(f'Running {sorter} for IMEC probe {probe_id}')
            sorting = si.run_sorter(
                sorter_name=sorter,
                recording=recording,
                remove_existing_folder=True,
                folder=folder,
                verbose=True,
                singularity_image=sorter_configs[sorter]["singularity_image"],
                **sorter_configs[sorter]['sorter_params'],
            )

if __name__ == "__main__":
    input_dir = Path('/Volumes/Petersen-Lab/analysis/Axel_Bisi/data/PB191/PB191_20241210_110601/Ephys/')
    config_file = '/Users/lebert/home/code/preprocessing_tools/ephys_preprocessing/ephys_preprocessing/preprocessing/preprocess_config_si.yaml'
    with open(config_file, 'r') as f:
        config = yaml.load(f, Loader=yaml.FullLoader)


    raw_path = Path('/Volumes/Petersen-Lab/data/PB191/Recording/Ephys/PB191_20241210_110601/PB191_g0')
    stream_names = stream_names, stream_ids = si.get_neo_streams('spikeglx', raw_path)
    rec = si.read_spikeglx(raw_path, "imec2.ap")
    print(rec)

    main(input_dir, config)
