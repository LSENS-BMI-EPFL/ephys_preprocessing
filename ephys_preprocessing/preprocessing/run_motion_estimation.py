#! /usr/bin/env/python3
"""
@author: Axel Bisi
@project: EphysUtils
@file: run_motion_estimation.py
@time: 8/2/2023 5:31 PM
"""
import os
import sys
import re
sys.path.append(os.path.dirname(os.path.abspath(__file__)))
sys.path.append(os.path.dirname(__file__))
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))
import pathlib
from loguru import logger

from ephys_preprocessing.utils import motion_utils
from ephys_preprocessing.config import rewrite_path
from ephys_preprocessing.utils.ephys_utils import check_if_valid_recording, get_exp_datetime, probe_selected


def main(input_dir, config):
    """
    Run motion estimation on processed data.
    :param input_dir:  path to preprocessed data
    :param config:  config dict
    :return:
    """

    date = get_exp_datetime(input_dir)
    catgt_epoch_name = os.path.basename(input_dir)
    epoch_name = catgt_epoch_name.lstrip('catgt_')

    probe_folders = [f for f in os.listdir(os.path.join(input_dir)) if 'imec' in f]
    logger.info('Input dir: {}'.format(input_dir))
    logger.info('Data to process: {}'.format(sorted(probe_folders)))
    n_probes = len(probe_folders)

    # Probe ids from the probe folder names (<run>_imec<id>): every probe, or only the probes selected for this task
    # (EPHYS_PROBES, see ephys_utils.probe_selected). Outputs go to each probe's own folder (<probe folder>/<preset>).
    probe_ids = sorted(int(m.group(1)) for m in (re.search(r'imec(\d+)$', f) for f in probe_folders) if m)
    for probe_id in probe_ids:
        if not probe_selected(probe_id):
            logger.info(f'Probe {probe_id} not selected for this task, skipped')
            continue
        logger.info(f'Processing probe {probe_id}')

        # Check if probe recording is valid
        mouse_id = next(p for p in epoch_name.split("_") if re.fullmatch(r"[A-Za-z]{2}\d{3}", p)) #mouse_id formats XX123
        if not check_if_valid_recording(config, mouse_id, probe_id, date):
            print(mouse_id, probe_id, date, 'skipped')
            continue

        probe_folder = '{}_imec{}'.format(epoch_name.replace('catgt_', ''), probe_id)
        probe_path = os.path.join(input_dir, epoch_name, probe_folder)
        probe_path = os.path.join(input_dir, probe_folder)
        probe_path = rewrite_path(probe_path, mouse_id, config.get('data_dir_rewrites'))

        #bin_file_name = [f for f in os.listdir(probe_path) if 'ap.bin' in f][0]
        #bin_path = pathlib.Path(os.path.join(probe_path, bin_file_name))
        #bin_path = str(bin_path).replace("_corrected", "") # not using the corrected version here

        # Run motion estimation pipeline
        preset = config['motion']['preset']
        out_path = pathlib.Path(os.path.join(probe_path, preset))
        out_path = rewrite_path(out_path, mouse_id, config.get('motion_output_rewrites'))

        stream_name = f'imec{probe_id}.ap'
        logger.info(f"Running motion estimation pipeline ({preset}) on probe {probe_id} at {probe_path}")
        #if not os.path.exists(out_path):
        motion_utils.run(folder_path=probe_path,
                         stream_name=stream_name,
                         output_folder=out_path,
                         preset=preset,
                         use_lfp=False,
                         overwrite=True)

    return


if __name__ == '__main__':
    main()
