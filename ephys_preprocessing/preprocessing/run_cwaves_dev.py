#! /usr/bin/env/python3
"""
@author: Axel Bisi
@project: EphysUtils
@file: run_cwaves.py
@time: 8/2/2023 11:13 PM
"""

# Imports
import os
import re
import sys
import pathlib
import subprocess
import pandas as pd
import numpy as np
from loguru import logger


def main(input_dir, config):
    """
    Run C_Waves on preprocessed spike data.
    This computes mean waveforms and SNR for each cluster identified by Kilosort.
    This does not need synchronization with task events as we're just looking at mean waveforms.
    :param input_dir:
    :param config:
    :return:
    """

    catgt_epoch_name = os.path.basename(input_dir)
    epoch_name = catgt_epoch_name.lstrip('catgt_')
    mouse_id = epoch_name.split('_')[0]

    probe_folders = [f for f in os.listdir(input_dir) if 'imec' in f]
    # Extract full numeric probe id (handles imec0..imec9 and imec10+)
    probe_ids = sorted({re.search(r'imec(\d+)', f).group(1) for f in probe_folders}, key=int)

    # Run C_Waves for each probe
    for probe_id in probe_ids:

        probe_folder = '{}_imec{}'.format(epoch_name, probe_id)

        kilosort_folders = (pathlib.Path(input_dir) / probe_folder).glob('kilosort*')

        if mouse_id.startswith('AB') or mouse_id.startswith('MH'):
            kilosort_folders = [f for f in kilosort_folders if f.name == 'kilosort4']

        for kilosort_folder in kilosort_folders:
            # Create output folder
            path_cwave_output = kilosort_folder / 'sorter_output' / 'cwaves'
            path_cwave_output.mkdir(parents=True, exist_ok=True)

            # Path to probe binary file
            apbin_fname = f'{epoch_name}_tcat_corrected.imec{probe_id}.ap.bin'
            meta_fname = f'{epoch_name}_tcat_corrected.imec{probe_id}.ap.meta'
            path_to_apbin = os.path.join(input_dir, probe_folder, apbin_fname)
            path_to_meta = os.path.join(input_dir, probe_folder, meta_fname)

            if not (os.path.exists(path_to_apbin) and os.path.exists(path_to_meta)):
                logger.warning('Files with _corrected suffix missing. Using _tcat files.')
                apbin_fname = f'{epoch_name}_tcat.imec{probe_id}.ap.bin'
                meta_fname = f'{epoch_name}_tcat.imec{probe_id}.ap.meta'
                path_to_apbin = os.path.join(input_dir, probe_folder, apbin_fname)
                path_to_meta = os.path.join(input_dir, probe_folder, meta_fname)

            # Prepare spike data for C_Waves
            path_input_files = kilosort_folder / 'sorter_output'

            # Create cluster table: incl. peak channel id. Need table row number <-> cluster_id equivalence (hence reindexing below).
            try:
                clus_info = pd.read_csv(os.path.join(path_input_files, 'cluster_info.tsv'),  # <- assumes Phy performed
                                        sep='\t')
            except FileNotFoundError:
                logger.warning(f'Skipping probe. No spike sorting at {path_input_files} or cluster_info.tsv file missing.')
                continue

            clus_info.set_index(keys='cluster_id', drop=False, inplace=True)  # set index to cluster_id

            # Track which cluster_ids are real (present in cluster_info.tsv) vs. padding
            # added below to satisfy C_Waves' requirement of contiguous row indices [0, N-1].
            original_cluster_ids = set(clus_info.cluster_id)

            clus_table = clus_info.reindex(range(np.max(clus_info.cluster_id) + 1),
                                        fill_value=0,
                                        copy=True)  # reindex with missing cluster ids
            clus_table = clus_table[['n_spikes', 'ch']]

            # Sanity check: clus_table.index must be positional (0..N-1) since we later
            # use np.delete(..., axis=0) with these index values directly as row positions.
            assert list(clus_table.index) == list(range(len(clus_table))), \
                'clus_table index must be a contiguous RangeIndex for row-position alignment with mean_waveforms.npy'

            path_clus_table = os.path.join(path_input_files, 'clus_table.npy')
            np.save(path_clus_table, np.array(clus_table.values, dtype=np.uint32))

            # Cluster time: spike timestamp (in samples) for each spikes
            spk_times = np.load(os.path.join(path_input_files, 'spike_times.npy'))
            spk_times_df = pd.DataFrame(spk_times, columns=['ts'])  # timestamps col

            # Set negative times to zero, and report how many were changed.
            # TODO: future C_Waves versions may not require this step (observed with Kilosort4)
            n_negative = int((spk_times_df['ts'] < 0).sum())
            spk_times_df.loc[spk_times_df['ts'] < 0, 'ts'] = 0
            logger.info(f'Negative spike times set to zero: {n_negative}')

            path_clus_time = os.path.join(path_input_files, 'clus_time.npy')
            clus_time_array = np.array(spk_times_df['ts'].values).astype(dtype=np.uint64)       # older syntax to convert negative int into unsigned
            np.save(path_clus_time, clus_time_array)

            # Cluster label: Cluster id for each spike event
            spk_clusters = np.load(os.path.join(path_input_files, 'spike_clusters.npy'))
            spk_clusters_df = pd.DataFrame(spk_clusters, columns=['cluster'])
            path_clus_lbl = os.path.join(path_input_files, 'clus_lbl.npy')
            np.save(path_clus_lbl, np.array(spk_clusters_df['cluster'].values, dtype=np.uint32))

            # Write C_Waves command
            if sys.platform.startswith('win'):
                C_waves_fullpath = 'C_waves'
                shell = True
            elif sys.platform.startswith('linux'):
                C_waves_fullpath = config['cwaves_path']
                C_waves_fullpath = C_waves_fullpath.replace('\\', '/') + "/runit.sh"
                shell = False
            else:
                raise NotImplementedError('OS not recognised')

            command = [C_waves_fullpath,
                    '-spikeglx_bin={}'.format(path_to_apbin),
                    '-clus_table_npy={}'.format(path_clus_table),
                    '-clus_time_npy={}'.format(path_clus_time),
                    '-clus_lbl_npy={}'.format(path_clus_lbl),
                    '-dest={}'.format(path_cwave_output),
                    '-samples_per_spike={}'.format(config['samples_per_spike']),
                    '-pre_samples={}'.format(config['pre_samples']),
                    '-num_spikes={}'.format(config['num_spikes']),
                    '-snr_radius_um={}'.format(config['snr_radius']) # requires snsGeomMap metadata entry, otherwise use -sns_radius
                    ]
            logger.info('C_waves command line will run: {}'.format(command))

            logger.info('Running C_waves for IMEC probe {}.'.format(probe_id))
            result = subprocess.run(command, shell=shell, cwd=config['cwaves_path'])

            if result.returncode != 0:
                logger.error(
                    f'C_Waves failed for probe {probe_id} (exit code {result.returncode}). '
                    f'Check C_Waves.log in {config["cwaves_path"]}.'
                )
                continue

            logger.info('C_waves log file at {}'.format(os.path.join(config['cwaves_path'], 'C_Waves.log')))

            # Remove padding rows (added above to satisfy C_Waves' contiguous-index requirement),
            # then resave mean_waveforms.npy so its row order matches cluster_info.tsv exactly.
            try:
                mean_waveforms = np.load(os.path.join(path_cwave_output, 'mean_waveforms.npy'))

                # Rows to drop = cluster_ids injected by reindex that were not in the
                # original cluster_info.tsv. This avoids misclassifying real clusters
                # that happen to have n_spikes == 0 and ch == 0 as padding.
                padding_ids = [cid for cid in clus_table.index if cid not in original_cluster_ids]

                if mean_waveforms.shape[0] != len(clus_table):
                    logger.warning(
                        f'mean_waveforms.npy row count ({mean_waveforms.shape[0]}) does not match '
                        f'clus_table row count ({len(clus_table)}) for probe {probe_id}. Skipping row removal.'
                    )
                else:
                    mean_waveforms = np.delete(mean_waveforms, padding_ids, axis=0)
                    np.save(os.path.join(path_cwave_output, 'mean_waveforms.npy'), mean_waveforms)
                    logger.info(
                        f'Removed {len(padding_ids)} padding rows from mean_waveforms.npy for probe {probe_id}. '
                        f'Remaining rows: {mean_waveforms.shape[0]} (== {len(original_cluster_ids)} real clusters).'
                    )
            except Exception as err:
                logger.error(f"Error matching cluster indices in mean_waveforms.npy with cluster_info.tsv file: {err}")
                continue

    return