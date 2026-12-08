#! /usr/bin/env/python3
"""
@author: Axel Bisi
@project: EphysUtils
@file: run_tprime.py
@time: 8/2/2023 8:02 PM
"""

# Imports
import os
import sys
import subprocess
import webbrowser
import pathlib
import numpy as np
from loguru import logger

from ephys_preprocessing.utils import readSGLX
from ephys_preprocessing.utils.ephys_utils import flatten_list, check_if_valid_recording, get_exp_datetime, probe_selected, get_selected_probes


def main(input_dir, config):
    """
    Run TPrime on processed and spike-sorted/curated ephys data.
    This aligns task events and spike times to the same time base.
    :param input_dir:  path to CatGT processed ephys data
    :param config:  config dict
    :return:
    """

    catgt_epoch_name = pathlib.Path(input_dir).name
    date = get_exp_datetime(input_dir)
    # Create output folder with aligned event times
    path_dest = os.path.join(input_dir, 'sync_event_times')
    pathlib.Path(path_dest).mkdir(parents=True, exist_ok=True)

    # Get epoch name and run name
    epoch_name = catgt_epoch_name[6:]  # MOUSENAME_gX
    mouse_id = epoch_name.split('_')[0]

    # Get synchronization period
    sglx_metafile_path = os.path.join(input_dir, '{}_tcat.nidq.meta'.format(epoch_name))
    print(sglx_metafile_path)
    sglx_meta_dict = readSGLX.readMeta(pathlib.Path(sglx_metafile_path))

    # Use specified syncperiod if available, otherwise use default
    if sglx_meta_dict['syncSourcePeriod'] is None:
        syncperiod = float(config['tprime']['syncperiod'])
    else:
        syncperiod = float(sglx_meta_dict['syncSourcePeriod'])

    # Get number of probes
    probe_folders = [f for f in os.listdir(input_dir) if 'imec' in f]
    n_probes = len(probe_folders)

    valid_probes = []   # probes whose spike times are aligned in this run
    sorted_probes = []  # all valid probes with spike times (any valid probe if a selection is set): reference probe candidates
    for probe_id in range(n_probes):

        if not check_if_valid_recording(config, mouse_id, probe_id, date):
            continue

        # With a probe selection, other probes may still be sorting in parallel tasks: the reference probe is then
        # chosen among valid probes (only its sync edge file is needed), not among probes with spike times
        if get_selected_probes() is not None:
            sorted_probes.append(probe_id)

        probe_folder = '{}_imec{}'.format(epoch_name, probe_id)

        meta_fname = f'{epoch_name}_tcat_corrected.imec{probe_id}.ap.meta'
        path_to_meta = os.path.join(input_dir, probe_folder, meta_fname)

        if not (os.path.exists(path_to_meta)):
            logger.warning('Files with _corrected suffix missing. Using _tcat files.')
            meta_fname = f'{epoch_name}_tcat.imec{probe_id}.ap.meta'
            path_to_meta = os.path.join(input_dir, probe_folder, meta_fname)

        # Read sampling rate #todo:clean up
        try:
            meta_full_path = pathlib.Path(path_to_meta)
            ap_meta_dict = readSGLX.readMeta(meta_full_path)
            imSampRate = float(ap_meta_dict['imSampRate'])  # probe-specific

        except KeyError as err:
            meta_full_path = pathlib.Path(str(path_to_meta).replace('catgt_', ''))
            meta_full_path = pathlib.Path(str(meta_full_path).replace('_tcat', '_t0'))
            ap_meta_dict = readSGLX.readMeta(meta_full_path)
            imSampRate = float(ap_meta_dict['imSampRate'])  # probe-specific

            logger.warning('No imSampRate found in meta file: {}. Using other file: {}'.format(path_to_meta, meta_full_path))

        kilosort_folders = (pathlib.Path(input_dir) / probe_folder).glob('kilosort*')

        if mouse_id.startswith('AB') or mouse_id.startswith('MH'):
            kilosort_folders = [f for f in kilosort_folders if f.name == 'kilosort4']

        for kilosort_folder in kilosort_folders:

            if get_selected_probes() is None and (kilosort_folder / 'sorter_output' / 'spike_times.npy').exists():
                sorted_probes.append(probe_id)
            if not probe_selected(probe_id):
                continue

            try:
                logger.info('Converting IMEC probe {} spike times to seconds for {}.'.format(probe_id, kilosort_folder.name))

                # Load spike times and convert in seconds
                spike_times = np.load(kilosort_folder / 'sorter_output' / 'spike_times.npy')
                spike_times_sec = spike_times / imSampRate
                path_to_spikes = kilosort_folder / 'sorter_output' / 'spike_times_sec.npy'
                np.save(path_to_spikes, spike_times_sec)
                valid_probes.append(probe_id)

            # If no spike times, skip probe
            except FileNotFoundError as e:
                logger.warning('No spike times for IMEC probe {} for {}: either spike sorting missing or invalid recording.'.format(probe_id, kilosort_folder.name))

    # Write TPrime command line
    nidq_stream_idx = 10  # arbitrary index number

    ## Set path to reference alignment probe
    # First check default reference probe is included in sorted probes (all probes, not only the selected ones)
    if config['tprime']['default_tostream_probe'] not in sorted_probes:
        default_tostream_probe = config['tprime']['default_tostream_probe'] + 1  # else use next one
    else:
        default_tostream_probe = config['tprime']['default_tostream_probe']

    path_ref_probe = os.path.join(input_dir, '{}_imec{}'.format(epoch_name, default_tostream_probe))
    ref_probe_edges_file = '{}_tcat_corrected.imec{}.ap.xd_{}_6_500.txt'.format(epoch_name,
                                                                                default_tostream_probe,
                                                                                int(ap_meta_dict[
                                                                                        'nSavedChans']) - 1)
    ref_probe_edge_path = os.path.join(path_ref_probe, ref_probe_edges_file)
    if not os.path.exists(ref_probe_edge_path):
        ref_probe_edges_file = '{}_tcat.imec{}.ap.xd_{}_6_500.txt'.format(epoch_name,
                                                                                    default_tostream_probe,
                                                                                    int(ap_meta_dict[
                                                                                            'nSavedChans']) - 1)
        ref_probe_edge_path = os.path.join(path_ref_probe, ref_probe_edges_file)

    # Set reference streams
    if sys.platform.startswith('win'):
        Tprime_fullpath = 'Tprime'
        shell = True
    elif sys.platform.startswith('linux'):
        Tprime_fullpath = config['tprime']['tprime_path']
        Tprime_fullpath = Tprime_fullpath.replace('\\', '/') + "/runit.sh"
        shell = False
    else:
        raise NotImplementedError('OS not recognised')

    command = [Tprime_fullpath,
               '-syncperiod={}'.format(syncperiod),                                         # arg: reference data stream edge times (IMEC 0)
               '-tostream={}'.format(ref_probe_edge_path),   # arg: stream index, sync pulse edge times
               '-fromstream={},{}'.format(nidq_stream_idx,
                                          os.path.join(input_dir, epoch_name + '_tcat.nidq.xa_0_0.txt'))
               ]


    # Add edge times & spike times for included each probe
    for probe_id in valid_probes:
        logger.info('Adding IMEC probe {} spike times sync arguments'.format(probe_id))

        probe_folder = '{}_imec{}'.format(epoch_name, probe_id)
        probe_folder_path = os.path.join(input_dir, probe_folder)

        probe_edgetime_files = [f for f in os.listdir(probe_folder_path) if 'ap.xd' in f]

        command.append('-fromstream={},{}'.format(probe_id,
                                                  os.path.join(probe_folder_path,
                                                               probe_edgetime_files[
                                                                   0])))  # stream index, edge times (probe)

        kilosort_folders = [ks.name for ks in pathlib.Path(probe_folder_path).glob('kilosort*')]
        for kilosort_folder in kilosort_folders:
            command.append('-events={},{},{}'.format(probe_id,
                                                 os.path.join(probe_folder_path, kilosort_folder, 'sorter_output', 'spike_times_sec.npy'),
                                                 os.path.join(probe_folder_path,  # save in original imec folder
                                                              '{}_imec{}_{}_spike_times_sec_sync.npy'.format(epoch_name,
                                                                                                          probe_id,
                                                                                                          kilosort_folder))))  # stream index, spike times
            command.append('-events={},{},{}'.format(probe_id,
                                                 os.path.join(probe_folder_path, kilosort_folder, 'sorter_output', 'spike_times_sec.npy'),
                                                 os.path.join(path_dest,  # save AGAIN along other aligned event times
                                                              '{}_imec{}_{}_spike_times_sec_sync.npy'.format(epoch_name,
                                                                                                          probe_id,
                                                                                                          kilosort_folder))))

    # Extract mouse name from input_dir
    mouse_name = pathlib.Path(input_dir).parents[2].name

    # Determine which event name to use for channel 4: context_transition or valve_times
    use_context_transition = mouse_name.startswith(('JL', 'PB'))
    event_name_ch4_on = 'context_transition_on' if use_context_transition else 'valve_times'
    event_name_ch4_off = 'context_transition_off' if use_context_transition else None  # xia only for context transitions

    # Define channel mappings for different setups
    # TODO make it dynamic for different tasks (context/learning)
    SETUP_CONFIGS = {
        543: {  # Myri's setup
            'name': 'Myri setup',
            'channels': {
                'trial_start_times': 1,
                'whisker_stim_times': 2,
                'piezo_licks': 3,
                event_name_ch4_on: 4,
                'cam0_frame_times': 5,
                'cam1_frame_times': 6,
                'auditory_stim_times': 7
            }
        },
        'default': {  # Axel's setup
            'name': 'Axel setup',
            'channels': {
                'trial_start_times': 1,
                'auditory_stim_times': 2,
                'whisker_stim_times': 3,
                event_name_ch4_on: 4,
                'cam0_frame_times': 5,
                'cam1_frame_times': 6,
                'piezo_licks': 7
            }
        }
    }

    # Add context_transition_off if using context transitions
    if use_context_transition:
        SETUP_CONFIGS[543]['channels']['context_transition_off'] = 4  # Using xia_4_0
        SETUP_CONFIGS['default']['channels']['context_transition_off'] = 4  # Using xia_4_0

    # Get setup configuration
    setup_sn = float(ap_meta_dict['imDatBsc_sn'])
    setup_config = SETUP_CONFIGS.get(setup_sn, SETUP_CONFIGS['default'])
    print(f"{setup_config['name']}")

    # Build event commands
    event_commands = []
    for event_name, channel in setup_config['channels'].items():
        # Special handling for context transition off which uses xia instead of xa
        if event_name == 'context_transition_off':
            channel_file = f'{epoch_name}_tcat.nidq.xia_{channel}_0.txt'
        else:
            channel_file = f'{epoch_name}_tcat.nidq.xa_{channel}_0.txt'
            
        event_commands.append(
            '-events={},{},{}'.format(
                nidq_stream_idx,
                os.path.join(input_dir, channel_file),
                os.path.join(path_dest, f'{event_name}.txt')
            )
        )

    # With a probe selection, keep existing task event files (only the selected probes are re-aligned)
    event_files = [os.path.join(path_dest, f'{event_name}.txt') for event_name in setup_config['channels']]
    if get_selected_probes() is not None and all(os.path.exists(f) for f in event_files):
        logger.info(f'Probe selection {sorted(get_selected_probes())}: task event files exist in {path_dest}, not re-written.')
    else:
        command.extend(event_commands)

    logger.info('TPrime command line will run: {}'.format(list(flatten_list(command))))

    logger.info('Running TPrime to align task events and spike times.')
    subprocess.run(list(flatten_list(command)), shell=shell, cwd=config['tprime']['tprime_path'])

    # logger.info('Opening TPrime log file at: {}'.format(os.path.join(config['tprime_path'], 'Tprime.log')))
    # webbrowser.open(os.path.join(config['tprime']['tprime_path'], 'Tprime.log'))

    return

