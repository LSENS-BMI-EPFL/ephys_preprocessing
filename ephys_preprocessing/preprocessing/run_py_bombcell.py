import os
import re
import pathlib
from loguru import logger
import bombcell as bc
import yaml

import ephys_preprocessing
from ephys_preprocessing.utils.readSGLX import readMeta
from ephys_preprocessing.utils.ephys_utils import check_if_valid_recording, extract_ks_version, get_exp_datetime
from ephys_preprocessing.utils.phylib_utils import load_phy_model

def main(input_dir, config):

    catgt_epoch_name = os.path.basename(input_dir)
    epoch_name = catgt_epoch_name.lstrip('catgt_')
    mouse_id = epoch_name.split('_')[0]
    date = get_exp_datetime(input_dir)

    ## Get epoch number and run name
    #epoch_names = [
    #    e for e in os.listdir(input_dir)
    #    if not (
    #            e.startswith(".")
    #            or e.endswith("log")
    #    )
    #    and 'catgt_' in e
    #]
    #epoch_names = [e for e in os.listdir(input_dir)]
#
    #if not epoch_names:
    #    raise FileNotFoundError(f"No epoch directory found in {input_dir}")
#
    #epoch_name = epoch_names[0]

    probe_folders = [f for f in os.listdir(input_dir) if 'imec' in f]
    probe_ids = [f[-1] for f in probe_folders]

    # Perform computations for each probe separately
    for probe_id in sorted(probe_ids):

        if int(probe_id) == 4 or probe_id == '4' or probe_id == 4:
            pass
        else:
            continue

        # Check if probe recording is valid
        mouse_id = next(
            p for p in epoch_name.split("_")
            if re.fullmatch(r"[A-Za-z]{2}\d{3}", p)
        )
        if not check_if_valid_recording(config, mouse_id, probe_id, date):
            continue


        probe_folder = '{}_imec{}'.format(epoch_name, probe_id)
        probe_path = os.path.join(input_dir, probe_folder)

        kilosort_folders = pathlib.Path(probe_path).glob('kilosort*')

        if mouse_id.startswith('AB') or mouse_id.startswith('MH'):
            kilosort_folders = [f for f in kilosort_folders if f.name == 'kilosort4']

        # Run bombcell for all kilosort folders
        for kilosort_folder in kilosort_folders:

            # Set paths
            ks_name = kilosort_folder.name
            kilosort_version = extract_ks_version(ks_name)
            if (mouse_id.startswith('AB') or mouse_id.startswith('MH')) and ks_name == 'kilosort2':     #legacy org
                kilosort_path = os.path.join(kilosort_folder)
            else:
                kilosort_path = os.path.join(kilosort_folder, 'sorter_output')       #default spikeinterface orc
            save_path = os.path.join(kilosort_path, 'bombcell')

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

                if not (os.path.exists(path_to_apbin) and os.path.exists(path_to_meta)):
                    input_dir = pathlib.Path(str(input_dir).replace('catgt_',''))
                    input_dir = pathlib.Path(str(input_dir).replace('tcat','t0'))
                    apbin_fname = apbin_fname.replace('tcat','t0')
                    meta_fname = meta_fname.replace('tcat','t0')
                    path_to_apbin = os.path.join(input_dir, probe_folder, apbin_fname)
                    path_to_meta = os.path.join(input_dir, probe_folder, meta_fname)

                # If paths still don't exist, log error and skip
                if not os.path.exists(path_to_apbin) or not os.path.exists(path_to_meta):
                    logger.error(f"Raw data files not found for probe {probe_id} at {path_to_apbin} and {path_to_meta}. Skipping bombcell {ks_name}")
                    continue

            # Load metadata
            logger.info("Getting parameters for Bombcell and updating them. Nullifying presence ratio metric for GOOD units.")
            param = bc.get_default_parameters(kilosort_path,
                                              raw_file=path_to_apbin,
                                              meta_file=path_to_meta,
                                              kilosort_version=kilosort_version,
                                              gain_to_uV=500) #hard-coded because imChan0apGain is missing in older recordings -> errors from bombcell

            meta_dict = readMeta(pathlib.Path(path_to_apbin))
            probe_type_for_bc = ephys_preprocessing.utils.readSGLX.get_neuropixel_version_from_meta(meta_dict)
            assert probe_type_for_bc in [1,2], "probe type is not 1 or 2 for bombcell"
            param.update({'savePlots':True, 'plotDetails':False, #TODO: remove for global
                          'computeDrift':True, 'minPresenceRatio':0.0,
                          'computeDistanceMetrics':True,
                          'nRawSpikesToExtract':1000, 'saveMultipleRaw':True,
                          'computeTimeChunks':False,
                          'probeType':probe_type_for_bc}) #todo:check probe type
            logger.info('Running bombcell for IMEC probe {}.'.format(probe_id))
            # Compute quality metrics
            try:

                quality_metrics, param, unit_type, unit_type_string, = bc.run_bombcell(kilosort_path, save_path, param)

                # Compute ephys properties for cell type classification
                ephys_param = bc.get_ephys_parameters(kilosort_path)

                # Compute all ephys properties - now defaults to ks_dir/bombcell
                ephys_properties, ephys_param = bc.run_all_ephys_properties(kilosort_path,
                                                                            param=param, #was ephys_param,
                                                                            save_path=save_path)


            except Exception as e:
                logger.error(f'Bombcell failed :{e}')
                logger.exception("Bombcell failed")

            # cluster_info table creation for Phy
            logger.info('Creating cluster_info table for IMEC probe {}.'.format(probe_id))
            phy_model = load_phy_model(os.path.join(kilosort_path, 'params.py'))
            phy_model.create_metrics_dataframe()
            phy_model.save_metrics_tsv(os.path.join(kilosort_path, 'cluster_info.tsv'))


    return

if __name__ == '__main__':
    input_dir = '/home/lebert/lsens_srv/analysis/Jules_Lebert/data/JL007/JL007_20250603_150143/Ephys/'
    config_file = '/home/lebert/code/spikesorting_pipeline/spikeinterface_preprocessing/ephys_preprocessing/scripts/preprocess_config_si.yaml'
    with open(config_file, 'r') as f:
        config = yaml.load(f, Loader=yaml.FullLoader)
    main(input_dir, config)