#! /usr/bin/env/python3
"""
@author: Axel Bisi
@project: EphysUtils
@file: run_catgt.py
@time: 8/2/2023 4:39 PM
"""


# Imports
import os
import sys
import subprocess
from ephys_preprocessing.utils.ephys_utils import flatten_list
import webbrowser
from loguru import logger

# Used when the config has no catgt.args (older configs): the full argument set of the 2024-2026 dataset.
DEFAULT_ARGS = ['-prb_fld', '-prb_miss_ok', '-t=0,0', '-t_miss_ok', '-startsecs=0.0', '-ni', '-ap', '-lf',
                '-lffilter=butter,12,1,500', '-apfilter=butter,12,300,10000', '-prb=0:6',
                '-xa=0,0,0,1,0,0', '-xa=0,0,1,4,0,0', '-xa=0,0,2,1,1,0', '-xa=0,0,3,1,1,0', '-xa=0,0,4,2,0,0',
                '-xia=0,0,4,2,0,0', '-xa=0,0,5,2,0,0', '-xa=0,0,6,2,0,0', '-xa=0,0,7,0.005,0.010,0',
                '-gblcar', '-out_prb_fld']

def main(input_dir, output_dir, config):
    """
    Run CatGT on raw ephys data and save to output directory.
    :param input_dir: path to raw ephys data
    :param config: config dict
    :return:
    """

    # Get epoch number and run name
    epoch_name_list = os.listdir(input_dir)
    epoch_name_list = [dir for dir in epoch_name_list if not dir.startswith('.')]
    #epoch_name = epoch_name_list[0] # first sglx run
    epoch_name = [e for e in epoch_name_list if not e.startswith('catgt') and not e.endswith('log')][0]

    epoch_number = epoch_name[-1] #g0, g1, etc
    run_name = epoch_name[0:-3]
    #run_name = [dir for dir in os.listdir(input_dir) if not dir.startswith('.')][0][0:-3]
    logger.info('Running CatGT on run {} (epoch {}) in input directory: {}'.format(run_name, epoch_number, input_dir))

    # Write CatGT command line
    if sys.platform.startswith('win'):
        catGTexe_fullpath = 'CatGT'
        shell = True
    elif sys.platform.startswith('linux'):
        catGTexe_fullpath = config['catgt_path']
        catGTexe_fullpath = catGTexe_fullpath.replace('\\', '/') + "/runit.sh"
        shell = False
    else:
        raise NotImplementedError('OS not recognised')

    if not config['overwrite'] and len(os.listdir(output_dir)) > 0: 
        logger.info('Catgt output directory {} already exists. Skipping CatGT...'.format(output_dir))
        return None  # caller falls back to the existing catgt_* folder

    # Run CatGT: -dir/-run/-g/-dest are set here, every other argument comes from config['args']
    # (see config/default.yaml; defaults to the full set used for the 2024-2026 dataset).
    extra_args = [a for a in config.get('args', DEFAULT_ARGS) if not a.startswith(('-dir=', '-run=', '-g=', '-dest='))]
    command = [catGTexe_fullpath,
               '-dir={}'.format(input_dir),
               '-run={}'.format(run_name),
               '-g={}'.format(epoch_number),
               *extra_args,
               '-dest={}'.format(output_dir),
               ]

    logger.info('CatGT command line will run: {}'.format(list(flatten_list(command))))

    logger.info('Running CatGT on {}.'.format(epoch_name))
    result = subprocess.run(list(flatten_list(command)), shell=shell, cwd=output_dir)
    if result.returncode != 0:
        raise RuntimeError('CatGT exited with return code {} (see CatGT.log in {})'.format(result.returncode, output_dir))


    # logger.info('Opening CatGT log file at: {}'.format(os.path.join(config['catgt_path'], 'CatGT.log')))
    # webbrowser.open(os.path.join(config['catgt_path'], 'CatGT.log'))

    return output_dir
