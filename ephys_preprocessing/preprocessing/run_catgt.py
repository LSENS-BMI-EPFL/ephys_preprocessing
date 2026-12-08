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
        return

    # Run CatGT
    command = [catGTexe_fullpath,
               '-dir={}'.format(input_dir),
               '-run={}'.format(run_name),
               '-prb_fld',
               '-prb_miss_ok',
               '-g={}'.format(epoch_number),
               '-t=0,0',
               '-t_miss_ok',
               #'-startsecs=0.0',
               '-ni',
               #'-lf',
               #'-lffilter=butter,12,1,500', #600
               #'-apfilter=butter,12,300,10000',
               '-ap',
               '-prb=0:6',
               '-xa=0,0,0,1,0,0',               # Square wave pulse from IMEC slot (on by default)
               #'-xa=0,0,1,4,0,0',               # Trial start
               #'-xa=0,0,2,1,1,0',               # Auditory stimulus (does not work)
               #'-xa=0,0,3,1,1,0',               # Whisker stimulus
               #'-xa=0,0,4,2,0,0',               # Valve opening / context transition (start of block)
               #'-xia=0,0,4,2,0,0',              # Context transition offset (end of block)
               #'-xa=0,0,5,2,0,0',               # Behaviour camera 0 frame times
               #'-xa=0,0,6,2,0,0',               # Behaviour camera 1 frame times
               #'-xa=0,0,7,0.005,0.010,0',       # Piezo lick sensor
               #'-gblcar',                       # global common median referencing (default), never applied to LFP
               '-dest={}'.format(output_dir),
               '-out_prb_fld'
               ]

    logger.info('CatGT command line will run: {}'.format(list(flatten_list(command))))

    logger.info('Running CatGT on {}.'.format(epoch_name))
    result = subprocess.run(list(flatten_list(command)), shell=shell, cwd=output_dir)
    if result.returncode != 0:
        logger.error('CatGT exited with return code {}'.format(result.returncode))


    # logger.info('Opening CatGT log file at: {}'.format(os.path.join(config['catgt_path'], 'CatGT.log')))
    # webbrowser.open(os.path.join(config['catgt_path'], 'CatGT.log'))

    return output_dir
