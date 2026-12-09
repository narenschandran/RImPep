import os
SCRIPT_PATH   = os.path.dirname(__file__)
PROJROOT      = os.path.join(SCRIPT_PATH, '..')
TUNE_DATA_DIR = os.path.join(PROJROOT, 'data', 'model-tuning')

import sys
sys.path.append(PROJROOT)

import argparse
parser = argparse.ArgumentParser()

#------------------------------------------------#
#         General configuration options          #
#------------------------------------------------#

parser.add_argument(
    "-s", "--seed",
    help = "Seed value for training model",
    required = True, type = int
)

parser.add_argument(
    "-f", "--force",
    help = "Force model training even if prior runs exist",
    action = "store_true",
)

parser.add_argument(
    "-d", "--output_dir",
    help = "Base output directory",
    required = False, type = str, default = 'tmp/model-tuning'
)

parser.add_argument(
    "-b", "--batch_size",
    help = "Batch size for model tuning",
    required = False, type = int, default = 256
)

#------------------------------------------------#
#          Model configuration options           #
#------------------------------------------------#
parser.add_argument(
    "-l", "--max_prot_len",
    help = "Maximum protein length",
    required = True, type = int
)

parser.add_argument(
    "-w", "--window_size",
    help = "Window size for hierarchical LSTM",
    required = True, type = int
)
parser.add_argument(
    "-T", "--use_tpm",
    help = "Train model with the TPM module",
    action = "store_true",
)
parser.add_argument(
    "-L", "--use_len",
    help = "Train model with the length module",
    action = "store_true",
)
parser.add_argument(
    "-E", "--use_epi",
    help = "Train model with the the epitope module. Also requires -D and -C to be specified",
    action = "store_true",
)
#
# Module activation and associated hyperparameters
parser.add_argument(
    "-S", "--seq_embdim",
    required = False, type = int, default = 0
)

parser.add_argument(
    "-D", "--lstm_dim",
    required = False, type = int, default = 0
)

parser.add_argument(
    "-C", "--lstm_annconf",
    required = False, default = None
)


args = parser.parse_args()

#
import numpy  as np
import pandas as pd

from promiselib.model import PROMISE2
from promiselib.TrainUtils import model_train, DefaultEarlyStopping
from promiselib.Utils import readPickle

import tensorflow as tf
import keras
from keras.optimizers import Adam

pkl_fname = 'p1000.pkl'
pkl_file  = os.path.join(TUNE_DATA_DIR, pkl_fname)
data = readPickle(pkl_file)
tr_inp, tr_out = data['train']

val_dat = data['val']
val_inp, val_out = data['val']
test_inp, test_out = data['test']

params = {
    'max_prot_size'   : args.max_prot_len,
    'wsize'           : args.window_size,
    'use_tpm'         : args.use_tpm,
    'use_len'         : args.use_len,
    'use_epi'         : args.use_epi,
    'seq_embdim'      : args.seq_embdim,
    'lstm_dim'        : args.lstm_dim,
    'lstm_annconf'    : args.lstm_annconf,
}


print("#----------------#")
print("|Model parameters|")
print("#----------------#")
for k, v in params.items():
    print(f"{k}: {v}")
print("#----------------#")

hist, perf, mod = model_train(
    modfn          = PROMISE2,
    params         = params,
    data           = data,
    seed           = args.seed,
    base_outdir    = args.output_dir,
    epochs         = 500,
    verbose        = 1,
    early_stopping = True,
    checkpoints    = True,
    tensorboard    = True,
    force          = args.force,
    batch_size     = args.batch_size
)
