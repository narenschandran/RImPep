import os
import numpy  as np
import pandas as pd

import tensorflow as tf
import keras

from promiselib.Layers import ConcatenateDLast, ANN, AminoEmbLayer, ExpandDim1, InputFolded_LSTM, ExpandDimLast, ConcatenateD1
from promiselib.Utils import make_uuid
from keras.layers import *


class PROMISE(tf.keras.models.Model):
    def get_config(self):
        return {
            'max_prot_size'    : self.max_prot_size,
            'wsize'            : self.wsize,
            'use_tpm'          : self.use_tpm,
            'seq_embdim'       : self.seq_embdim,
            'seq_lstmdim'      : self.seq_lstmdim,
            'seq_annconf'      : self.seq_annconf,
            'epi_lstmdim'      : self.epi_lstmdim,
            'epi_annconf'      : self.epi_annconf,
            'prob_annconf'     : self.prob_annconf,
        }

    def __init__(self,
                 max_prot_size = 300, wsize = 50,
                 use_tpm     = False,
                 seq_embdim  = 0,
                 seq_annconf = None,
                 seq_lstmdim = 0,
                 epi_lstmdim = 0,
                 epi_annconf = None,
                 prob_annconf = 'sigmoid16_sigmoid1'):
        super().__init__()

        # Useful Operators !!!! DON'T MOVE
        # [1] zero_maker   - Set all values to zero
        # Whenever we don't want to use a specific layer, we just convert
        # the values to zeros using zero_maker. In case there are multiple
        # dimensions, we use reduce_sum later on to produce a single
        # output zero value.
        self.zero_maker   = lambda x : tf.cast(tf.zeros_like(x), tf.float32)
        self.one_maker    = lambda x : tf.cast(tf.ones_like(x), tf.float32)

        # We start off by fixing the maximum protein size
        # that can be processed by the model and also
        # ensure that it can be divided completely by the
        # input window size.
        self.max_prot_size = max_prot_size
        self.wsize         = wsize
        if self.max_prot_size % self.wsize != 0:
            raise ValueError("wsize is not a perfect multiple of max_prot_size")
        self.nwindows = self.max_prot_size // self.wsize

        # Tracking and configuring model components will be used
        # [1] TPM
        self.use_tpm     = use_tpm
        if self.use_tpm:
            print("MODEL INIT: Using [TPM] values")
            self.tpm_procl = tf.math.log1p
        else:
            print("MODEL INIT: Ignoring [TPM] values")
            self.tpm_procl = self.zero_maker



        # [2] Protein sequence
        self.seq_embdim  = seq_embdim if seq_lstmdim > 0 else 0
        self.seq_lstmdim = seq_lstmdim if seq_embdim > 0 else 0
        self.seq_annconf = seq_annconf if self.seq_embdim > 0 else None
        self.use_seq     = (self.seq_embdim > 0) and (self.seq_lstmdim > 0)
        if self.use_seq:
            print("MODEL INIT: Using [sequence] embdding")
            self.seq_layer  = InputFolded_LSTM(
                 size      = self.max_prot_size,
                 wsize     = self.wsize,
                 mask_val  = 0,
                 lstmdim   = self.seq_lstmdim,
                 annconf   = self.seq_annconf,
                 embdim    = self.seq_embdim,
                 nfeatures = 1,
                 add_last_dim = True,
                 name = "seq_inpfold_lstm")
            self.seq_procl  = lambda x: self.seq_layer(x)
        else:
            print("MODEL INIT: Ignoring [sequence] embedding")
            self.seq_procl = lambda x : tf.reduce_sum(self.zero_maker(x), axis = -1, keepdims = True)

        # [3] Epitope scan
        self.epi_lstmdim = epi_lstmdim if epi_lstmdim is not None else 0
        self.use_epi     = self.epi_lstmdim > 0
        self.epi_annconf = epi_annconf
        if self.use_epi:
            # This should produce a fixed-dimension embedding
            # for the epitope scanning input.
            print("MODEL INIT: Using [Epitope scanning] input")
            self.epi_layer  = InputFolded_LSTM(
                 size      = self.max_prot_size,
                 wsize     = self.wsize,
                 mask_val  = -1.0,
                 lstmdim   = self.epi_lstmdim,
                 annconf   = self.epi_annconf,
                 embdim    = 0,
                 nfeatures = 2,
                 add_last_dim = False,
                 name = "seq_inpfold_lstm")

            self.epi_procl  = lambda x: self.epi_layer(x)

        else:
            print("MODEL INIT: Ignoring [Epitope scan]")
            self.epi_procl = lambda x : tf.reduce_sum(tf.reduce_sum(self.zero_maker(x), axis = -1, keepdims = False), axis = -1, keepdims = True)

        # Output wrangling layers
        self.prob_annconf  = prob_annconf
        self.concat        = ConcatenateDLast(name = 'concat_proc')
        self.combn_probl   = ANN(self.prob_annconf, name = 'combn_probl')

        # self.len_procl = lambda x: tf.math.log1p(tf.reduce_sum(tf.cast(x[:,:,1] > (-1.0), tf.float32), axis = 1, keepdims = True))

        self.model_name_set()


    def model_name_set(self):

        conf      = self.get_config()
        keys      = sorted(list(conf.keys()))
        comps     = [str(conf[key]) for key in keys]
        comp_str  = "-".join(comps)
        comp_hash = make_uuid(comp_str)

        c1 = 't' if self.use_tpm else 'x'
        c2 = 's' if self.use_seq else 'x'
        c3 = 'e' if self.use_epi else 'x'

        model_base = 'model-' + ''.join([c1, c2, c3]) + "-"
        self.model_name = model_base + comp_hash

    def call(self, inputs):
        tpm_inp, seq_inp, epi_inp = inputs

        # Each of the model inputs will be processed into
        # a tensor with one dimension to be fed into the
        # final layer.
        # [1] TPM
        tpm_proc  = self.tpm_procl(tpm_inp)

        # [2] Protein sequence embedding
        seq_proc  = self.seq_procl(seq_inp)

        # [3] Epitope scanning
        epi_proc  = self.epi_procl(epi_inp)
        # len_proc  = self.len_procl(epi_inp)

        # The outputs from the previous 3 modules will be
        # integrated and processed by a final ANN.
        out     = self.combn_probl(self.concat([tpm_proc, seq_proc, epi_proc]))
        return out

    def seqemb_model_get(self):
        seqinp     = Input((self.max_prot_size,))
        seqemb     = self.seq_layer(seqinp)
        seqemb_mod = keras.Model(inputs = [seqinp], outputs = seqemb)
        return seqemb_mod

    def epiemb_model_get(self):
        epi_inp  = Input((self.max_prot_size,2))
        epiemb   = self.epi_procl(epi_inp)
        epimod   = keras.Model(inputs = [epi_inp], outputs = epiemb)
        return epimod

    def simple_model_get(self):
        tpm_proc      = Input((1,))
        seq_proc      = Input((self.seq_lstmdim * 2, ))
        epi_proc      = Input((self.epi_lstmdim * 2,))

        proc          = self.concat([tpm_proc, seq_proc, epi_proc])
        out           = self.combn_probl(proc)
        simple_mod    = keras.Model(inputs = [tpm_proc, seq_proc, epi_proc], outputs = out)
        return simple_mod



class PROMISE2(tf.keras.models.Model):
    def get_config(self):
        return {
            'max_prot_size'    : self.max_prot_size,
            'wsize'            : self.wsize,
            'use_tpm'          : self.use_tpm,
            'use_len'          : self.use_len,
            'use_epi'          : self.use_epi,
            'seq_embdim'       : self.seq_embdim,
            'lstm_dim'         : self.lstm_dim,
            'lstm_annconf'     : self.lstm_annconf,
            'out_annconf'      : self.out_annconf,
            'lstm_dropout'     : self.lstm_dropout,
            'lstm_recdropout'  : self.lstm_recdropout,
        }

    def __init__(self,
                 max_prot_size = 3000, wsize = 50,
                 use_tpm      = False,
                 use_len      = False,
                 use_epi      = False,
                 seq_embdim   = 0,
                 lstm_dim     = 0,
                 lstm_annconf = None,
                 out_annconf  = 'sigmoid1',
                 lstm_dropout = 0.0,
                 lstm_recdropout = 0.0):
        super().__init__()

        # Useful Operators !!!! DON'T MOVE
        # [1] zero_maker   - Set all values to zero
        # Whenever we don't want to use a specific layer, we just convert
        # the values to zeros using zero_maker. In case there are multiple
        # dimensions, we use reduce_sum later on to produce a single
        # output zero value.
        self.zero_maker   = lambda x : tf.cast(tf.zeros_like(x), tf.float32)
        self.one_maker    = lambda x : tf.cast(tf.ones_like(x), tf.float32)
        #self.concat       = ConcatenateDLast(name = 'concat_proc')

        # We start off by fixing the maximum protein size
        # that can be processed by the model and also
        # ensure that it can be divided completely by the
        # input window size.
        self.max_prot_size = max_prot_size
        self.wsize         = wsize
        if self.max_prot_size % self.wsize != 0:
            raise ValueError("wsize is not a perfect multiple of max_prot_size")
        self.nwindows = self.max_prot_size // self.wsize

        self.use_tpm = use_tpm
        self.use_len = use_len
        self.use_epi = use_epi

        self.seq_embdim = seq_embdim
        self.use_seq    = self.seq_embdim > 0

        self.use_epi = use_epi

        if (not self.use_seq) and (not self.use_epi):
            self.lstm_dim        = 0
            self.lstm_annconf    = 0
            self.lstm_dropout    = 0
            self.lstm_recdropout = 0
        else:
            self.lstm_dim        = lstm_dim
            self.lstm_annconf    = lstm_annconf
            self.lstm_dropout    = lstm_dropout
            self.lstm_recdropout = lstm_recdropout

        if ((self.lstm_dim == 0) or (self.lstm_annconf is None)) and (self.use_seq or self.use_epi):
            raise ValueError("lstm_dim and lstm_annconf needs to be set for using seq or epi modules")


        # [1] TPM
        if self.use_tpm:
            print("MODEL INIT: Using [TPM]")
            self.tpm_procl = lambda x: tf.math.log1p(x)
        else:
            print("MODEL INIT: Ignoring [TPM]")
            self.tpm_procl = lambda x: self.one_maker(x)

        # [1.5] Length
        if self.use_len:
            print("MODEL INIT: Using [protein length]")
            self.len_from_seq = lambda x: tf.reduce_sum(tf.cast(x > 0, tf.float32), axis = -1, keepdims = True)
            self.len_procl = lambda x: tf.math.log1p(self.len_from_seq(x))
        else:
            print("MODEL INIT: Ignoring [protein length]")
            self.len_procl = lambda x: self.one_maker(tf.reduce_sum(self.zero_maker(x), axis = -1, keepdims = True))

        # [2] Protein sequence
        if self.use_seq:
            print("MODEL INIT: Using [sequence] embdding")
            self.seq_layer  = InputFolded_LSTM(
                 size      = self.max_prot_size,
                 wsize     = self.wsize,
                 mask_val  = 0,
                 lstmdim   = self.lstm_dim,
                 annconf   = self.lstm_annconf,
                 embdim    = self.seq_embdim,
                 nfeatures = 1,
                 dropout   = self.lstm_dropout,
                 recurrent_dropout = self.lstm_recdropout,
                 return_sequences = False,
                 add_last_dim = True,
                 name = "seq_inpfold_lstm")
            self.seq_condense = ANN("gelu16_softplus1", name = 'seq_condense')
            self.seq_procl = lambda x: self.seq_condense(self.seq_layer(x))
        else:
            print("MODEL INIT: Ignoring [sequence] embedding")
            self.seq_procl = lambda x : self.one_maker(tf.reduce_sum(self.zero_maker(x), axis = 1, keepdims = True))


        # [3] Epitope scan
        if self.use_epi:
            # This should produce a fixed-dimension embedding
            # for the epitope scanning input.
            print("MODEL INIT: Using [Epitope scanning] input")
            self.epi_layer  = InputFolded_LSTM(
                 size      = self.max_prot_size,
                 wsize     = self.wsize,
                 mask_val  = -1.0,
                 lstmdim   = self.lstm_dim,
                 annconf   = self.lstm_annconf,
                 embdim    = 0,
                 nfeatures = 2,
                 dropout   = self.lstm_dropout,
                 recurrent_dropout = self.lstm_recdropout,
                 return_sequences = False,
                 add_last_dim = False,
                 name = "epi_inpfold_lstm")
            self.epi_condense = ANN("gelu16_softplus1", name = 'epi_condense')
            self.epi_procl = lambda x: self.epi_condense(self.epi_layer(x))
        else:
            print("MODEL INIT: Ignoring [Epitope scan]")
            self.epi_procl  = lambda x: self.one_maker(tf.reduce_sum(tf.reduce_sum(self.zero_maker(x), axis = -1), axis = -1, keepdims = True))


        # if self.use_seq or self.use_epi:
        #     self.condense_l = ANN("gelu8_softplus1", name = "condense_ann")
        # else:
        #     self.condense_l = tf.identity

        # # Output wrangling layers
        self.out_annconf = out_annconf
        self.outl = ANN(self.out_annconf, name = 'out')

        self.model_name_set()


    def model_name_set(self):

        conf      = self.get_config()
        keys      = sorted(list(conf.keys()))
        comps     = [str(conf[key]) for key in keys]
        comp_str  = "-".join(comps)
        comp_hash = make_uuid(comp_str)

        c1 = 't' if self.use_tpm else 'x'
        c2 = 'l' if self.use_len else 'x'
        c3 = 's' if self.use_seq else 'x'
        c4 = 'e' if self.use_epi else 'x'

        model_base = 'model-' + ''.join([c1, c2, c3, c4]) + "-"
        self.model_name = model_base + comp_hash
        print(f"Setting model name to: {self.model_name}")

    def call(self, inputs):
        tpm_inp, seq_inp, epi_inp = inputs

        #print("@@@@@")
        #print(f"TPM inp: {tpm_inp.shape}")
        tpm_proc = self.tpm_procl(tpm_inp)
        #print(f"TPM proc: {tpm_proc.shape}")

        len_proc = self.len_procl(seq_inp)
        #print(f"Len proc: {len_proc.shape}")

        #print(f"Seq inp: {seq_inp.shape}")
        sproc = self.seq_procl(seq_inp)
        #print(f"Seq proc: {sproc.shape}")

        # print(f"Epi inp: {epi_inp.shape}")
        eproc = self.epi_procl(epi_inp)
        # print(f"Epi proc: {eproc.shape}")

        seproc = (sproc + eproc)
        #seproc = self.condense_l(self.concat([sproc, eproc]))
        out0 = tpm_proc * len_proc * seproc
        #print(f"Out0: f{out0.shape}")

        out = self.outl(out0)
        #print(f"Out: f{out.shape}")

        return out

    def seqemb_model_get(self):
        seqinp     = Input((self.max_prot_size,))
        seqemb     = self.seq_procl(seqinp)
        seqemb_mod = keras.Model(inputs = [seqinp], outputs = seqemb)
        return seqemb_mod

    def epiemb_model_get(self):
        epi_inp  = Input((self.max_prot_size,2))
        epiemb   = self.epi_procl(epi_inp)
        epimod   = keras.Model(inputs = [epi_inp], outputs = epiemb)
        return epimod

    def simple_model_get(self):
        tpm_proc      = Input((1,))
        len_proc      = Input((1,))
        seq_proc      = Input((1,))
        epi_proc      = Input((1,))

        proc          = tpm_proc * len_proc * (seq_proc + epi_proc)
        out           = self.outl(proc)
        simple_mod    = keras.Model(inputs = [tpm_proc, len_proc, seq_proc, epi_proc], outputs = out)
        return simple_mod


