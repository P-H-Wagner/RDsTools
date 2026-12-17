import pdb
import uproot
import numpy as np
import pandas as pd
from glob import glob
import matplotlib.pyplot as plt
import sys
import os
import glob
import time
import ROOT
import json
from datetime import datetime

sys.path.append(os.path.abspath("/work/pahwagne/RDsTools/help"))
from helper import *

#import the model
import tensorflow as tf
from tensorflow import keras

now = datetime.now()
dt  = now.strftime("%d_%m_%Y_%H_%M_%S")

print("Bonjour!")

# pNN training (the folder written by bdt_trainer_pnn.py, e.g. pnn_2026_12_16_10_00_00)
pnn_model = "HOOK_PNN"
pnn_path  = f"/work/pahwagne/RDsTools/classification/{pnn_model}"

# must be the same as in the training (bdt_trainer_pnn.py)
width = 256   # neurons per hidden layer (6 hidden layers)

# Load datasets into chain

chain = ROOT.TChain("tree")
chain.Add("HOOK_FILE_IN")

rdf = ROOT.RDataFrame(chain)
rdf = rdf.AsNumpy()
df  = pd.DataFrame(rdf)

# open the pNN tools: features, weight cap, number of folds, runs and their priors
with open(f"{pnn_path}/pnn_tools_pimu.json", "r") as f:
    data_ = json.load(f)

features = data_["features"]   # phiPi_m is the last one: the mass input of the pNN
w_max    = data_["w_max"]      # maximum weight
n_folds  = data_["n_folds"]

if "runs" in data_:
    # several trainings: one folder per run (run0, run1, ...), each with its own prior
    # the folders are written relative to the classification folder
    runs   = [r if r.startswith("/") else f"/work/pahwagne/RDsTools/classification/{r}" for r in data_["runs"]]
    priors = data_["priors"]
else:
    # old single training: the models are directly in the pNN folder
    runs   = [pnn_path]
    priors = [data_["prior"]]

n_runs = len(runs)
print(f"Runs: {n_runs}")

print("Features loaded :)")


#######################################
# Preprocessing of the inputs         #
#######################################

# the same as in the training (bdt_trainer_pnn.py)

def applyPreprocessing(df, prep):
  '''
    Returns the NN inputs (numpy array, one row per event):
      [standardised features..., "is NaN" inputs..., t]
    with t = (phiPi_m - m(Ds)) / 100 MeV, NOT standardised: the mass enters linearly (parametric NN)
  '''

  columns     = []
  nan_columns = []

  for var in features:

    if var == "phiPi_m": continue

    x     = df[var].values.astype(np.float64)
    is_ok = np.isfinite(x)
    x     = np.where(is_ok, x, 0.)

    if prep[var]["heavy_tail"]:
      x = np.arcsinh(x)

    x = np.clip(x, prep[var]["low"], prep[var]["high"])
    x = (x - prep[var]["mean"]) / prep[var]["std"]
    x = np.where(is_ok, x, 0.)
    columns.append(x)

    if prep[var]["has_nan"]:
      nan_columns.append((~is_ok).astype(np.float64))

  # the mass as the last input
  t = (df["phiPi_m"].values.astype(np.float64) - dsMass_) / 0.1

  inputs = np.stack(columns + nan_columns + [t], axis=1).astype(np.float32)
  return inputs


#######################################
# The model                           #
#######################################

# the same as in the training (bdt_trainer_pnn.py)

def makeModel(n_inputs):
  '''
    MLP: 6 hidden layers of 256 neurons with SiLU activation (called "swish" in keras), one output.
    output = p = P(right sign | inputs)
  '''

  model = keras.Sequential([
    keras.Input(shape=(n_inputs,)),
    keras.layers.Dense(width, activation="swish"),
    keras.layers.Dense(width, activation="swish"),
    keras.layers.Dense(width, activation="swish"),
    keras.layers.Dense(width, activation="swish"),
    keras.layers.Dense(width, activation="swish"),
    keras.layers.Dense(width, activation="swish"),
    keras.layers.Dense(1    , activation="sigmoid"),
  ])

  return model


#######################################
# Evaluate each run and fold          #
#######################################

folds = df["event"].values.astype(np.int64) % n_folds

for run in range(n_runs):

    run_dir = runs[run]
    prior   = priors[run]   # brings wrong sign x weight to the correct sign normalisation
    print(f"Run {run}: {run_dir}, prior {prior:.4f}")

    prob = np.full(len(df), np.nan)

    #evaluate each event on the corresponding fold
    for fold in range(n_folds):

        mask = (folds == fold)
        if not np.any(mask):
            continue

        # Model that has NOT been trained on this fold:
        # model k is trained on all events with event % 5 != k, so it evaluates the events with event % 5 == k
        model_fold = fold

        # Load the preprocessing of this model
        with open(f"{run_dir}/prep_fold{model_fold}.json", "r") as f:
            prep = json.load(f)

        # number of inputs: features + "is NaN" inputs + the mass
        n_inputs = len(prep)
        for var in prep:
            if prep[var]["has_nan"]: n_inputs += 1
        n_inputs += 1

        # Load corresponding model
        model = makeModel(n_inputs)
        model.load_weights(f"{run_dir}/model_fold{model_fold}.weights.h5")

        # Predict only events belonging to this fold
        X_fold     = applyPreprocessing(df.loc[mask], prep)
        prob[mask] = model.predict(X_fold, batch_size=100000, verbose=0)[:, 0]

        del model, X_fold

    # free the memory of the models of this run
    keras.backend.clear_session()

    # p/(1-p) * prior, capped at w_max (the same as in the training)
    s       = np.clip(prob, 1e-6, 1 - 1e-6)
    weights = s / (1 - s) * prior
    weights = np.minimum(weights, w_max)

    df[f"pnn_prob_run{run}"]   = prob   .astype(np.float32)
    df[f"sf_weights_run{run}"] = weights.astype(np.float32)


print("used models is:")
print(pnn_model)

#######################################
# Average over the runs               #
#######################################

# sf_weights     : average weight of all runs (nominal)
# sf_weights_std : spread of the weight between the runs (per event, only for plots / checks)
# sf_weights_run*: weight of every run, needed for the bin-by-bin uncertainty of the templates

w_cols = [f"sf_weights_run{run}" for run in range(n_runs)]
p_cols = [f"pnn_prob_run{run}"   for run in range(n_runs)]

df["sf_weights"] = df[w_cols].mean(axis=1).astype(np.float32)
df["pnn_prob"]   = df[p_cols].mean(axis=1).astype(np.float32)

if n_runs > 1: df["sf_weights_std"] = df[w_cols].std(axis=1).astype(np.float32)
else:          df["sf_weights_std"] = np.zeros(len(df), dtype=np.float32)

# save into tree:
outfile = uproot.recreate("HOOK_FILE_OUT")
outfile["tree"] = df
