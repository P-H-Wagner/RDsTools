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

# pNN training (the date folder written by bdt_trainer_pnn.py)
#pnn_model = "HOOK_PNN"

# must be the same as in the training (bdt_trainer_pnn.py)
width = 256   # neurons per hidden layer (6 hidden layers)

# Load datasets into chain

chain = ROOT.TChain("tree")
chain.Add("HOOK_FILE_IN")

rdf = ROOT.RDataFrame(chain)
rdf = rdf.AsNumpy()
df  = pd.DataFrame(rdf)

# open the pNN tools: features, prior, weight cap, number of folds
with open(f"/work/pahwagne/RDsTools/classification/{pnn_model}/pnn_tools_pimu.json", "r") as f:
    data_ = json.load(f)

features = data_["features"]   # phiPi_m is the last one: the mass input of the pNN
prior    = data_["prior"]      # brings wrong sign x weight to the correct sign normalisation
w_max    = data_["w_max"]      # maximum weight
n_folds  = data_["n_folds"]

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
# Evaluate each fold                  #
#######################################

folds = df["event"].values.astype(np.int64) % n_folds
df["pnn_prob"] = np.nan

#evaluate each event on the corresponding fold
for fold in range(n_folds):
    print("Fold: ", fold)

    mask = (folds == fold)
    if not np.any(mask):
        continue

    # Model that has NOT been trained on this fold:
    # model k is trained on all events with event % 5 != k, so it evaluates the events with event % 5 == k
    model_fold = fold

    print(f"Evaluating fold {fold} with model {model_fold}")

    # Load the preprocessing of this model
    with open(f"/work/pahwagne/RDsTools/classification/{pnn_model}/prep_fold{model_fold}.json", "r") as f:
        prep = json.load(f)

    # number of inputs: features + "is NaN" inputs + the mass
    n_inputs = len(prep)
    for var in prep:
        if prep[var]["has_nan"]: n_inputs += 1
    n_inputs += 1

    # Load corresponding model
    model = makeModel(n_inputs)
    model.load_weights(f"/work/pahwagne/RDsTools/classification/{pnn_model}/model_fold{model_fold}.weights.h5")

    # Predict only events belonging to this fold
    X_fold = applyPreprocessing(df.loc[mask], prep)
    df.loc[mask, "pnn_prob"] = model.predict(X_fold, batch_size=100000, verbose=0)[:, 0]

    del model, X_fold


print("used models is:")
print(pnn_model)

#pdb.set_trace()
#apply weights column

# p/(1-p) * prior, capped at w_max (the same as in the training)
s       = np.clip(df['pnn_prob'], 1e-6, 1 - 1e-6)
weights = s / (1 - s) * prior
weights = np.minimum(weights, w_max)
df["sf_weights"] = weights

# save into tree:
outfile = uproot.recreate("HOOK_FILE_OUT")
outfile["tree"] = df
