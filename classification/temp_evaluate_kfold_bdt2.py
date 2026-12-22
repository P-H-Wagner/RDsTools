import uproot
import xgboost as xgb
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
from sklearn.model_selection import train_test_split
from sklearn.metrics import accuracy_score, roc_auc_score, roc_curve

sys.path.append(os.path.abspath("/work/pahwagne/RDsTools/help"))
from helper import *

now = datetime.now()
dt  = now.strftime("%d_%m_%Y_%H_%M_%S")

print("Bonjour!")

# Names of the branches written by THIS (second) BDT. The input files already
# contain score{i} (and possibly class) from the first BDT, which stay untouched.
PREFIX = "bdt2_"

# Skim on the first BDT: keep only candidates with a small comb. probability.
# Applied in the RDataFrame before reading, so rejected events are never loaded.
SKIM = "score7 < 0.01"

#load model
model = {}
nfolds = 10

for n in range(nfolds):
  model[n]     = xgb.Booster()
  model[n]     .load_model(f'/work/pahwagne/RDsTools/classification/bdt_outputs/bdt_HOOK_DATE_TIME/bdt_model_{n}.json')

# get features (can choose fold 0 wlog)
with open(f"/work/pahwagne/RDsTools/classification/bdt_outputs/bdt_HOOK_DATE_TIME/bdt_tools_0.json", "r") as f:
    data = json.load(f)
    features       = list(data["features"])

# Load datasets into chain

files =  [
"HOOK_FILE_IN",
]

chain = ROOT.TChain("tree")
for f in files:
    chain.Add(f)

rdf = ROOT.RDataFrame(chain)

if "score7" not in [str(c) for c in rdf.GetColumnNames()]:
  raise ValueError("Input has no score7 branch from the first BDT, cannot apply the skim")

n_before = rdf.Count()
rdf      = rdf.Filter(SKIM, "first-BDT skim")
n_after  = rdf.Count()

# GetColumnNames() returns C++ std::string objects: convert to Python str
cols = [str(c) for c in rdf.GetColumnNames()]

arr = rdf.AsNumpy(cols)
df = pd.DataFrame({str(k): v for k, v in arr.items()})

print(f"Skim '{SKIM}': kept {n_after.GetValue()} of {n_before.GetValue()} candidates")

missing = [c for c in features if c not in df.columns]
if missing:
  raise ValueError(f"Model inputs missing in the input file: {missing}")

# columns of the first BDT that must not be overwritten
first_bdt_cols = [c for c in df.columns if c.startswith("score") or c == "class"]
print(f"Keeping first-BDT columns: {first_bdt_cols}")

# turn into dmatrix and predict score (on features column only, then append to full df)
# Model n never saw fold n (trained on n+1..n+8, early stopping on n-1),
# so every event is scored by a model that did not see it.

to_save = []
for n in range(nfolds):

  df_slice = df [df["event"] % nfolds == n].reset_index(drop=True)
  if len(df_slice) == 0:
    continue

  #predict for every fold, and then append
  X_df   = xgb.DMatrix(df_slice[features])
  y_pred = model[n].predict(X_df)

  classes = y_pred.shape[1]
  for i in range(classes):
    df_slice[f"{PREFIX}score{i}"] = y_pred[:, i]
  df_slice[f"{PREFIX}class"] = np.argmax(y_pred, axis = 1)

  to_save.append(df_slice)


# save into tree:
# if nothing passes the skim, still write the (empty) tree so downstream jobs find the file
out = pd.concat(to_save, ignore_index=True) if to_save else df
# write columns explicitly: passing the DataFrame would add its pandas index as an extra "index" branch
with uproot.recreate("HOOK_FILE_OUT") as f:
  f["tree"] = {c: out[c].to_numpy() for c in out.columns}
