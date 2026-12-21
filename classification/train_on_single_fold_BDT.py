import pdb
import pickle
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
from sklearn.model_selection import train_test_split
from sklearn.metrics import accuracy_score, roc_auc_score, roc_curve, confusion_matrix
from datetime import datetime
import argparse
import yaml
import seaborn

sys.path.append(os.path.abspath("/work/pahwagne/RDsTools/help"))
from helper import *

ROOT.gStyle.SetOptStat(0)
ROOT.gStyle.SetOptTitle(0)
ROOT.gErrorIgnoreLevel = ROOT.kError

###########################
# Parse arguments         #
###########################

parser = argparse.ArgumentParser()
parser.add_argument('-dt', '--datetime'  , required=True)
parser.add_argument('-f' , '--fold'      , required=True)
parser.add_argument('-d', '--debug'  , action='store_true' )
args = parser.parse_args()
fold = args.fold
dt = args.datetime

debug = False
if args.debug: debug = args.debug

path_local = f"./bdt_outputs/bdt_{dt}"

def loadData(dt,fold):

  path       = f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/bdt_training/{dt}"
  print(f"====> Loading data from {path}")

  with open(f"{path}/X_train_{fold}.pck", 'rb') as f:
    X_train = pickle.load(f)
  with open(f"{path}/y_train_{fold}.pck", 'rb') as f:
    y_train  = pickle.load(f)
  with open(f"{path}/w_train_{fold}.pck", 'rb') as f:
    w_train  = pickle.load(f)

  with open(f"{path}/X_val_{fold}.pck", 'rb') as f:
    xx_val   = pickle.load(f)
  with open(f"{path}/y_val_{fold}.pck", 'rb') as f:
    y_val    = pickle.load(f)
  with open(f"{path}/w_val_{fold}.pck", 'rb') as f:
    w_val    = pickle.load(f)

  return X_train, y_train, w_train, xx_val, y_val, w_val 


 
#load data

X_train, y_train, w_train, X_val, y_val, w_val = loadData(dt, fold)
# use .train() rather than .fit() -> allows more complex handling

# prepare input as Dmatrix
dtrain = xgb.DMatrix(data=X_train, label=y_train, weight=w_train) 
dval   = xgb.DMatrix(data=X_val  , label=y_val  , weight=w_val  )

# define the model here!
  
def lr_schedule(step):
    initial_lr = 0.1
    decay_rate = 0.99
    return initial_lr * (decay_rate ** step)

params = {
  #"n_jobs"     : 8,
  "num_class"  : 8,
  "objective"  : "multi:softprob",
  "eval_metric": "mlogloss",
  "max_depth"  : 3, 
  "eta"        : 0.005,
  #"lambda"     : 80.0,
  #"alpha"      : 80.0,
  "gamma"      : 100,
  #"tree_method": "gpu_hist", #gpu usage
  "tree_method": "hist", #gpu usage
  "n_jobs"     : 8,
  #"min_child_weight": 150
}

evals        = [(dtrain, "train"), (dval, "eval")]

rounds = 30000 
#rounds = 100000 
es = 30
history = {}

callbacks = [xgb.callback.LearningRateScheduler(lr_schedule)]
model = xgb.train(
    params,
    dtrain,
    num_boost_round=rounds,
    evals=evals,
    evals_result=history,
    early_stopping_rounds=es,
    verbose_eval=True,
#    callbacks = callbacks
)

print("=====> training finished")
model.save_model       ( path_local + f'/bdt_model_{fold}.json') 

with open(path_local + f"/history_fold_{fold}.pkl", "wb") as f:
    pickle.dump(history, f)

with open( path_local + f"/info.txt", "w") as f:
  f.write( f" These plots use the following params: {params}, with {rounds} rounds and early stopping after {es}\n")

features = X_train.columns.values.tolist()

with open( path_local + f"/bdt_tools_{fold}.json", "w") as f: 
  json.dump({"features": features}, f)


