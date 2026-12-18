from sklearn.preprocessing import LabelBinarizer
from concurrent.futures import ProcessPoolExecutor
import xgboost as xgb
import pdb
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
from sklearn.metrics import accuracy_score, roc_auc_score, roc_curve,  auc, confusion_matrix, ConfusionMatrixDisplay
from datetime import datetime
import argparse
import random
import re
import pickle
import seaborn

sys.path.append(os.path.abspath("/work/pahwagne/RDsTools/help"))
from helper import *

ROOT.gStyle.SetOptStat(0)
ROOT.gStyle.SetOptTitle(0)

################################################
# Logic: We train on wrong  vs right sign data #
# in the left data SB, interpret the score as  #
# a weight for the wrong sign data.            #
# Evaluation happens on the right SB as a test #
################################################


# Set: export PYTHONNOUSERSITE=1 when running on CPU with cpu_bdt environment!

parser = argparse.ArgumentParser()
parser.add_argument('-dt', '--datetime'  , required=True)
args = parser.parse_args()
dt   = args.datetime

#toSave
path_local = f"/work/pahwagne/RDsTools/classification/bdt_outputs/bdt_{dt}"

colors = [
"red",
"green",
"blue",
"yellow",
"orange",
"purple",
"pink",
"cyan",
"magenta",
"brown"
]



#######################################
# Plot ROC curve and prob. histo      #
#######################################

def plotRoc(model, y_pred_train, y_pred_val ,y_train    ,y_val, flag = "", roc_type = "train"):


  ### TRAIN
  #transform the y_train into one hot shape
  y_train_binarizer = LabelBinarizer().fit(y_train)
  y_train_onehot    = y_train_binarizer.transform(y_train)

  ### VALIDATION
  #transform the y_val into one hot shape
  y_val_binarizer = LabelBinarizer().fit(y_val)
  y_val_onehot    = y_val_binarizer.transform(y_val)

  col =['c','g','m','r','b','k']
  linestyles = ['solid','dotted','dashed', 'dashdot',(0, (1, 10)),(0,(3, 5, 1, 5, 1, 5))]
  
  for sig in range(6):

    #train
    fpr_train,tpr_train,_ = roc_curve((y_train == sig).astype(int), y_pred_train[:,sig])
    roc_auc_train = auc(fpr_train,tpr_train)
    #test
    fpr_val,tpr_val,_ = roc_curve((y_val == sig).astype(int), y_pred_val[:,sig])
    roc_auc_val = auc(fpr_val,tpr_val)

    plt.figure()

    #train
    plt.plot(fpr_train, tpr_train, label=f'Train AUC = {round(roc_auc_train,4)}',color = col[1] ,linestyle = linestyles[0])
    #test
    plt.plot(fpr_val, tpr_val, label=f'Val AUC = {round(roc_auc_val,4)}',color = col[2] ,linestyle = linestyles[2])


    xy = np.linspace(0,1,11)
    plt.plot(xy, xy, color='grey', linestyle='--',label = 'No skill')
    plt.title(f'One-vs-all ROC of class {sig} - {roc_type}')
    plt.xlabel('False positive rate')
    plt.ylabel('True positive rate')
    plt.legend()
    plt.savefig(path_local + f'/roc_{roc_type}_class{sig}{flag}.pdf')
    plt.clf()
    plt.close()

  return 


#######################################
# Plot loss function                  #
#######################################



def plotLoss(history, flag = ""):
  '''
    Plot the loss for training and validation sets
  '''

  loss_train = history["train"]["mlogloss"]
  loss_val   = history["eval" ]["mlogloss"]
  epochs     = range(1, len(loss_train)+1)

  plt.figure()
  plt.plot(epochs, loss_train, 'g', label='Training loss')
  plt.plot(epochs, loss_val, 'b', label='Validation loss')

  plt.xlabel('Rounds')
  plt.ylabel('Loss')
  plt.legend()
  plt.savefig(path_local + f'/loss{flag}.pdf')
  plt.clf()
  plt.close()


def plotScore(model,y_pred_val, X_test, y_test, flag = ""):


  classes = 6
  for i in range(classes):

    #only select events where true label is i
    scores = y_pred_val[y_test == i]


    #for these events, plot the score of all classes

    col ={0:'c',1:'g',2:'m',3:'r',4:'b',5:'k'}

    plt.figure()
    for j in range(classes):
      plt.hist(scores[:,j], bins = 31, range = (0,1), alpha = 0.5, color = col[j], histtype='stepfilled', label = f"class {j}", density=True)
    plt.legend()
    plt.savefig(f"{path_local}/scores_for_class_{i}{flag}.pdf")
    plt.clf()
    plt.close()


    plt.figure()
    #also get argmax for these events
    pred_class = np.argmax(scores, axis = 1)
    counts     = np.bincount(pred_class)

    #plot distro into histogram
    plt.bar(range(len(counts)), counts, color = col[i], alpha = 0.5, label = f"class {i}")
    plt.legend()

    plt.savefig(f"{path_local}/class_pred_for_class_{i}{flag}.pdf")
    plt.clf()
    plt.close()

def doKsTest(model, X_train,X_test,y_train,y_test, fold = None):

  #these will hold the average histo for each class (average over folds)
  h1_av = {}
  h2_av = {}


  classes = 6
  for i in range(classes):
    h1_av[i] = ROOT.TH1F(f'train_{i}_av', f'train_{i}_av', 50, 0, 1)
    h2_av[i] = ROOT.TH1F(f'test_{i}_av' , f'test_{i}_av' , 50, 0, 1)

  #convert into dmatrix and predict
  y_pred_train = model.predict(xgb.DMatrix(X_train))#.head(50000)))
  y_pred_test  = model.predict(xgb.DMatrix(X_test ))#.head(50000)))

  #y_train = y_train.head(50000)
  #y_test = y_test.head(50000)

  for i in range(classes):
    #select only events where the true class is class {i}
    scores_train = y_pred_train[y_train == i]
    scores_test  = y_pred_test [y_test  == i]

    #only keep class i and save it
    scores_train = scores_train[:,i]
    scores_test  = scores_test [:,i]

    #np.savetxt(f"{path}/scoretrain_{i}.csv", scores_train, delimiter = ",")
    #np.savetxt(f"{path}/scoretest_{i}.csv" , scores_test , delimiter = ",")

    #fill root histos and do KS test
    h1 = ROOT.TH1F(f'train_{i}', f'train_{i}', 50, 0, 1)
    h2 = ROOT.TH1F(f'test_{i}' , f'test_{i}' , 50, 0, 1)

    for s_train, s_test in zip(scores_train, scores_test):
      h1.Fill(s_train)
      h2.Fill(s_test )

    c1=ROOT.TCanvas()
    if h1.Integral()!=0: h1.Scale(1./h1.Integral())
    if h2.Integral()!=0: h2.Scale(1./h2.Integral())

    # add to average
    h1_av[i].Add(h1)
    h2_av[i].Add(h2)

    c1.Draw()

    h1.GetXaxis().SetTitle("score")
    h1.GetYaxis().SetRangeUser(0, max([h2.GetMaximum(),h1.GetMaximum()])*1.6)
    h1.SetFillColor(ROOT.kGreen+2)
    h1.SetLineColor(ROOT.kGreen+2)
    h1.SetFillStyle(3345)
    h1.Draw('HIST')
    h1.Draw('E SAME')

    h2.SetLineColor(ROOT.kBlack)
    h2.SetMarkerStyle(8)
    h2.SetMarkerSize(0.5)
    h2.SetMarkerColor(ROOT.kBlack)
    h2.Draw('EP SAME')

    ks_score = h1.KolmogorovTest(h2)
    ks_value = ROOT.TPaveText(0.5, 0.76, 0.88, 0.80, 'nbNDC')
    ks_value.AddText(f'KS score of class {i} = {round(ks_score,3)}')
    ks_value.SetFillColor(0)
    ks_value.Draw('EP SAME')
    leg = ROOT.TLegend(.55,.82,.83,.88)

    leg.AddEntry(h1 ,'Training' ,'F' )
    leg.AddEntry(h2 ,'Validation' ,'EP' )
    leg.Draw("SAME")
    c1.SaveAs(f"{path_local}/KS_test_class_{i}_fold_{fold}.pdf")
    c1.Close()
    del c1

def plotKS(model, X_train, y_train, X_test, y_test, flag = ""):

  # we only have class 0 and class 1, plot them on one.

  y_pred_train = model.predict(xgb.DMatrix(X_train[features]))#.head(50000)))
  y_pred_test  = model.predict(xgb.DMatrix(X_test [features]))#.head(50000)))


  for i in [0,1]:

    #select only events where the true class is class {i}
    scores_train = y_pred_train[y_train == i]
    scores_test  = y_pred_test [y_test  == i]

    if i == 0:
      scores_train = 1 - scores_train # get score for class 0
      scores_test  = 1 - scores_test # get score for class 0

    #np.savetxt(f"{path}/scoretrain_{i}.csv", scores_train, delimiter = ",")
    #np.savetxt(f"{path}/scoretest_{i}.csv" , scores_test , delimiter = ",")
    #fill root histos and do KS test

    c1=ROOT.TCanvas()
    h1 = ROOT.TH1F(f'train_{i}', f'train_{i}', 30, 0.2, 0.7)
    h2 = ROOT.TH1F(f'test_{i}' , f'test_{i}' , 30, 0.2, 0.7)

    for s_train, s_test in zip(scores_train, scores_test):
      h1.Fill(s_train)
      h2.Fill(s_test )

    if h1.Integral()!=0: h1.Scale(1./h1.Integral())
    if h2.Integral()!=0: h2.Scale(1./h2.Integral())

    # add to average
    h1.GetXaxis().SetTitle("score")
    h1.GetYaxis().SetRangeUser(0, max([h2.GetMaximum(),h1.GetMaximum()])*1.6)

    if i == 0:
      h1.SetFillColor(ROOT.kBlue)
      h1.SetLineColor(ROOT.kBlue)
    else:
      h1.SetFillColor(ROOT.kRed)
      h1.SetLineColor(ROOT.kRed)

    h1.SetFillStyle(3345)
    h1.Draw('HIST E')
    h1.Draw('E SAME')
    h2.SetLineColor(ROOT.kBlack)
    h2.SetMarkerStyle(8)
    h2.SetMarkerSize(0.5)
    h2.SetMarkerColor(ROOT.kBlack)
    h2.Draw('EP SAME')

    ks_score = h1.KolmogorovTest(h2)
    xpos1 = 0.11 
    xpos2 = 0.5
    ks_value = ROOT.TPaveText(xpos1, 0.76, xpos2, 0.80, 'nbNDC')
    ks_value.AddText(f'KS score of class {i} = {round(ks_score,3)}')
    ks_value.SetFillColor(0)
    ks_value.Draw('EP SAME')

    xpos1 = 0.11 
    xpos2 = 0.5
    leg = ROOT.TLegend(xpos1,.82,xpos2,.88)
    leg.AddEntry(h1 ,'Training' ,'F' )
    leg.AddEntry(h2 ,'Validation' ,'EP' )
    leg.Draw("SAME")

    c1.SaveAs( dt + f"/plots{flag}/KS_test_class{i}.pdf")
    c1.Close()
    del c1
 
def plotCorr(model, xx, score, features, fold):

  for i in range(6):
    xx.loc[:, f"score{i}"] = score[:, i]
    features.append(f"score{i}")

  corr = xx.corr()
  # Set up the matplotlib figure
  f, ax = plt.subplots(figsize=(11, 9))
  # Generate a custom diverging colormap
  cmap = seaborn.diverging_palette(220, 10, as_cmap=True)
  # Draw the heatmap with the mask and correct aspect ratio
  g = seaborn.heatmap(corr, cmap=cmap, vmax=1., vmin=-1, center=0, annot=True, fmt='.1f', square=True, linewidths=.8, cbar_kws={"shrink": .8},  annot_kws={"size": 2})
  # force all ticklabels to show (otherwise it gives an error with set_xticklabels(..)
  g.set_xticks(range(len(features)))
  g.set_yticks(range(len(features)))
  # rotate axis labels
  g.set_xticklabels(features, rotation='vertical')
  g.set_yticklabels(features, rotation='horizontal')
  # plt.show()
  #plt.figure(figsize=(12, 12))
  plt.title(f'Linear correlation matrix - Fold {fold}')
  plt.tight_layout()
  plt.savefig(f"{path_local}/corr_fold_{fold}.pdf")
  plt.clf()
  plt.close()

  xx = xx.drop(columns=[f"score{i}" for i in range(6)])
  return


def plotAcc(model, X_train, X_val, y_train, y_val, history, flag=""):

    X_train = xgb.DMatrix(X_train)
    X_val   = xgb.DMatrix(X_val  )

    n_rounds = len(history["train"]["mlogloss"])

    acc_train = []
    acc_val = []

    for r in range(1, n_rounds + 1):
        pred_train = model.predict(X_train, iteration_range=(0, r))
        pred_val   = model.predict(X_val,   iteration_range=(0, r))

        acc_train.append(
            accuracy_score(y_train, np.argmax(pred_train, axis=1))
        )
        acc_val.append(
            accuracy_score(y_val, np.argmax(pred_val, axis=1))
        )

    epochs = range(1, n_rounds + 1)

    plt.figure()
    plt.plot(epochs, acc_train, label="Training ")
    plt.plot(epochs, acc_val, label="Validation ")
    plt.xlabel("Rounds")
    plt.ylabel("Accuracy")
    plt.legend()
    plt.savefig(path_local + f"/accuracy{flag}.pdf")
    plt.close()

def plotConf (model  , y_pred_val, y_val, fold):

  #make y_pred a 1d list (same shape as y_val)
  y_pred_val_1d = [np.argmax(p) for p in y_pred_val]

  #build cm matrix
  cm = confusion_matrix(y_val, y_pred_val_1d, labels=[0,1,2,3,4,5])#, normalize="true")
  cm = cm.astype(float)

  for i,row in enumerate(cm):
    cm[i] = row / float(sum(row)) 
    cm[i] = [round(entry,2) for entry in cm[i]] 

  disp = ConfusionMatrixDisplay(confusion_matrix=cm, display_labels = [r"$D_s\tau$",r"$D^*_s \tau$", r"$D_s\mu$",r"$D^*_s \mu$","H_b", "comb. + fakes"])
  disp.plot(values_format=".2f")
  plt.xticks(rotation=45, ha="right")
  plt.xlabel("Predicted class")
  plt.ylabel("True class")
  plt.savefig(path_local + f"/cm_fold{fold}.pdf", bbox_inches="tight")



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
  with open(f"{path_local}/history_fold_{fold}.pkl", 'rb') as f:
    history = pickle.load(f)


  return X_train, y_train, w_train, xx_val, y_val, w_val, history



#################
# Load BDT info #
#################

#get the number of folds
files = glob.glob(f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/bdt_training/{dt}/X_train_*.pck")
folds = [int(re.search(r'_(\d+)\.pck', f).group(1)) for f in files]
max_fold = max(folds) #f.e. 9 when we have 10 folds (0, ..., 9)
nfolds = max_fold + 1

print(f"====> Plotting for model with {nfolds} folds")

###################
# K-folding loop  #
###################
dict_epochs          = {}
dict_toPlot_loss     = {}
dict_toPlot_acc      = {}
dict_toPlot_val_loss = {}
dict_toPlot_val_acc  = {}
dict_score_0         = {}
dict_score_1         = {}
dict_score_2         = {}
dict_score_3         = {}
dict_score_4         = {}
dict_score_5         = {}
dict_h1_0            = {}
dict_h2_0            = {}
dict_h1_1            = {}
dict_h2_1            = {}
dict_h1_2            = {}
dict_h2_2            = {}
dict_h1_3            = {}
dict_h2_3            = {}
dict_h1_4            = {}
dict_h2_4            = {}
dict_h1_5            = {}
dict_h2_5            = {}


#for fold in range(nfolds):
for fold in [8,9]:

  print(f"====> Printing for fold {fold}")

  #load data
  X_train, y_train, w_train, X_val, y_val, w_val, history = loadData(dt, fold)  
  features = (X_train.columns).tolist()

  #DEBUG:
  #X_train=X_train.head(100000)
  #y_train=y_train.head(100000)
  #X_val=X_val.head(100000)
  #y_val=y_val.head(100000)

  #load model
  model = xgb.Booster()
  model.load_model(f'/work/pahwagne/RDsTools/classification/bdt_outputs/bdt_{dt}/bdt_model_{fold}.json')
 
  print(f"==> predicting only once for this fold ...")
  dtrain       = xgb.DMatrix(X_train)
  dval         = xgb.DMatrix(X_val)
  y_pred_train = model.predict(dtrain)
  y_pred_val   = model.predict(dval)
  print(f"==> prediction DONE")


  #plot!
  plotAcc  (model  , X_train   , X_val  ,y_train    ,y_val , history, flag   = f"_fold{fold}")
  print(f"==> acc DONE")

  plotRoc  (model  , y_pred_train, y_pred_val ,y_train    ,y_val , flag   = f"_fold{fold}", roc_type = "")
  print(f"==> roc DONE")

  plotConf (model  , y_pred_val, y_val, fold)
  print(f"==> connfusion matrix DONE")

  plotLoss (history,                                        flag   = f"_fold{fold}")
  print(f"==> loss DONE")

  plotScore(model  , y_pred_val, X_val,              y_val , flag   = f"_fold{fold}")
  print(f"==> score DONE")

  doKsTest (model  , X_train   ,X_val   ,y_train   ,y_val , fold   = fold          )
  print(f"==> KS DONE")

  plotCorr (model  , X_train, y_pred_train, features, fold)
  print(f"==> corr DONE")


