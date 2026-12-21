import os
import sys
import re
import glob
import pickle
import argparse
import multiprocessing as mp
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
 
import numpy as np
 
################################################
# Logic: We train on wrong  vs right sign data #
# in the left data SB, interpret the score as  #
# a weight for the wrong sign data.            #
# Evaluation happens on the right SB as a test #
################################################
 
# Set: export PYTHONNOUSERSITE=1 when running on CPU with cpu_bdt environment!
 
N_CLASSES  = 8   # overwritten per fold from the model's output shape
 
# labels in the order of is_signal in the training script
CLASS_LABELS = [r"$D_s\tau$", r"$D^*_s \tau$", r"$D_s\mu$", r"$D^*_s \mu$",
                r"$H_b$ (327)", r"$H_b$ (337)", r"$H_b$ rest", "comb. + fakes"]
 
# one colour per class (tab10 has 10 distinct colours)
CLASS_COLORS = ['c', 'g', 'm', 'r', 'b', 'orange', 'saddlebrown', 'k', 'olive', 'pink']
 
 
def class_label(i):
  return CLASS_LABELS[i] if i < len(CLASS_LABELS) else f"class {i}"
PNFS_BASE  = "/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/bdt_training"
LOCAL_BASE = "/work/pahwagne/RDsTools/classification/bdt_outputs"
 
 
def setup_libs():
  """Import heavy libs inside the worker (spawn-safe) and force batch / non-GUI backends."""
  global xgb, plt, seaborn, ROOT, pd
  global accuracy_score, roc_curve, auc, confusion_matrix, ConfusionMatrixDisplay
 
  import matplotlib
  matplotlib.use("Agg")                     # no display on the server
  import matplotlib.pyplot as plt
  import pandas as pd
  import xgboost as xgb
  import seaborn
  import ROOT
  from sklearn.metrics import accuracy_score, roc_curve, auc, confusion_matrix, ConfusionMatrixDisplay
 
  ROOT.gROOT.SetBatch(True)                 # never try to open X11 windows for TCanvas
  ROOT.gErrorIgnoreLevel = ROOT.kWarning    # silence "Info in <TCanvas::Print>" spam
  ROOT.gStyle.SetOptStat(0)
  ROOT.gStyle.SetOptTitle(0)
  ROOT.TH1.AddDirectory(False)              # avoid "replacing existing histogram" warnings
 
  sys.path.append(os.path.abspath("/work/pahwagne/RDsTools/help"))
  # equivalent of `from helper import *` from the original script
  import helper
  globals().update({k: v for k, v in vars(helper).items() if not k.startswith("_") and k not in globals()})
 
 
#######################################
# Plot ROC curve                      #
#######################################
 
def plotRoc(path_local, y_pred_train, y_pred_val, y_train, y_val, flag="", roc_type=""):
 
  col = CLASS_COLORS
  linestyles = ['solid', 'dotted', 'dashed', 'dashdot']
 
  for sig in range(N_CLASSES):
 
    fpr_train, tpr_train, _ = roc_curve((y_train == sig).astype(int), y_pred_train[:, sig])
    fpr_val,   tpr_val,   _ = roc_curve((y_val   == sig).astype(int), y_pred_val  [:, sig])
 
    plt.figure()
    plt.plot(fpr_train, tpr_train, label=f'Train AUC = {round(auc(fpr_train, tpr_train), 4)}', color=col[1], linestyle=linestyles[0])
    plt.plot(fpr_val,   tpr_val,   label=f'Val AUC = {round(auc(fpr_val, tpr_val), 4)}',       color=col[2], linestyle=linestyles[2])
 
    xy = np.linspace(0, 1, 11)
    plt.plot(xy, xy, color='grey', linestyle='--', label='No skill')
    plt.title(f'One-vs-all ROC of class {sig} - {roc_type}')
    plt.xlabel('False positive rate')
    plt.ylabel('True positive rate')
    plt.legend()
    plt.savefig(path_local + f'/roc_{roc_type}_class{sig}{flag}.pdf')
    plt.close()
 
 
#######################################
# Plot loss function                  #
#######################################
 
def plotLoss(path_local, history, flag=""):
 
  loss_train = history["train"]["mlogloss"]
  loss_val   = history["eval" ]["mlogloss"]
  epochs     = range(1, len(loss_train) + 1)
 
  plt.figure()
  plt.plot(epochs, loss_train, 'g', label='Training loss')
  plt.plot(epochs, loss_val,   'b', label='Validation loss')
  plt.xlabel('Rounds')
  plt.ylabel('Loss')
  plt.legend()
  plt.savefig(path_local + f'/loss{flag}.pdf')
  plt.close()
 
 
def plotScore(path_local, y_pred_val, y_test, flag=""):
 
  col = CLASS_COLORS
 
  for i in range(N_CLASSES):
 
    scores = y_pred_val[y_test == i]
 
    plt.figure()
    for j in range(N_CLASSES):
      plt.hist(scores[:, j], bins=31, range=(0, 1), alpha=0.5, color=col[j], histtype='stepfilled', label=class_label(j), density=True)
    plt.legend()
    plt.savefig(f"{path_local}/scores_for_class_{i}{flag}.pdf")
    plt.close()
 
    plt.figure()
    counts = np.bincount(np.argmax(scores, axis=1), minlength=N_CLASSES)
    plt.bar(range(len(counts)), counts, color=col[i], alpha=0.5, label=class_label(i))
    plt.xticks(range(N_CLASSES), [class_label(k) for k in range(N_CLASSES)], rotation=45, ha="right")
    plt.tight_layout()
    plt.legend()
    plt.savefig(f"{path_local}/class_pred_for_class_{i}{flag}.pdf")
    plt.close()
 
 
def doKsTest(path_local, y_pred_train, y_pred_test, y_train, y_test, fold=None):
  """Uses the predictions computed once per fold (the original re-predicted here)
  and fills the histograms in C++ via FillN instead of a Python Fill() loop."""
 
  for i in range(N_CLASSES):
 
    scores_train = np.ascontiguousarray(y_pred_train[y_train == i, i], dtype=np.float64)
    scores_test  = np.ascontiguousarray(y_pred_test [y_test  == i, i], dtype=np.float64)
 
    h1 = ROOT.TH1F(f'train_{i}_f{fold}', f'train_{i}', 50, 0, 1)
    h2 = ROOT.TH1F(f'test_{i}_f{fold}' , f'test_{i}' , 50, 0, 1)
 
    # NOTE: the original zip(train, test) loop silently truncated the training
    # sample to the size of the test sample. Here every event is used.
    if len(scores_train): h1.FillN(len(scores_train), scores_train, np.ones_like(scores_train))
    if len(scores_test ): h2.FillN(len(scores_test ), scores_test , np.ones_like(scores_test ))
 
    c1 = ROOT.TCanvas(f"c_ks_{i}_f{fold}", "", 800, 600)
    if h1.Integral() != 0: h1.Scale(1. / h1.Integral())
    if h2.Integral() != 0: h2.Scale(1. / h2.Integral())
 
    h1.GetXaxis().SetTitle("score")
    h1.GetYaxis().SetRangeUser(0, max([h2.GetMaximum(), h1.GetMaximum()]) * 1.6)
    h1.SetFillColor(ROOT.kGreen + 2)
    h1.SetLineColor(ROOT.kGreen + 2)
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
    ks_value.AddText(f'KS score of class {i} = {round(ks_score, 3)}')
    ks_value.SetFillColor(0)
    ks_value.Draw('SAME')
    leg = ROOT.TLegend(.55, .82, .83, .88)
    leg.AddEntry(h1, 'Training',   'F')
    leg.AddEntry(h2, 'Validation', 'EP')
    leg.Draw("SAME")
    c1.SaveAs(f"{path_local}/KS_test_class_{i}_fold_{fold}.pdf")
    c1.Close()
 
 
def plotCorr(path_local, X, score, fold, max_rows=500_000, seed=42):
  """Correlation matrix on a random subsample (shown with 1 decimal, so 500k
  rows is far more than enough). Does not modify X or the feature list."""
 
  n = len(X)
  if max_rows and n > max_rows:
    idx = np.random.default_rng(seed).choice(n, size=max_rows, replace=False)
    idx.sort()
  else:
    idx = np.arange(n)
 
  xx = X.iloc[idx].copy()
  for i in range(N_CLASSES):
    xx[f"score{i}"] = score[idx, i]
  features = xx.columns.tolist()
 
  corr = xx.corr()
  f, ax = plt.subplots(figsize=(11, 9))
  cmap = seaborn.diverging_palette(220, 10, as_cmap=True)
  g = seaborn.heatmap(corr, cmap=cmap, vmax=1., vmin=-1, center=0, annot=True, fmt='.1f', square=True,
                      linewidths=.8, cbar_kws={"shrink": .8}, annot_kws={"size": 2}, ax=ax)
  g.set_xticks(np.arange(len(features)) + 0.5)
  g.set_yticks(np.arange(len(features)) + 0.5)
  g.set_xticklabels(features, rotation='vertical')
  g.set_yticklabels(features, rotation='horizontal')
  plt.title(f'Linear correlation matrix - Fold {fold}')
  plt.tight_layout()
  plt.savefig(f"{path_local}/corr_fold_{fold}.pdf")
  plt.close()
 
 
def accuracy_vs_rounds(model, X, y, rounds, nthread):
  """Accuracy after each round in `rounds` (ascending).
 
  Uses a fresh DMatrix: XGBoost caches predictions per DMatrix, so with
  ascending iteration ranges (0, r) each call only evaluates the new trees.
  (Reusing a DMatrix already predicted with all trees would break this.)
  The remaining cost is a fixed overhead per call, so the main speed-up is
  evaluating fewer rounds (see --acc-points).
  """
  dmat = xgb.DMatrix(X, nthread=nthread)
  acc  = []
  for r in rounds:
    pred = model.predict(dmat, iteration_range=(0, r))
    acc.append(float(np.mean(np.argmax(pred, axis=1) == y)))
  del dmat
  return acc
 
 
def plotAcc(path_local, model, X_train, X_val, y_train, y_val, history, nthread, flag="", n_points=100):
 
  n_rounds = min(len(history["train"]["mlogloss"]), model.num_boosted_rounds())
 
  if n_points and n_points < n_rounds:
    rounds = np.unique(np.linspace(1, n_rounds, n_points).astype(int)).tolist()
  else:
    rounds = list(range(1, n_rounds + 1))
 
  acc_train = accuracy_vs_rounds(model, X_train, y_train, rounds, nthread)
  acc_val   = accuracy_vs_rounds(model, X_val,   y_val,   rounds, nthread)
 
  plt.figure()
  plt.plot(rounds, acc_train, label="Training ")
  plt.plot(rounds, acc_val,   label="Validation ")
  plt.xlabel("Rounds")
  plt.ylabel("Accuracy")
  plt.legend()
  plt.savefig(path_local + f"/accuracy{flag}.pdf")
  plt.close()
 
 
def plotConf(path_local, y_pred_val, y_val, fold):
 
  y_pred_val_1d = np.argmax(y_pred_val, axis=1)
  cm = confusion_matrix(y_val, y_pred_val_1d, labels=list(range(N_CLASSES)), normalize="true")
  cm = np.round(cm, 2)
 
  disp = ConfusionMatrixDisplay(confusion_matrix=cm, display_labels=[class_label(k) for k in range(N_CLASSES)])
  disp.plot(values_format=".2f")
  plt.xticks(rotation=45, ha="right")
  plt.xlabel("Predicted class")
  plt.ylabel("True class")
  plt.savefig(path_local + f"/cm_fold{fold}.pdf", bbox_inches="tight")
  plt.close("all")
 
 
def _load_pickle(fname):
  with open(fname, 'rb') as f:
    return pickle.load(f)
 
 
def loadData(dt, fold, path_local):
  """Reads the 7 pickles in parallel threads (I/O bound, helps a lot on /pnfs)."""
 
  path = f"{PNFS_BASE}/{dt}"
  print(f"====> [fold {fold}] Loading data from {path}", flush=True)
 
  names = {
    "X_train": f"{path}/X_train_{fold}.pck",
    "y_train": f"{path}/y_train_{fold}.pck",
    "w_train": f"{path}/w_train_{fold}.pck",
    "X_val"  : f"{path}/X_val_{fold}.pck",
    "y_val"  : f"{path}/y_val_{fold}.pck",
    "w_val"  : f"{path}/w_val_{fold}.pck",
    "history": f"{path_local}/history_fold_{fold}.pkl",
  }
  with ThreadPoolExecutor(max_workers=len(names)) as ex:
    futs = {k: ex.submit(_load_pickle, v) for k, v in names.items()}
    d = {k: f.result() for k, f in futs.items()}
 
  return d["X_train"], d["y_train"], d["w_train"], d["X_val"], d["y_val"], d["w_val"], d["history"]
 
 
def process_fold(dt, fold, nthread, acc_points, corr_rows):
 
  setup_libs()
  os.environ["OMP_NUM_THREADS"] = str(nthread)
 
  path_local = f"{LOCAL_BASE}/bdt_{dt}"
  tag = f"[fold {fold}]"
  print(f"====> {tag} start ({nthread} threads)", flush=True)
 
  X_train, y_train, w_train, X_val, y_val, w_val, history = loadData(dt, fold, path_local)
 
  # numpy labels -> fast boolean masks everywhere
  y_train_np = np.asarray(y_train).ravel()
  y_val_np   = np.asarray(y_val).ravel()
 
  model = xgb.Booster()
  model.load_model(f'{path_local}/bdt_model_{fold}.json')
  model.set_param({"nthread": nthread})
 
  print(f"==> {tag} predicting only once for this fold ...", flush=True)
  dtrain       = xgb.DMatrix(X_train, nthread=nthread)
  dval         = xgb.DMatrix(X_val,   nthread=nthread)
  y_pred_train = model.predict(dtrain)
  y_pred_val   = model.predict(dval)
  del dtrain, dval
 
  global N_CLASSES
  N_CLASSES = y_pred_val.shape[1]
  print(f"==> {tag} model has {N_CLASSES} classes", flush=True)
  print(f"==> {tag} prediction DONE", flush=True)
 
  flag = f"_fold{fold}"
 
  plotAcc  (path_local, model, X_train, X_val, y_train_np, y_val_np, history, nthread, flag=flag, n_points=acc_points)
  print(f"==> {tag} acc DONE", flush=True)
 
  plotRoc  (path_local, y_pred_train, y_pred_val, y_train_np, y_val_np, flag=flag, roc_type="")
  print(f"==> {tag} roc DONE", flush=True)
 
  plotConf (path_local, y_pred_val, y_val_np, fold)
  print(f"==> {tag} confusion matrix DONE", flush=True)
 
  plotLoss (path_local, history, flag=flag)
  print(f"==> {tag} loss DONE", flush=True)
 
  plotScore(path_local, y_pred_val, y_val_np, flag=flag)
  print(f"==> {tag} score DONE", flush=True)
 
  doKsTest (path_local, y_pred_train, y_pred_val, y_train_np, y_val_np, fold=fold)
  print(f"==> {tag} KS DONE", flush=True)
 
  plotCorr (path_local, X_train, y_pred_train, fold, max_rows=corr_rows)
  print(f"==> {tag} corr DONE", flush=True)
 
  return fold
 
 
def main():
 
  parser = argparse.ArgumentParser()
  parser.add_argument('-dt', '--datetime', required=True)
  parser.add_argument('-f', '--folds', type=int, nargs='*', default=None,
                      help="folds to plot (default: all found on /pnfs)")
  parser.add_argument('-j', '--workers', type=int, default=0,
                      help="folds processed in parallel (default: min(#folds, #cpus//4))")
  parser.add_argument('--acc-points', type=int, default=100,
                      help="evaluate the accuracy curve at this many rounds (0 = every round, slow)")
  parser.add_argument('--corr-rows', type=int, default=500_000,
                      help="rows used for the correlation matrix (0 = all)")
  args = parser.parse_args()
  dt = args.datetime
 
  files = glob.glob(f"{PNFS_BASE}/{dt}/X_train_*.pck")
  all_folds = sorted(int(re.search(r'_(\d+)\.pck', f).group(1)) for f in files)
  folds = args.folds if args.folds else all_folds
  print(f"====> Model has {len(all_folds)} folds, plotting folds {folds}")
 
  ncpu    = os.cpu_count() or 1
  workers = args.workers or max(1, min(len(folds), ncpu // 4))
  workers = min(workers, len(folds))
  nthread = max(1, ncpu // workers)
  print(f"====> {workers} parallel fold(s) x {nthread} threads each (cpus: {ncpu})")
 
  if workers == 1:
    for fold in folds:
      process_fold(dt, fold, nthread, args.acc_points, args.corr_rows)
    return
 
  # spawn: fresh interpreter per worker -> safe with ROOT and OpenMP
  ctx = mp.get_context("spawn")
  with ProcessPoolExecutor(max_workers=workers, mp_context=ctx) as ex:
    futs = {ex.submit(process_fold, dt, f, nthread, args.acc_points, args.corr_rows): f for f in folds}
    for fut in as_completed(futs):
      fut.result()  # re-raise any error from the worker
      print(f"====> fold {futs[fut]} finished", flush=True)
 
 
if __name__ == "__main__":
  main()
