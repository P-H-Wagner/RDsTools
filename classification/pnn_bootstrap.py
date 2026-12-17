from concurrent.futures import ProcessPoolExecutor
import pdb
import numpy as np
import pandas as pd
from glob import glob
import matplotlib
import matplotlib.pyplot as plt
import sys
import os
import glob
import time
import ROOT
import json 
import yaml
import tensorflow as tf
from tensorflow import keras
from sklearn.metrics import roc_auc_score, roc_curve
from datetime import datetime
import argparse
from root_numpy import tree2array
import random

sys.path.append(os.path.abspath("/work/pahwagne/RDsTools/help"))
from helper import *

ROOT.gStyle.SetOptStat(0)
ROOT.gStyle.SetOptTitle(0)

#################################################
# Logic: sign-flip parametric NN (pNN)          #
#                                               #
# 1) We train wrong vs right sign data in the   #
#    phiPi_m sidebands (no Ds there).           #
# 2) phiPi_m is an INPUT of the NN: the score   #
#    is smooth in the mass, so it can be used   #
#    under the Ds peak, where we never trained. #
# 3) Signal-like MC in the sidebands is         #
#    subtracted from the right sign (negative   #
#    weights): the NN learns the combinatorial. #
# 4) Weight for wrong sign: p/(1-p) * prior,    #
#    capped at 20.                              #
# 5) 5 folds (event % 5): every event gets its  #
#    weight from the model which did not see it.#
# 6) Validation: calibration in phiPi_m, closure#
#    in the near sidebands, weight distribution.#
#################################################


# Set: export PYTHONNOUSERSITE=1 when running on CPU with cpu_bdt environment! (needs tensorflow / keras)

parser = argparse.ArgumentParser()
parser.add_argument('-d', '--debug'  , action='store_true' )
parser.add_argument('-m', '--model'  )
parser.add_argument('-p', '--pnn'    ) # folder of an earlier pNN training: no training, only weights and plots
parser.add_argument('-n', '--n_runs' , type=int, default=1) # number of equivalent trainings (only the seeds differ), data is loaded once
parser.add_argument('-b', '--bootstrap', action='store_true') # each run also resamples the training events (Poisson(1) weights)
parser.add_argument('-o', '--out'    ) # output folder (default: date and time). Needed for --prepare and --run
parser.add_argument('--prepare'      , action='store_true') # slurm step 1: load data, normalisation fit, training sample -> <out>/cache, no training
parser.add_argument('-r', '--run'    , type=int) # slurm step 2: train only this run from the prepared data
parser.add_argument('-c', '--cache'  ) # prepared data: files <cache>_df_train.pkl, ... (default: <out>/cache/cache)
args = parser.parse_args()

if (args.prepare or args.run is not None) and not args.out:
  sys.exit("--prepare and --run need the output folder: -o <folder>")

# python bdt_trainer_pnn.py -n 20        -> 20 trainings, different seeds
# python bdt_trainer_pnn.py -n 20 -b     -> 20 trainings, different seeds + bootstrap of the training events
# python bdt_trainer_pnn.py -p <folder>  -> no training, loads all runs found in <folder>/run*

#ipython -i bdt_trainer_pnn.py -- --debug
#
# Workflow for the MC normalisation:
#   the script always starts with the normalisation fit (wrong sign as combinatorial),
#   s_mc and lambda_hb from the fit are used for the MC subtraction in the training

debug = False
if args.debug: debug = args.debug
if args.model: nn_model = args.model

# Load datasets 
chain = ROOT.TChain("tree")

data_path_ws = []
data_path_rs = []


##################################
# Load RS and WS data            #
##################################

#for f in split_by_parts["data_bph1"]:
#
#  #f_wrong = f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/with_iso/{f}WS_fullBPark/*"
#  #f_right = f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/with_iso/{f}_fullBPark/*"
#
#  #we train on pre-trained data
#  data_path_ws.append(f_wrong) 
#  print(f"appending: {f_wrong}")
#  data_path_rs.append(f_right) 
#  print(f"appending: {f_right}")

#model = "2026_12_10_13_07_12"
#model = "2026_12_12_01_43_08"
model = "2026_12_15_22_00_57"
f_wrong = f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/score_trees/data_bph1WS_{model}/*"
f_right = f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/score_trees/data_bph1_{model}/*"

print(f"appending: {f_wrong}")
print(f"appending: {f_right}")

data_path_ws.append(f_wrong)
data_path_rs.append(f_right) 


##################################
# Load MC to subtract from RS    #
##################################

mc_path_sig = []
mc_path_hb  = []

#for f in sig_flatNanos:
#  mc_path_sig.append(f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/with_iso/{f}_fullBPark/*")
#  print(f"appending MC: {mc_path_sig[-1]}")
#
#for f in hb_flatNanos:
#  mc_path_hb.append(f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/with_iso/{f}_fullBPark/*")
#  print(f"appending MC: {mc_path_hb[-1]}")


f_sig = f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/score_trees/sig_{model}/*"
f_hb  = f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/score_trees/hb_{model}/*"

mc_path_sig.append(f_sig)
mc_path_hb.append(f_hb)


print(f"appending MC: {f_sig}")
print(f"appending MC: {f_hb}")



#date time
now = datetime.now()
dt  = now.strftime("%d_%m_%Y_%H_%M_%S")

# fixed output folder (slurm), or the folder of a prepared training when pooling it
if args.out: dt = args.out

# prepared data (slurm): <cache>_df_train.pkl, <cache>_df_wrong.pkl, <cache>_df_correct.pkl, <cache>_meta.json
if args.cache: cache = args.cache
elif args.pnn: cache = args.pnn + "/cache/cache"
else:          cache = dt + "/cache/cache"

from_cache = (args.run is not None) or os.path.exists(cache + "_meta.json")

# pooling a prepared training: plots go into the same folder
if args.pnn and from_cache: dt = args.pnn


#######################################
# MC Normalization                    #
#######################################

# MC subtraction: normalisation of the MC to the data (from the template fit)
s_mc          = None     # scale of the signal MC, set by the normalisation fit
lambda_hb     = None     # scale of the Hb MC, relative to the signal MC, set by the normalisation fit
subtract_mc   = True     # set to False for a first test without MC subtraction

with open(f"/work/pahwagne/RDsTools/hammercpp/development_branch/weights/{averageWeightsYaml}/average_weights.yaml","r") as f:
  averages = yaml.safe_load(f)

av_dsmu      = averages["central_w_dsmu"]
av_dstau     = averages["central_w_dstau"]
av_dsstarmu  = averages["central_w_dsstarmu"]
av_dsstartau = averages["central_w_dsstartau"]

#create a string to get the average weight
central_av = f"(gen_sig==0) * {av_dsmu} + (gen_sig==1) * {av_dstau} + (gen_sig==10) * {av_dsstarmu} + (gen_sig==11) * {av_dsstartau}"

sig_weight    = f"central_w * trigger_sf * w_pu / ({central_av})"      
hb_weight     = "trigger_sf * w_pu "      


#######################################
# pNN settings                        #
#######################################


n_folds       = 5        # fold of an event = event % 5
w_max         = 40.0     # maximum weight
val_fraction  = 0.1      # fraction of the training events used for the early stopping
max_per_class = 2000000  # use at most this many wrong / right sign events in the training
max_mc        = 1000000  # use at most this many events per MC sample

width         = 256      # neurons per hidden layer (6 hidden layers)
epochs        = 60
patience      = 6        # early stopping: stop after 6 epochs without improvement
lr            = 1e-3     # learning rate
wd            = 1e-4     # weight decay
batch_size    = 4096

norm_bin      = 0.0025   # GeV, bin width of the normalisation fit

#######################################
# Load the dataframe                  #
#######################################

def load_one_file(name, branches, selection):

    f = ROOT.TFile.Open(name)
    tree_obj = f.Get("tree")

    arr = tree2array(tree_obj, selection=selection, branches=branches)
    df = pd.DataFrame(arr)
    print(name, df.shape, f"{df.memory_usage(deep=True).sum()/1024**3:.2f} GB")

    f.Close()
    del arr

    return df

# top-level helper
def load_file_for_pool(fn_br_sel):
    fn, branches, selection = fn_br_sel
    return load_one_file(fn, branches, selection)


def getDf(path, branches = None, selection = None, debug = None):

  print("Start loading df...")

  if isinstance(path,list):
    files = []
    for p in path:
      files += glob.glob(p)
  else:
    files = glob.glob(path)

  if debug:
    print("Loading less files for debugging...")
    files = files[:3]
    print(files)

  dfs = []
  batch_size = 50

  with ProcessPoolExecutor(max_workers=4) as exe:

      for i in range(0, len(files), batch_size):

          batch_files = files[i:i+batch_size]
          args = [(fn, branches, selection) for fn in batch_files]

          results = list(exe.map(load_file_for_pool, args))

          dfs.append(pd.concat(results, ignore_index=True))

          del results
          import gc
          gc.collect()

          print(f"Loaded {min(i+batch_size, len(files))}/{len(files)} files")

  df = pd.concat(dfs, ignore_index=True)
  # no random subsampling here: it is done in the training sample (max_per_class)

  del dfs
  gc.collect()

  return df

#######################################
# Define signal regions and sidebands #
#######################################

# All regions in m(KKpi) - m(Ds):
#
#   training sidebands:  -220 to -138 MeV,  -60 to -35 MeV,  +35 to +60 MeV,  +62 to +185 MeV
#   window:              -60  to +60  MeV  (loaded, but only used for the validation, never trained on)
#
# -138 to -60 MeV is never used: the D+ -> phi pi peak sits there.

sb1    = f"(({dsMass_ - 0.220} < phiPi_m) && (phiPi_m < {dsMass_ - 0.138}))"
sb2    = f"(({dsMass_ - 0.060} < phiPi_m) && (phiPi_m < {dsMass_ - 0.035}))"
sb3    = f"(({dsMass_ + 0.035} < phiPi_m) && (phiPi_m < {dsMass_ + 0.060}))"
sb4    = f"(({dsMass_ + 0.062} < phiPi_m) && (phiPi_m < {dsMass_ + 0.185}))"
window = f"(({dsMass_ - 0.060} < phiPi_m) && (phiPi_m < {dsMass_ + 0.060}))"

training_sidebands = f"({sb1} || {sb2} || {sb3} || {sb4})"
loaded_region      = f"({sb1} || {sb2} || {sb3} || {sb4} || {window})"


# The same regions for the dataframes (dm in MeV)

def getDm(df):
  # m(KKpi) - m(Ds) in MeV
  return (df["phiPi_m"].values - dsMass_) * 1000.

def isTrainingSideband(df):
  dm  = getDm(df)
  sb1 = (dm > -220) & (dm < -138)
  sb2 = (dm >  -60) & (dm <  -35)
  sb3 = (dm >   35) & (dm <   60)
  sb4 = (dm >   62) & (dm <  185)
  return sb1 | sb2 | sb3 | sb4

def isNearSideband(df):
  # near sidebands: 35 < |dm| < 60 MeV
  dm = getDm(df)
  return (np.abs(dm) > 35) & (np.abs(dm) < 60)

def isPeak(df):
  # peak: |dm| < 35 MeV (contains the Ds in data!)
  dm = getDm(df)
  return np.abs(dm) < 35


# sign conditions
pimu_wrong   = "&& ((mu_charge*pi_charge > 0) && (k1_charge*k2_charge < 0))" # pimu wrong
kk_wrong     = "&& ((k1_charge*k2_charge > 0))"                              # kk wrong 
correct_sign = "&& ((k1_charge*k2_charge < 0) && (mu_charge*pi_charge < 0))"

d_plus_window = 0.05 #0.050 # GeV
lambda_window = 0.025 #0.020 # GeV

#check charge between kaon and pion
k1_pi_charge = f"(k1_charge * pi_charge)"
k2_pi_charge = f"(k2_charge * pi_charge)"

d_plus_k1_wrong     = f"fabs(kPiPi_m_k1_wrong - 1.86966)"
d_plus_k2_wrong     = f"fabs(kPiPi_m_k2_wrong - 1.86966)"
lambda_k1_wrong     = f"fabs(pKPi_m_k1_wrong - 2.28646)"
lambda_k2_wrong     = f"fabs(pKPi_m_k2_wrong - 2.28646)"

#selection on the comb. score (pNN reference: bdt_score5 < 0.1), e.g. " && (score5 < 0.1)" on the score trees
score_cut = " && (score7<0.1)"

#same base: sidebands + window
train_region_rs = with_iso + f" && {loaded_region} " + score_cut
train_region_ws = with_iso + f" && {loaded_region} " + score_cut

#exclude d+ window
train_region_rs += f"&& (({k2_pi_charge} > 0) * ({d_plus_k2_wrong} > {d_plus_window}) + ({k1_pi_charge} > 0) * ({d_plus_k1_wrong} > {d_plus_window})) "
train_region_ws += f"&& (({k2_pi_charge} > 0) * ({d_plus_k2_wrong} > {d_plus_window}) + ({k1_pi_charge} > 0) * ({d_plus_k1_wrong} > {d_plus_window})) "
#exclude lambda window
train_region_rs += f"&& (({k2_pi_charge} > 0) * ({lambda_k2_wrong} > {lambda_window}) + ({k1_pi_charge} > 0) * ({lambda_k1_wrong} > {lambda_window})) " 
train_region_ws += f"&& (({k2_pi_charge} > 0) * ({lambda_k2_wrong} > {lambda_window}) + ({k1_pi_charge} > 0) * ({lambda_k1_wrong} > {lambda_window})) " 

#MC: only the training sidebands, same vetoes as the right sign
mc_region  = with_iso + f" && {training_sidebands} " + score_cut
mc_region += f"&& (({k2_pi_charge} > 0) * ({d_plus_k2_wrong} > {d_plus_window}) + ({k1_pi_charge} > 0) * ({d_plus_k1_wrong} > {d_plus_window})) "
mc_region += f"&& (({k2_pi_charge} > 0) * ({lambda_k2_wrong} > {lambda_window}) + ({k1_pi_charge} > 0) * ({lambda_k1_wrong} > {lambda_window})) " 

#MC for the normalisation fit: same selection, full mass range
mc_region_all  = with_iso + score_cut
mc_region_all += f"&& (({k2_pi_charge} > 0) * ({d_plus_k2_wrong} > {d_plus_window}) + ({k1_pi_charge} > 0) * ({d_plus_k1_wrong} > {d_plus_window})) "
mc_region_all += f"&& (({k2_pi_charge} > 0) * ({lambda_k2_wrong} > {lambda_window}) + ({k1_pi_charge} > 0) * ({lambda_k1_wrong} > {lambda_window})) " 

#MC truth: signal = Ds mu, Ds tau, Ds* mu, Ds* tau.  Hb = everything else with a true Ds mu from the same mother
sig_truth = " && ((gen_sig == 0) || (gen_sig == 1) || (gen_sig == 10) || (gen_sig == 11))"
hb_truth  = " && (gen_sig != 0) && (gen_sig != 1) && (gen_sig != 10) && (gen_sig != 11) && (gen_match_success == 1) && (gen_same_mother == 1)"

low_mass     = f"&& (dsMu_m < {bsMass_})"
high_mass    = f"((dsMu_m > {bsMass_}))"

start_time = time.time()

#trigger = " && (mu7_ip4==1)"
trigger = " "

#######################################
# Defining training features          #
#######################################

features = [

    "score0",
    "score1",
    "score2",
    "score3",
    "score4",
    "score5",
    "score6",
    "score7",
    #"score6",
    
    # helicity
    'cosPhiDs_lhcb_alt',
    'cosPhiDs_reco_1',
    'cosPhiDs_reco_2',
    
    'cosMuW_lhcb_alt',
    #'cosMuW_reco_1',
    #'cosMuW_reco_2',
    
    'cosPlaneDs_lhcb_alt',
    'cosPlaneDs_reco_1',
    'cosPlaneDs_reco_2',
    
    'cosPiK1',
    
    # vertex info
    #'fv_chi2', # dont take prob, they can hit the prec. limit when small!
    #'tv_chi2', # "
    #'sv_chi2', # "
    
    # displacement
    'lxyz_bs_sig', #contains nans
    'lxyz_ds_sig', #contains nans
    
    #'dxy_mu_sig_pv',
    #'dxy_mu_sig_sv',
    
    # kinematics
    'mu_pt',
    'mu_eta',
    'pi_pt',
    #'pi_eta',
    'k1_pt',
    #'k1_eta',
    'k2_pt',
    #'k2_eta',
    
    # masses
    #'kk_m',
    #'phiPi_m',
    #'dsMu_m',
    
    # delta R
    #'kk_deltaR',
    #'phiPi_deltaR',
    #'dsMu_deltaR',
    
    # q2 and co
    
    'bs_pt_lhcb_alt',
    'e_star_lhcb_alt',
    'q2_lhcb_alt',
    'm2_miss_lhcb_alt',
    'pt_miss_lhcb_alt',
    
    'bs_pt_reco_1',
    'e_star_reco_1',
    'q2_reco_1',
    'pt_miss_reco_1',
    'm2_miss_reco_1',
    
    'bs_pt_reco_2',
    'e_star_reco_2',
    'q2_reco_2',
    'pt_miss_reco_2',
    'm2_miss_reco_2',
    
    #'disc_negativity',
    #'ds_vtx_cosine_xy_pv',
    #'kappa',
    
    #'signed_decay_ip3d_mu_ds_sv',
    'signed_decay_ip3d_mu_bs_sv',
    
    #'rel_iso_03',
    'rel_iso_03_pv',
    #'rel_iso_03_sv',
    #'rel_iso_03_ds_sv',
    #'rel_iso_03_tv',
    
    "e_gamma",
    
    "photon_pt",
    "gamma_dm",
    #"dsPhotonMu_m",
    
    "bs_mass_corr",
    #"bs_mass_corr",
    #"bs_mass_corr_photon)",
    #"ds_perp",
    #"ds_perp_photon",
    "ds_mu_perp",
    #"ds_mu_perp_photon"
    
    'ds_rf_cos_pi'       ,
    'ds_rf_psi'          ,
    'ds_rf_cos_k'        ,
    'ptfrac_pi'          ,
    'ptfrac_kss'         ,
    'efrac_kss_kk'       ,
    'm_kos_pi'           ,
    'm_kos_kss2pi'       ,
    
    


    "phiPi_m", # the mass: input of the parametric NN, MUST be the LAST feature

]

add_branches = [

    "q2_coll",
    "q2_lhcb_alt",
    "q2_reco_1",
    "q2_reco_2",

    "bs_pt_lhcb_alt",
    "bs_pt_coll",
    "bs_pt_reco_1",
    "bs_pt_reco_2",

    "kk_deltaR",
    "phiPi_deltaR",
    "dsMu_deltaR",

    "pt_miss_coll",  
    "pt_miss_lhcb_alt",  
    "pt_miss_reco_1",  
    "pt_miss_reco_2",  

    "m2_miss_coll",  
    "m2_miss_lhcb_alt",  
    "m2_miss_reco_1",  
    "m2_miss_reco_2",  

    "phiPi_m",
    "kk_m",

    "mu_pt",
    "mu_eta",
    "pi_pt",
    "pi_eta",
    "k1_pt",
    "k2_pt",
    "k1_eta",
    "k2_eta",

    "bs_eta_lhcb_alt",
    "bs_phi_lhcb_alt",

    "dsMu_m",

    "fv_chi2",
    "sv_chi2",
    "tv_chi2",

    "cosPiK1",
    "cosMuW_coll",
    "cosMuW_lhcb_alt",
    "cosMuW_reco_1",
    "cosMuW_reco_2",

    "e_gamma",

    "event",

    "mu7_ip4",
    "mu9_ip6",

    "mu_charge",
    "pi_charge",
    "k1_charge",
    "k2_charge",

    "e_star_coll",
    "e_star_lhcb_alt",
    "e_star_reco_1",
    "e_star_reco_2",

    "lxy_ds", 

    "mu_is_global", 
    "mu_id_medium", 

    "disc_negativity",
    "ds_vtx_cosine_xyz_pv",
    "kappa",

    'lxy_bs_sig',
    'lxy_ds_sig',
    
    'dxy_mu_pv',
    'dxy_mu_sig_pv',
    'dxy_mu_err_pv',

    'signed_decay_ip3d_mu_ds_sv',
    'signed_decay_ip3d_mu_bs_sv',
    
    'rel_iso_03_pv',
   
    'ds_perp',
    'bs_mass_corr', 
    'fv_prob',
    'photon_pt',
    'dsPhoton_m', 


]

#needed for selection

branches = list(set(features + add_branches))

#MC: needed for the truth selection
mc_branches = ["gen_sig", "gen_match_success", "gen_same_mother", "trigger_sf", "w_pu"]


#######################################
# Preprocessing of the inputs         #
#######################################

def fitPreprocessing(df):
  '''
    Fitted on the training events of one fold, for every feature except phiPi_m:
      - NaN: replaced by 0 later, and the NN gets an extra "is NaN" input (0 or 1)
      - very long tails (tail >> core of the distribution): compressed with asinh
      - clipped to the 0.1% - 99.9% quantiles
      - standardised: (x - mean) / std
  '''

  prep = {}

  for var in features:

    # the mass is not standardised, see applyPreprocessing
    if var == "phiPi_m": continue

    x     = df[var].values.astype(np.float64)
    is_ok = np.isfinite(x)
    x     = x[is_ok]

    # long tail: distance median -> 99.9% quantile is more than 20 times the core width (25% - 75%)
    q001, q25, q50, q75, q999 = np.quantile(x, [0.001, 0.25, 0.5, 0.75, 0.999])
    core_width = max(q75 - q25, 1e-9)
    tail_width = q999 - q50
    is_continuous = len(np.unique(x[:20000])) > 15
    heavy_tail = (tail_width > 20 * core_width) and is_continuous

    if heavy_tail:
      x = np.arcsinh(x)

    low, high = np.quantile(x, [0.001, 0.999])
    x = np.clip(x, low, high)

    prep[var] = {
      "heavy_tail": bool(heavy_tail),
      "low"       : float(low),
      "high"      : float(high),
      "mean"      : float(x.mean()),
      "std"       : float(x.std() + 1e-9),
      "has_nan"   : bool((~is_ok).any()),
    }

  return prep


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


def getOptimizer():
  '''AdamW = Adam with weight decay. In keras.optimizers from TF 2.11 on, before in keras.optimizers.experimental'''

  if hasattr(keras.optimizers, "AdamW"):
    return keras.optimizers.AdamW(learning_rate=lr, weight_decay=wd)
  else:
    return keras.optimizers.experimental.AdamW(learning_rate=lr, weight_decay=wd)


def cosineLearningRate(epoch, current_lr):
  '''learning rate goes from lr (first epoch) down to 0 (last epoch) along a cosine'''

  return lr * 0.5 * (1 + np.cos(np.pi * epoch / epochs))


#######################################
# Training of one fold                #
#######################################

def trainFold(df_train, fold, run, path):
  '''
    Trains the model of one fold on all events with event % 5 != fold.
    10% of them (random) are used for the early stopping.
    The events with event % 5 == fold are NOT seen: they get their weight from this model later.
    run : number of the training, changes all seeds (run 0 = the seeds of the old single training)
    path: folder of this run, the model, preprocessing and history are saved there
  '''

  print(f"=====> Run {run}: training fold {fold}")
  t0 = time.time()
  keras.backend.clear_session()

  seed = 100 + fold + 1000 * run
  keras.utils.set_random_seed(seed)
  print(f"GPUs: {tf.config.list_physical_devices('GPU')}")

  # events of this fold
  df_fold = df_train[df_train["event"] % n_folds != fold]

  # random 10% for the early stopping
  rng    = np.random.default_rng(2000 + fold + 1000 * run)
  is_val = rng.random(len(df_fold)) < val_fraction
  df_tr  = df_fold[~is_val]
  df_val = df_fold[ is_val]
  print(f"       events of the fold selected   : {time.time() - t0:6.1f} s")

  # preprocessing: fitted on the training events only
  prep = fitPreprocessing(df_tr)
  print(f"       preprocessing fitted          : {time.time() - t0:6.1f} s")



  x_tr  = applyPreprocessing(df_tr, prep)
  y_tr  = df_tr["target"].values.astype(np.float32)
  w_tr  = df_tr["weight"].values.astype(np.float32)   # per-event weights: 1 for data, negative for the subtracted MC

  x_val = applyPreprocessing(df_val, prep)
  y_val = df_val["target"].values.astype(np.float32)
  w_val = df_val["weight"].values.astype(np.float32)
  print(f"       inputs prepared               : {time.time() - t0:6.1f} s")

  model = makeModel(x_tr.shape[1])
  model.compile(optimizer=getOptimizer(), loss="binary_crossentropy")
  print(f"       model built                   : {time.time() - t0:6.1f} s")


  # the best model (lowest validation loss) is written to this file during the training
  weights_file = path + f"/model_fold{fold}.weights.h5"

  callbacks = [
    keras.callbacks.LearningRateScheduler(cosineLearningRate),
    keras.callbacks.EarlyStopping(monitor="val_loss", min_delta=1e-5, patience=patience),
    keras.callbacks.ModelCheckpoint(weights_file, monitor="val_loss", save_best_only=True, save_weights_only=True),
  ]


  train_data = tf.data.Dataset.from_tensor_slices((x_tr, y_tr, w_tr))
  train_data = train_data.shuffle(len(y_tr), seed=seed, reshuffle_each_iteration=True)
  train_data = train_data.batch(batch_size).prefetch(tf.data.AUTOTUNE)
 
  val_data   = tf.data.Dataset.from_tensor_slices((x_val, y_val, w_val))
  val_data   = val_data.batch(65536).prefetch(tf.data.AUTOTUNE)
  print(f"       data pipeline ready           : {time.time() - t0:6.1f} s")
 
  # the loss of every event is multiplied by its weight (third element of the data: negative for the MC)
  fit = model.fit(train_data, validation_data=val_data, epochs=epochs, callbacks=callbacks, verbose=2)

  print(f"       training finished             : {time.time() - t0:6.1f} s")

  # take the best model, not the last one
  model.load_weights(weights_file)

  history = {"train": [], "val": []}
  for value in fit.history["loss"]:
    history["train"].append(float(value))
  for value in fit.history["val_loss"]:
    history["val"].append(float(value))

  print(f"=====> fold {fold}: best validation loss {min(history['val']):.6f}")

  # save the preprocessing and the loss history (the model is already saved)
  with open(path + f"/prep_fold{fold}.json", "w") as f:
    json.dump(prep, f, indent=1)
  with open(path + f"/history_fold{fold}.json", "w") as f:
    json.dump(history, f)

  return model, prep, history


#######################################
# Load a trained fold                 #
#######################################

def loadFold(path, fold):

  with open(path + f"/prep_fold{fold}.json") as f:
    prep = json.load(f)

  # number of inputs: features + "is NaN" inputs + the mass
  n_inputs = len(prep)
  for var in prep:
    if prep[var]["has_nan"]: n_inputs += 1
  n_inputs += 1

  model = makeModel(n_inputs)
  model.load_weights(path + f"/model_fold{fold}.weights.h5")

  return model, prep


#######################################
# Probability and weight              #
#######################################

def getProb(model, prep, df):
  '''P(right sign) for all events of df'''

  if len(df) == 0:
    return np.zeros(0)

  inputs = applyPreprocessing(df, prep)
  prob   = model.predict(inputs, batch_size=100000, verbose=0)[:, 0]

  return prob.astype(np.float64)

def getWeights(df, models, preps, prior):
  '''
    Every event is evaluated by the model which did NOT see it in the training: fold = event % 5.
    weight = p / (1 - p) * prior, capped at w_max
    models, preps: the 5 folds of one run
  '''

  fold = df["event"].values.astype(np.int64) % n_folds
  prob = np.zeros(len(df))

  prob[fold == 0] = getProb(models[0], preps[0], df[fold == 0])
  prob[fold == 1] = getProb(models[1], preps[1], df[fold == 1])
  prob[fold == 2] = getProb(models[2], preps[2], df[fold == 2])
  prob[fold == 3] = getProb(models[3], preps[3], df[fold == 3])
  prob[fold == 4] = getProb(models[4], preps[4], df[fold == 4])

  prob   = np.clip(prob, 1e-6, 1 - 1e-6)
  weight = prob / (1 - prob) * prior
  weight = np.minimum(weight, w_max)

  return prob, weight

def addRunWeights(run, models, preps, prior):
  '''probability and weight of one run, stored as extra columns: pnn_prob_run{run}, sf_weights_run{run}'''

  df_wrong  [f"pnn_prob_run{run}"], df_wrong  [f"sf_weights_run{run}"] = getWeights(df_wrong  , models, preps, prior)
  df_correct[f"pnn_prob_run{run}"], df_correct[f"sf_weights_run{run}"] = getWeights(df_correct, models, preps, prior)

#######################################
# Normalisation fit in phiPi_m        #
#######################################

# Model for the correct sign data in dm = phiPi_m - m(Ds):
#
#   correct(dm) = s_mc * [ signal MC(dm) + lambda_hb * Hb MC(dm) ]  +  k * [ wrong sign ](dm)
#
#   s_mc      : scale of the signal MC to the data                          (free)
#   lambda_hb : scale of the Hb MC relative to the signal MC                (counted, fixed in the fit)
#   k         : normalisation of the combinatorial                          (free)
#
# lambda_hb: the Hb sample also contains the signal decay Ds mu nu (gen_sig 0).
# Counting them in both samples gives the luminosity ratio of the two samples.
#
# Fit range: training sidebands + |dm| < 60 MeV. The D+ -> phi pi peak (-138 to -60 MeV) is excluded.
# Least squares fit, errors from the covariance (data statistics only).


def fitNorm():
 
  print("=====> Normalisation fit in phiPi_m")

  dsmu_truth = "&&(gen_sig==0)"
 
  # MC, full mass range
  df_sig    = getDf(mc_path_sig, branches = branches + mc_branches + ["central_w"], selection = mc_region_all + correct_sign + trigger + sig_truth , debug = debug)

  # some hammer weeights are nan
  n_before = len(df_sig)
  df_sig   = df_sig[np.isfinite(df_sig["central_w"])]
  print(f"=====> removed {n_before - len(df_sig)} of {n_before} signal MC events with nan central_w")

  df_hb     = getDf(mc_path_hb , branches = branches + mc_branches                , selection = mc_region_all + correct_sign + trigger + hb_truth  , debug = debug)
  df_hb_sig = getDf(mc_path_hb , branches = branches + mc_branches                , selection = mc_region_all + correct_sign + trigger + dsmu_truth, debug = debug)
 
  w_sig    = np.asarray(np.ones(len(df_sig   )) * df_sig   .eval(sig_weight), dtype=np.float64)
  w_hb     = np.asarray(np.ones(len(df_hb    )) * df_hb    .eval(hb_weight) , dtype=np.float64)
  w_hb_sig = np.asarray(np.ones(len(df_hb_sig)) * df_hb_sig.eval(hb_weight) , dtype=np.float64)
 
  # lambda_hb: Ds mu nu in the signal sample / Ds mu nu in the Hb sample
  n_dsmu_sig = w_sig[df_sig["gen_sig"].values == 0].sum()
  n_dsmu_hb  = w_hb_sig.sum()
  lambda_fit = n_dsmu_sig / n_dsmu_hb
  print(f"=====> lambda_hb = {n_dsmu_sig:.1f} / {n_dsmu_hb:.1f} = {lambda_fit:.4f}")
 
  # combinatorial
  comb_weights = np.ones(len(df_wrong))
  comb_label   = "wrong sign"
 
  # histograms in phiPi_m, from m(Ds) - 220 MeV to m(Ds) + 185 MeV
  bins    = np.arange(dsMass_ - 0.220, dsMass_ + 0.185 + 0.0001, norm_bin)
  centers = 0.5 * (bins[1:] + bins[:-1])
 
  h_data, _ = np.histogram(df_correct["phiPi_m"], bins=bins)
  h_comb, _ = np.histogram(df_wrong  ["phiPi_m"], bins=bins, weights=comb_weights)
  h_sig , _ = np.histogram(df_sig    ["phiPi_m"], bins=bins, weights=w_sig)
  h_hb  , _ = np.histogram(df_hb     ["phiPi_m"], bins=bins, weights=w_hb)
  h_mc      = h_sig + lambda_fit * h_hb
 
  # fit range: training sidebands + m(Ds) +- 60 MeV, i.e. without the D+ region (m(Ds) - 138 to m(Ds) - 60 MeV)
  # (0.0001 GeV margin: bin edges are floating point numbers)
  in_sb1    = (bins[:-1] > dsMass_ - 0.220 - 0.0001) & (bins[1:] < dsMass_ - 0.138 + 0.0001)
  in_window = (bins[:-1] > dsMass_ - 0.060 - 0.0001) & (bins[1:] < dsMass_ + 0.060 + 0.0001)
  in_sb4    = (bins[:-1] > dsMass_ + 0.062 - 0.0001) & (bins[1:] < dsMass_ + 0.185 + 0.0001)
  fit_bin   = in_sb1 | in_window | in_sb4
 
  # least squares: h_data = s_mc * h_mc + k * h_comb, error of a bin = sqrt(h_data)
  error  = np.sqrt(np.maximum(h_data[fit_bin], 1))
  A      = np.stack([h_mc[fit_bin] / error, h_comb[fit_bin] / error], axis=1)
  b      = h_data[fit_bin] / error
  result = np.linalg.lstsq(A, b, rcond=None)
 
  s_mc_fit = result[0][0]
  k_fit    = result[0][1]
 
  covariance = np.linalg.inv(A.T @ A)
  s_mc_err   = np.sqrt(covariance[0, 0])
  k_err      = np.sqrt(covariance[1, 1])
 
  h_total = s_mc_fit * h_mc + k_fit * h_comb
  chi2    = np.sum((h_data[fit_bin] - h_total[fit_bin])**2 / error**2)
  ndf     = fit_bin.sum() - 2
 
  print(f"=====> combinatorial: {comb_label}")
  print(f"       s_mc      = {s_mc_fit:.5f} +- {s_mc_err:.5f}")
  print(f"       k (comb.) = {k_fit:.4f} +- {k_err:.4f}")
  print(f"       chi2/ndf  = {chi2:.0f}/{ndf}")
 
  with open(dt + "/norm.json", "w") as f:
    json.dump({"s_mc": float(s_mc_fit), "s_mc_err": float(s_mc_err), "lambda_hb": float(lambda_fit),
               "k_comb": float(k_fit), "k_comb_err": float(k_err), "chi2": float(chi2), "ndf": int(ndf), "combinatorial": comb_label}, f, indent=1)
 
  # stacked plot: comb + Hb + signal vs data, ratio pad
  fig, (ax_top, ax_ratio) = plt.subplots(2, 1, figsize=(8, 8), sharex=True, gridspec_kw={"height_ratios": [2.4, 1.1], "hspace": 0.05})
 
  ax_top.hist([centers, centers, centers], bins=bins, weights=[k_fit * h_comb, s_mc_fit * lambda_fit * h_hb, s_mc_fit * h_sig],
              stacked=True, histtype='stepfilled', color=["gray", "cornflowerblue", "orange"],
              #label=[f"Wrong sign ({comb_label}), k = {k_fit:.3f}", r"$H_b$, $\lambda_{hb}$" + f" = {lambda_fit:.3f}", r"Signal, $\lambda_{sig}$" + f" = {s_mc_fit:.4g}"])
              label=[f"Wrong sign", r"$H_b$", r"Signal" ])
  ax_top.errorbar(centers, h_data, yerr=np.sqrt(h_data), fmt='o', markersize=3, color='black', label='Data')
  ax_top.set_ylabel(f'Events / {norm_bin * 1000:.1f} MeV')
  #ax_top.set_title(f'chi2/ndf = {chi2:.0f}/{ndf}, grey: not fitted', loc='left')
  ax_top.legend(loc='upper right', fontsize=9)
 
  ratio = h_data / np.where(h_total > 0, h_total, np.nan)
  ax_ratio.errorbar(centers, ratio, yerr=np.sqrt(h_data) / np.where(h_total > 0, h_total, np.nan), fmt='o', markersize=3, color='black')
  ax_ratio.axhline(1, color='black', linestyle='--')
  ax_ratio.set_ylim(0.8, 1.2)
  ax_ratio.set_ylabel('Data / Exp.')
  ax_ratio.set_xlabel(rf'm$(KK\pi)$ [GeV]')
 
  # grey: not fitted (D+ region)
  ax_top  .axvspan(dsMass_ - 0.138, dsMass_ - 0.060, color='gray', alpha=0.2)
  ax_ratio.axvspan(dsMass_ - 0.138, dsMass_ - 0.060, color='gray', alpha=0.2)
 
  plt.savefig( dt + "/plots_pimu/norm_fit.pdf", bbox_inches="tight")
  plt.close()

  return s_mc_fit, lambda_fit
 

#######################################
# Modes                               #
#######################################
#
# all in one job (data loaded once, runs one after the other):
#   python bdt_trainer_pnn.py -n 20 [-b]
#
# slurm (see submit_pnn.sh and pnn_job.sh):
#   1) python bdt_trainer_pnn.py --prepare -o <folder> -c <cache> [-b]   loads the data, normalisation fit, training sample -> <cache>_*.pkl
#   2) python bdt_trainer_pnn.py --run r   -o <folder> -c <cache>        trains only run r -> <folder>/run{r}   (one array job per run)
#   3) python bdt_trainer_pnn.py -p <folder> -c <cache>                  loads all runs + the prepared data, pools the runs, plots

if args.run is not None and not os.path.exists(cache + "_meta.json"):
  sys.exit(f"--run needs the prepared data: {cache}_meta.json not found, run --prepare first")

if from_cache:

  #############################
  # Load the prepared data    #
  #############################

  print(f"=====> Loading the prepared data from {cache}_*")
  os.makedirs(dt + "/plots_pimu", exist_ok=True)

  with open(cache + "_meta.json") as f:
    meta = json.load(f)

  n_wrong_sb   = meta["n_wrong_sb"]
  n_correct_sb = meta["n_correct_sb"]
  sum_mc       = meta["sum_mc"]
  bootstrap    = meta["bootstrap"] or args.bootstrap

  df_train = pd.read_pickle(cache + "_df_train.pkl")

  # a single run only needs the training sample
  if args.run is None:
    df_wrong   = pd.read_pickle(cache + "_df_wrong.pkl")
    df_correct = pd.read_pickle(cache + "_df_correct.pkl")

  print(f"File loading time: {time.time() - start_time:.1f} seconds")

else:

  bootstrap = args.bootstrap

  #############
  # Load data #
  #############

  # WRONG SIGN EVENTS (training sidebands + window)
  df_wrong   = getDf(data_path_ws, branches = branches, selection = train_region_ws + pimu_wrong   + trigger, debug = debug  ) 

  # CORRECT SIGN EVENTS (training sidebands + window)
  df_correct = getDf(data_path_rs, branches = branches, selection = train_region_rs + correct_sign + trigger, debug = debug  ) 

  # LOADING TIME
  end_time = time.time()
  elapsed_time = end_time - start_time
  print(f"File loading time: {elapsed_time:.4f} seconds")

  if not os.path.exists(dt + "/plots_pimu"):
    os.makedirs(dt + "/plots_pimu")

  #######################################
  # Do normalisation fit of MC to data  #
  #######################################

  s_mc, lambda_hb = fitNorm()

  # a negative scale would ADD the MC instead of subtracting it
  if subtract_mc and s_mc <= 0:
    sys.exit(f"Normalisation fit gave s_mc = {s_mc}: check plots_pimu/norm_fit.pdf before training")

  with open( dt + f"/info_pimu.txt", "w") as f:
    f.write( f" pNN: width {width} x 6 layers, epochs {epochs}, patience {patience}, lr {lr}, wd {wd}, batch {batch_size}\n")
    f.write( f" folds {n_folds}, weight cap {w_max}, features {features}\n")
    f.write( f" trigger: {trigger}, score cut: {score_cut}\n")
    f.write( f" MC subtraction: {subtract_mc}, s_mc {s_mc}, lambda_hb {lambda_hb}, MC weights {sig_weight} / {hb_weight}\n")
    f.write( f" pNN taken from: {args.pnn}\n")
    f.write( f" runs: {args.n_runs}, bootstrap: {args.bootstrap}\n")

  if not args.pnn:

    #######################################
    # Here we restrict to the sidebands   #
    #######################################

    # WRONG SIGN: target 0, weight 1
    df_train_wrong = df_wrong[isTrainingSideband(df_wrong)].copy()
    n_wrong_sb     = len(df_train_wrong)

    #clip if df too big
    if n_wrong_sb > max_per_class:
      df_train_wrong = df_train_wrong.sample(n=max_per_class, random_state=777)

    df_train_wrong["target"] = 0
    df_train_wrong["weight"] = 1.0
    print(f"=====> We have {n_wrong_sb} wrong sign events in the sidebands, we use {len(df_train_wrong)}")

    # CORRECT SIGN: target 1, weight 1
    df_train_correct = df_correct[isTrainingSideband(df_correct)].copy()
    n_correct_sb     = len(df_train_correct)

    #clip if df too big
    if n_correct_sb > max_per_class:
      df_train_correct = df_train_correct.sample(n=max_per_class, random_state=777)

    df_train_correct["target"] = 1
    df_train_correct["weight"] = 1.0
    print(f"=====> We have {n_correct_sb} correct sign events in the sidebands, we use {len(df_train_correct)}")

    # fraction of the correct sign events we use (1 without subsampling): the MC is scaled the same way
    # this calculates the fraction of correct events used for training (after clipping) and before
    frac_used = len(df_train_correct) / n_correct_sb

    ######################################
    # Subtract the MC from the RS sample #
    ######################################

    # MC: gets also target 1, NEGATIVE weight -> correct sign target = correct sign data - MC
    if subtract_mc:

      df_sig = getDf(mc_path_sig, branches = branches + mc_branches + ["central_w"], selection = mc_region + correct_sign + trigger + sig_truth, debug = debug)

      # remove events with nan central_w
      df_sig = df_sig[np.isfinite(df_sig["central_w"])]

      df_hb  = getDf(mc_path_hb , branches = branches + mc_branches, selection = mc_region + correct_sign + trigger + hb_truth , debug = debug)

      df_sig["mc_weight"] = s_mc             * df_sig.eval(sig_weight)
      df_hb ["mc_weight"] = s_mc * lambda_hb * df_hb .eval(hb_weight)

      # expected number of signal-like events in the correct sign sidebands
      sum_mc = df_sig["mc_weight"].sum() + df_hb["mc_weight"].sum()
      print(f"=====> MC in the sidebands: signal {df_sig['mc_weight'].sum():.1f}, Hb {df_hb['mc_weight'].sum():.1f} expected events")

      n_sig = len(df_sig)
      if n_sig > max_mc:
        df_sig = df_sig.sample(n=max_mc, random_state=778)
        df_sig["mc_weight"] = df_sig["mc_weight"] * n_sig / max_mc

      n_hb = len(df_hb)
      if n_hb > max_mc:
        df_hb = df_hb.sample(n=max_mc, random_state=778)
        df_hb["mc_weight"] = df_hb["mc_weight"] * n_hb / max_mc

      df_sig["target"] = 1
      df_sig["weight"] = - df_sig["mc_weight"] * frac_used
      df_hb ["target"] = 1
      df_hb ["weight"] = - df_hb ["mc_weight"] * frac_used

    else:

      sum_mc = 0.0
      df_sig = pd.DataFrame(columns = features + ["event", "target", "weight"])
      df_hb  = pd.DataFrame(columns = features + ["event", "target", "weight"])

    # ---> literally adding MC events to the RS sample but with a negative weight!!

    # concatenate wrong, correct and MC into one for the training :D
    columns  = features + ["event", "target", "weight"]
    df_train = pd.concat([df_train_wrong[columns], df_train_correct[columns], df_sig[columns], df_hb[columns]], ignore_index=True)
    df_train["event"]  = df_train["event"].astype(np.int64)
    df_train["target"] = df_train["target"].astype(np.float32)
    df_train["weight"] = df_train["weight"].astype(np.float32)

#######################################
# Save the prepared data (slurm)      #
#######################################

if args.prepare:

  os.makedirs(os.path.dirname(os.path.abspath(cache)), exist_ok=True)

  df_train  .to_pickle(cache + "_df_train.pkl")
  df_wrong  .to_pickle(cache + "_df_wrong.pkl")
  df_correct.to_pickle(cache + "_df_correct.pkl")

  with open(cache + "_meta.json", "w") as f:
    json.dump({"n_wrong_sb": int(n_wrong_sb), "n_correct_sb": int(n_correct_sb), "sum_mc": float(sum_mc), "bootstrap": bool(args.bootstrap)}, f, indent=1)

  print(f"=====> Prepared data written to {cache}_*")
  print(f"=====> Next: one job per run with --run r -o {dt}, then -p {dt}")
  sys.exit(0)


#######################################
# Prior                               #
#######################################

# The NN sees "used_correct" vs "used_wrong" events, so p/(1-p) contains used_correct/used_wrong.
# We replace it by the true ratio in the sidebands (correct sign net of the MC) / wrong sign.
# Then wrong sign x weight has the normalisation of the correct sign combinatorial.
# Computed per run: with --bootstrap the used events change from run to run.

def getPrior(df_run, path):

  n_correct_net = n_correct_sb - sum_mc
  used_wrong    = df_run["weight"][df_run["target"] == 0].sum()  # = number of wrong sign events without bootstrap
  used_correct  = df_run["weight"][df_run["target"] == 1].sum()  # includes the negative MC

  prior = (used_wrong / used_correct) * (n_correct_net / n_wrong_sb)
  print(f"=====> prior = ({used_wrong:.1f} / {used_correct:.1f}) * ({n_correct_net:.1f} / {n_wrong_sb}) = {prior:.4f}")

  with open(path + "/prior_pimu.json", "w") as f:
    json.dump({"prior": float(prior), "n_wrong_sb": int(n_wrong_sb), "n_correct_sb": int(n_correct_sb), "sum_mc": float(sum_mc),
               "used_wrong": float(used_wrong), "used_correct": float(used_correct)}, f, indent=1)

  return prior


#######################################
# Training of one run (5 folds)       #
#######################################

def trainRun(run):

  run_dir = dt + f"/run{run}"
  os.makedirs(run_dir, exist_ok=True)

  # bootstrap: every training event gets a Poisson(1) factor on its weight (the fold of an event does not change)
  if bootstrap:
    df_run = df_train.copy()
    rng_bs = np.random.default_rng(3000 + run)
    df_run["weight"] = df_run["weight"] * rng_bs.poisson(1.0, len(df_run)).astype(np.float32)
  else:
    df_run = df_train

  prior = getPrior(df_run, run_dir)

  models, preps, histories = [], [], []
  for fold in range(n_folds):
    model, prep, history = trainFold(df_run, fold, run, run_dir)
    models.append(model)
    preps.append(prep)
    histories.append(history)

  print(f"=====> Run {run} done, time so far: {time.time() - start_time:.1f} seconds")

  return run_dir, models, preps, histories, prior


if args.run is not None:

  #######################################
  # Slurm: train only one run, then stop#
  #######################################

  trainRun(args.run)
  sys.exit(0)

elif not args.pnn:

  #######################################
  # Training: n_runs x 5 folds          #
  #######################################

  # the data is loaded once (above), only the training is repeated
  run_dirs = []
  priors   = []

  for run in range(args.n_runs):

    run_dir, models, preps, histories, prior = trainRun(run)
    run_dirs.append(run_dir)
    priors.append(prior)

    # weights of this run, out-of-fold
    addRunWeights(run, models, preps, prior)

    # run 0 is kept for the loss and KS plots
    if run == 0:
      histories_run0 = histories
      prob_fold0     = getProb(models[0], preps[0], df_train)

  print(f"Training time: {time.time() - start_time:.1f} seconds")

else:

  #######################################
  # Load an earlier training            #
  #######################################

  # all runs in the folder (run0, run1, ...). An old single training (no run folders) is loaded as run 0.
  run_dirs = glob.glob(args.pnn + "/run*")
  run_dirs = sorted(run_dirs, key = lambda d: int(d.split("/run")[-1]))
  if len(run_dirs) == 0:
    run_dirs = [args.pnn]
  print(f"=====> Loading {len(run_dirs)} runs from {args.pnn}")

  priors = []
  for run, run_dir in enumerate(run_dirs):

    models, preps = [], []
    for fold in range(n_folds):
      model, prep = loadFold(run_dir, fold)
      models.append(model)
      preps.append(prep)

    with open(run_dir + "/prior_pimu.json") as f:
      prior = json.load(f)["prior"]
    priors.append(prior)

    addRunWeights(run, models, preps, prior)

    # with the prepared data (slurm) the loss and KS plots of run 0 can be made here
    if run == 0 and from_cache:
      histories_run0 = []
      for fold in range(n_folds):
        with open(run_dir + f"/history_fold{fold}.json") as f:
          histories_run0.append(json.load(f))
      prob_fold0 = getProb(models[0], preps[0], df_train)


#######################################
# Pool the runs                       #
#######################################

# per event: mean weight of all runs (used for all plots below) and the spread between the runs
n_runs = len(run_dirs)

for df in [df_wrong, df_correct]:

  w_cols = [f"sf_weights_run{run}" for run in range(n_runs)]
  p_cols = [f"pnn_prob_run{run}"   for run in range(n_runs)]

  df["sf_weights"] = df[w_cols].mean(axis=1)
  df["pnn_prob"]   = df[p_cols].mean(axis=1)

  if n_runs > 1: df["sf_weights_std"] = df[w_cols].std(axis=1)
  else:          df["sf_weights_std"] = 0.0

with open( dt + "/pnn_tools_pimu.json", "w") as f: 
  json.dump({"features": features, "priors": [float(p) for p in priors], "w_max": w_max, "n_folds": n_folds,
             "pnn": args.pnn if args.pnn else dt, "runs": run_dirs, "bootstrap": args.bootstrap}, f, indent=1)


#######################################
# Plot ROC curve and prob. histo      #
#######################################

def plotRoc(df_wrong, df_correct, flag = ""):
  '''ROC and score distribution in the training sidebands, with the out-of-fold probability (data only)'''

  wrong   = df_wrong  [isTrainingSideband(df_wrong  )]
  correct = df_correct[isTrainingSideband(df_correct)]

  y_prob = np.concatenate([wrong["pnn_prob"].values, correct["pnn_prob"].values])
  y_true = np.concatenate([np.zeros(len(wrong))    , np.ones(len(correct))      ])

  auc = roc_auc_score(y_true, y_prob)
  print(f'AUC Score {flag}: {auc:.4f}')

  fpr, tpr, _ = roc_curve(y_true, y_prob)

  # Plot ROC curve
  plt.figure()
  fig, axes = plt.subplots(1, 2, figsize=(12, 6))
  
  # ROC Curve
  axes[0].plot(fpr, tpr, label=f'ROC Curve (AUC = {auc:.4f})', color='blue')
  axes[0].plot([0, 1], [0, 1], linestyle='--', color='gray')  # Diagonal line
  axes[0].set_xlabel('False Positive Rate')
  axes[0].set_ylabel('True Positive Rate')
  axes[0].set_title('Receiver Operating Characteristic (ROC) Curve')
  axes[0].legend()
  axes[0].grid()

  # Prediction distribution
  low, high = np.quantile(y_prob, [0.001, 0.999])
  prob_bins = np.linspace(low, high, 50)
  axes[1].hist(wrong  ["pnn_prob"], bins=prob_bins, alpha=0.5, label='Wrong sign'  , color='red'  , density=True)
  axes[1].hist(correct["pnn_prob"], bins=prob_bins, alpha=0.5, label='Correct sign', color='green', density=True)
  axes[1].set_xlabel('Predicted Probability (out-of-fold)')
  axes[1].set_ylabel('a.u.')
  axes[1].set_title('Prediction Distribution')
  axes[1].legend()
  axes[1].grid()
  
  plt.tight_layout()
  plt.savefig( dt + f'/plots{flag}/roc.pdf')
  plt.close('all')


#######################################
# Plot loss function                  #
#######################################

def plotLoss(history, fold, flag = ""):
  '''
    Plot the loss for training and validation sets of one fold
  '''

  loss_train = history["train"]
  loss_val   = history["val"]
  epochs     = range(1, len(loss_train)+1)

  plt.figure()
  plt.plot(epochs, loss_train, 'g', label='Training loss')
  plt.plot(epochs, loss_val, 'b', label='Validation loss')

  plt.xlabel('Epochs')
  plt.ylabel('Loss')
  plt.title(f'fold {fold}', loc='left')
  plt.legend()
  plt.savefig(dt + f'/plots{flag}/loss_fold{fold}.pdf')
  plt.close()


#######################################
# Closure plots (near sidebands)      #
#######################################

closure_lines = []

def plotHist(df_wrong,df_correct, var, bins, start,stop, flag = "", region = "sb"):
  '''
    Correct sign vs wrong sign x weight. NOT normalised: the prior gives the normalisation.
    region: "sb" = near sidebands (default), "train" = all training sidebands, "peak" = |dm| < 35 MeV
  '''

  # Select the phiPi_m region
  if region == "sb":
    df_wrong   = df_wrong  [isNearSideband(df_wrong  )]
    df_correct = df_correct[isNearSideband(df_correct)]
    title      = "near sidebands 35 < |dm| < 60 MeV"
  if region == "train":
    df_wrong   = df_wrong  [isTrainingSideband(df_wrong  )]
    df_correct = df_correct[isTrainingSideband(df_correct)]
    title      = "training sidebands"
  if region == "peak":
    df_wrong   = df_wrong  [isPeak(df_wrong  )]
    df_correct = df_correct[isPeak(df_correct)]
    title      = "peak |dm| < 35 MeV"

  # Remove NaN
  df_wrong   = df_wrong  [np.isfinite(df_wrong  [var])]
  df_correct = df_correct[np.isfinite(df_correct[var])]

  # Define binning
  bins = np.linspace(start, stop, bins + 1)

  # Overflow and underflow go into the last and first bin
  x_wrong   = np.clip(df_wrong  [var].values, start, stop - 1e-9 * (stop - start))
  x_correct = np.clip(df_correct[var].values, start, stop - 1e-9 * (stop - start))
  weights   = df_wrong["sf_weights"].values

  # Histograms
  h_correct , _ = np.histogram(x_correct, bins=bins)
  h_weighted, _ = np.histogram(x_wrong  , bins=bins, weights=weights)
  h_w2      , _ = np.histogram(x_wrong  , bins=bins, weights=weights**2)  # stat. error of the weighted histogram

  # Chi2 between correct and weighted (stat. errors of both)
  error2     = h_correct + h_w2
  ok         = error2 > 0
  chi2       = np.sum((h_correct[ok] - h_weighted[ok])**2 / error2[ok])
  ndf        = ok.sum()

  # Chi2 of the shape only: weighted scaled to the correct
  norm       = h_correct.sum() / max(h_weighted.sum(), 1e-9)
  chi2_shape = np.sum((h_correct[ok] - norm * h_weighted[ok])**2 / (h_correct[ok] + norm**2 * h_w2[ok]))

  closure_lines.append(f"{var:30s} {region:6s}  chi2/ndf {chi2:6.0f}/{ndf:<4d}  shape {chi2_shape:6.0f}/{ndf - 1:<4d}  yield correct/weighted {norm:.3f}")

  # Create the figure: histograms on top, ratio below
  fig, (ax_top, ax_ratio) = plt.subplots(2, 1, figsize=(8, 8), sharex=True, gridspec_kw={"height_ratios": [2.4, 1.1], "hspace": 0.05})

  ax_top.hist(x_wrong  , bins=bins                 , label='Wrong sign'         , histtype='step', linewidth=2, color="red"  , linestyle="--")
  ax_top.hist(x_correct, bins=bins                 , label='Correct sign'       , histtype='step', linewidth=2, color="green")
  ax_top.hist(x_wrong  , bins=bins, weights=weights, label='Wrong sign weighted', histtype='step', linewidth=2, color="blue" )
  ax_top.set_ylabel('Events')
  ax_top.set_title(title, loc='left')
  ax_top.legend(loc='upper right')

  # Ratio correct / weighted with stat. error
  bin_centers = 0.5 * (bins[1:] + bins[:-1])
  ratio       = h_correct / np.where(h_weighted > 0, h_weighted, np.nan)
  ratio_error = ratio * np.sqrt(1 / np.where(h_correct > 0, h_correct, np.nan) + h_w2 / np.where(h_weighted > 0, h_weighted, np.nan)**2)

  #ax_ratio.errorbar(bin_centers, ratio, yerr=ratio_error, fmt='o', color='blue', label=f'chi2/ndf = {chi2:.0f}/{ndf}, shape {chi2_shape:.0f}/{ndf - 1}')
  ax_ratio.errorbar(bin_centers, ratio, yerr=ratio_error, fmt='o', color='black')
  ax_ratio.axhline(1, color='black', linestyle='--')
  ax_ratio.set_ylim(0.5, 1.5)
  ax_ratio.set_ylabel('Correct / weighted')
  #ax_ratio.legend(loc='upper left', fontsize=9)

  label = var
  # Labels and legend
  if "lhcb_alt" in var: label = var.replace("lhcb_alt", "xyz")
  if "reco"     in var: label = var.replace("reco", "math")
  ax_ratio.set_xlabel(label)

  plt.savefig( dt + f"/plots{flag}/{var}_{region}.pdf", bbox_inches="tight")
  plt.close()
  return 


#######################################
# Calibration in phiPi_m              #
#######################################

calib_lines = []

def printRatio(name, is_correct, is_wrong, df_wrong):
  '''correct / (wrong x weight) in one region, with stat. error'''

  n_correct  = is_correct.sum()
  n_weighted = df_wrong["sf_weights"].values[is_wrong].sum()
  sum_w2     = (df_wrong["sf_weights"].values[is_wrong]**2).sum()

  ratio = n_correct / n_weighted
  error = ratio * np.sqrt(1 / max(n_correct, 1) + sum_w2 / n_weighted**2)

  line = f"{name:22s} correct {n_correct:10.0f}   wrong x w {n_weighted:10.0f}   ratio {ratio:.3f} +- {error:.3f}"
  calib_lines.append(line)
  print(line)


def plotCalib(df_wrong, df_correct, flag = ""):
  '''
    phiPi_m - m(Ds) of correct and wrong x weight over the full range.
    The ratio should be ~1 and the same in all training sidebands.
    In data the peak contains the Ds: ratio > 1 there by construction.
  '''

  dm_correct = getDm(df_correct)
  dm_wrong   = getDm(df_wrong)

  # Ratio per region
  printRatio("sb -220 to -138 MeV", (dm_correct > -220) & (dm_correct < -138), (dm_wrong > -220) & (dm_wrong < -138), df_wrong)
  printRatio("sb  -60 to  -35 MeV", (dm_correct >  -60) & (dm_correct <  -35), (dm_wrong >  -60) & (dm_wrong <  -35), df_wrong)
  printRatio("sb  +35 to  +60 MeV", (dm_correct >   35) & (dm_correct <   60), (dm_wrong >   35) & (dm_wrong <   60), df_wrong)
  printRatio("sb  +62 to +185 MeV", (dm_correct >   62) & (dm_correct <  185), (dm_wrong >   62) & (dm_wrong <  185), df_wrong)
  printRatio("near sidebands"     , isNearSideband(df_correct)               , isNearSideband(df_wrong)                , df_wrong)
  printRatio("peak"               , isPeak(df_correct)                       , isPeak(df_wrong)                        , df_wrong)

  # Histograms in 5 MeV bins
  bins    = np.arange(-220, 190, 5)
  weights = df_wrong["sf_weights"].values

  h_correct , _ = np.histogram(dm_correct, bins=bins)
  h_weighted, _ = np.histogram(dm_wrong  , bins=bins, weights=weights)
  h_w2      , _ = np.histogram(dm_wrong  , bins=bins, weights=weights**2)

  fig, (ax_top, ax_ratio) = plt.subplots(2, 1, figsize=(8, 8), sharex=True, gridspec_kw={"height_ratios": [2.4, 1.1], "hspace": 0.05})

  ax_top.hist(dm_wrong  , bins=bins                 , label='Wrong sign'         , histtype='step', linewidth=2, color="red"  , linestyle="--")
  ax_top.hist(dm_correct, bins=bins                 , label='Correct sign'       , histtype='step', linewidth=2, color="green")
  ax_top.hist(dm_wrong  , bins=bins, weights=weights, label='Wrong sign weighted', histtype='step', linewidth=2, color="blue" )
  ax_top.set_ylabel('Events / 5 MeV')
  ax_top.set_title('grey: not used in the training', loc='left')
  ax_top.legend(loc='upper right')

  bin_centers = 0.5 * (bins[1:] + bins[:-1])
  ratio       = h_correct / np.where(h_weighted > 0, h_weighted, np.nan)
  ratio_error = ratio * np.sqrt(1 / np.where(h_correct > 0, h_correct, np.nan) + h_w2 / np.where(h_weighted > 0, h_weighted, np.nan)**2)

  ax_ratio.errorbar(bin_centers, ratio, yerr=ratio_error, fmt='o', color='blue')
  ax_ratio.axhline(1, color='black', linestyle='--')
  ax_ratio.set_ylim(0.8, 1.2)
  ax_ratio.set_ylabel('Correct / weighted')
  ax_ratio.set_xlabel('m(KKpi) - m(Ds) [MeV]')

  # grey: regions not used in the training
  ax_top  .axvspan(-138, -60, color='gray', alpha=0.2)
  ax_top  .axvspan( -35,  35, color='gray', alpha=0.2)
  ax_top  .axvspan(  60,  62, color='gray', alpha=0.2)
  ax_ratio.axvspan(-138, -60, color='gray', alpha=0.2)
  ax_ratio.axvspan( -35,  35, color='gray', alpha=0.2)
  ax_ratio.axvspan(  60,  62, color='gray', alpha=0.2)

  plt.savefig( dt + f"/plots{flag}/calib.pdf", bbox_inches="tight")
  plt.close()

  with open(dt + "/calib.txt", "w") as f:
    f.write("\n".join(calib_lines) + "\n")


#######################################
# Weight distribution                 #
#######################################

def printWeights(name, weights, lines):
  '''mean, max, fraction at the cap and n_eff/N = (sum w)^2 / (N sum w^2)'''

  n_eff_frac = weights.sum()**2 / (weights**2).sum() / len(weights)
  at_cap     = (weights >= w_max - 1e-3).mean()

  line = f"{name:18s} N {len(weights):9d}   mean {weights.mean():.2f}   max {weights.max():.2f}   at cap {100 * at_cap:.3f}%   n_eff/N {n_eff_frac:.2f}"
  lines.append(line)
  print(line)
  return n_eff_frac


def plotWeights(df_wrong, flag = ""):
  '''
    Distribution of the weights. Look for: no pile-up at the cap, n_eff/N ~ 0.55 - 0.65 (reference).
    n_eff/N < 1 means the wrong sign statistics is diluted by the weights.
  '''

  w_peak  = df_wrong["sf_weights"].values[isPeak(df_wrong)]
  w_near  = df_wrong["sf_weights"].values[isNearSideband(df_wrong)]
  w_train = df_wrong["sf_weights"].values[isTrainingSideband(df_wrong)]

  lines = []
  neff_peak  = printWeights("peak"              , w_peak , lines)
  neff_near  = printWeights("near sidebands"    , w_near , lines)
  neff_train = printWeights("training sidebands", w_train, lines)

  bins = np.linspace(0, w_max, 41)

  plt.figure(figsize=(8, 6))
  plt.hist(w_peak , bins=bins, weights=np.ones(len(w_peak )) / len(w_peak ), histtype='step', linewidth=2, color="red" , label=f"peak, n_eff/N = {neff_peak:.2f}")
  plt.hist(w_near , bins=bins, weights=np.ones(len(w_near )) / len(w_near ), histtype='step', linewidth=2, color="blue", label=f"near sidebands, n_eff/N = {neff_near:.2f}")
  plt.hist(w_train, bins=bins, weights=np.ones(len(w_train)) / len(w_train), histtype='step', linewidth=2, color="gray", label=f"training sidebands, n_eff/N = {neff_train:.2f}", linestyle="--")
  plt.yscale('log')
  plt.xlabel(f'wrong sign weight (capped at {w_max})')
  plt.ylabel('fraction of wrong sign events')
  plt.legend()
  plt.savefig( dt + f"/plots{flag}/weights.pdf", bbox_inches="tight")
  plt.close()

  with open(dt + "/weights.txt", "w") as f:
    f.write("\n".join(lines) + "\n")

#######################################
# Weights of the single runs          #
#######################################

def plotRunWeights(df_wrong, df_correct, flag = ""):
  '''
    Single runs vs average (sf_weights = mean over the runs, used in all other plots):
      weights_single_vs_average.pdf : per event, weight of a single run vs the average weight (all runs together), in the peak
      weights_runs_band.pdf         : weight distribution, grey band = min to max of the single runs, black = average
      calib_runs.pdf                : correct / (wrong x weight) in phiPi_m, grey band = single runs, black = average
  '''

  df = df_wrong[isPeak(df_wrong)]

  # 1) single weight vs average weight, all runs in one plot
  w_average = np.tile(df["sf_weights"].values, n_runs)
  w_single  = np.concatenate([df[f"sf_weights_run{run}"].values for run in range(n_runs)])

  w_top = np.quantile(w_average, 0.999)
  bins  = np.linspace(0, w_top, 61)

  plt.figure(figsize=(7, 6))
  plt.hist2d(w_average, w_single, bins=[bins, bins], norm=matplotlib.colors.LogNorm(), cmap="viridis")
  plt.colorbar(label="events x runs")
  plt.plot([0, w_top], [0, w_top], color="red", linestyle="--", label="single = average")
  plt.xlabel("average weight")
  plt.ylabel("weight of a single run")
  plt.title(f"wrong sign in the peak, {n_runs} runs", loc='left')
  plt.legend(loc="upper left")
  plt.savefig( dt + f"/plots{flag}/weights_single_vs_average.pdf", bbox_inches="tight")
  plt.close()

  # 2) weight distribution: band of the single runs + average
  bins    = np.linspace(0, w_max, 41)
  centers = 0.5 * (bins[1:] + bins[:-1])

  h_runs = []
  for run in range(n_runs):
    h, _ = np.histogram(df[f"sf_weights_run{run}"].values, bins=bins)
    h_runs.append(h / len(df))
  h_runs = np.array(h_runs)

  h_av, _ = np.histogram(df["sf_weights"].values, bins=bins)
  h_av    = h_av / len(df)

  plt.figure(figsize=(8, 6))
  plt.fill_between(centers, h_runs.min(axis=0), h_runs.max(axis=0), step="mid", color="gray", alpha=0.5, label=f"single runs (min - max of {n_runs})")
  plt.step(centers, h_av, where="mid", color="black", linewidth=2, label="average")
  plt.yscale('log')
  plt.xlabel(f'wrong sign weight (capped at {w_max})')
  plt.ylabel('fraction of wrong sign events')
  plt.title("peak", loc='left')
  plt.legend()
  plt.savefig( dt + f"/plots{flag}/weights_runs_band.pdf", bbox_inches="tight")
  plt.close()

  # 3) calibration in phiPi_m: band of the single runs + average
  dm_correct   = getDm(df_correct)
  dm_wrong     = getDm(df_wrong)
  bins         = np.arange(-220, 190, 5)
  centers      = 0.5 * (bins[1:] + bins[:-1])
  h_correct, _ = np.histogram(dm_correct, bins=bins)

  ratio_runs = []
  for run in range(n_runs):
    h_run, _ = np.histogram(dm_wrong, bins=bins, weights=df_wrong[f"sf_weights_run{run}"].values)
    ratio_runs.append(h_correct / np.where(h_run > 0, h_run, np.nan))
  ratio_runs = np.array(ratio_runs)

  h_av, _ = np.histogram(dm_wrong, bins=bins, weights=df_wrong["sf_weights"].values)
  h_w2, _ = np.histogram(dm_wrong, bins=bins, weights=df_wrong["sf_weights"].values**2)
  ratio   = h_correct / np.where(h_av > 0, h_av, np.nan)
  error   = ratio * np.sqrt(1 / np.where(h_correct > 0, h_correct, np.nan) + h_w2 / np.where(h_av > 0, h_av, np.nan)**2)

  fig, ax = plt.subplots(figsize=(8, 6))
  ax.fill_between(centers, np.nanmin(ratio_runs, axis=0), np.nanmax(ratio_runs, axis=0), step="mid", color="gray", alpha=0.5, label=f"single runs (min - max of {n_runs})")
  ax.errorbar(centers, ratio, yerr=error, fmt='o', markersize=3, color='black', label="average (stat. error)")
  ax.axhline(1, color='black', linestyle='--')
  ax.axvspan(-138, -60, color='red', alpha=0.1)
  ax.axvspan( -35,  35, color='red', alpha=0.1)
  ax.axvspan(  60,  62, color='red', alpha=0.1)
  ax.set_ylim(0.8, 1.2)
  ax.set_xlabel('m(KKpi) - m(Ds) [MeV]')
  ax.set_ylabel('Correct / weighted')
  ax.set_title('red: not used in the training', loc='left')
  ax.legend(loc='upper right')
  plt.savefig( dt + f"/plots{flag}/calib_runs.pdf", bbox_inches="tight")
  plt.close()


#######################################
# Spread between the runs             #
#######################################

spread_lines = []

def plotRunSpread(df_wrong, var, bins, start, stop, region = "peak", flag = ""):
  '''
    Wrong sign x weight histogram once per run.
    Per bin: stat  = sqrt(sum w^2) of the pooled weights (what you have now as bin-by-bin uncertainty)
             train = std of the bin content between the runs (uncertainty of ONE training)
    Widening of the bin-by-bin uncertainty = sqrt(stat^2 + train^2) / stat
    If the template uses the pooled (mean) weights, the training uncertainty of the mean is train / sqrt(n_runs).
  '''

  if n_runs < 2:
    print("=====> only one run, no spread between the runs")
    return

  if region == "peak" : df_wrong = df_wrong[isPeak(df_wrong)]
  if region == "sb"   : df_wrong = df_wrong[isNearSideband(df_wrong)]
  if region == "train": df_wrong = df_wrong[isTrainingSideband(df_wrong)]
  df_wrong = df_wrong[np.isfinite(df_wrong[var])]

  bins = np.linspace(start, stop, bins + 1)
  x    = np.clip(df_wrong[var].values, start, stop - 1e-9 * (stop - start))

  # one histogram per run
  h_runs = []
  for run in range(n_runs):
    h, _ = np.histogram(x, bins=bins, weights=df_wrong[f"sf_weights_run{run}"].values)
    h_runs.append(h)
  h_runs = np.array(h_runs)

  h_mean   = h_runs.mean(axis=0)
  train    = h_runs.std(axis=0, ddof=1)
  h_w2, _  = np.histogram(x, bins=bins, weights=df_wrong["sf_weights"].values**2)
  stat     = np.sqrt(h_w2)

  ok       = stat > 0
  widening = np.sqrt(stat[ok]**2 + train[ok]**2) / stat[ok]

  line = f"{var:15s} {region:6s}  train/stat: median {np.median(train[ok] / stat[ok]):.2f}   widening: median {np.median(widening):.2f}, max {widening.max():.2f}"
  spread_lines.append(line)
  print(line)

  # plot: relative uncertainties per bin
  centers = 0.5 * (bins[1:] + bins[:-1])
  plt.figure(figsize=(8, 6))
  plt.step(centers, stat  / np.where(h_mean > 0, h_mean, np.nan), where="mid", color="black", label="stat. (sum w^2)")
  plt.step(centers, train / np.where(h_mean > 0, h_mean, np.nan), where="mid", color="red"  , label=f"training (std of {n_runs} runs)")
  plt.xlabel(var)
  plt.ylabel("relative uncertainty per bin")
  plt.title(f"wrong sign x weight, {region}", loc='left')
  plt.legend()
  plt.savefig( dt + f"/plots{flag}/run_spread_{var}_{region}.pdf", bbox_inches="tight")
  plt.close()

  with open(dt + "/run_spread.txt", "w") as f:
    f.write("\n".join(spread_lines) + "\n")


#def plotKS(model, X_train, y_train, X_test, y_test, flag = ""):
def plotKS(model, y_pred_train, y_train, y_pred_test, y_test, flag = ""):

  # we only have class 0 and class 1, plot them on one.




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

    h1_min = min(scores_train)
    h1_max = max(scores_train)
 
    h2_min = min(scores_test)
    h2_max = max(scores_test)
   
    start = min([h1_min, h2_min])
    stop  = max([h1_max, h2_max])
 
    if not np.isfinite(start) or not np.isfinite(stop) or start == stop:
      start, stop = 0.0, 1.0
    h1 = ROOT.TH1F(f'train_{i}', f'train_{i}', 100, start, stop)
    h2 = ROOT.TH1F(f'test_{i}' , f'test_{i}' , 100, start, stop)

    for s_train in scores_train:
      h1.Fill(float(s_train))
    for s_test in scores_test:
      h2.Fill(float(s_test))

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
 


#######################################
# Run the validation                  #
#######################################

# ROC of the out-of-fold score
plotRoc(df_wrong, df_correct, flag = "_pimu")

if not args.pnn or from_cache:

  #plot loss (run 0)
  plotLoss(histories_run0[0], 0, flag = "_pimu")
  plotLoss(histories_run0[1], 1, flag = "_pimu")
  plotLoss(histories_run0[2], 2, flag = "_pimu")
  plotLoss(histories_run0[3], 3, flag = "_pimu")
  plotLoss(histories_run0[4], 4, flag = "_pimu")

  #plot KS test: the model of fold 0 (run 0) on the events it was trained on vs the events it never saw (data only, no MC)
  #prob_fold0 is computed in the training loop, right after run 0
  is_data    = df_train["weight"].values > 0
  is_seen    = (df_train["event"].values % n_folds != 0) & is_data
  is_unseen  = (df_train["event"].values % n_folds == 0) & is_data
  plotKS(None, prob_fold0[is_seen], df_train["target"].values[is_seen], prob_fold0[is_unseen], df_train["target"].values[is_unseen], flag = "_pimu")

# spread between the runs: how much does the training widen the bin-by-bin uncertainty?
plotRunSpread(df_wrong, "score0" , 20, 0, 1 , region = "peak", flag = "_pimu")
plotRunSpread(df_wrong, "score1" , 20, 0, 1 , region = "peak", flag = "_pimu")
plotRunSpread(df_wrong, "score2" , 20, 0, 1 , region = "peak", flag = "_pimu")
plotRunSpread(df_wrong, "score3" , 20, 0, 1 , region = "peak", flag = "_pimu")
plotRunSpread(df_wrong, "score4" , 20, 0, 1 , region = "peak", flag = "_pimu")
plotRunSpread(df_wrong, "score5" , 20, 0, 1 , region = "peak", flag = "_pimu")
plotRunSpread(df_wrong, "score6" , 20, 0, 1 , region = "peak", flag = "_pimu")
plotRunSpread(df_wrong, "score7" , 20, 0, 1 , region = "peak", flag = "_pimu")
plotRunSpread(df_wrong, "q2_coll", 12, 0, 12, region = "peak", flag = "_pimu")
plotRunSpread(df_wrong, "q2_lhcb_alt", 12, 0, 12, region = "peak", flag = "_pimu")
plotRunSpread(df_wrong, "m2_miss_lhcb_alt", 12, 0, 8, region = "peak", flag = "_pimu")

# calibration in phiPi_m: correct / (wrong x weight) should be ~1 in all training sidebands
plotCalib(df_wrong, df_correct, flag = "_pimu")

# weight distribution (average weight)
plotWeights(df_wrong, flag = "_pimu")

# single runs vs average: weight distributions, spread per event, calibration per run
plotRunWeights(df_wrong, df_correct, flag = "_pimu")

# closure in the near sidebands (35 < |dm| < 60 MeV)
plotHist(df_wrong ,df_correct, "score0", 30,0,  1          , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "score1", 30,0,  1          , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "score2", 30,0,  1          , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "score3", 30,0,  1          , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "score4", 30,0,  1          , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "score5", 30,0,  1          , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "score6", 30,0,  1          , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "score7", 30,0,  1          , flag = "_pimu", region = "sb")
#plotHist(df_wrong ,df_correct, "score6", 30,0,  1          , flag = "_pimu", region = "sb")

plotHist(df_wrong ,df_correct, "phiPi_deltaR", 20, 0 ,0.5  , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "dsMu_deltaR", 20, 0 ,1     , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "kk_deltaR", 20, 0 ,0.3     , flag = "_pimu", region = "sb")

plotHist(df_wrong ,df_correct, "bs_pt_coll", 20, 0 ,30     , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "bs_pt_lhcb_alt", 20, 0 ,30 , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "bs_pt_reco_2", 20, 0 ,30   , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "bs_pt_reco_1", 20, 0 ,30   , flag = "_pimu", region = "sb")

#plotHist(df_wrong ,df_correct, "dsMu_m", 25,2, 5.366       , flag = "_pimu", region = "")
plotHist(df_wrong ,df_correct, "dsMu_m", 25,2, 5.366       , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "dsMu_m", 25,5.366, 8.0       , flag = "_pimu", region = "sb")
#plotHist(df_wrong ,df_correct, "phiPi_m", 20, 1.91, 2.028  , flag = "_pimu", region = "")
plotHist(df_wrong ,df_correct, "phiPi_m", 20, 1.8, 2.1  , flag = "_pimu", region = "sb")

plotHist(df_wrong ,df_correct, "q2_coll", 20, 0 ,12        , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "q2_lhcb_alt", 20, 0 ,12    , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "q2_reco_1", 20, 0 ,12      , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "q2_reco_2", 20, 0 ,12      , flag = "_pimu", region = "sb")

plotHist(df_wrong ,df_correct, "mu_pt", 30,  7, 15         , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "pi_pt", 20,  0, 6          , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "k1_pt", 20,  0, 6          , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "k2_pt", 20,  0, 6          , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "mu_eta", 25,  -2.4, 2.4    , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "pi_eta", 25,  -2.4, 2.4    , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "k1_eta", 25,  -2.4, 2.4    , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "k2_eta", 25,  -2.4, 2.4    , flag = "_pimu", region = "sb")

plotHist(df_wrong ,df_correct, "m2_miss_coll", 20, 0 ,6    , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "m2_miss_lhcb_alt", 20, 0 ,6    , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "m2_miss_reco_1", 20, 0 ,6    , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "m2_miss_reco_2", 20, 0 ,6    , flag = "_pimu", region = "sb")

plotHist(df_wrong ,df_correct, "pt_miss_coll"    , 20, 0 ,30    , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "pt_miss_lhcb_alt", 20, 0 ,30    , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "pt_miss_reco_1"  , 20, 0 ,30    , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "pt_miss_reco_2"  , 20, 0 ,30    , flag = "_pimu", region = "sb")


plotHist(df_wrong ,df_correct, "cosPiK1", 20, -1 ,1        , flag = "_pimu", region = "sb")

plotHist(df_wrong ,df_correct, "cosMuW_coll"    , 20, -1 ,1, flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "cosMuW_lhcb_alt", 20, -1 ,1, flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "cosMuW_reco_1"  , 20, -1 ,1, flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "cosMuW_reco_2"  , 20, -1 ,1, flag = "_pimu", region = "sb")

plotHist(df_wrong ,df_correct, "e_star_coll", 25,0, 3      , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "e_star_lhcb_alt", 25,0, 3  , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "e_star_reco_1", 25,0, 3    , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "e_star_reco_2", 25,0, 3    , flag = "_pimu", region = "sb")

plotHist(df_wrong ,df_correct, "sv_chi2", 25,0, 10         , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "tv_chi2", 25,0,  7         , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "fv_chi2", 25,0,  5         , flag = "_pimu", region = "sb")

plotHist(df_wrong ,df_correct, "lxy_ds_sig", 25,0,  10        , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "lxy_bs_sig", 25,0,  10        , flag = "_pimu", region = "sb")

plotHist(df_wrong ,df_correct, "signed_decay_ip3d_mu_ds_sv", 30,-0.5,  0.5        , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "rel_iso_03_pv", 30,0,  1.0        , flag = "_pimu", region = "sb")

plotHist(df_wrong ,df_correct, "photon_pt" , 30,0,  2.0          , flag = "_pimu", region = "sb")
plotHist(df_wrong ,df_correct, "dsPhoton_m", 30,2.0,  2.3        , flag = "_pimu", region = "sb")

plotHist(df_wrong ,df_correct, "dxy_mu_sig_pv", 30, 0.0,  20        , flag = "_pimu", region = "sb")



plotHist(df_wrong ,df_correct, "score0", 30,0,  1          , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "score1", 30,0,  1          , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "score2", 30,0,  1          , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "score3", 30,0,  1          , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "score4", 30,0,  1          , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "score5", 30,0,  1          , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "score6", 30,0,  1          , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "score7", 30,0,  1          , flag = "_pimu", region = "train")
#plotHist(df_wrong ,df_correct, "score6", 30,0,  1          , flag = "_pimu", region = "train")

plotHist(df_wrong ,df_correct, "phiPi_deltaR", 20, 0 ,0.5  , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "dsMu_deltaR", 20, 0 ,1     , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "kk_deltaR", 20, 0 ,0.3     , flag = "_pimu", region = "train")

plotHist(df_wrong ,df_correct, "bs_pt_coll", 20, 0 ,30     , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "bs_pt_lhcb_alt", 20, 0 ,30 , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "bs_pt_reco_2", 20, 0 ,30   , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "bs_pt_reco_1", 20, 0 ,30   , flag = "_pimu", region = "train")

#plotHist(df_wrong ,df_correct, "dsMu_m", 25,2, 5.366       , flag = "_pimu", region = "")
plotHist(df_wrong ,df_correct, "dsMu_m", 25,2, 5.366       , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "dsMu_m", 25,5.366, 8.0       , flag = "_pimu", region = "train")
#plotHist(df_wrong ,df_correct, "phiPi_m", 20, 1.91, 2.028  , flag = "_pimu", region = "")
plotHist(df_wrong ,df_correct, "phiPi_m", 20, 1.8, 2.1  , flag = "_pimu", region = "train")

plotHist(df_wrong ,df_correct, "q2_coll", 20, 0 ,12        , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "q2_lhcb_alt", 20, 0 ,12    , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "q2_reco_1", 20, 0 ,12      , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "q2_reco_2", 20, 0 ,12      , flag = "_pimu", region = "train")

plotHist(df_wrong ,df_correct, "mu_pt", 30,  7, 15         , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "pi_pt", 20,  0, 6          , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "k1_pt", 20,  0, 6          , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "k2_pt", 20,  0, 6          , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "mu_eta", 25,  -2.4, 2.4    , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "pi_eta", 25,  -2.4, 2.4    , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "k1_eta", 25,  -2.4, 2.4    , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "k2_eta", 25,  -2.4, 2.4    , flag = "_pimu", region = "train")

plotHist(df_wrong ,df_correct, "m2_miss_coll", 20, 0 ,6    , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "m2_miss_lhcb_alt", 20, 0 ,6    , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "m2_miss_reco_1", 20, 0 ,6    , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "m2_miss_reco_2", 20, 0 ,6    , flag = "_pimu", region = "train")

plotHist(df_wrong ,df_correct, "pt_miss_coll"    , 20, 0 ,30    , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "pt_miss_lhcb_alt", 20, 0 ,30    , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "pt_miss_reco_1"  , 20, 0 ,30    , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "pt_miss_reco_2"  , 20, 0 ,30    , flag = "_pimu", region = "train")


plotHist(df_wrong ,df_correct, "cosPiK1", 20, -1 ,1        , flag = "_pimu", region = "train")

plotHist(df_wrong ,df_correct, "cosMuW_coll"    , 20, -1 ,1, flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "cosMuW_lhcb_alt", 20, -1 ,1, flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "cosMuW_reco_1"  , 20, -1 ,1, flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "cosMuW_reco_2"  , 20, -1 ,1, flag = "_pimu", region = "train")

plotHist(df_wrong ,df_correct, "e_star_coll", 25,0, 3      , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "e_star_lhcb_alt", 25,0, 3  , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "e_star_reco_1", 25,0, 3    , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "e_star_reco_2", 25,0, 3    , flag = "_pimu", region = "train")

plotHist(df_wrong ,df_correct, "sv_chi2", 25,0, 10         , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "tv_chi2", 25,0,  7         , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "fv_chi2", 25,0,  5         , flag = "_pimu", region = "train")

plotHist(df_wrong ,df_correct, "lxy_ds_sig", 25,0,  10        , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "lxy_bs_sig", 25,0,  10        , flag = "_pimu", region = "train")

plotHist(df_wrong ,df_correct, "signed_decay_ip3d_mu_ds_sv", 30,-0.5,  0.5        , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "rel_iso_03_pv", 30,0,  1.0        , flag = "_pimu", region = "train")

plotHist(df_wrong ,df_correct, "photon_pt" , 30,0,  2.0          , flag = "_pimu", region = "train")
plotHist(df_wrong ,df_correct, "dsPhoton_m", 30,2.0,  2.3        , flag = "_pimu", region = "train")

plotHist(df_wrong ,df_correct, "dxy_mu_sig_pv", 30, 0.0,  20        , flag = "_pimu", region = "train")

plotHist(df_wrong ,df_correct, "score0", 30,0,  1          , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "score1", 30,0,  1          , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "score2", 30,0,  1          , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "score3", 30,0,  1          , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "score4", 30,0,  1          , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "score5", 30,0,  1          , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "score6", 30,0,  1          , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "score7", 30,0,  1          , flag = "_pimu", region = "peak")
#plotHist(df_wrong ,df_correct, "score6", 30,0,  1          , flag = "_pimu", region = "peak")

plotHist(df_wrong ,df_correct, "phiPi_deltaR", 20, 0 ,0.5  , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "dsMu_deltaR", 20, 0 ,1     , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "kk_deltaR", 20, 0 ,0.3     , flag = "_pimu", region = "peak")

plotHist(df_wrong ,df_correct, "bs_pt_coll", 20, 0 ,30     , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "bs_pt_lhcb_alt", 20, 0 ,30 , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "bs_pt_reco_2", 20, 0 ,30   , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "bs_pt_reco_1", 20, 0 ,30   , flag = "_pimu", region = "peak")

#plotHist(df_wrong ,df_correct, "dsMu_m", 25,2, 5.366       , flag = "_pimu", region = "")
plotHist(df_wrong ,df_correct, "dsMu_m", 25,2, 5.366       , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "dsMu_m", 25,5.366, 8.0       , flag = "_pimu", region = "peak")
#plotHist(df_wrong ,df_correct, "phiPi_m", 20, 1.91, 2.028  , flag = "_pimu", region = "")
plotHist(df_wrong ,df_correct, "phiPi_m", 20, 1.8, 2.1  , flag = "_pimu", region = "peak")

plotHist(df_wrong ,df_correct, "q2_coll", 20, 0 ,12        , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "q2_lhcb_alt", 20, 0 ,12    , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "q2_reco_1", 20, 0 ,12      , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "q2_reco_2", 20, 0 ,12      , flag = "_pimu", region = "peak")

plotHist(df_wrong ,df_correct, "mu_pt", 30,  7, 15         , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "pi_pt", 20,  0, 6          , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "k1_pt", 20,  0, 6          , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "k2_pt", 20,  0, 6          , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "mu_eta", 25,  -2.4, 2.4    , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "pi_eta", 25,  -2.4, 2.4    , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "k1_eta", 25,  -2.4, 2.4    , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "k2_eta", 25,  -2.4, 2.4    , flag = "_pimu", region = "peak")

plotHist(df_wrong ,df_correct, "m2_miss_coll", 20, 0 ,6    , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "m2_miss_lhcb_alt", 20, 0 ,6    , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "m2_miss_reco_1", 20, 0 ,6    , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "m2_miss_reco_2", 20, 0 ,6    , flag = "_pimu", region = "peak")

plotHist(df_wrong ,df_correct, "pt_miss_coll"    , 20, 0 ,30    , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "pt_miss_lhcb_alt", 20, 0 ,30    , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "pt_miss_reco_1"  , 20, 0 ,30    , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "pt_miss_reco_2"  , 20, 0 ,30    , flag = "_pimu", region = "peak")


plotHist(df_wrong ,df_correct, "cosPiK1", 20, -1 ,1        , flag = "_pimu", region = "peak")

plotHist(df_wrong ,df_correct, "cosMuW_coll"    , 20, -1 ,1, flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "cosMuW_lhcb_alt", 20, -1 ,1, flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "cosMuW_reco_1"  , 20, -1 ,1, flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "cosMuW_reco_2"  , 20, -1 ,1, flag = "_pimu", region = "peak")

plotHist(df_wrong ,df_correct, "e_star_coll", 25,0, 3      , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "e_star_lhcb_alt", 25,0, 3  , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "e_star_reco_1", 25,0, 3    , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "e_star_reco_2", 25,0, 3    , flag = "_pimu", region = "peak")

plotHist(df_wrong ,df_correct, "sv_chi2", 25,0, 10         , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "tv_chi2", 25,0,  7         , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "fv_chi2", 25,0,  5         , flag = "_pimu", region = "peak")

plotHist(df_wrong ,df_correct, "lxy_ds_sig", 25,0,  10        , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "lxy_bs_sig", 25,0,  10        , flag = "_pimu", region = "peak")

plotHist(df_wrong ,df_correct, "signed_decay_ip3d_mu_ds_sv", 30,-0.5,  0.5        , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "rel_iso_03_pv", 30,0,  1.0        , flag = "_pimu", region = "peak")

plotHist(df_wrong ,df_correct, "photon_pt" , 30,0,  2.0          , flag = "_pimu", region = "peak")
plotHist(df_wrong ,df_correct, "dsPhoton_m", 30,2.0,  2.3        , flag = "_pimu", region = "peak")

plotHist(df_wrong ,df_correct, "dxy_mu_sig_pv", 30, 0.0,  20        , flag = "_pimu", region = "peak")








# chi2 table of the closure plots
with open(dt + "/closure.txt", "w") as f:
  f.write("\n".join(closure_lines) + "\n")
print("\n".join(closure_lines))

print(f"Done: {dt}")
