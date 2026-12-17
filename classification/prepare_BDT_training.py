import pdb
import pickle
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
ROOT.EnableImplicitMT()

###########################
# Parse arguments         #
###########################

parser = argparse.ArgumentParser()
parser.add_argument('-dt', '--datetime'  , required=True)
parser.add_argument("--sel"              , required = True, help = "specify baseline selection (choose one in helper.py)")
parser.add_argument('-d' , '--debug'     , action='store_true' )
args = parser.parse_args()


if args.sel not in baselines.keys() :
  raise ValueError ("Error: Not a valid key for --sel, please use one defined in helper.py")

debug = False
if args.debug: debug = args.debug

scratch_dir = f"/scratch/pahwagne/{args.datetime}"

with open("/work/pahwagne/RDsTools/hammercpp/development_branch/weights/02_07_2026_15_35_35/average_weights.yaml","r") as f:
  averages = yaml.safe_load(f)

#date time
now = datetime.now()
dt  = now.strftime("%d_%m_%Y_%H_%M_%S")
path = f"./bdt_outputs/bdt_{dt}/"
os.makedirs(path)

#number of folds
nfolds = 10

###########################
# Define features         #
###########################

# Define features and target
features = [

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

#"photon_pt",
#"gamma_dm",
#"dsPhotonMu_m",

"bs_mass_corr",
#"bs_mass_corr",
#"bs_mass_corr_photon)",
#"ds_perp",
#"ds_perp_photon",
"ds_mu_perp",
#"ds_mu_perp_photon"

#'ds_rf_cos_pi'       , 
#'ds_rf_psi'          , 
#'ds_rf_cos_k'        , 
#'ptfrac_pi'          , 
#'ptfrac_kss'         , 
#'efrac_kss_kk'       , 
#'m_kos_pi'           , 
#'m_kos_kss2pi'       , 

]

#needed for filtering, selection, etc.
more_vars = ["lxy_ds","mu_id_medium","fv_prob","mu_is_global",
"ds_vtx_cosine_xyz_pv",
"mu7_ip4",
"mu8_ip3",
"mu8_ip5",
"mu8_ip6",
"mu9_ip4",
"mu9_ip5",
"mu9_ip6",
"mu12_ip6",
"k1_charge", "k2_charge", "pi_charge", "mu_charge"
]


###########################
# Define helper functions #
###########################
def getDf(path, branches=None, selection=None, debug=None):

    import ROOT
    import glob
    import pandas as pd

    print(f"Start loading df for path {path}")

    if isinstance(path, list):
        files = []
        for p in path:
            files += glob.glob(p)
    else:
        files = glob.glob(path)

    if debug:
        print("Debug mode: using only 3 files")
        files = files[:3]

    rdf = ROOT.RDataFrame("tree", files)

    if selection:
        print(selection)
        rdf = rdf.Filter(selection)  # MUST be C++ syntax

    if branches:
        rdf = rdf.AsNumpy(branches)

    df = pd.DataFrame(rdf)

    nmax = 1000000
    if len(df) > nmax: 
      df = df.sample(n=nmax, random_state=42, replace = False)

    return df

#def getDf(path, branches = None, selection = None, debug = None):
#
#   
#
#  print(f"Start loading df for path {path}")
#
#  #make it python compatible
#  selection = selection.replace("||"," or ")
#  selection = selection.replace("&&"," and ")
#
#  if isinstance(path,list):
#    files = []
#    for p in path:
#      files += glob.glob(p)
#  else:
#    files = glob.glob(path)
#
#
#  if debug:
#    print("Loading less files for debugging...")
#    files = files[:3]
#    print(files)
#
#  pd_list = [] 
#
#  total = int(len(files))
#
#  for i,name in enumerate(files):
#
#    tree = uproot.open(name)["tree"]
#
#    if selection:
#      #arr = tree.arrays(
#      #    expressions=branches,
#      #    cut=selection,
#      #    library="pd"
#      #)
#     
#      arr = tree.arrays(branches, library="pd")
#      arr = arr.query(selection, engine="python") 
# 
#    else:
#      arr = tree.arrays(
#          expressions=branches,
#          library="pd"
#      )
#
#    pd_list.append(arr)
#
#    progress = int((i + 1) * 100 / total)
#    last_printed = -1
#
#    if (progress % 10 == 0 ) and (progress != last_printed): 
#      print(f" ... processed {progress} %")
#      last_printed = progress
#
#  df = pd.concat(pd_list) 
# 
#  return df

def filterDf(df, selection):

  #only used when using uproot (slow af)

  #change to python expr
  selection = selection.replace("&&", " and ")
  selection = selection.replace("||", " or ")
  selection = selection.replace("!(", " ~( ") #expressions like !(mu7_ip4) -> ~(mu7_ip4)

  print(f"Filtering files with selection {selection}")
  df_sel = df.query(selection).copy()

  return df_sel


def getRdf(path, debug = None):

  chain = ROOT.TChain("tree")

  if debug:
    print("Loading less files for debugging...")
    for f in glob.glob(path)[:100]: 
      print(f"Adding file {f}")
      chain.Add(f) 
  
  else:
    chain.Add(path)

  rdf = ROOT.RDataFrame(chain)

  print(f"Rdf is well defined here with {rdf.Count().GetValue()} events")

  #need to return both, chain and rdf to keep rdf alive!! Otherwise segfault

  return rdf, chain

#######################################
# Plot loss function                  #
#######################################

def getRegions(sigma):

  #signal region
  mlow   = dsMass_ - nSignalRegion*sigma
  mhigh  = dsMass_ + nSignalRegion*sigma

  #sideband start
  mlow2  = dsMass_ - nSidebands*sigma
  mhigh2 = dsMass_ + nSidebands*sigma

  #sideband stops
  mlow3  = mlow2  - sbWidth*sigma
  mhigh3 = mhigh2 + sbWidth*sigma

  signalRegion      = f"&& ({mlow} < phiPi_m) && (phiPi_m < {mhigh})"
  anti_signalRegion = f"&& ((({mlow3} < phiPi_m) && (phiPi_m < {mlow2})) || (({mhigh2} < phiPi_m) && (phiPi_m < {mhigh3}))) "
  leftSB            = f"&& ({mlow3} < phiPi_m) && (phiPi_m < {mlow2})"
  rightSB           = f"&& ({mhigh2} < phiPi_m) && (phiPi_m < {mhigh3})"

  return mlow, mhigh, mlow2, mhigh2, mlow3, mhigh3, signalRegion, anti_signalRegion, leftSB, rightSB


#######################################
# Define regions and selections       #
#######################################

#define sidebands for now
sigma = 0.009 #GeV, eyeballing


mlow, mhigh, mlow2, mhigh2, mlow3, mhigh3, signalRegion, anti_signalRegion, left_sb_cut, right_sb_cut = getRegions(sigma)

# sign conditions
wrong_sign   = "&& ((mu_charge*pi_charge > 0) && (k1_charge*k2_charge < 0))" # only flip pi-mu charge!
correct_sign = "&& ((k1_charge*k2_charge < 0) && (mu_charge*pi_charge < 0))"

# NEW: remove D+ window from training!
d_plus_min = 1.869 - 0.05 #require 50Mev lower --> otherwise veto (one sided)
lambda_window = 0.025
lambda_window_double = 0.02
 
k1_pi_charge = f"(k1_charge * pi_charge)"
k2_pi_charge = f"(k2_charge * pi_charge)"

lambda_k1_wrong        = f"fabs(pKPi_m_k1_wrong - 2.28646)"
lambda_k2_wrong        = f"fabs(pKPi_m_k2_wrong - 2.28646)"

lambda_k1_double_wrong = f"fabs(pKPi_m_k1_double_wrong - 2.28646)"
lambda_k2_double_wrong = f"fabs(pKPi_m_k2_double_wrong - 2.28646)"


correct_sign += f"&& (({k2_pi_charge} > 0) * (kPiPi_m_k2_wrong < {d_plus_min}) + ({k1_pi_charge} > 0) * (kPiPi_m_k1_wrong < {d_plus_min})) "
wrong_sign   += f"&& (({k2_pi_charge} > 0) * (kPiPi_m_k2_wrong < {d_plus_min}) + ({k1_pi_charge} > 0) * (kPiPi_m_k1_wrong < {d_plus_min})) "

correct_sign += f"&& (({k2_pi_charge} > 0) * ({lambda_k2_wrong} > {lambda_window}) + ({k1_pi_charge} > 0) * ({lambda_k1_wrong} > {lambda_window})) "
wrong_sign   += f"&& (({k2_pi_charge} > 0) * ({lambda_k2_wrong} > {lambda_window}) + ({k1_pi_charge} > 0) * ({lambda_k1_wrong} > {lambda_window})) "

correct_sign += f"&& (({k2_pi_charge} > 0) * ({lambda_k2_double_wrong} > {lambda_window_double}) + ({k1_pi_charge} > 0) * ({lambda_k1_double_wrong} > {lambda_window_double})) "
wrong_sign   += f"&& (({k2_pi_charge} > 0) * ({lambda_k2_double_wrong} > {lambda_window_double}) + ({k1_pi_charge} > 0) * ({lambda_k1_double_wrong} > {lambda_window_double})) "


#high mass
highMass    = f"&& (dsMu_m > {bsMass_})"
#lowMass     = f"&& (dsMu_m < {bsMass_})"
lowMass     = f""


trigger_mc   = ""
trigger_data = ""

# Lets collect everything which is not signal and not combinatorial into hb (for now)
hbSelec = " && (gen_sig != 0) && (gen_sig != 1) && (gen_sig != 10) && (gen_sig != 11) && (gen_match_success == 1) && (gen_same_mother == 1)"
hbSelec_fd_327 = " && (gen_sig == 327) && (gen_match_success == 1) && (gen_same_mother == 1)"
hbSelec_fd_337 = " && (gen_sig == 337) && (gen_match_success == 1) && (gen_same_mother == 1)"
hbSelec_rest = " && (gen_sig > 11) && (gen_sig != 327) && (gen_sig != 337) && (gen_match_success == 1) && (gen_same_mother == 1)"

#Sign flip selection for data

start_time = time.time()

###########################
# define classes          #
###########################
classes = 8

#class selections
sel = {}

base = baselines[args.sel]
dsMass_ = 1.968

#left sb
base += f"&&((phiPi_m < {dsMass_ - 0.138}) || (phiPi_m > {dsMass_ - 0.060})) " #exclude D+ region


sel[0] = base + trigger_mc   + "&& (gen_sig == 1)"  + lowMass + correct_sign 
sel[1] = base + trigger_mc   + "&& (gen_sig == 11)" + lowMass + correct_sign 
sel[2] = base + trigger_mc   + "&& (gen_sig == 0)"  + lowMass + correct_sign 
sel[3] = base + trigger_mc   + "&& (gen_sig == 10)" + lowMass + correct_sign 
sel[4] = base + trigger_mc   + hbSelec_fd_327       + lowMass + correct_sign 
sel[5] = base + trigger_mc   + hbSelec_fd_337       + lowMass + correct_sign 
sel[6] = base + trigger_mc   + hbSelec_rest         + lowMass + correct_sign 
sel[7] = base + trigger_data                        + lowMass + wrong_sign 


###########################
# Load data and mc sets   #
###########################

sig_path   = [
f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/hammer/25/{sig_hammer_flatNano}/*",
f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/hammer/25/{sig_hammer_flatNano2}/*",
]

#hb_path    = f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/{args.sel}/{hb_flatNanos[0]}_D_only/*"
hb_path    = [
f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/{args.sel}/{hb_flatNanos[0]}_fullBPark/*",
f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/{args.sel}/{hb_flatNanos[1]}_fullBPark/*"
]

data_path  = [ 
 #f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/{args.sel}/20260227_105644_D_only/*"    ,
 #f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/bdt_weighted_data/{bdt_model}/data_bph1_{bdt_model}/*"

 # PART 1
 f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/{args.sel}/20261112_220444WS_fullBPark/*"    ,
 f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/{args.sel}/20261112_100105WS_fullBPark/*",
 f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/{args.sel}/20261112_094331WS_fullBPark/*",
 f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/{args.sel}/20261112_083142WS_fullBPark/*",

 # PART 2
 #f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/{args.sel}/20260227_104615_fullBPark/*"    ,
 #f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/{args.sel}/29_05_2026_07_05_38_fullBPark/*",
 #f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/{args.sel}/27_05_2026_22_31_02_fullBPark/*",
 #f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/{args.sel}/27_05_2026_17_18_28_fullBPark/*",



]

print("bonjour")

#filter df and define the seperate classes
dfs = {}
for i in range(4):
  dfs[i]  = getDf(sig_path , branches = features + ["event", "central_w", "trigger_sf", "w_pu"] + more_vars + ["gen_sig", "gen_match_success"], selection = sel[i], debug = debug)
  #dfs[i]  = getDf(sig_path , branches = features + ["event", "central_w"]  , selection = sel[i], debug = debug)
  dfs[i]["is_signal"] = i

dfs[4]    = getDf(hb_path  , branches = features + ["event", "trigger_sf", "w_pu", "hb_weight"] + more_vars + ["gen_sig", "gen_match_success", "gen_same_mother"]             , selection = sel[4], debug = debug)
#dfs[4]    = getDf(hb_path  , branches = features + ["event"]               , selection = sel[4], debug = debug)
dfs[4]["is_signal"] = 4

dfs[5]    = getDf(hb_path  , branches = features + ["event", "trigger_sf", "w_pu", "hb_weight"] + more_vars + ["gen_sig", "gen_match_success", "gen_same_mother"]             , selection = sel[5], debug = debug)
#dfs[4]    = getDf(hb_path  , branches = features + ["event"]               , selection = sel[4], debug = debug)
dfs[5]["is_signal"] = 5

dfs[6]    = getDf(hb_path  , branches = features + ["event", "trigger_sf", "w_pu", "hb_weight"] + more_vars + ["gen_sig", "gen_match_success", "gen_same_mother"]             , selection = sel[6], debug = debug)
#dfs[4]    = getDf(hb_path  , branches = features + ["event"]               , selection = sel[4], debug = debug)
dfs[6]["is_signal"] = 6

dfs[7]    = getDf(data_path, branches = features + ["event"] + more_vars, selection = sel[7], debug = debug)
dfs[7]["is_signal"] = 7

for i in range(8):
  print(f"=====> We have {len(dfs[i])} events for training in class {i}")


##########################
# Define sample weights  #     
##########################

#collect the effectvie populations of all classes
eff_pop = {}

#names = {0:"dstau", 1:"dsstartau", 2:"dsmu", 3:"dsstarmu", 4:"hb", 5:"comb"}
names = {0:"dstau", 1:"dsstartau", 2:"dsmu", 3:"dsstarmu", 4:"hb_327", 5:"hb_337", 6:"hb_rest", 7:"comb"}

#the efffective population of signal class i is just the sum of hammer weights
for i in range(4): 
  print(f"population of class {names[i]}")
  #eff_pop[i] = (dfs[i]["central_w"] / averages[f"central_w_{names[i]}"]).sum()
  eff_pop[i] = (dfs[i]["central_w"] / averages[f"central_w_{names[i]}"] * dfs[i]["trigger_sf"] * dfs[i]["w_pu"]).sum()

#the efffective population of hb class is just the population (no weight)
eff_pop[4] = (dfs[4]["trigger_sf"] * dfs[4]["w_pu"]).sum() * dfs[4]["hb_weight"]).sum() 
#eff_pop[4] = len(dfs[4]) 

eff_pop[5] = (dfs[5]["trigger_sf"] * dfs[5]["w_pu"]).sum() * dfs[5]["hb_weight"]).sum() 
eff_pop[6] = (dfs[6]["trigger_sf"] * dfs[6]["w_pu"]).sum() * dfs[6]["hb_weight"]).sum() 


#the efffective population of data class is just the bdt signflip weight
eff_pop[7] = len(dfs[7]) 

total_pop = sum(eff_pop.values())

#define total weights

# the total weight of class i is given by:
# hammer weights * class weight (signal)
# class weight (hb)
# resp. sf weight * class weight (data)

for i in range(4): 
  dfs[i]["total_w"] = (total_pop / eff_pop[i]) * dfs[i]["central_w"] / averages[f"central_w_{names[i]}"] * dfs[i]["trigger_sf"] * dfs[i]["w_pu"] 
  #dfs[i]["total_w"] = (total_pop / eff_pop[i]) * dfs[i]["central_w"] / averages[f"central_w_{names[i]}"] 

dfs[4]["total_w"]   = (total_pop / eff_pop[4]) * dfs[4]["trigger_sf"]  * dfs[4]["w_pu"] * dfs[4]["hb_weight"] 
dfs[5]["total_w"]   = (total_pop / eff_pop[5]) * dfs[5]["trigger_sf"]  * dfs[5]["w_pu"] * dfs[5]["hb_weight"] 
dfs[6]["total_w"]   = (total_pop / eff_pop[6]) * dfs[6]["trigger_sf"]  * dfs[6]["w_pu"] * dfs[6]["hb_weight"] 

dfs[7]["total_w"]   = (total_pop / eff_pop[7])
 

end_time = time.time()
elapsed_time = end_time - start_time
print(f"Loading Time: {elapsed_time:.4f} seconds")

###########################
# Prepare train/test df   #
###########################

df = pd.concat(dfs, ignore_index = True)
# features must be complete in every class; only non-feature columns may be missing
assert not df[features].isna().any().any(), \
  df[features].isna().sum()[lambda s: s > 0]


#stack all the different pandas for training/testing
#replace all nans with 1.0 (f.e. if not sharing the same columns)
df = pd.concat(dfs, ignore_index = True).fillna(1.0)
#shuffle rows
df = df.sample(frac=1, random_state=1968).reset_index(drop=True)

#split data into folds

# create cyclic list, f.e. for nfold = 5, this is:
# [0,1,2,3,4,0,1,2,3,4]
cyclic = list(range(nfolds)) * 2

X_folds = {}
y_folds = {}
w_folds = {}
model   = {}
history = {n:{} for n in range(nfolds)}

for n in range(nfolds):
  
  #trick to split into folds using event number! :D
  X_folds[n] = df[features   ] [ df["event"] % nfolds == n ]
  y_folds[n] = df["is_signal"] [ df["event"] % nfolds == n ]
  w_folds[n] = df["total_w"  ] [ df["event"] % nfolds == n ]

  #reset the pandas index
  X_folds[n] = X_folds[n].reset_index(drop=True)
  y_folds[n] = y_folds[n].reset_index(drop=True)
  w_folds[n] = w_folds[n].reset_index(drop=True)

for n in range(nfolds):

  #get train and test indices for fold n
  train_indices = [cyclic[n + (i+1)] for i in range(nfolds - 2)  ]
  test_index    = cyclic[ n + nfolds - 1]
  print(f"For fold/net {n} we train on folds {train_indices} and test on fold {test_index}")
  
  #important to re-index after concatinating several pandas array! drop = True drops the old numbering 
  X_train  = pd.concat([ X_folds[i] for i in train_indices]).reset_index(drop=True)
  y_train  = pd.concat([ y_folds[i] for i in train_indices]).reset_index(drop=True)
  w_train  = pd.concat([ w_folds[i] for i in train_indices]).reset_index(drop=True)

  X_val    = X_folds[test_index] .reset_index(drop=True)
  y_val    = y_folds[test_index] .reset_index(drop=True)
  w_val    = w_folds[test_index] .reset_index(drop=True)


  
  with open(f"{scratch_dir}/X_train_{n}.pck", "wb") as f:
    pickle.dump(X_train, f)
  with open(f"{scratch_dir}/y_train_{n}.pck", "wb") as f:
    pickle.dump(y_train, f)
  with open(f"{scratch_dir}/w_train_{n}.pck", "wb") as f:
    pickle.dump(w_train, f)
  with open(f"{scratch_dir}/X_val_{n}.pck", "wb") as f:
    pickle.dump(X_val, f)
  with open(f"{scratch_dir}/y_val_{n}.pck", "wb") as f:
    pickle.dump(y_val, f)
  with open(f"{scratch_dir}/w_val_{n}.pck", "wb") as f:
    pickle.dump(w_val, f)
  with open(f"{scratch_dir}/features.pck", "wb") as f:
    pickle.dump(features, f)

  # use .train() rather than .fit() -> allows more complex handling

