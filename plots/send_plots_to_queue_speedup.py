import glob
import ROOT
import argparse
import os
import sys
import yaml
from datetime import datetime
import matplotlib.pyplot as plt
import pdb
import json

ROOT.ROOT.EnableImplicitMT(8) 

sys.path.append(os.path.abspath("/work/pahwagne/RDsTools/comb"))
sys.path.append(os.path.abspath("/work/pahwagne/RDsTools/help"))

from sidebands import getSigma, getABCS
from signflip  import getSignflipRatio, getSignflipRatioTest, fitAnotherVar, getExp
from helper import * 
from histModels import models, modelsSR, pastNN_models, pastNN_2Dmodels 
from blinding import *
import numpy as np


########################
# Argument parsing     #
########################

def boolean_string(s):
    if s not in {"false", "true"}:
        raise ValueError("Error: Not a valid boolean string, please use 'true' or 'false' (all lowercase!)")
    return s == "true"

# parsing
parser = argparse.ArgumentParser()
parser.add_argument("--nn",          required = True,     help = "Specify 'before' or 'past' neural network plots ") 
parser.add_argument("--hammer",      required = True,     help = "Specify 'true' or 'false' to apply hammer weights") 
parser.add_argument("--hammer_sys",  required = True,     help = "Specify 'true' or 'false' to save weight variation shapes") 
parser.add_argument("--bs_tau",      required = True,     help = "Specify 'true' or 'false' to apply bs lifetime weights") 
parser.add_argument("--bs_tau_sys",  required = True,     help = "Specify 'true' or 'false' to save bs lifetime shape variation") 
parser.add_argument("--bs_kin",      required = True,     help = "Specify 'true' or 'false' to apply bs lifetime weights") 
parser.add_argument("--bs_kin_sys",  required = True,     help = "Specify 'true' or 'false' to save bs lifetime shape variation") 
parser.add_argument("--pileup",      required = True,     help = "Specify 'true' or 'false' to apply pileup weights") 
parser.add_argument("--pileup_sys",  required = True,     help = "Specify 'true' or 'false' to save pileup shape variation") 
parser.add_argument("--bdt",         required = True,     help = "Specify 'true' or 'false' to add bdt weights") 
parser.add_argument("--bdt2",        required = True,     help = "Specify 'true' or 'false' to add bdt weights2") 
parser.add_argument("--debug",       action='store_true', help = "If given, run plotter with 50k events only") 
parser.add_argument("--control",                          help = "If given, run control plots, either 'highmass', 'leftsb', 'rightsb' or 'complete' or 'custom' ") 
parser.add_argument("--cut",                              help = "Cut on the discriminator score 5. ") 
parser.add_argument("--sel",                              help = "specify baseline selection (choose one in helper.py)") 
parser.add_argument("--parts",        required = False,   help = "specify which parts to plot, comma separated, f.e.: 1,2,3") 
parser.add_argument("--model",                            help = "overwrite model in helper file")
parser.add_argument("--tilt",                             help = "define tilt of combinatorial bgk")
parser.add_argument("--findcut",      required = False,   help = "dt string") 
parser.add_argument("--comb_ens",    default = "false",   help = "Specify 'true' or 'false' to save the pNN ensemble templates (combEns)")
args = parser.parse_args()

if args.nn not in  ["before", "past"]:
  raise ValueError ("Error: Not a valid key for --nn, please use 'before' or 'past' (all lowercase!)")
else: pastNN      = (args.nn == "past")

if args.hammer not in ["true", "false"]:
  raise ValueError ("Error: Not a valid key for --hammer, please use 'true' or 'false' (all lowercase!)")
else: hammer_central = (args.hammer == "true")

if args.hammer_sys not in ["true", "false"]:
  raise ValueError ("Error: Not a valid key for --sys, please use 'true' or 'false' (all lowercase!)")
else: hammer_sys = (args.hammer_sys == "true")

if args.bs_tau not in ["true", "false"]:
  raise ValueError ("Error: Not a valid key for --bs_tau, please use 'true' or 'false' (all lowercase!)")
else: bs_tau_central = (args.bs_tau == "true")

if args.bs_kin not in ["true", "false"]:
  raise ValueError ("Error: Not a valid key for --bs_kin, please use 'true' or 'false' (all lowercase!)")
else: bs_kin_central = (args.bs_kin == "true")

if args.bs_tau_sys not in ["true", "false"]:
  raise ValueError ("Error: Not a valid key for --sys, please use 'true' or 'false' (all lowercase!)")
else: bs_tau_sys = (args.bs_tau_sys == "true")

if args.bs_kin_sys not in ["true", "false"]:
  raise ValueError ("Error: Not a valid key for --sys, please use 'true' or 'false' (all lowercase!)")
else: bs_kin_sys = (args.bs_kin_sys == "true")

if args.pileup not in ["true", "false"]:
  raise ValueError ("Error: Not a valid key for --pileup, please use 'true' or 'false' (all lowercase!)")
else: pileup_central = (args.pileup == "true")

if args.pileup_sys not in ["true", "false"]:
  raise ValueError ("Error: Not a valid key for --sys, please use 'true' or 'false' (all lowercase!)")
else: pileup_sys = (args.pileup_sys == "true")

if args.bdt not in ["true", "false"]:
  raise ValueError ("Error: Not a valid key for --bdt , please use 'true' or 'false' (all lowercase!)")
else: bdt = (args.bdt == "true")

if args.bdt2 not in ["true", "false"]:
  raise ValueError ("Error: Not a valid key for --bdt2 , please use 'true' or 'false' (all lowercase!)")
else: bdt2 = (args.bdt2 == "true")

if args.comb_ens not in ["true", "false"]:
  raise ValueError ("Error: Not a valid key for --comb_ens, please use 'true' or 'false' (all lowercase!)")
else: comb_ens = (args.comb_ens == "true")

if args.sel not in baselines.keys() :
  print("Error: Not a valid key for --sel, please use one defined in helper.py")
  sel = " "
else: sel = args.sel

if args.control and args.control not in ["highmass","leftsb","rightsb", "complete", "custom"]:
    raise ValueError ("Error: Not a valid key for --control, please use 'highmass', 'sb' or 'complete' or 'custom' ")
control = args.control

if args.parts :
  parts = args.parts.split(",")
  parts = [int(x) for x in parts] 
else:
  parts = None

if args.model:
  print(f"====> Overwriting nn model, using: {args.model} instead")
  nn_model2 = args.model

d_plus_min = 1.869 - 0.05 #require 50Mev lower --> otherwise veto (one sided)
lambda_window = 0.025
lambda_window_double = 0.02

#check charge between kaon and muon
k1_pi_charge = f"(k1_charge * pi_charge)"
k2_pi_charge = f"(k2_charge * pi_charge)"

lambda_k1_wrong        = f"fabs(pKPi_m_k1_wrong - 2.28646)"
lambda_k2_wrong        = f"fabs(pKPi_m_k2_wrong - 2.28646)"

lambda_k1_double_wrong = f"fabs(pKPi_m_k1_double_wrong - 2.28646)"
lambda_k2_double_wrong = f"fabs(pKPi_m_k2_double_wrong - 2.28646)"

#optional arguments
if args.cut and not pastNN : score_cut = f" " #&& (kk_m > 1.015) && (kk_m < 1.025)"  
elif args.cut and pastNN   : score_cut = f" && (score7 < {args.cut}) && (bdt2_score7 < 0.4) && (bdt2_score2 < 0.5) && (bdt2_score3 > 0.35 ) && (phiPi_m > 1.92)    && (phiPi_m < 2.02)" 
#elif args.cut and pastNN : score_cut = f" && (bs_pt_lhcb_alt > 8) && (abs(cosPiK1) > 0.9) && (cosMuW_lhcb_alt < -0.2) && (bs_pt_lhcb_alt > 20) && (bs_mass_corr < 7) "  
else                       : score_cut = ""

#score_cut += f"&& (phiPi_m > 1.91) && (phiPi_m < 2.025)"
#score_cut += f"&& (((phiPi_m > 1.74835) && (phiPi_m < 1.83035)) || ((phiPi_m > 1.90835) && (phiPi_m < 2.15335))) "
score_cut += f"&& (((phiPi_m > 1.8) && (phiPi_m < 1.83035)) || ((phiPi_m > 1.90835) && (phiPi_m < 2.15335))) "


if args.debug: debug = 1000000
else         : debug = None

#update pastNN models
if pastNN: 
  models.update(pastNN_models)

#loading systematics
if hammer_sys:
  print(f"====> Adding the following systematics: {systematics_scalar} and {systematics_vector}") #defined in helper.py
  sys_scalar = systematics_scalar
  sys_vector = systematics_vector

with open(f"/work/pahwagne/RDsTools/hammercpp/development_branch/weights/{averageWeightsYaml}/average_weights.yaml","r") as f:
#with open(f"/work/pahwagne/RDsTools/hammercpp/development_branch/weights/20_10_2025_09_57_12/average_weights.yaml","r") as f:
  averages = yaml.safe_load(f)

# remove nan whammer weights:
hammer_str = ""

if hammer_central:
  hammer_str += "&& (TMath::Finite(central_w) > 0 )"

if hammer_sys:
  for sys in systematics_vector:
    hammer_str += f" && (TMath::Finite({sys}_up) > 0   )"
    hammer_str += f" && (TMath::Finite({sys}_down) > 0 )"


# disable title and stats and displaying
ROOT.gStyle.SetOptTitle(0)
ROOT.gStyle.SetOptStat(0)
ROOT.gROOT.SetBatch(True)
ROOT.TH1.SetDefaultSumw2() #apply weights!

# get date and time
now = datetime.now()
dt  = now.strftime("%d_%m_%Y_%H_%M_%S") 

#specify chan:variable for each chan to only plot this variable per chan
fitted_vars = {} #leave empty if you want all

#where to save plots and datacards
toSave_plots        = f"/work/pahwagne/RDsTools/plots/cmsplots_binned/{dt}/"
toSave_cards        = f"/work/pahwagne/RDsTools/fit/datacards_binned/{dt}"
shapes_folder       = f"/work/pahwagne/RDsTools/fit/shapes_binned/{dt}/"
shapes_folder_blind = f"/work/pahwagne/RDsTools/fit/shapes_binned/{dt}/blind/"

if args.findcut:
  #save the relation between this dt and the cut
  with open(f"/work/pahwagne/RDsTools/plots/cut_plots/{args.findcut}/cut_map.txt", "a") as f:
    f.write(f"{dt}:{args.cut}\n")


if not os.path.exists(toSave_plots): 
  os.makedirs(toSave_plots)
  os.makedirs(toSave_plots + "/log")  
  os.makedirs(toSave_plots + "/err")  

if not os.path.exists(shapes_folder): 
  os.makedirs(shapes_folder)

if not os.path.exists(shapes_folder_blind): 
  os.makedirs(shapes_folder_blind)

#also freeze sigma here!
sigma = 0.009
baseline = baselines[sel]

# Summary of settings
with open( toSave_plots + f"/info.txt", "a") as f:
  f.write(f"====> Running  {args.nn} neural network and bdt: {bdt} and bdt2: {bdt2} with hammer on: {hammer_central} and sys {hammer_sys} with bs lt: {bs_tau_central} and bs lt sys: {bs_tau_sys} on baseline {sel} on nn {nn_model2}\n and cut {score_cut}")
  print  (f"====> Running  {args.nn} neural network and bdt: {bdt} and bdt2: {bdt2} with hammer on: {hammer_central} and sys {hammer_sys} with bs lt: {bs_tau_central} and bs lt sys: {bs_tau_sys} on baseline {sel} on nn {nn_model2}\n and cut {score_cut}")


#############
# Split MC  #
#############

#if trigger == "mu7":
#data_selec   = " && (mu7_ip4 == 1)"
#mc_selec     = " && (mu7_ip4 == 1) && (static_cast<int>(event) % 20 < 10) " #on mc we use event nr (all triggers are on for mc!)
#else:
#data_selec   = " && ((mu9_ip6 == 1) && (mu7_ip4 == 0)) "
#mc_selec     = " && (mu9_ip6 == 1) && (static_cast<int>(event) % 20 >= 10) "

#data_selec = "&& ((mu7_ip4 == 1)||(mu8_ip3==1)||(mu8p5_3p5)||(mu8_ip5==1)||(mu8_ip6==1)||(mu9_ip4==1)||(mu9_ip5==1)||(mu9_ip6==1)||(mu10p5_3p5)||(mu12_ip6))"
#data_selec = "&& ((mu7_ip4 == 1)||(mu8_ip3==1)||(mu8_ip5==1)||(mu8_ip6==1)||(mu9_ip4==1)||(mu9_ip5==1)||(mu9_ip6==1)||(mu12_ip6))"
#data_selec = " && ((mu7_ip4 == 1))"
#data_selec = " && ((mu8_ip3 == 1))"
#data_selec = " && ((mu8_ip5 == 1))"
#data_selec = " && ((mu8p5_3p5 == 1))"
#data_selec = " && ((mu8_ip6 == 1))"
#data_selec = " && ((mu9_ip4 == 1))"
#data_selec = " && ((mu9_ip5 == 1))"
#data_selec = " && ((mu9_ip5 == 1))"
#data_selec = " && ((mu9_ip6 == 1))"
#data_selec = " && ((mu12_ip6 == 1))"
data_selec = " "

#mc_selec  = "&& ((mu7_ip4 == 1)||(mu8_ip3==1)||(mu8p5_3p5)||(mu8_ip5==1)||(mu8_ip6==1)||(mu9_ip4==1)||(mu9_ip5==1)||(mu9_ip6==1)||(mu10p5_3p5)||(mu12_ip6))"
#mc_selec = "&& ((mu7_ip4 == 1)||(mu8_ip3==1)||(mu8_ip5==1)||(mu8_ip6==1)||(mu9_ip4==1)||(mu9_ip5==1)||(mu9_ip6==1)||(mu12_ip6))"
#mc_selec = "&& ((mu7_ip4 == 1)||(mu8_ip3==1)||(mu8_ip5==1)||(mu8_ip6==1)||(mu9_ip5==1)||(mu9_ip6==1)||(mu12_ip6))"
#mc_selec = " && ((mu7_ip4 != 1) && (mu9_ip6==1))"
#mc_selec = " && (mu9_ip6 == 1) && (static_cast<int>(event) % 20 >= 10) "
#mc_selec = " && ((mu7_ip4 == 1))"
#mc_selec = " && ((mu8_ip3 == 1))"
#mc_selec = " && ((mu8_ip5 == 1))"
#mc_selec = " && ((mu8p5_3p5 == 1))"
#mc_selec = " && ((mu8_ip6 == 1))"
#mc_selec = " && ((mu9_ip4 == 1))"
#mc_selec = " && ((mu9_ip5 == 1))"
#mc_selec = " && ((mu9_ip6 == 1))"
#mc_selec  = " && ((mu12_ip6 == 1))"
mc_selec   = " "

# set the to be splitter variable and binning
split   = "cosMuW_lhcb_alt"
#split = "score2"
#split = "score5"

binning = [[-99,99]]
#binning = [[0,0.7],[0.7,1]]

################
## 3D binning ##
################

binning_str = []

sr_string = " && ((phiPi_m >= 1.94134) && (phiPi_m <= 1.99534 ) )"
sb_string = " && ((phiPi_m < 1.94 ) || (phiPi_m > 1.995  ) )"

#used later
mass_sb       = "    ((phiPi_m <  1.92) || (phiPi_m >  2.02))" 
mass_sb_left  = "    (phiPi_m > 1.91) && (phiPi_m <  1.92)" 
mass_sb_right = "    (phiPi_m >  2.02) && (phiPi_m < 2.025)" 
mass_center = " && ((phiPi_m >= 1.92) && (phiPi_m <= 2.02))"
mass_full   = " (phiPi_m > 1.74835) && (phiPi_m < 2.15335) " 

##
################################################
### BINNING IN AN
#################################################
#
### for hammer
#binning_str.append( mass_full                                                                                                        ); fitted_vars[0]  = "phiPi_m";
#
## comb control region
#binning_str.append( mass_sb_left                                                                                                     ); fitted_vars[1]  = "phiPi_m";
#binning_str.append( mass_sb_right                                                                                                    ); fitted_vars[2]  = "phiPi_m";
#
## comb control region
#binning_str.append( "(bdt2_class==2)" + mass_center ); fitted_vars[3]   ="bdt2_score2";
#binning_str.append( "(bdt2_class==3)" + mass_center ); fitted_vars[4]   ="bdt2_score3";
#binning_str.append( "((bdt2_class==4)||(bdt2_class==5)||(bdt2_class==6))" + mass_center ); fitted_vars[5]   ="bdt2_score4";
##binning_str.append( "(bdt2_class==5)" + mass_center ); fitted_vars[5]   ="q2_coll";
#
##mass regions 
#m1 = " &&   (phiPi_m > 1.955) && (phiPi_m < 1.98)"
#m2 = " && (((phiPi_m > 1.94)  && (phiPi_m < 1.955)) || ((phiPi_m > 1.98) && (phiPi_m < 2.0 ))) "
#m3 = " && (((phiPi_m > 1.92)  && (phiPi_m < 1.94))  || ((phiPi_m > 2.0)  && (phiPi_m < 2.02))) "
#m3_left  = " && ((phiPi_m > 1.92)  && (phiPi_m < 1.94)) "
#m3_right = " && ((phiPi_m > 2.0)  && (phiPi_m < 2.02)) "
#
##tau
#binning_str.append( "(bdt2_class==0)" + m1 + "&& (q2_coll >= 0)   && (q2_coll < 8)  " + mass_center ); fitted_vars[6]   ="bdt2_score0";
#binning_str.append( "(bdt2_class==0)" + m1 + "&& (q2_coll >= 8)   && (q2_coll < 10) " + mass_center ); fitted_vars[7]   ="bdt2_score0";
#binning_str.append( "(bdt2_class==0)" + m1 + "&& (q2_coll >= 10)  && (q2_coll < 12) " + mass_center ); fitted_vars[8]   ="bdt2_score0";
#
#binning_str.append( "(bdt2_class==0)" + m2 + "&& (q2_coll >= 0)   && (q2_coll < 8) " + mass_center ); fitted_vars[9]    ="bdt2_score0";
#binning_str.append( "(bdt2_class==0)" + m2 + "&& (q2_coll >= 8)   && (q2_coll < 12)" + mass_center ); fitted_vars[10]    ="bdt2_score0";
##binning_str.append( "(bdt2_class==0)" + m2 + "&& (q2_coll >= 10)  && (q2_coll < 12)" + mass_center ); fitted_vars[10]   ="bdt2_score0";
#
##binning_str.append( "(bdt2_class==0)" + m3 + "&& (q2_coll >= 0)   && (q2_coll < 12) " + mass_center ); fitted_vars[11]   ="bdt2_score0";
#binning_str.append( "(bdt2_class==0)" + m3_left  + "&& (q2_coll >= 0)   && (q2_coll < 12) " + mass_center ); fitted_vars[11]   ="bdt2_score0";
##binning_str.append( "(bdt2_class==0)" + m3_right + "&& (q2_coll >= 0)   && (q2_coll < 12) " + mass_center ); fitted_vars[12]   ="bdt2_score0";
##binning_str.append( "(bdt2_class==0)" + m3 + "&& (q2_coll >= 8)   && (q2_coll < 12)" + mass_center ); fitted_vars[12]   ="bdt2_score0";
##binning_str.append( "(bdt2_class==0)" + m3 + "&& (q2_coll >= 10)  && (q2_coll < 12)" + mass_center ); fitted_vars[13]   ="bdt2_score0";
#
#
##tau star
#binning_str.append( "(bdt2_class==1)" + m1 + "&& (q2_coll >= 0)   && (q2_coll < 8) " + mass_center ); fitted_vars[12]   = "bdt2_score1";
#binning_str.append( "(bdt2_class==1)" + m1 + "&& (q2_coll >= 8)   && (q2_coll < 10)" + mass_center ); fitted_vars[13]   = "bdt2_score1" ;# "bdt2_score1";
#binning_str.append( "(bdt2_class==1)" + m1 + "&& (q2_coll >= 10)  && (q2_coll < 12)" + mass_center ); fitted_vars[14]   = "bdt2_score1" ;# "bdt2_score1";
#
#binning_str.append( "(bdt2_class==1)" + m2 + "&& (q2_coll >= 0)   && (q2_coll < 8) " + mass_center ); fitted_vars[15]   = "bdt2_score1" ;# "bdt2_score1";
#binning_str.append( "(bdt2_class==1)" + m2 + "&& (q2_coll >= 8)   && (q2_coll < 12)" + mass_center ); fitted_vars[16]   = "bdt2_score1" ;# "bdt2_score1";
##binning_str.append( "(bdt2_class==1)" + m2 + "&& (q2_coll >= 10)  && (q2_coll < 12)" + mass_center ); fitted_vars[19]   = "bdt2_score1" ;# "bdt2_score1";
#
##binning_str.append( "(bdt2_class==1)" + m3 + "&& (q2_coll >= 0)   && (q2_coll < 12) " + mass_center ); fitted_vars[17]   = "bdt2_score1" ;# "bdt2_score1";
#binning_str.append( "(bdt2_class==1)" + m3_left  + "&& (q2_coll >= 0)   && (q2_coll < 12) " + mass_center ); fitted_vars[17]   = "bdt2_score1" ;# "bdt2_score1";
##binning_str.append( "(bdt2_class==1)" + m3_right + "&& (q2_coll >= 0)   && (q2_coll < 12) " + mass_center ); fitted_vars[19]   = "bdt2_score1" ;# "bdt2_score1";
##binning_str.append( "(bdt2_class==1)" + m3 + "&& (q2_coll >= 8)   && (q2_coll < 12)" + mass_center ); fitted_vars[19]   = "bdt2_score1" ;# "bdt2_score1";
##binning_str.append( "(class==1)" + m3 + "&& (q2_coll >= 10)  && (q2_coll < 12)" + mass_center ); fitted_vars[22]   = "score1" ;# "score1";
################################################
#
#################################################
#### BINNING IN AN  (revised categories)
##################################################
##
##mass regions (Dm = m(KKpi) - 1.96835 GeV)
#m_sb   = " (((phiPi_m > 1.74835) && (phiPi_m < 1.83035)) || ((phiPi_m > 1.90835) && (phiPi_m < 1.92)) || ((phiPi_m > 2.02) && (phiPi_m < 2.15335))) "
#m_sr   = " &&   (phiPi_m > 1.92)    && (phiPi_m < 2.02) "
#m_core = " &&   (phiPi_m > 1.95635) && (phiPi_m < 1.98035) "
#m_side = " && (((phiPi_m > 1.92)    && (phiPi_m < 1.95635)) || ((phiPi_m > 1.98035) && (phiPi_m < 2.02))) "
#
### for hammer
#binning_str.append( mass_full ); fitted_vars[0]  = "phiPi_m";
#
## ch1_sb: comb control region (any class, one bin)
#binning_str.append( m_sb ); fitted_vars[1]  = "phiPi_m";
#
## ch2_mu: q2 (4 bins, 0-12) x m2_miss
#binning_str.append( "(bdt2_class==2)" + m_sr + "&& (m2_miss_lhcb_alt < 0.) "                              ); fitted_vars[2]  = "q2_coll";
#binning_str.append( "(bdt2_class==2)" + m_sr + "&& (m2_miss_lhcb_alt >= 0.0) && (m2_miss_lhcb_alt < 0.3) "   ); fitted_vars[3]  = "q2_coll";
#binning_str.append( "(bdt2_class==2)" + m_sr + "&& (m2_miss_lhcb_alt >= 0.3) && (m2_miss_lhcb_alt < 0.6) "   ); fitted_vars[4]  = "q2_coll";
#binning_str.append( "(bdt2_class==2)" + m_sr + "&& (m2_miss_lhcb_alt >= 0.6) "                               ); fitted_vars[5]  = "q2_coll";
#
## ch3_mustar: q2 (4 bins, 0-12) x m2_miss
#binning_str.append( "(bdt2_class==3)" + m_sr + "&& (m2_miss_lhcb_alt < 0.) "                              ); fitted_vars[6]  = "q2_coll";
#binning_str.append( "(bdt2_class==3)" + m_sr + "&& (m2_miss_lhcb_alt >= 0.0) && (m2_miss_lhcb_alt < 0.3) "   ); fitted_vars[7]  = "q2_coll";
#binning_str.append( "(bdt2_class==3)" + m_sr + "&& (m2_miss_lhcb_alt >= 0.3) && (m2_miss_lhcb_alt < 0.6) "   ); fitted_vars[8]  = "q2_coll";
#binning_str.append( "(bdt2_class==3)" + m_sr + "&& (m2_miss_lhcb_alt >= 0.6) "                               ); fitted_vars[9]  = "q2_coll";
#
## ch4_hb: q2 (4 bins, 0-12) x m2_miss
#binning_str.append( "(bdt2_class==6)" + m_sr + "&& (m2_miss_lhcb_alt < 0.5) "                              ); fitted_vars[10] = "q2_coll";
#binning_str.append( "(bdt2_class==6)" + m_sr + "&& (m2_miss_lhcb_alt >= 0.5) && (m2_miss_lhcb_alt < 2) "   ); fitted_vars[11] = "q2_coll";
#binning_str.append( "(bdt2_class==6)" + m_sr + "&& (m2_miss_lhcb_alt >= 2)   && (m2_miss_lhcb_alt < 4) "   ); fitted_vars[12] = "q2_coll";
#binning_str.append( "(bdt2_class==6)" + m_sr + "&& (m2_miss_lhcb_alt >= 4) "                               ); fitted_vars[13] = "q2_coll";
#
## ch6_fd (new): Ds(2317) share of feed-down prob (4 bins, 0-1) x total feed-down prob
## bdt2_class 4 = Bs -> Ds0*(2317) mu nu,  bdt2_class 5 = Bs -> Ds1(2460) mu nu
## ch6_fd (new): 4x4 grid of score4 x score5
## bdt2_class 4 = Bs -> Ds0*(2317) mu nu,  bdt2_class 5 = Bs -> Ds1(2460) mu nu
## rows: bdt2_score4 (4 bins), fitted: bdt2_score5 (4 bins, set the binning in histModels)
#binning_str.append( "((bdt2_class==4) || (bdt2_class==5))" + m_sr + "&& (bdt2_score4 < 0.2) "  ); fitted_vars[14] = "bdt2_score5";
#binning_str.append( "((bdt2_class==4) || (bdt2_class==5))" + m_sr + "&& (bdt2_score4 >= 0.2)"  ); fitted_vars[15] = "bdt2_score5";
#
##tau
#binning_str.append( "(bdt2_class==0)" + m_core                                                  ); fitted_vars[16] = "bdt2_score0";   # tau_m1 (20 bins 0-1)
#binning_str.append( "(bdt2_class==0)" + m_side + "&& (q2_coll < 8) "                        ); fitted_vars[17] = "bdt2_score0";   # tau_m2_q0
#binning_str.append( "(bdt2_class==0)" + m_side + "&& (q2_coll >= 8)  && (q2_coll < 10) "); fitted_vars[18] = "bdt2_score0";   # tau_m2_q1
#binning_str.append( "(bdt2_class==0)" + m_side + "&& (q2_coll >= 10) "                      ); fitted_vars[19] = "bdt2_score0";   # tau_m2_q2
#
##tau star
#binning_str.append( "(bdt2_class==1)" + m_core                                                  ); fitted_vars[20] = "bdt2_score1";   # taustar_m1
#binning_str.append( "(bdt2_class==1)" + m_side + "&& (q2_coll < 8) "                        ); fitted_vars[21] = "bdt2_score1";   # taustar_m2_q0
#binning_str.append( "(bdt2_class==1)" + m_side + "&& (q2_coll >= 8)  && (q2_coll < 10) "); fitted_vars[22] = "bdt2_score1";   # taustar_m2_q1
#binning_str.append( "(bdt2_class==1)" + m_side + "&& (q2_coll >= 10) "                      ); fitted_vars[23] = "bdt2_score1";   # taustar_m2_q2

##############
## TIZI BINNING
#m_sb   = " (((phiPi_m > 1.74835) && (phiPi_m < 1.83035)) || ((phiPi_m > 1.90835) && (phiPi_m < 1.92)) || ((phiPi_m > 2.02) && (phiPi_m < 2.15335))) "
#m_sr   = " &&   (phiPi_m > 1.92)    && (phiPi_m < 2.02) "
#
### for hammer
#binning_str.append( mass_full ); fitted_vars[0]  = "phiPi_m";
#
## comb control region (any class, one bin)
#binning_str.append( m_sb ); fitted_vars[1]  = "phiPi_m";
#
## dsmu control region
#binning_str.append( "(bdt2_score2 > 0.5)" + m_sr  ); fitted_vars[2]  = "q2_coll";
##ds star mu 
#binning_str.append( "(bdt2_score2 < 0.5) && (bdt2_score3 > 0.35 )"                                                + m_sr  ); fitted_vars[3]  = "dsPhoton_m";
##dc control region
#binning_str.append( "(bdt2_score2 < 0.5) && (bdt2_score3 < 0.35 ) && (bdt2_score6 > 0.3)"                         + m_sr  ); fitted_vars[4]  = "ds_perp";
##fd control region
#binning_str.append( "(bdt2_score2 < 0.5) && (bdt2_score3 < 0.35 ) && (bdt2_score6 < 0.3) && (bdt2_score5 > 0.25)" + m_sr  ); fitted_vars[5]  = "score4";
#
#
## tau control region
#binning_str.append( "(bdt2_score2 < 0.5) && (bdt2_score3 < 0.35 ) && (bdt2_score6 < 0.3) && (bdt2_score5 < 0.25) && (bdt2_class==0) && (q2_coll >= 0)   && (q2_coll < 8 ) " + m_sr  ); fitted_vars[6]   = "m2_miss_lhcb_alt";
#binning_str.append( "(bdt2_score2 < 0.5) && (bdt2_score3 < 0.35 ) && (bdt2_score6 < 0.3) && (bdt2_score5 < 0.25) && (bdt2_class==0) && (q2_coll >= 8)   && (q2_coll < 10) " + m_sr  ); fitted_vars[7]   = "m2_miss_lhcb_alt";
#binning_str.append( "(bdt2_score2 < 0.5) && (bdt2_score3 < 0.35 ) && (bdt2_score6 < 0.3) && (bdt2_score5 < 0.25) && (bdt2_class==0) && (q2_coll >= 10)  && (q2_coll < 16) " + m_sr  ); fitted_vars[8]   = "m2_miss_lhcb_alt";
#
##tau* control region
#binning_str.append( "(bdt2_score2 < 0.5) && (bdt2_score3 < 0.35 ) && (bdt2_score6 < 0.3) && (bdt2_score5 < 0.25) && (bdt2_class==1) && (q2_coll >= 0)   && (q2_coll < 8 ) " + m_sr  ); fitted_vars[9]   = "m2_miss_lhcb_alt";
#binning_str.append( "(bdt2_score2 < 0.5) && (bdt2_score3 < 0.35 ) && (bdt2_score6 < 0.3) && (bdt2_score5 < 0.25) && (bdt2_class==1) && (q2_coll >= 8)   && (q2_coll < 10) " + m_sr  ); fitted_vars[10]  = "m2_miss_lhcb_alt";
#binning_str.append( "(bdt2_score2 < 0.5) && (bdt2_score3 < 0.35 ) && (bdt2_score6 < 0.3) && (bdt2_score5 < 0.25) && (bdt2_class==1) && (q2_coll >= 10)  && (q2_coll < 16) " + m_sr  ); fitted_vars[11]  = "m2_miss_lhcb_alt";


################################################
#

################################################
### BINNING IN AN  (revised categories)
#################################################
#
# bdt2_class: fit category from evaluate_bdt2.py = argmax over six probabilities
#             (comb. excluded, feed-down 4+5 summed and stored as class 4).
#             0 = Ds tau, 1 = Ds* tau, 2 = Ds mu, 3 = Ds* mu, 4 = feed-down, 6 = other Hb
# comb. is removed by the cut on bdt2_score7, applied to every region (sidebands too)


##mass regions (Dm = m(KKpi) - 1.96835 GeV)
#m_sb   = " (((phiPi_m > 1.74835) && (phiPi_m < 1.83035)) || ((phiPi_m > 1.90835) && (phiPi_m < 1.92)) || ((phiPi_m > 2.02) && (phiPi_m < 2.15335))) " 
#m_sr   = " &&   (phiPi_m > 1.92)    && (phiPi_m < 2.02) "                                       
#m_core = " &&   (phiPi_m > 1.95635) && (phiPi_m < 1.98035) "                                        
#m_side = " && (((phiPi_m > 1.92)    && (phiPi_m < 1.95635)) || ((phiPi_m > 1.98035) && (phiPi_m < 2.02))) " 
#
### for hammer
#binning_str.append( mass_full                                                                                                                                       ); fitted_vars[0]  = "phiPi_m";
#
## ch1_sb: comb control region (any class, one bin)
#binning_str.append( m_sb                                                                                                                                            ); fitted_vars[1]  = "phiPi_m";
#
## ch2_mu: q2 (4 bins, 0-12)
##   m2_miss < 0, 0-0.5, 0.5-1 x cos theta_mu in the W frame (3 bins)
##   m2_miss > 1 (few events), no angular split
#binning_str.append( "(bdt2_class==2)" + m_sr + "&& (m2_miss_lhcb_alt < 0.0) && (cosMuW_lhcb_alt < 0.37) "                                                           ); fitted_vars[2]  = "q2_coll";
#binning_str.append( "(bdt2_class==2)" + m_sr + "&& (m2_miss_lhcb_alt < 0.0) && (cosMuW_lhcb_alt >= 0.37) && (cosMuW_lhcb_alt < 0.9) "                               ); fitted_vars[3]  = "q2_coll";
#binning_str.append( "(bdt2_class==2)" + m_sr + "&& (m2_miss_lhcb_alt < 0.0) && (cosMuW_lhcb_alt >= 0.9) "                                                           ); fitted_vars[4]  = "q2_coll";
#
#binning_str.append( "(bdt2_class==2)" + m_sr + "&& (m2_miss_lhcb_alt >= 0.0) && (m2_miss_lhcb_alt < 0.5) && (cosMuW_lhcb_alt < 0.37) "                              ); fitted_vars[5]  = "q2_coll";
#binning_str.append( "(bdt2_class==2)" + m_sr + "&& (m2_miss_lhcb_alt >= 0.0) && (m2_miss_lhcb_alt < 0.5) && (cosMuW_lhcb_alt >= 0.37) && (cosMuW_lhcb_alt < 0.9) "  ); fitted_vars[6]  = "q2_coll";
#binning_str.append( "(bdt2_class==2)" + m_sr + "&& (m2_miss_lhcb_alt >= 0.0) && (m2_miss_lhcb_alt < 0.5) && (cosMuW_lhcb_alt >= 0.9) "                              ); fitted_vars[7]  = "q2_coll";
#
#binning_str.append( "(bdt2_class==2)" + m_sr + "&& (m2_miss_lhcb_alt >= 0.5) && (m2_miss_lhcb_alt < 1) && (cosMuW_lhcb_alt < 0.37) "                                ); fitted_vars[8]  = "q2_coll";
#binning_str.append( "(bdt2_class==2)" + m_sr + "&& (m2_miss_lhcb_alt >= 0.5) && (m2_miss_lhcb_alt < 1) && (cosMuW_lhcb_alt >= 0.37) && (cosMuW_lhcb_alt < 0.9) "    ); fitted_vars[9]  = "q2_coll";
#binning_str.append( "(bdt2_class==2)" + m_sr + "&& (m2_miss_lhcb_alt >= 0.5) && (m2_miss_lhcb_alt < 1) && (cosMuW_lhcb_alt >= 0.9) "                                ); fitted_vars[10] = "q2_coll";
#
#binning_str.append( "(bdt2_class==2)" + m_sr + "&& (m2_miss_lhcb_alt >= 1) "                                                                                        ); fitted_vars[11] = "q2_coll";
#
## ch3_mustar: q2 (4 bins, 0-12)
##   m2_miss < 0, 0-0.5, 0.5-1 x cos theta_mu in the W frame (4 bins)
##   m2_miss > 1 (few events), no angular split
#binning_str.append( "(bdt2_class==3)" + m_sr + "&& (m2_miss_lhcb_alt < 0.0) && (cosMuW_lhcb_alt < 0.37) "                                                           ); fitted_vars[12] = "q2_coll";
#binning_str.append( "(bdt2_class==3)" + m_sr + "&& (m2_miss_lhcb_alt < 0.0) && (cosMuW_lhcb_alt >= 0.37) && (cosMuW_lhcb_alt < 0.72) "                              ); fitted_vars[13] = "q2_coll";
#binning_str.append( "(bdt2_class==3)" + m_sr + "&& (m2_miss_lhcb_alt < 0.0) && (cosMuW_lhcb_alt >= 0.72) && (cosMuW_lhcb_alt < 0.9) "                               ); fitted_vars[14] = "q2_coll";
#binning_str.append( "(bdt2_class==3)" + m_sr + "&& (m2_miss_lhcb_alt < 0.0) && (cosMuW_lhcb_alt >= 0.9) "                                                           ); fitted_vars[15] = "q2_coll";
#
#binning_str.append( "(bdt2_class==3)" + m_sr + "&& (m2_miss_lhcb_alt >= 0.0) && (m2_miss_lhcb_alt < 0.5) && (cosMuW_lhcb_alt < 0.37) "                              ); fitted_vars[16] = "q2_coll";
#binning_str.append( "(bdt2_class==3)" + m_sr + "&& (m2_miss_lhcb_alt >= 0.0) && (m2_miss_lhcb_alt < 0.5) && (cosMuW_lhcb_alt >= 0.37) && (cosMuW_lhcb_alt < 0.72) " ); fitted_vars[17] = "q2_coll";
#binning_str.append( "(bdt2_class==3)" + m_sr + "&& (m2_miss_lhcb_alt >= 0.0) && (m2_miss_lhcb_alt < 0.5) && (cosMuW_lhcb_alt >= 0.72) && (cosMuW_lhcb_alt < 0.9) "  ); fitted_vars[18] = "q2_coll";
#binning_str.append( "(bdt2_class==3)" + m_sr + "&& (m2_miss_lhcb_alt >= 0.0) && (m2_miss_lhcb_alt < 0.5) && (cosMuW_lhcb_alt >= 0.9) "                              ); fitted_vars[19] = "q2_coll";
#
#binning_str.append( "(bdt2_class==3)" + m_sr + "&& (m2_miss_lhcb_alt >= 0.5) && (m2_miss_lhcb_alt < 1) && (cosMuW_lhcb_alt < 0.37) "                                ); fitted_vars[20] = "q2_coll";
#binning_str.append( "(bdt2_class==3)" + m_sr + "&& (m2_miss_lhcb_alt >= 0.5) && (m2_miss_lhcb_alt < 1) && (cosMuW_lhcb_alt >= 0.37) && (cosMuW_lhcb_alt < 0.72) "   ); fitted_vars[21] = "q2_coll";
#binning_str.append( "(bdt2_class==3)" + m_sr + "&& (m2_miss_lhcb_alt >= 0.5) && (m2_miss_lhcb_alt < 1) && (cosMuW_lhcb_alt >= 0.72) && (cosMuW_lhcb_alt < 0.9) "    ); fitted_vars[22] = "q2_coll";
#binning_str.append( "(bdt2_class==3)" + m_sr + "&& (m2_miss_lhcb_alt >= 0.5) && (m2_miss_lhcb_alt < 1) && (cosMuW_lhcb_alt >= 0.9) "                                ); fitted_vars[23] = "q2_coll";
#
#binning_str.append( "(bdt2_class==3)" + m_sr + "&& (m2_miss_lhcb_alt >= 1) "                                                                                        ); fitted_vars[24] = "q2_coll";
#
## ch4_hb: q2 (4 bins, 0-12) x m2_miss (4), no angular split (as before)
#binning_str.append( "(bdt2_class==6)" + m_sr + "&& (m2_miss_lhcb_alt < 0.5) "                                                                                       ); fitted_vars[25] = "q2_coll";
#binning_str.append( "(bdt2_class==6)" + m_sr + "&& (m2_miss_lhcb_alt >= 0.5) && (m2_miss_lhcb_alt < 2) "                                                            ); fitted_vars[26] = "q2_coll";
#binning_str.append( "(bdt2_class==6)" + m_sr + "&& (m2_miss_lhcb_alt >= 2) && (m2_miss_lhcb_alt < 4) "                                                              ); fitted_vars[27] = "q2_coll";
#binning_str.append( "(bdt2_class==6)" + m_sr + "&& (m2_miss_lhcb_alt >= 4) "                                                                                        ); fitted_vars[28] = "q2_coll";
#
## ch6_fd: 4x4 grid of p(Ds0*(2317)) x p(Ds1(2460)), split by p(Ds* mu) -> 32 bins
## rows: bdt2_score4 (4 bins) x bdt2_score3 below/above 0.188, fitted: bdt2_score5 (4 bins, set the binning in histModels)
## edges are the supervisor's: replace them by the quartiles of your feed-down MC in this category
## ((class==4) || (class==5)) also works with the old 8-class argmax
#binning_str.append( "((bdt2_class==4) || (bdt2_class==5))" + m_sr + "&& (bdt2_score4 < 0.16) && (bdt2_score3 < 0.188) "                                             ); fitted_vars[29] = "bdt2_score5";
#binning_str.append( "((bdt2_class==4) || (bdt2_class==5))" + m_sr + "&& (bdt2_score4 >= 0.16) && (bdt2_score4 < 0.195) && (bdt2_score3 < 0.188) "                   ); fitted_vars[30] = "bdt2_score5";
#binning_str.append( "((bdt2_class==4) || (bdt2_class==5))" + m_sr + "&& (bdt2_score4 >= 0.195) && (bdt2_score4 < 0.233) && (bdt2_score3 < 0.188) "                  ); fitted_vars[31] = "bdt2_score5";
#binning_str.append( "((bdt2_class==4) || (bdt2_class==5))" + m_sr + "&& (bdt2_score4 >= 0.233) && (bdt2_score3 < 0.188) "                                           ); fitted_vars[32] = "bdt2_score5";
#
#binning_str.append( "((bdt2_class==4) || (bdt2_class==5))" + m_sr + "&& (bdt2_score4 < 0.16) && (bdt2_score3 >= 0.188) "                                            ); fitted_vars[33] = "bdt2_score5";
#binning_str.append( "((bdt2_class==4) || (bdt2_class==5))" + m_sr + "&& (bdt2_score4 >= 0.16) && (bdt2_score4 < 0.195) && (bdt2_score3 >= 0.188) "                  ); fitted_vars[34] = "bdt2_score5";
#binning_str.append( "((bdt2_class==4) || (bdt2_class==5))" + m_sr + "&& (bdt2_score4 >= 0.195) && (bdt2_score4 < 0.233) && (bdt2_score3 >= 0.188) "                 ); fitted_vars[35] = "bdt2_score5";
#binning_str.append( "((bdt2_class==4) || (bdt2_class==5))" + m_sr + "&& (bdt2_score4 >= 0.233) && (bdt2_score3 >= 0.188) "                                          ); fitted_vars[36] = "bdt2_score5";
#
##tau
#binning_str.append( "(bdt2_class==0)" + m_core                                                                                                                      ); fitted_vars[37] = "bdt2_score0";   # tau_m1 (20 bins 0-1)
#binning_str.append( "(bdt2_class==0)" + m_side + "&& (q2_coll < 8) "                                                                                                ); fitted_vars[38] = "bdt2_score0";   # tau_m2_q0
#binning_str.append( "(bdt2_class==0)" + m_side + "&& (q2_coll >= 8)  && (q2_coll < 10) "                                                                            ); fitted_vars[39] = "bdt2_score0";   # tau_m2_q1
#binning_str.append( "(bdt2_class==0)" + m_side + "&& (q2_coll >= 10) "                                                                                              ); fitted_vars[40] = "bdt2_score0";   # tau_m2_q2
#
##tau star
#binning_str.append( "(bdt2_class==1)" + m_core                                                                                                                      ); fitted_vars[41] = "bdt2_score1";   # taustar_m1 (20 bins 0-1)
#binning_str.append( "(bdt2_class==1)" + m_side + "&& (q2_coll < 8) "                                                                                                ); fitted_vars[42] = "bdt2_score1";   # taustar_m2_q0
#binning_str.append( "(bdt2_class==1)" + m_side + "&& (q2_coll >= 8)  && (q2_coll < 10) "                                                                            ); fitted_vars[43] = "bdt2_score1";   # taustar_m2_q1
#binning_str.append( "(bdt2_class==1)" + m_side + "&& (q2_coll >= 10) "                                                                                              ); fitted_vars[44] = "bdt2_score1";   # taustar_m2_q2

###################################################


for b in binning:
 
  # b is a list
  #binning_str.append( f"( {split} > {b[0]} ) && ( {split} < {b[1]} )" + sr_string)  
  #binning_str.append( f"( {split} > {b[0]} ) && ( {split} < {b[1]} )" + sb_string)  
  #binning_str.append( f"( {split} > {b[0]} ) && ( {split} < {b[1]} )" + mass_center)  
  binning_str.append( f"( {split} > {b[0]} ) && ( {split} < {b[1]} )" )  



##overwrite
binning = binning_str

if ((len(fitted_vars) != 0) and (len(fitted_vars) != len(binning))): print("Abort! Bin:var dict doesn't match binning!"); sys.exit()


##########################
# write info into file   #
##########################

with open(f"{toSave_plots}/fitted_vars.json", "w") as f:
  json.dump(fitted_vars,f)

##############################
# Load chain into RDataFrame #
##############################

def getRdf(files, path, debug = None, bph_part = None, isData = None):

  #print(f"I am in getRdf for files {files} and path {path}")

  # prepare the chain
  chain = ROOT.TChain("tree")

  if debug: 

    files_str = f"{path}/{files[0]}/*11.root"
    print(files_str)
    n = chain.Add(files_str)

  else:    

    
    files_str = [f"{path}/{f}/*.root" for f in files]
    print(files_str)

    for f in files_str: n = chain.Add(f)

  rdf = ROOT.RDataFrame("tree", files_str)
  print(f"(Adding {n} files for plotting)")
  #print(files_str)

  return (chain,rdf)

########################################
# Assign selections depending on the   #
# MC signal ID                         #
########################################

class selections:

  def __init__(self, selec):

    self.hb =        selec + mc_selec + " && (gen_sig != 0) && (gen_sig != 1) && (gen_sig != 10) && (gen_sig != 11) & (gen_match_success ==1)&& (gen_same_mother == 1) "
    self.bs =        selec + mc_selec + " && (300 <= gen_sig) && (gen_sig < 400) "
    self.b0 =        selec + mc_selec + " && (200 <= gen_sig) && (gen_sig < 300) "
    self.bplus =     selec + mc_selec + " && (100 <= gen_sig) && (gen_sig < 200) "
    self.dsMu =      selec + mc_selec + " && (gen_sig == 0)"   
    self.dsTau =     selec + mc_selec + " && (gen_sig == 1)"  
    self.dsStarMu =  selec + mc_selec + " && (gen_sig == 10)"  
    self.dsStarTau = selec + mc_selec + " && (gen_sig == 11)" 
    self.bare =      selec + data_selec

#######################################
# Define signal regions and sidebands #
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
 
  print("Signal Region is:", signalRegion)

  return mlow, mhigh, mlow2, mhigh2, mlow3, mhigh3, signalRegion, anti_signalRegion, leftSB, rightSB

#########################################
## INPUT SAMPLES                       ##
#########################################

# Create rdf from tree
print(f"====> Start creating RDataFrames")

#prepare the defaults
#files_sig  = sig_flatNanos 
#files_sig  = [f + "_RS_only_fullBPark" for f in sig_flatNanos]
files_sig  = [sig_hammer_flatNano]
files_hb   = [f + "_fullBPark" for f in hb_flatNanos]
#files_hb   = [f + "_RS_only" for f in hb_flatNanos]

files_data = []
if parts:
  for part in parts:
    files_data += split_by_parts[f"data_bph{part}"]
else:
  files_data = data_flatNanos 

#NEW!!
base_data = files_data.copy() 
files_data    = [f + "_fullBPark" for f in base_data]
#files_data    = [f + "_RS_RANDOM" for f in base_data]
files_data_sf = [f + "WS_fullBPark" for f in base_data]
#files_data_sf = [f + "_WS_RANDOM" for f in base_data]
#files_data_sf = files_data 

#default: we always run on pre-skimmed files
path_sig  = f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/hammer/25/{sig_hammer_flatNano}/"
#path_sig  = f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/{args.sel}/"
path_hb   = f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/{args.sel}/"
path_data = f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/{args.sel}/"

#path_sig  = f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/"
#path_hb   = f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/"
#path_data = f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/"

#NEW!!
#path_data_sf = f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/{args.sel}/"
path_data_sf = path_data 

#update sig
if hammer_central:

  files_sig  = [sig_hammer_flatNano]
  path_sig   = f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/hammer/25/" 


#update sig and data (includes hammer weights and bdt weights anyways)
if pastNN:

  files_sig  = [f"sig_{nn_model2}"]
  files_hb   = [f"hb_{nn_model2}" ]
  if parts:
    #files_data = [f"data_bph{part}_{nn_model2}" for part in parts]
    #NEW!!
    files_data    = [f"data_bph{part}_{nn_model2}" for part in parts]
    #files_data    = [f"data_bph{part}_{nn_model2}" for part in parts]
    files_data_sf = [f"data_bph{part}WS_{nn_model2}" for part in parts]
    #files_data_sf = [f"data_bph{part}_{nn_model2}" for part in parts]
  else:
    files_data = [f"data_{nn_model2}" ]

  path_sig   = f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/score_trees/" 
  path_hb    = f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/score_trees/" 
  path_data  = f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/score_trees/" 
  path_data_sf = f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/score_trees/" 

#update data
#if (bdt and not bdt2):
#
#  if parts:  
#    #files_data = [f"{bdt_model}/data_bph{part}_{bdt_model}/" for part in parts]
#    files_data_sf = [f"{bdt_model}/data_bph{part}_{bdt_model}/" for part in parts]
#  else:
#    files_data = [f"{bdt_model}" ]
#
#  path_data_sf  = f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/bdt_weighted_data/" 

#if (bdt and not bdt2):
#
#  if parts:  
#    #files_data = [f"{pnn_model}/data_bph{part}_{pnn_model}/" for part in parts]
#    files_data_sf = [f"{pnn_model}/data_bph{part}_{pnn_model}/" for part in parts]
#  else:
#    files_data = [f"{pnn_model}" ]
#
#  path_data_sf  = f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/pnn_weighted_data/" 



#update data again (bdt2 only exists with nn!)
if (pastNN and bdt and bdt2):

  files_data = [bdt_data_afternn] 
  path_data  = f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/bdt_weighted_data/" 


if (pastNN and not bdt and bdt2) or (not pastNN and bdt2):

  print("Illegal argument combination bdt {bdt} and bdt2 {bdt2} !")
  sys.exit()


print(f"====> Running on the following files: \n sig: {path_sig} \n hb: {path_hb} \n data: {path_data} \n")


print(f"==> Files for signal:", files_sig)
chainSig,   rdfSig       = getRdf( files_sig , path_sig , debug = debug)

print(f"==> Files for hb:", files_hb)
chainHb,    rdfHb        = getRdf( files_hb  , path_hb  , debug = debug)

print(f"==> Files for data:", files_data)
chainData,  rdfData      = getRdf( files_data, path_data, debug = debug)
print(f"==> Files for data sf:", files_data_sf)
chainDataSf,rdfDataSf    = getRdf( files_data_sf, path_data_sf, debug = debug)

#########################################
## COLOR SCHEME                        ##
#########################################

def getColorAndLabel(var):

  "Colors for simple plot of signgle histograms, default" 

  if   "gen"      in var: color,label = ROOT.kMagenta,    "Gen"
  elif "coll"     in var: color,label = ROOT.kBlack,      "Coll."
  elif "lhcb_alt" in var: color,label = ROOT.kBlue,       "LHCb xyz"
  elif "lhcb"     in var: color,label = ROOT.kViolet,     "LHCb z"
  elif "reco_1"   in var: color,label = ROOT.kGreen,      "Math. 1"
  elif "reco_2"   in var: color,label = ROOT.kOrange,     "Math. 2"
  elif "weighted" in var: color,label = ROOT.kRed,        "Weighted Math."

  else:                   color,label = ROOT.kBlack,      "Reco"

  return (color,label)

def getHbColorAndLabel():
  return (ROOT.kGray + 2, "Hb")


def getColorAndLabelSignalDistinction(key):

  "Adapt colors for multi histogram plot, f.e. mu vs tau"

  labels = []
  colors = []

  if "mutau" in key:    
    labels.append(r"#mu - signals");   labels.append(r"#tau - signals")
    colors.append(ROOT.kAzure);         colors.append(ROOT.kPink)
  
  elif "dsdsstar" in key: 
    labels.append(r"D_{s} - signals"); labels.append(r"D*_{s} - signals")
    colors.append(ROOT.kMagenta - 4); colors.append(ROOT.kGreen + 3)

  elif "allsignals" in key:      
    labels.append(r"D_{s} #mu"); labels.append(r"D_{s} #tau"); labels.append(r"D*_{s} #mu");   labels.append(r"D*_{s} #tau")
    colors.append(ROOT.kAzure);  colors.append(ROOT.kPink);    colors.append(ROOT.kMagenta - 4); colors.append(ROOT.kGreen + 3)
 
  elif "stacked" in key:
    colors = {}
   
    labels.append(r"D_{s} #mu"); labels.append(r"D_{s} #tau"); labels.append(r"D*_{s} #mu");   labels.append(r"D*_{s} #tau"); labels.append(r"H_{b}"); labels.append(r"Data");
    colors = {"dsMu":   ROOT.kBlue - 2,
              "dsTau":  ROOT.kGreen,
              "dsStarMu":   ROOT.kCyan,
              "dsStarTau":  ROOT.kOrange,
              "hb":         ROOT.kRed,
              "bs":         ROOT.kRed - 9,
              "b0":         ROOT.kRed - 6,
              "bplus":      ROOT.kRed - 5,
              "combL":      ROOT.kGray+1,
              "combR":      ROOT.kGray+1,
              "data_sf":    ROOT.kGray+1,
              "data_sf_kk":    ROOT.kGray+1,
              "data_sf_pimu":    ROOT.kGray+1,
              "data_sf_both":    ROOT.kGray+1,
              "data_sf_one":    ROOT.kGray+1,
              "data":       ROOT.kBlack}

  if "hb" in key:
    hbColor,hbLabel = getHbColorAndLabel()
    labels.append(hbLabel)
    colors.append(hbColor)

  return (colors,labels)

#########################################
## CREATE LEGEND                       ##
#########################################

def getLegend(key, x0 = 0.5, y0 = 0.8, x1 = 0.9, y1 = 0.9, nColumns = 1):

  "Default setting is x0,y0,x1,y1 as given with 1 column"

  if ('all' in key or 'method' in key):
    # 4 signals and no gini, stretch legend
    x0 = 0.3
    y0 = 0.75
    

  legend = ROOT.TLegend(x0,y0,x1,y1)
  legend.SetTextSize(0.04)
  legend.SetBorderSize(0)
  legend.SetFillStyle(0)
  legend.SetNColumns(nColumns) 
 
  return legend

#########################################
## GET YMAX FOR PLOTTING               ##
#########################################

def getYMax(histos, norm = True):
 
  if not isinstance(histos, list): histos = [histos]

  maxis = []
  for hist in histos:
    if norm: 
      try: hist.Scale(1/hist.Integral())
      except: pass 
    maxis.append(hist.GetMaximum())
 
  return max(maxis)

#########################################
## TOOLS FOR WEIGHTED RECO METHOD      ##
#########################################


def getReco1Scale(name, selection, start, stop, chain = chainSig):

  ntot   = chain.GetEntries(selection + f"&&      ({name}_reco_1 > {start}) && ({name}_reco_1 < {stop}) && (gen_{name} > {start}) && (gen_{name} < {stop}) && ({name}_reco_1 == {name}_reco_1)")
  nReco1 = chain.GetEntries(selection + f"&& ({name}_reco_1 > {start}) && ({name}_reco_1 < {stop}) && (gen_{name} > {start}) && (gen_{name} < {stop}) && (abs({name}_reco_1 - gen_{name}) < abs({name}_reco_2 - gen_{name})) && ({name}_reco_1 == {name}_reco_1)")
    
  return nReco1 / ntot 

def getWeightedReco(histos, name, selection, norm = True):

  #get bin edges
  nBins = histos[name + "_reco_1"].GetNbinsX()
  start = histos[name + "_reco_1"].GetXaxis().GetBinLowEdge(1) #first bin ( 0 is underflow!)
  stop  = histos[name + "_reco_1"].GetXaxis().GetBinUpEdge(nBins) #last bin ( 0 is underflow!)
  #get reco scale
  reco1Scale = getReco1Scale(name, selection, start, stop)

  #clone recos
  reco1Copy = histos[name + "_reco_1"].Clone()
  reco2Copy = histos[name + "_reco_2"].Clone()

  #normalize
  if norm: 
    reco1Copy.Scale(1/histos[name + "_reco_1"].Integral())
    reco2Copy.Scale(1/histos[name + "_reco_2"].Integral())

    reco1Copy.GetYaxis().SetTitle("a.u.")

  #scale and add them
  reco1Copy.Scale(reco1Scale) 
  reco2Copy.Scale(1 - reco1Scale) 
  reco1Copy.Add(reco2Copy)
    
  return reco1Copy 

#########################################
## GINI COEFFICIENT                    ## 
#########################################

def getGini(histos,key):

  if "mutau" in key: label    = r"Gini #mu vs. #tau"
  if "dsdsstar" in key: label = r"Gini D_{s} vs. D*_{s}" 
  if "sighb" in key:  label   = r"Gini Sig. vs. Hb"
  areaTot, area1, area2 = 0,0,0

  for i in range(histos[0].GetNbinsX()):
   
    entry1 = histos[0].GetBinContent(i+1)
    entry2 = histos[1].GetBinContent(i+1)
    areaTot += entry1 + entry2
 
    if (entry1 >= entry2):
      area1 += entry1 - entry2 
    else:
      area2 += entry2 - entry1 

  giniCoeff = round((area1 + area2) / areaTot,2)

  giniText = ROOT.TPaveText(0.2, 0.8, 0.5, 0.9, 'nbNDC')
  giniText.AddText(f'{label} = {giniCoeff}')
  giniText.SetTextFont(42)
  giniText.SetTextSize(0.04)
  giniText.SetFillColor(0)
  giniText.SetFillStyle(0)
  giniText.SetBorderSize(0)

  return giniText
#########################################
## Lambda functions for hammer weight  ##
#########################################

ROOT.gROOT.ProcessLine(r'''float get_hammer_weight(float central, int sig){

  float average_w;
  float w = central;

  double dsStarTau_w = 3.304854088595039;
  double dsStarMu_w  = 3.198165968764498;

  if (sig == 0){ 
    w = 1.0;
    average_w = 1.0; 
  }
  else if (sig == 1){ 
    w = 1.0;
    average_w = 1.0; 
  }
  else if (sig == 10){ 
    average_w = dsStarMu_w;
  }
  else if (sig == 11){ 
    average_w = dsStarTau_w;
  }

  return w / average_w;

  }''')


###########################################
# Prepare signflip fit                    #
###########################################

def prepareSignFlip (hb, hb_scale, signals):

  #scale hb to other MC
  hb.Scale(hb_scale)

  #add all signals and hb together
  hRest    = hb 
  for sig in signals:
    hRest.Add( sig ) 

  return hRest
 
def addSystematics(hist_dict, var, selec_DsTau, selec_DsMu, selec_DsStarTau, selec_DsStarMu ):

   # if there are systematics, include them in the scaling
   for s in sys_scalar:
     for direc in ["Up", "Down"]:
       hist_dict["dsTau_"     + s + direc] = selec_DsTau    [var + "_" + s + direc]
       hist_dict["dsMu_"      + s + direc] = selec_DsMu     [var + "_" + s + direc]

   for s in sys_vector:
     for direc in ["Up", "Down"]:
       hist_dict["dsStarTau_" + s + direc] = selec_DsStarTau[var + "_" + s + direc]
       hist_dict["dsStarMu_"  + s + direc] = selec_DsStarMu [var + "_" + s + direc]

   return hist_dict


#########################################
## CREATE DEFAULT HISTOS               ##
#########################################

def createHistos(selection, rdf, data = False , variables = None, ff_central = False, ff_sys = False, lt_central = False, lt_sys = False, kin_central = False, kin_sys = False, pu_central = False, pu_sys = False, mc = None, sf_weights = None, sf_weights2 = None, region = None, massfit = False, comb = None):

  "Creates histograms of all histograms in <models> (prepared in histModels.py) with the <selection>"
  "If <variables> are given, only these variables from <models> are created" #f.e. for the phiPi mass or DsMu with different selection

  print(" ====> ff_sys: "        , ff_sys   )
  print(" ====> selection is: "  , selection)

  histos = {}

  if pastNN:           models.update(pastNN_models)
  if massfit == False: models.update(modelsSR)

  # define the final weight string

  total_w_str = ""

  if (mc and not ff_central):
    total_w_str = "trigger_sf"
    #total_w_str = "trigger_sf_mu7"
  
  if (mc and ff_central):

    central_av = averages[ "central_w_" + mc]
    total_w_str = f"trigger_sf * central_w / {central_av}"
    #total_w_str = f"trigger_sf_mu7 * central_w / {central_av}"
    #total_w_str = f"central_w / {central_av}"
 
  if (sf_weights and not sf_weights2):
    total_w_str = "sf_weights"

  if (sf_weights and sf_weights2):
    total_w_str = "sf_weights * sf_weights2"

  if (mc and lt_central):
  
    # Bs lifetime is only applied to signals and bs in hb! 
    if total_w_str != "": total_w_str += " * ((is_bs == 1) ? w_bs_tau : 1.0)" 
    else                : total_w_str += "   ((is_bs == 1) ? w_bs_tau : 1.0)"

  if (mc and kin_central):

    # Bs kinematics are only applied to signals and bs in hb! 
    if total_w_str != "": total_w_str += " * ((is_bs == 1) ? w_bs_kin : 1.0)"
    else                : total_w_str += "   ((is_bs == 1) ? w_bs_kin : 1.0)" 

  if (mc and pu_central):

    #pileup is applied to all MC
    if total_w_str != "": total_w_str += " * w_pu"
    else                : total_w_str += "   w_pu"

  if mc:
    total_w_str += " * (dalitz_w)"

  if mc and "hb" in mc:
    total_w_str += " * (hb_weight)"


  print(f" ====> Total applied weight is: {total_w_str}" )
  print(f" ====> ff_sys: "        , ff_sys   )
  print(f" ====> selection is: "  , selection)

  ################################################################
  # Filter rdf and modify rdf once and for all for all variables #
  ################################################################

  # Shift mass peak of MC by half permill --> weights that change along x
  # This is not a per-event weight! Just a change along x, only applied for the mass itself

  #bool                      #true for MC                            #true for data
  mass_shifted         = f"(run==1) * 0.9995 * phiPi_m         + (run!=1) * phiPi_m"
  mass_shifted_smeared = f"(run==1) * 0.9995 * smear * phiPi_m + (run!=1) * phiPi_m"
  #mass_expr    = f"(run==1) * 0.9995 * phiPi_m + (run!=1) * phiPi_m"


  ##dxy_err_expr = f"(run==1) * 1.00 * dxy_mu_err_pv + (run!=1) * dxy_mu_err_pv"
  ##dxy_sig_expr = f" dxy_mu_pv / dxy_mu_err_pv_corr "


  rdf_filt = rdf\
             .Define("m_shifted",mass_shifted)\
             .Filter(selection)\
             .Define("smear","gRandom->Gaus(1.0, 0.001)")\
             .Define("m_corr"   ,mass_shifted_smeared)

  if mc:
    rdf_filt = rdf_filt.Define("is_bs","((gen_sig >= 300 && gen_sig < 400) || ((gen_sig == 0) || (gen_sig == 1) || (gen_sig == 10) || (gen_sig ==11))) ")

  for var,model in models.items(): 

      ################################
      # Special binnings             #
      ################################

      #if ("score1" in var or var == "phiPi_m" or "q2_coll" in var or var == "ds_perp") and (split == "score2" ) and region != None:
      #  
      #  #adapt the binning
      #  print(f"======> Adapt binning for {var} and region {region}")
  
      #  model = special_models_score2[var + f"_bin{region}" ]  

      #if bdt_binning == True:
      #   model = special_models_bdt[var + f"_bin{region}" ] 
      #   print(f"======> Adapt binning for {var} and region {region}")

      ##############################################
      # Fill only variables, if explicitly given!  #
      ##############################################

      if variables:
        if var not in variables: 
          print(f"Skip plotting variable {var}");     
          continue 


      ##############################################
      # Start filling                              #
      ##############################################

      print("Filling variable ", var)

      # CHANGED
      #if   var == "phiPi_m"      : tofill = "m_corr"
      #else: tofill = var
      tofill = var

 
      if (total_w_str == "" or data == True):
        print("filling without weights")
        histos[var] = rdf_filt\
                      .Histo1D(model[0], tofill) 

      else:
        print("filling with weights")
        histos[var] = rdf_filt\
                      .Define("total_w", total_w_str)\
                      .Histo1D(model[0], tofill, "total_w")
 

      # NO SYSYTEMATICS NEEDED HERE, just fix the proportions

  return histos


def runAndStyle(*hist_dicts):

  # run all booked histos together (one event loop per RDataFrame, concurrently), then style them
  ROOT.RDF.RunGraphs([h for d in hist_dicts for h in d.values()])

  for histos in hist_dicts:
    for var in histos.keys():
      histos[var].GetXaxis().SetTitle(models[var][1])
      histos[var].SetMaximum(1.2 * histos[var].GetBinContent(histos[var].GetMaximumBin()))
      
      #get default colors 
      color,_ = getColorAndLabel(var)
      histos[var].SetLineColor(color)
      histos[var].SetLineWidth(2)


def createBinnedPlots(splitter, regions, discriminator, controlPlotsHighMass = None, controlPlotsLeftSideband = None, controlPlotsRightSideband = None, controlPlotsComplete = None, controlPlotsCustom = None  ):
  

  # splitter is the varible you want to use to define regions. F.e. q^2
  # regions is a list of intervals in the splitter variable, f.e. [[0,4],[4,8],[8,12]]
  # we will plot variables defined in models


  # this dictionary will hold a list of datacard paths (corresponding to the different regions) for every variable
  # since we define the regions in the variable {splitter} itself, we dont include the splitter variable to plot
  #cards       = {var: [] for var in models.keys() if ((var != splitter)  and (var != "phiPi_m"))}
  cards       = {var: [] for var in models.keys()}
  #cards_blind = {var: [] for var in models.keys() if ((var != splitter)  and (var != "phiPi_m"))}
  cards_blind = {var: [] for var in models.keys()}



  ################################
  # Define important selections  #
  ################################

  high_mass         = f" && (dsMu_m > {bsMass_})"
  low_mass          = f" && (dsMu_m < {bsMass_})"
  wrong_sign        = f" && (((k1_charge*k2_charge > 0) || (mu_charge*pi_charge > 0)))"
  right_sign        = f" && (((k1_charge*k2_charge < 0) && (mu_charge*pi_charge < 0)))"
  kk_wrong          = f" && (k1_charge*k2_charge > 0) && (mu_charge*pi_charge < 0)"
  pimu_wrong        = f" && (mu_charge*pi_charge > 0) && (k1_charge*k2_charge < 0)"
  both_wrong        = f" && (mu_charge*pi_charge > 0) && (k1_charge*k2_charge > 0)"
  kk_wrong_incl     = f" && (k1_charge*k2_charge > 0)" #inclusive



  
  right_sign += f"&& (({k2_pi_charge} > 0) * (kPiPi_m_k2_wrong < {d_plus_min}) + ({k1_pi_charge} > 0) * (kPiPi_m_k1_wrong < {d_plus_min})) "
  right_sign += f"&& (({k2_pi_charge} > 0) * ({lambda_k2_wrong} > {lambda_window}) + ({k1_pi_charge} > 0) * ({lambda_k1_wrong} > {lambda_window})) "
  right_sign += f"&& (({k2_pi_charge} > 0) * ({lambda_k2_double_wrong} > {lambda_window_double}) + ({k1_pi_charge} > 0) * ({lambda_k1_double_wrong} > {lambda_window_double})) "
 

  pimu_wrong += f"&& (({k2_pi_charge} > 0) * (kPiPi_m_k2_wrong < {d_plus_min}) + ({k1_pi_charge} > 0) * (kPiPi_m_k1_wrong < {d_plus_min})) "
  pimu_wrong += f"&& (({k2_pi_charge} > 0) * ({lambda_k2_wrong} > {lambda_window}) + ({k1_pi_charge} > 0) * ({lambda_k1_wrong} > {lambda_window})) "
  pimu_wrong += f"&& (({k2_pi_charge} > 0) * ({lambda_k2_double_wrong} > {lambda_window_double}) + ({k1_pi_charge} > 0) * ({lambda_k1_double_wrong} > {lambda_window_double})) "



  ################################################
  # Extract sigma from fit to MC DsMu signal to  #
  # define signal region.                        #
  ################################################

  # define signal region and sidebands :)
  mlow,   mhigh,   mlow2,   mhigh2,   mlow3,   mhigh3,   signalRegion,   anti_signalRegion,   leftSB,   rightSB   = getRegions(sigma)

  m0 = models["phiPi_m"][0].fXLow
  m1 = models["phiPi_m"][0].fXUp

  ################################
  # Fit the Ds mass for signflip #
  ################################


  # We fit the Ds mass on the most general region (just apply the baseline selection) 
  # and get form it the ratio of yields.
  # Later, if we continue with the binning loop, we can just apply this ratio, the selection
  # is automatically applied since the to-be-plotted histograms already care the selection  in its belly

  selection_massfit = baseline + right_sign + low_mass
  selec_massfit     = selections(selection_massfit)

  ## Signal and Hb (Hammer variations are never needed for the massfit)
  print("#########\n DsMu \n#########")
  selec_M_DsMu            = createHistos(selec_massfit.dsMu      + hammer_str +score_cut,    rdfSig       ,variables = ["phiPi_m"] , ff_central = hammer_central, mc = "dsmu"       , lt_central = bs_tau_central, kin_central = bs_kin_central, pu_central = pileup_central)

  print("#########\n DsMu \n#########")
  selec_M_DsMu_woHammer   = createHistos(selec_massfit.dsMu      + hammer_str +score_cut,    rdfSig       ,variables = ["phiPi_m"] ,                              mc = "dsmu"       , lt_central = bs_tau_central, kin_central = bs_kin_central, pu_central = pileup_central)

  print("#########\n DsTau \n#########")
  selec_M_DsTau           = createHistos(selec_massfit.dsTau     + hammer_str +score_cut,    rdfSig       ,variables = ["phiPi_m"] , ff_central = hammer_central, mc = "dstau"      , lt_central = bs_tau_central, kin_central = bs_kin_central, pu_central = pileup_central)

  print("#########\n DsStarMu \n#########")
  selec_M_DsStarMu        = createHistos(selec_massfit.dsStarMu  + hammer_str +score_cut,    rdfSig       ,variables = ["phiPi_m"] , ff_central = hammer_central, mc = "dsstarmu"   , lt_central = bs_tau_central, kin_central = bs_kin_central, pu_central = pileup_central)

  print("#########\n DsStarTau \n#########")
  selec_M_DsStarTau       = createHistos(selec_massfit.dsStarTau + hammer_str +score_cut,    rdfSig       ,variables = ["phiPi_m"] , ff_central = hammer_central, mc = "dsstartau"  , lt_central = bs_tau_central, kin_central = bs_kin_central, pu_central = pileup_central)



  print("#########\n Hb \n#########")
  selec_M_Hb              = createHistos(selec_massfit.hb        +score_cut,    rdfHb        ,variables = ["phiPi_m"] ,                              mc = "hb"         , lt_central = bs_tau_central, kin_central = bs_kin_central, pu_central = pileup_central)
  print("#########\n Mu in Hb \n#########")
  selec_M_Mu_in_Hb        = createHistos(selec_massfit.dsMu      +score_cut,    rdfHb        ,variables = ["phiPi_m"] ,                              mc = "dsmu_in_hb" , lt_central = bs_tau_central, kin_central = bs_kin_central, pu_central = pileup_central)
  print("#########\n Data \n#########")
  selec_M_Data            = createHistos(selec_massfit.bare      +score_cut,    rdfData      ,variables = ["phiPi_m"] , data = True                                    )

  #no BDT2 correction here since we do this plot before the nn cut :D

  #fill this using event weights
  print("#########\n Comb (PiMu) \n#########\n")
  selec_M_Data_sf_pimu = createHistos(  baseline + data_selec + pimu_wrong +score_cut + low_mass,    rdfDataSf    , variables= ["phiPi_m"], sf_weights = bdt, sf_weights2 = bdt2, comb = "applyWeight" ) 

  runAndStyle(selec_M_DsMu, selec_M_DsMu_woHammer, selec_M_DsTau, selec_M_DsStarMu, selec_M_DsStarTau, selec_M_Hb, selec_M_Mu_in_Hb, selec_M_Data, selec_M_Data_sf_pimu)

  selec_M_DsTau_blind     = { key: selec_M_DsTau[key].Clone()      for key in selec_M_DsTau.keys()     }
  selec_M_DsStarTau_blind = { key: selec_M_DsStarTau[key].Clone()  for key in selec_M_DsStarTau.keys() }


  #selec_M_DsTau["phiPi_m"].Scale(0.3)
  #selec_M_DsStarTau["phiPi_m"].Scale(0.3)

  #since the dsmu signal in Hb is not hammered, we calc. the scale for unhammered dsmu and hb. The effects should cancel! 
  hb_ratio_massfit = selec_M_Hb["phiPi_m"].Integral() / selec_M_Mu_in_Hb["phiPi_m"].Integral()
  #hb_scale_massfit = selec_M_DsMu["phiPi_m"].Integral() * hb_ratio_massfit / selec_M_Hb["phiPi_m"].Integral() 
  hb_scale_massfit = selec_M_DsMu_woHammer["phiPi_m"].Integral() * hb_ratio_massfit / selec_M_Hb["phiPi_m"].Integral() 
   
 
  for key in selec_M_DsTau_blind.keys()    : selec_M_DsTau_blind[key]    .Scale(blind_scalar)    
  for key in selec_M_DsStarTau_blind.keys(): selec_M_DsStarTau_blind[key].Scale(blind_vector)    




  pimu_prefit = selec_M_Data_sf_pimu["phiPi_m"].Clone().Integral() 


  # get the signflip scale by fitting the ds mass peak of sf data against hb + signal (called hRest)

  hRest_blind = prepareSignFlip(  selec_M_Hb              ["phiPi_m"].Clone()  , hb_scale_massfit,
                                 [selec_M_DsMu            ["phiPi_m"].Clone()  , 
                                  selec_M_DsStarMu        ["phiPi_m"].Clone()  , 
                                  selec_M_DsTau_blind     ["phiPi_m"].Clone()  , 
                                  selec_M_DsStarTau_blind ["phiPi_m"].Clone()] ) 

  rest_prefit_blind = hRest_blind                    .Clone().Integral() 


  pimu_postfit_blind, rest_postfit_blind, abc = getSignflipRatio(selec_M_Data_sf_pimu["phiPi_m"].Clone(), hRest_blind      ,selec_M_Data["phiPi_m"].Clone(), mlow, mhigh, mlow2, mhigh2, mlow3, mhigh3, "phiPi_m", m0, m1)


  hRest       = prepareSignFlip(  selec_M_Hb              ["phiPi_m"].Clone()  , hb_scale_massfit,
                                  [selec_M_DsMu            ["phiPi_m"].Clone()  , 
                                   selec_M_DsStarMu        ["phiPi_m"].Clone()  , 
                                   selec_M_DsTau           ["phiPi_m"].Clone()  , 
                                   selec_M_DsStarTau       ["phiPi_m"].Clone()] ) 

  rest_prefit = hRest                          .Clone().Integral() 

  pimu_postfit, rest_postfit, abc = getSignflipRatio(selec_M_Data_sf_pimu["phiPi_m"].Clone(), hRest      ,selec_M_Data["phiPi_m"].Clone(), mlow, mhigh, mlow2, mhigh2, mlow3, mhigh3, "phiPi_m", m0, m1)

  # now get the yiel ratios (postfit/prefit) 
  global scale_bkg,        scale_pimu,       scale_n
  global scale_bkg_blind,  scale_pimu_blind, scale_n_blind
  

  scale_pimu       = pimu_postfit       / pimu_prefit 
  scale_pimu_blind = pimu_postfit_blind / pimu_prefit 

  scale_rest       = rest_postfit       / rest_prefit 
  scale_rest_blind = rest_postfit_blind / rest_prefit_blind 


  # adapt selections for special regions

  if controlPlotsComplete:
    #just extend to the complete mass range to see the sidebands
    signalRegion = ""

  if controlPlotsCustom:
    #just extend with a custom selection 
    splitter     = "score5"
    regions      = [[0.1,0.99]] #[[0,bsMass_],[bsMass_, 8]]
    low_mass     = "" # remove since we are now in the high mass region
    signalRegion = "" # remove to keep as much background as possible 
    discriminator = ""


  if controlPlotsHighMass:
    # if we want to do control plots, we want to plot in the high mass region 
    # the splitter must be dsMu mass and the regions is [bs mass, 8]      
    splitter     = "dsMu_m"
    regions      = [[bsMass_,8]] #[[0,bsMass_],[bsMass_, 8]]
    low_mass     = "" # remove since we are now in the high mass region
    signalRegion = "" # remove to keep as much background as possible 
    discriminator = ""
 
  if controlPlotsRightSideband:
    # if we want to do control plots, we want to plot in the sideband region 
    # the splitter must be phiPi mass and the regions leftSB and rightSB      
    #splitter     = "phiPi_m"
    splitter     = "m_shifted"
    #regions      = [[mhigh2,mhigh3]]
    regions      = [[2.02,10.0]]
    print("Doing control plots, change regions to:", regions)
    signalRegion = "" # remove since we are now in the sidebands 
    #low_mass     = "" # remove to keep as much background as possible  
    #discriminator = ""

  if controlPlotsLeftSideband:
    # if we want to do control plots, we want to plot in the sideband region 
    # the splitter must be phiPi mass and the regions leftSB and rightSB      
    splitter     = "phiPi_m"
    #splitter     = "m_shifted"
    #regions      = [[ml3,mlow2]]
    regions      = [[0.0,1.92]]
    print("Doing control plots, change regions to:", regions)
    signalRegion = "" # remove since we are now in the sidebands 
    #low_mass     = "" # remove to keep as much background as possible  
    #discriminator = "(abs(cosPiK1) > 0.9)"


  ##############################
  # Start looping over regions #
  ##############################

  for i,region in enumerate(regions):


    with open( toSave_plots + f"/info.txt", "a") as f:
      f.write( f"====> ch{i} belongs to region: {region} \n")
  
    

    # now we restrict to the splitter region we want to plot

    if isinstance(region, list): 
      #if region is of type list, i.e. [0,2], define selection as:
      baseline_region   = baseline + f" && ({splitter} > {region[0]}) && ({splitter} < {region[1]})" 
    else:
      #else it is a string, (used for 3D), f.e. region = "(q2_coll < 6) && (class == 0)"
      baseline_region   = baseline + f" && {region}" 
    

    #low_mass = ""
    # Define selections which hold all important selections next to baseline  
    selection        = baseline_region + right_sign + low_mass #for all other variables
    selection        += discriminator  
    data_selection   = baseline_region + data_selec + discriminator + pimu_wrong      + low_mass 

    ########################################
    # write normalization info into file   #
    ########################################

    norm_params = {
    "scale_pimu"            : scale_pimu,
    "scale_pimu_blind"      : scale_pimu_blind,
    "scale_rest"            : scale_rest,
    "scale_rest_blind"      : scale_rest_blind,
    "hb_ratio_massfit": hb_ratio_massfit,
    "hb_scale_massfit": hb_scale_massfit,
    #"trigger"         : trigger,
    }


    with open(f"{toSave_plots}/normalization_parameters.json", "w") as f:
      json.dump(norm_params,f)


    ###############################
    # Histograms in signal region #
    # NEW: submit to the queue    #
    ###############################

    #write a .sh file which can be submitted to the queue

    #top of the sh file
    core  = f"#!/bin/bash \n"
    core += f"eval \"$(conda shell.bash hook)\" \n"
    #core += f"conda activate /work/pahwagne/environments/skim_env \n"
    core += f"conda activate /work/pahwagne/environments/tf \n"

    #python command line
    python_command =  f"python plot_single_channel_and_bin.py" 
    #python_command += f" --nn=\"{args.nn}\" --hammer=\"{args.hammer}\" --hammer_sys=\"{args.hammer_sys}\" --trigger=\"{args.trigger}\" --bdt=\"{args.bdt}\" --bdt2=\"{args.bdt2}\" "
    python_command += f" --nn=\"{args.nn}\" --hammer=\"{args.hammer}\" --hammer_sys=\"{args.hammer_sys}\" --bs_tau=\"{args.bs_tau}\" --bs_tau_sys=\"{args.bs_tau_sys}\" --bs_kin=\"{args.bs_kin}\" --bs_kin_sys=\"{args.bs_kin_sys}\" --pileup=\"{args.pileup}\" --pileup_sys=\"{args.pileup_sys}\" --bdt=\"{args.bdt}\" --bdt2=\"{args.bdt2}\" "
    python_command += f" --comb_ens=\"{args.comb_ens}\" "
    python_command += f" --bin={i} --region=\"{region}\" --toSave_plots=\"{toSave_plots}\" --selection=\"{selection}\" --data_selection=\"{data_selection}\" --split={split} "
    #python_command += f" --tau={tau} --n0_exp={n0_exp} "
    #python_command += " --scale_pimu={scale_pimu} --scale_rest={scale_rest} --hb_ratio_massfit={hb_ratio_massfit} "

    if parts: python_command += f" --parts={args.parts} "
    if args.model: python_command += f" --model={args.model} "
    #optinal arguments
    if args.debug:   python_command += f" --debug"
  

    #submitter command line
    #sh_command = f"sbatch -p short -o {toSave_plots}/log/log{i}.log -e {toSave_plots}/err/err{i}.err"
    #sh_command = f"sbatch -p short --cpus-per-task=4 --mem-per-cpu=4000M --time=60 "
    #sh_command = f"sbatch -p standard --cpus-per-task=8 --mem-per-cpu=4000M --time=120 "
    sh_command = f"sbatch -p short --cpus-per-task=8 --mem-per-cpu=4000M --time=60 "

    with open( toSave_plots + f"/submitter_DsMu_ch{i}.sh"         , "w") as f:
      f.write(core)
      f.write(f" {python_command} --channel=DsMu ")
    os.system("chmod +x " + toSave_plots + f"/submitter_DsMu_ch{i}.sh" )
    os.system(sh_command + f"-o {toSave_plots}/log/log_DsMu{i}.log -e {toSave_plots}/err/err_DsMu{i}.err " + toSave_plots + f"/submitter_DsMu_ch{i}.sh"    )  
    #print(sh_command + f"-o {toSave_plots}/log/log_DsMu{i}.log -e {toSave_plots}/err/err_DsMu{i}.err " + toSave_plots + f"/submitter_DsMu_ch{i}.sh"    )  
    #print    ( toSave_plots + f"/submitter_DsMu_ch{i}.sh"    )  
    #os.system( toSave_plots + f"/submitter_DsMu_ch{i}.sh"    )  


    with open( toSave_plots + f"/submitter_DsMu_woHammer_ch{i}.sh", "w") as f:
      f.write(core)
      f.write(f" {python_command} --channel=DsMu_woHammer")
    os.system(sh_command + f" -o {toSave_plots}/log/log_DsMu_woHammer{i}.log -e {toSave_plots}/err/err_DsMu_woHammer{i}.err " + toSave_plots + f"/submitter_DsMu_woHammer_ch{i}.sh"    )  


    with open( toSave_plots + f"/submitter_DsTau_ch{i}.sh"        , "w") as f:
      f.write(core)
      f.write(f" {python_command} --channel=DsTau  ")
    os.system(sh_command + f"-o {toSave_plots}/log/log_DsTau{i}.log -e {toSave_plots}/err/err_DsTau{i}.err " + toSave_plots + f"/submitter_DsTau_ch{i}.sh"    )  


    with open( toSave_plots + f"/submitter_DsStarMu_ch{i}.sh"     , "w") as f:
      f.write(core)
      f.write(f" {python_command} --channel=DsStarMu  ")
    os.system(sh_command + f"-o {toSave_plots}/log/log_DsStarMu{i}.log -e {toSave_plots}/err/err_DsStarMu{i}.err " + toSave_plots + f"/submitter_DsStarMu_ch{i}.sh"    )  


    with open( toSave_plots + f"/submitter_DsStarTau_ch{i}.sh"    , "w") as f:
      f.write(core)
      f.write(f" {python_command} --channel=DsStarTau  ")
    os.system(sh_command + f"-o {toSave_plots}/log/log_DsStarTau{i}.log -e {toSave_plots}/err/err_DsStarTau{i}.err " + toSave_plots + f"/submitter_DsStarTau_ch{i}.sh"    )  


    with open( toSave_plots + f"/submitter_Hb_ch{i}.sh"           , "w") as f:
      f.write(core)
      f.write(f" {python_command} --channel=Hb")
    os.system(sh_command + f"-o {toSave_plots}/log/log_Hb{i}.log -e {toSave_plots}/err/err_Hb{i}.err " + toSave_plots + f"/submitter_Hb_ch{i}.sh"    )  

    with open( toSave_plots + f"/submitter_Hb_327_ch{i}.sh"           , "w") as f:
      f.write(core)
      f.write(f" {python_command} --channel=Hb_327")
    os.system(sh_command + f"-o {toSave_plots}/log/log_Hb_327{i}.log -e {toSave_plots}/err/err_Hb_327_{i}.err " + toSave_plots + f"/submitter_Hb_327_ch{i}.sh"    )  

    with open( toSave_plots + f"/submitter_Hb_337_ch{i}.sh"           , "w") as f:
      f.write(core)
      f.write(f" {python_command} --channel=Hb_337")
    os.system(sh_command + f"-o {toSave_plots}/log/log_Hb_337{i}.log -e {toSave_plots}/err/err_Hb_337_{i}_.err " + toSave_plots + f"/submitter_Hb_337_ch{i}.sh"    )  

    with open( toSave_plots + f"/submitter_Hb_200_ch{i}.sh"           , "w") as f:
      f.write(core)
      f.write(f" {python_command} --channel=Hb_200")
    os.system(sh_command + f"-o {toSave_plots}/log/log_Hb_200{i}.log -e {toSave_plots}/err/err_Hb_200_{i}.err " + toSave_plots + f"/submitter_Hb_200_ch{i}.sh"    )  

    with open( toSave_plots + f"/submitter_Hb_210_ch{i}.sh"           , "w") as f:
      f.write(core)
      f.write(f" {python_command} --channel=Hb_210")
    os.system(sh_command + f"-o {toSave_plots}/log/log_Hb_210{i}.log -e {toSave_plots}/err/err_Hb_210_{i}.err " + toSave_plots + f"/submitter_Hb_210_ch{i}.sh"    )  

    with open( toSave_plots + f"/submitter_Hb_213_ch{i}.sh"           , "w") as f:
      f.write(core)
      f.write(f" {python_command} --channel=Hb_213")
    os.system(sh_command + f"-o {toSave_plots}/log/log_Hb_213{i}.log -e {toSave_plots}/err/err_Hb_213_{i}.err " + toSave_plots + f"/submitter_Hb_213_ch{i}.sh"    )  

    with open( toSave_plots + f"/submitter_Hb_anything_else_ch{i}.sh"           , "w") as f:
      f.write(core)
      f.write(f" {python_command} --channel=Hb_anything_else")
    os.system(sh_command + f"-o {toSave_plots}/log/log_Hb_anything_else{i}.log -e {toSave_plots}/err/err_Hb_anything_else_{i}.err " + toSave_plots + f"/submitter_Hb_anything_else_ch{i}.sh"    )  

    #with open( toSave_plots + f"/submitter_Hb_same_mother_ch{i}.sh"           , "w") as f:
    #  f.write(core)
    #  f.write(f" {python_command} --channel=Hb_same_mother")
    #os.system(sh_command + f"-o {toSave_plots}/log/log_Hb_same_mother{i}.log -e {toSave_plots}/err/err_Hb_same_mother_{i}.err " + toSave_plots + f"/submitter_Hb_same_mother_ch{i}.sh"    )  






    #with open( toSave_plots + f"/submitter_Hb_fd_ch{i}.sh"           , "w") as f:
    #  f.write(core)
    #  f.write(f" {python_command} --channel=Hb_fd")
    #os.system(sh_command + f"-o {toSave_plots}/log/log_Hb_fd{i}.log -e {toSave_plots}/err/err_Hb_fd{i}.err " + toSave_plots + f"/submitter_Hb_fd_ch{i}.sh"    )  

    #with open( toSave_plots + f"/submitter_Hb_dc_ch{i}.sh"           , "w") as f:
    #  f.write(core)
    #  f.write(f" {python_command} --channel=Hb_dc")
    #os.system(sh_command + f"-o {toSave_plots}/log/log_Hb_dc{i}.log -e {toSave_plots}/err/err_Hb_dc{i}.err " + toSave_plots + f"/submitter_Hb_dc_ch{i}.sh"    )  



    #with open( toSave_plots + f"/submitter_Hb_others_ch{i}.sh"           , "w") as f:
    #  f.write(core)
    #  f.write(f" {python_command} --channel=Hb_others")
    #os.system(sh_command + f"-o {toSave_plots}/log/log_Hb_others{i}.log -e {toSave_plots}/err/err_Hb_others{i}.err " + toSave_plots + f"/submitter_Hb_others_ch{i}.sh"    )  



    #with open( toSave_plots + f"/submitter_Hb_bs_ch{i}.sh"           , "w") as f:
    #  f.write(core)
    #  f.write(f" {python_command} --channel=Hb_bs")
    #os.system(sh_command + f"-o {toSave_plots}/log/log_Hb_bs{i}.log -e {toSave_plots}/err/err_Hb_bs{i}.err " + toSave_plots + f"/submitter_Hb_bs_ch{i}.sh"    )  

    #with open( toSave_plots + f"/submitter_Hb_bs_fd_ch{i}.sh"           , "w") as f:
    #  f.write(core)
    #  f.write(f" {python_command} --channel=Hb_bs_fd")
    #os.system(sh_command + f"-o {toSave_plots}/log/log_Hb_bs_fd{i}.log -e {toSave_plots}/err/err_Hb_bs_fd{i}.err " + toSave_plots + f"/submitter_Hb_bs_fd_ch{i}.sh"    )  

    #with open( toSave_plots + f"/submitter_Hb_bs_dc_ch{i}.sh"           , "w") as f:
    #  f.write(core)
    #  f.write(f" {python_command} --channel=Hb_bs_dc")
    #os.system(sh_command + f"-o {toSave_plots}/log/log_Hb_bs_dc{i}.log -e {toSave_plots}/err/err_Hb_bs_dc{i}.err " + toSave_plots + f"/submitter_Hb_bs_dc_ch{i}.sh"    )  



    #with open( toSave_plots + f"/submitter_Hb_bpm_ch{i}.sh"           , "w") as f:
    #  f.write(core)
    #  f.write(f" {python_command} --channel=Hb_bpm")
    #os.system(sh_command + f"-o {toSave_plots}/log/log_Hb_bpm{i}.log -e {toSave_plots}/err/err_Hb_bpm{i}.err " + toSave_plots + f"/submitter_Hb_bpm_ch{i}.sh"    )  

    #with open( toSave_plots + f"/submitter_Hb_bpm_fd_ch{i}.sh"           , "w") as f:
    #  f.write(core)
    #  f.write(f" {python_command} --channel=Hb_bpm_fd")
    #os.system(sh_command + f"-o {toSave_plots}/log/log_Hb_bpm_fd{i}.log -e {toSave_plots}/err/err_Hb_bpm_fd{i}.err " + toSave_plots + f"/submitter_Hb_bpm_fd_ch{i}.sh"    )  

    #with open( toSave_plots + f"/submitter_Hb_bpm_dc_ch{i}.sh"           , "w") as f:
    #  f.write(core)
    #  f.write(f" {python_command} --channel=Hb_bpm_dc")
    #os.system(sh_command + f"-o {toSave_plots}/log/log_Hb_bpm_dc{i}.log -e {toSave_plots}/err/err_Hb_bpm_dc{i}.err " + toSave_plots + f"/submitter_Hb_bpm_dc_ch{i}.sh"    )  




    #with open( toSave_plots + f"/submitter_Hb_b0_ch{i}.sh"           , "w") as f:
    #  f.write(core)
    #  f.write(f" {python_command} --channel=Hb_b0")
    #os.system(sh_command + f"-o {toSave_plots}/log/log_Hb_b0{i}.log -e {toSave_plots}/err/err_Hb_b0{i}.err " + toSave_plots + f"/submitter_Hb_b0_ch{i}.sh"    )  

    #with open( toSave_plots + f"/submitter_Hb_b0_fd_ch{i}.sh"           , "w") as f:
    #  f.write(core)
    #  f.write(f" {python_command} --channel=Hb_b0_fd")
    #os.system(sh_command + f"-o {toSave_plots}/log/log_Hb_b0_fd{i}.log -e {toSave_plots}/err/err_Hb_b0_fd{i}.err " + toSave_plots + f"/submitter_Hb_b0_fd_ch{i}.sh"    )  

    #with open( toSave_plots + f"/submitter_Hb_b0_dc_ch{i}.sh"           , "w") as f:
    #  f.write(core)
    #  f.write(f" {python_command} --channel=Hb_b0_dc")
    #os.system(sh_command + f"-o {toSave_plots}/log/log_Hb_b0_dc{i}.log -e {toSave_plots}/err/err_Hb_b0_dc{i}.err " + toSave_plots + f"/submitter_Hb_b0_dc_ch{i}.sh"    )  




    #with open( toSave_plots + f"/submitter_Hb_lambdab_ch{i}.sh"           , "w") as f:
    #  f.write(core)
    #  f.write(f" {python_command} --channel=Hb_lambdab")
    #os.system(sh_command + f"-o {toSave_plots}/log/log_Hb_lambdab{i}.log -e {toSave_plots}/err/err_Hb_lambdab{i}.err " + toSave_plots + f"/submitter_Hb_lambdab_ch{i}.sh"    )  

    #with open( toSave_plots + f"/submitter_Hb_lambdab_fd_ch{i}.sh"           , "w") as f:
    #  f.write(core)
    #  f.write(f" {python_command} --channel=Hb_lambdab_fd")
    #os.system(sh_command + f"-o {toSave_plots}/log/log_Hb_lambdab_fd{i}.log -e {toSave_plots}/err/err_Hb_lambdab_fd{i}.err " + toSave_plots + f"/submitter_Hb_lambdab_fd_ch{i}.sh"    )  

    #with open( toSave_plots + f"/submitter_Hb_lambdab_dc_ch{i}.sh"           , "w") as f:
    #  f.write(core)
    #  f.write(f" {python_command} --channel=Hb_lambdab_dc")
    #os.system(sh_command + f"-o {toSave_plots}/log/log_Hb_lambdab_dc{i}.log -e {toSave_plots}/err/err_Hb_lambdab_dc{i}.err " + toSave_plots + f"/submitter_Hb_lambdab_dc_ch{i}.sh"    )  



    with open( toSave_plots + f"/submitter_Mu_in_Hb_ch{i}.sh"     , "w") as f:
      f.write(core)
      f.write(f" {python_command} --channel=Mu_in_Hb")
    os.system(sh_command + f"-o {toSave_plots}/log/log_Mu_in_Hb{i}.log -e {toSave_plots}/err/err_Mu_in_Hb{i}.err " + toSave_plots + f"/submitter_Mu_in_Hb_ch{i}.sh"    )  


    with open( toSave_plots + f"/submitter_Data_ch{i}.sh"         , "w") as f:
      f.write(core)
      f.write(f" {python_command} --channel=Data")
    os.system(sh_command + f"-o {toSave_plots}/log/log_Data{i}.log -e {toSave_plots}/err/err_Data{i}.err " + toSave_plots + f"/submitter_Data_ch{i}.sh"    )  


    with open( toSave_plots + f"/submitter_sf_pimu_ch{i}.sh"        , "w") as f:
      f.write(core)
      f.write(f" {python_command} --channel=Data_sf_pimu")
    os.system(sh_command + f"-o {toSave_plots}/log/log_pimu{i}.log -e {toSave_plots}/err/err_pimu{i}.err " + toSave_plots + f"/submitter_sf_pimu_ch{i}.sh"    )  
   
if control == "highmass":
  createBinnedPlots(split,binning, discriminator = score_cut, controlPlotsHighMass = True) 
elif control == "leftsb":
  createBinnedPlots(split,binning, discriminator = score_cut, controlPlotsLeftSideband = True) 
elif control == "rightsb":
  createBinnedPlots(split,binning, discriminator = score_cut, controlPlotsRightSideband = True) 
elif control == "complete":
  createBinnedPlots(split,binning, discriminator = score_cut, controlPlotsComplete = True) 
elif control == "custom":
  createBinnedPlots(split,binning, discriminator = score_cut, controlPlotsCustom = True)
else:
  createBinnedPlots(split,binning, discriminator = score_cut)
