import os
import numpy as np
from glob import glob
from datetime import datetime
import sys 
import argparse
import re #for pattern matchin
import ROOT
sys.path.append(os.path.abspath("/work/pahwagne/RDsTools/help"))
from helper import *



#############################################
# In this file we skim the files coming     #
# from the nanoAOD production. Additionally #
# we add the weighted reco branch and the   #
# pileup weights.                           #
#############################################

def boolean_string(s):
    if s not in {'False', 'True'}:
        raise ValueError('Not a valid boolean string')
    return s == 'True'

def filesFromFolder(direc):
   filenames = os.listdir(direc)
   return [ direc + filename for filename in filenames ]

parser = argparse.ArgumentParser()

parser.add_argument("--date_time", required = True)
parser.add_argument("--channel"  , required = True)  
parser.add_argument("--selection", required = True)  
parser.add_argument("--hammered" , required = True, type = boolean_string)   

args = parser.parse_args()

#python create_skimmer.py --date_time=20260227_105644 --channel=data --selection=base_wout_tv_25 --hammered=False
#python create_skimmer.py --date_time=20_03_2026_09_37_22 --channel=sig --selection=minimal --hammered=True

####################

# datetime logic 
dt_in = args.date_time

now    = datetime.now()
dt     = now.strftime("%d_%m_%Y_%H_%M_%S") 

####################

if args.hammered:
  dt_out = dt #save as a new dir without overwriting the old hammer
else:
  dt_out = dt_in 

queue = 'standard' 
time = 180
nevents = -1
filesPerJob = 10

#naming and files
if    args.channel == 'sig'    : naming = 'all_signals' 
elif  args.channel == 'hb'     : naming = 'hb_inclusive'
elif  args.channel == 'b0'     : naming = 'b0'          
elif  args.channel == 'bs'     : naming = 'bs'          
#elif  args.channel == 'lambdab': naming = 'lambdab'    
elif  args.channel == 'bplus'  : naming = 'bplus'       
else:                            naming = 'data'        

# get chain to access variable names (need all files bc sometimes they are empty for data)
if args.hammered:
  directory = f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/hammer/25/signal_default_{dt_in}/*"
else:
  directory = f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/{dt_in}/*"

chain = ROOT.TChain("tree")
chain.Add(directory)

# get the inputfiles
inputfiles = filesFromFolder(directory[:-1]) # remove * used for the chain
#inputfiles = inputfiles[:1]

#branches and names
branches = chain.GetListOfBranches()
names    = [branch.GetName() for branch in branches]

# errors and logs

if not os.path.exists(f"./{dt_in}_{args.selection}/"):
  os.makedirs(f"{dt_in}_{args.selection}/logs")
  os.makedirs(f"{dt_in}_{args.selection}/errs")


bspt_json = "/work/pahwagne/RDsTools/corrections/bs_kinematics_ricc/bs_pt_weight/bs_pt_weights_all_evt.json"
with open(bspt_json) as f:
    J = json.load(f)
bs_pt_variations = [f"{v['name']}_{d}" for v in J["smooth"]["stat_variations"] for d in ("up", "down")]
print(bs_pt_variations)

###############################
# Corrections and systematics #
###############################

if args.channel == "sig":

  #rename time branch to avoid clashes with cpp time library ...
   
  forLoop = f"df = df.Define  ('bs_time'    ,'get_time(gen_pv_x, gen_pv_y, gen_pv_z, gen_sv_x, gen_sv_y, gen_sv_z, gen_bs_boost)') \n"
  forLoop += f"df \\"

  forLoop += f"\n.Define  ('w_bs_tau'          ,'get_w_bs_tau      (bs_time)                             ') \\"
  forLoop += f"\n.Define  ('w_bs_tau_up'       ,'get_w_bs_tau_up   (bs_time)                             ') \\"
  forLoop += f"\n.Define  ('w_bs_tau_down'     ,'get_w_bs_tau_down (bs_time)                             ') \\"

  forLoop += f"\n.Define  ('w_pu'              ,'get_w_pu              (gen_numPUInts)           ') \\"
  forLoop += f"\n.Define  ('w_pu_up'           ,'get_w_pu_up           (gen_numPUInts)           ') \\"
  forLoop += f"\n.Define  ('w_pu_down'         ,'get_w_pu_down         (gen_numPUInts)           ') \\"

  forLoop += f"\n.Define  ('gen_bs_y'          ,'get_rapidity(gen_bs_eta, gen_bs_phi, gen_bs_pt, gen_bs_m)') \\"
  forLoop += f"\n.Define  ('gen_abs_bs_y'      ,'abs(gen_bs_y)                                           ') \\"
  forLoop += f"\n.Define  ('w_bs_kin_old'      ,'get_w_bs_kin(gen_bs_pt, gen_abs_bs_y)                   ') \\"
  forLoop += f"\n.Define  ('w_bs_kin'          ,'1.0') \\"
  forLoop += f"\n.Define  ('w_bs_kin_up'       ,'1.0 + abs(1 - get_bs_pt_weight(gen_bs_pt))') \\"
  forLoop += f"\n.Define  ('w_bs_kin_down'     ,'1.0 - abs(1 - get_bs_pt_weight(gen_bs_pt))') \\"
  forLoop += f"\n.Define  ('w_bs_kin_up_old'   ,'get_w_bs_kin_up(gen_bs_pt, gen_abs_bs_y)                ') \\"
  forLoop += f"\n.Define  ('w_bs_kin_down_old' ,'get_w_bs_kin_down(gen_bs_pt, gen_abs_bs_y)              ') \\"

  forLoop += f"\n.Define  ('abs_mu_eta'        ,'abs(mu_eta)                                             ') \\"
  forLoop += f"\n.Define  ('dxy_mu_err_pv_corr','get_corr_dxy(mu_pt_old, abs_mu_eta, dxy_mu_err_pv)          ') \\"
  forLoop += f"\n.Define  ('dxy_mu_sig_pv_corr','dxy_mu_pv/dxy_mu_err_pv_corr          ') \\"

  forLoop += f"\n.Define  ('trigger_sf'        ,'get_trigger_sf       (mu_pt_old, dxy_mu_sig_pv_corr)        ') \\"
  forLoop += f"\n.Define  ('trigger_sf_err_hi' ,'get_trigger_sf_err_hi(mu_pt_old, dxy_mu_sig_pv_corr)        ') \\"
  forLoop += f"\n.Define  ('trigger_sf_err_lo' ,'get_trigger_sf_err_lo(mu_pt_old, dxy_mu_sig_pv_corr)        ') \\"

  forLoop += f"\n.Define  ('trigger_sf_old'        ,'get_trigger_sf_old       (mu_pt_old, dxy_mu_sig_pv_corr)') \\"
  forLoop += f"\n.Define  ('trigger_sf_err_hi_old' ,'get_trigger_sf_err_hi_old(mu_pt_old, dxy_mu_sig_pv_corr)') \\"
  forLoop += f"\n.Define  ('trigger_sf_err_lo_old' ,'get_trigger_sf_err_lo_old(mu_pt_old, dxy_mu_sig_pv_corr)') \\"

  forLoop += f"\n.Define  ('kPiPi_m_k1_wrong'      , 'get_KPiPi_m(k1_pt, k1_eta, k1_phi, k2_pt, k2_eta, k2_phi, k2_m, pi_pt, pi_eta, pi_phi, pi_m)') \\"
  forLoop += f"\n.Define  ('kPiPi_m_k2_wrong'      , 'get_KPiPi_m(k2_pt, k2_eta, k2_phi, k1_pt, k1_eta, k1_phi, k1_m, pi_pt, pi_eta, pi_phi, pi_m)') \\"

  forLoop += f"\n.Define  ('pKPi_m_k1_wrong'      , 'get_pKPi_m(k1_pt, k1_eta, k1_phi, k2_pt, k2_eta, k2_phi, k2_m, pi_pt, pi_eta, pi_phi, pi_m)') \\"
  forLoop += f"\n.Define  ('pKPi_m_k2_wrong'      , 'get_pKPi_m(k2_pt, k2_eta, k2_phi, k1_pt, k1_eta, k1_phi, k1_m, pi_pt, pi_eta, pi_phi, pi_m)') \\"

  forLoop += f"\n.Define  ('kPi_m_k1_wrong'      , 'get_KPi_m(k1_pt, k1_eta, k1_phi, k2_pt, k2_eta, k2_phi, k2_m, pi_m)') \\"
  forLoop += f"\n.Define  ('kPi_m_k2_wrong'      , 'get_KPi_m(k2_pt, k2_eta, k2_phi, k1_pt, k1_eta, k1_phi, k1_m, pi_m)') \\"

  forLoop += f"\n.Define  ('dsK_m'       , 'get_dsMu_m(k1_pt, k1_eta, k1_phi, k1_m, k2_pt, k2_eta, k2_phi, k2_m, pi_pt, pi_eta, pi_phi, pi_m, mu_pt, mu_eta, mu_phi, k1_m)') \\"
  forLoop += f"\n.Define  ('dsPi_m'      , 'get_dsMu_m(k1_pt, k1_eta, k1_phi, k1_m, k2_pt, k2_eta, k2_phi, k2_m, pi_pt, pi_eta, pi_phi, pi_m, mu_pt, mu_eta, mu_phi, pi_m)') \\"

  forLoop += f"\n.Define  ('dalitz_w', 'get_dalitz_weight(gen_k1_pt, gen_k1_eta, gen_k1_phi, gen_k1_charge, gen_k2_pt, gen_k2_eta, gen_k2_phi, gen_k2_charge, gen_pi_pt, gen_pi_eta, gen_pi_phi, gen_pi_charge)') \\"

  #added to improve bkg correction
  forLoop += f"\n.Define  ('gamma_dm' , 'dsPhoton_m - phiPi_m') \\"
  forLoop += f"\n.Define  ('ds_geo'        , 'get_ds_geometry(k1_pt, k1_eta, k1_phi, k1_charge, k2_pt, k2_eta, k2_phi, k2_charge, pi_pt, pi_eta, pi_phi, pi_charge)') \\"
  forLoop += f"\n.Define  ('ds_rf_cos_pi'  , 'ds_geo[0]') \\"
  forLoop += f"\n.Define  ('ds_rf_psi'     , 'ds_geo[1]') \\"
  forLoop += f"\n.Define  ('ds_rf_cos_k'   , 'ds_geo[2]') \\"
  forLoop += f"\n.Define  ('ptfrac_pi'     , 'ds_geo[3]') \\"
  forLoop += f"\n.Define  ('ptfrac_kss'    , 'ds_geo[4]') \\"
  forLoop += f"\n.Define  ('efrac_kss_kk'  , 'ds_geo[5]') \\"
  forLoop += f"\n.Define  ('m_kos_pi'      , 'ds_geo[6]') \\"
  forLoop += f"\n.Define  ('m_kos_kss2pi'  , 'ds_geo[7]') \\"  
  forLoop += f"\n.Define  ('free_bs_e_hash_mu', 'get_e_hash_mu(bs_pt_lhcb_alt, bs_eta_lhcb_alt, bs_phi_lhcb_alt, k1_pt, k1_eta, k1_phi, k2_pt, k2_eta, k2_phi, pi_pt, pi_eta, pi_phi, mu_pt, mu_eta, mu_phi)') \\"
  forLoop += f"\n.Define  ('free_cos_theta_k_pi', 'ds_rf_cos_k') \\"



if args.channel == "hb":
  forLoop  = f"df = df.Define  ('bs_time'    ,'get_time(gen_pv_x, gen_pv_y, gen_pv_z, gen_sv_x, gen_sv_y, gen_sv_z, gen_bs_boost)') \n"
  forLoop += f"df \\"

  forLoop += f"\n.Define  ('w_bs_tau'          ,'get_w_bs_tau      (bs_time)                             ') \\"
  forLoop += f"\n.Define  ('w_bs_tau_up'       ,'get_w_bs_tau_up   (bs_time)                             ') \\"
  forLoop += f"\n.Define  ('w_bs_tau_down'     ,'get_w_bs_tau_down (bs_time)                             ') \\"

  forLoop += f"\n.Define  ('w_pu'              ,'get_w_pu              (gen_numPUInts)           ') \\"
  forLoop += f"\n.Define  ('w_pu_up'           ,'get_w_pu_up           (gen_numPUInts)           ') \\"
  forLoop += f"\n.Define  ('w_pu_down'         ,'get_w_pu_down         (gen_numPUInts)           ') \\"

  forLoop += f"\n.Define  ('gen_bs_y'          ,'get_rapidity(gen_bs_eta, gen_bs_phi, gen_bs_pt, gen_bs_m)') \\"
  forLoop += f"\n.Define  ('gen_abs_bs_y'      ,'abs(gen_bs_y)                                           ') \\"
  forLoop += f"\n.Define  ('w_bs_kin_old'      ,'get_w_bs_kin(gen_bs_pt, gen_abs_bs_y)                   ') \\"
  forLoop += f"\n.Define  ('w_bs_kin'          ,'1.0') \\"
  forLoop += f"\n.Define  ('w_bs_kin_up'       ,'1.0 + abs(1 - get_bs_pt_weight(gen_bs_pt))') \\"
  forLoop += f"\n.Define  ('w_bs_kin_down'     ,'1.0 - abs(1 - get_bs_pt_weight(gen_bs_pt))') \\"


  forLoop += f"\n.Define  ('abs_mu_eta'        ,'abs(mu_eta)                                             ') \\"
  forLoop += f"\n.Define  ('dxy_mu_err_pv_corr','get_corr_dxy(mu_pt_old, abs_mu_eta, dxy_mu_err_pv)          ') \\"
  forLoop += f"\n.Define  ('dxy_mu_sig_pv_corr','dxy_mu_pv/dxy_mu_err_pv_corr          ') \\"

  forLoop += f"\n.Define  ('trigger_sf'        ,'get_trigger_sf       (mu_pt_old, dxy_mu_sig_pv_corr)        ') \\"
  forLoop += f"\n.Define  ('trigger_sf_err_hi' ,'get_trigger_sf_err_hi(mu_pt_old, dxy_mu_sig_pv_corr)        ') \\"
  forLoop += f"\n.Define  ('trigger_sf_err_lo' ,'get_trigger_sf_err_lo(mu_pt_old, dxy_mu_sig_pv_corr)        ') \\"

  forLoop += f"\n.Define  ('trigger_sf_old'        ,'get_trigger_sf_old       (mu_pt_old, dxy_mu_sig_pv_corr)') \\"
  forLoop += f"\n.Define  ('trigger_sf_err_hi_old' ,'get_trigger_sf_err_hi_old(mu_pt_old, dxy_mu_sig_pv_corr)') \\"
  forLoop += f"\n.Define  ('trigger_sf_err_lo_old' ,'get_trigger_sf_err_lo_old(mu_pt_old, dxy_mu_sig_pv_corr)') \\"

  forLoop += f"\n.Define  ('kPiPi_m_k1_wrong'      , 'get_KPiPi_m(k1_pt, k1_eta, k1_phi, k2_pt, k2_eta, k2_phi, k2_m, pi_pt, pi_eta, pi_phi, pi_m)') \\"
  forLoop += f"\n.Define  ('kPiPi_m_k2_wrong'      , 'get_KPiPi_m(k2_pt, k2_eta, k2_phi, k1_pt, k1_eta, k1_phi, k1_m, pi_pt, pi_eta, pi_phi, pi_m)') \\"

  forLoop += f"\n.Define  ('pKPi_m_k1_wrong'      , 'get_pKPi_m(k1_pt, k1_eta, k1_phi, k2_pt, k2_eta, k2_phi, k2_m, pi_pt, pi_eta, pi_phi, pi_m)') \\"
  forLoop += f"\n.Define  ('pKPi_m_k2_wrong'      , 'get_pKPi_m(k2_pt, k2_eta, k2_phi, k1_pt, k1_eta, k1_phi, k1_m, pi_pt, pi_eta, pi_phi, pi_m)') \\"

  forLoop += f"\n.Define  ('kPi_m_k1_wrong'      , 'get_KPi_m(k1_pt, k1_eta, k1_phi, k2_pt, k2_eta, k2_phi, k2_m, pi_m)') \\"
  forLoop += f"\n.Define  ('kPi_m_k2_wrong'      , 'get_KPi_m(k2_pt, k2_eta, k2_phi, k1_pt, k1_eta, k1_phi, k1_m, pi_m)') \\"

  forLoop += f"\n.Define  ('dsK_m'       , 'get_dsMu_m(k1_pt, k1_eta, k1_phi, k1_m, k2_pt, k2_eta, k2_phi, k2_m, pi_pt, pi_eta, pi_phi, pi_m, mu_pt, mu_eta, mu_phi, k1_m)') \\"
  forLoop += f"\n.Define  ('dsPi_m'      , 'get_dsMu_m(k1_pt, k1_eta, k1_phi, k1_m, k2_pt, k2_eta, k2_phi, k2_m, pi_pt, pi_eta, pi_phi, pi_m, mu_pt, mu_eta, mu_phi, pi_m)') \\"
  forLoop += f"\n.Define  ('dalitz_w', 'get_dalitz_weight(gen_k1_pt, gen_k1_eta, gen_k1_phi, gen_k1_charge, gen_k2_pt, gen_k2_eta, gen_k2_phi, gen_k2_charge, gen_pi_pt, gen_pi_eta, gen_pi_phi, gen_pi_charge)') \\"

  #added to improve bkg correction
  forLoop += f"\n.Define  ('gamma_dm' , 'dsPhoton_m - phiPi_m') \\"
  forLoop += f"\n.Define  ('ds_geo'        , 'get_ds_geometry(k1_pt, k1_eta, k1_phi, k1_charge, k2_pt, k2_eta, k2_phi, k2_charge, pi_pt, pi_eta, pi_phi, pi_charge)') \\"
  forLoop += f"\n.Define  ('ds_rf_cos_pi'  , 'ds_geo[0]') \\"
  forLoop += f"\n.Define  ('ds_rf_psi'     , 'ds_geo[1]') \\"
  forLoop += f"\n.Define  ('ds_rf_cos_k'   , 'ds_geo[2]') \\"
  forLoop += f"\n.Define  ('ptfrac_pi'     , 'ds_geo[3]') \\"
  forLoop += f"\n.Define  ('ptfrac_kss'    , 'ds_geo[4]') \\"
  forLoop += f"\n.Define  ('efrac_kss_kk'  , 'ds_geo[5]') \\"
  forLoop += f"\n.Define  ('m_kos_pi'      , 'ds_geo[6]') \\"
  forLoop += f"\n.Define  ('m_kos_kss2pi'  , 'ds_geo[7]') \\"  
  forLoop += f"\n.Define  ('free_bs_e_hash_mu', 'get_e_hash_mu(bs_pt_lhcb_alt, bs_eta_lhcb_alt, bs_phi_lhcb_alt, k1_pt, k1_eta, k1_phi, k2_pt, k2_eta, k2_phi, pi_pt, pi_eta, pi_phi, mu_pt, mu_eta, mu_phi)') \\"
  forLoop += f"\n.Define  ('free_cos_theta_k_pi', 'ds_rf_cos_k') \\"



if args.channel == "data":
  forLoop = "df \\"
 
  if ("20260227_105644" in dt_in ) or ("20260227_104615" in dt_in ) or ("20260227_102607" in dt_in ):
    #dirty fix
    #since the period D was produced on crb earlier this year without the 8p5 and 10p5 parts, lets add a column manually
    #we set the trigger zero all the time, since it was never on in period D!
    
    forLoop += f"\n.Define  ('mu8p5_3p5'  , '0.0') \\"
    forLoop += f"\n.Define  ('mu10p5_3p5' , '0.0') \\"

  forLoop += f"\n.Define  ('kPiPi_m_k1_wrong'      , 'get_KPiPi_m(k1_pt, k1_eta, k1_phi, k2_pt, k2_eta, k2_phi, k2_m, pi_pt, pi_eta, pi_phi, pi_m)') \\"
  forLoop += f"\n.Define  ('kPiPi_m_k2_wrong'      , 'get_KPiPi_m(k2_pt, k2_eta, k2_phi, k1_pt, k1_eta, k1_phi, k1_m, pi_pt, pi_eta, pi_phi, pi_m)') \\"

  forLoop += f"\n.Define  ('pKPi_m_k1_wrong'      , 'get_pKPi_m(k1_pt, k1_eta, k1_phi, k2_pt, k2_eta, k2_phi, k2_m, pi_pt, pi_eta, pi_phi, pi_m)') \\"
  forLoop += f"\n.Define  ('pKPi_m_k2_wrong'      , 'get_pKPi_m(k2_pt, k2_eta, k2_phi, k1_pt, k1_eta, k1_phi, k1_m, pi_pt, pi_eta, pi_phi, pi_m)') \\"

  forLoop += f"\n.Define  ('kPi_m_k1_wrong'      , 'get_KPi_m(k1_pt, k1_eta, k1_phi, k2_pt, k2_eta, k2_phi, k2_m, pi_m)') \\"
  forLoop += f"\n.Define  ('kPi_m_k2_wrong'      , 'get_KPi_m(k2_pt, k2_eta, k2_phi, k1_pt, k1_eta, k1_phi, k1_m, pi_m)') \\"

  forLoop += f"\n.Define  ('dsK_m'       , 'get_dsMu_m(k1_pt, k1_eta, k1_phi, k1_m, k2_pt, k2_eta, k2_phi, k2_m, pi_pt, pi_eta, pi_phi, pi_m, mu_pt, mu_eta, mu_phi, k1_m)') \\"
  forLoop += f"\n.Define  ('dsPi_m'      , 'get_dsMu_m(k1_pt, k1_eta, k1_phi, k1_m, k2_pt, k2_eta, k2_phi, k2_m, pi_pt, pi_eta, pi_phi, pi_m, mu_pt, mu_eta, mu_phi, pi_m)') \\"

  #added to improve bkg correction
  forLoop += f"\n.Define  ('gamma_dm' , 'dsPhoton_m - phiPi_m') \\"
  forLoop += f"\n.Define  ('ds_geo'        , 'get_ds_geometry(k1_pt, k1_eta, k1_phi, k1_charge, k2_pt, k2_eta, k2_phi, k2_charge, pi_pt, pi_eta, pi_phi, pi_charge)') \\"
  forLoop += f"\n.Define  ('ds_rf_cos_pi'  , 'ds_geo[0]') \\"
  forLoop += f"\n.Define  ('ds_rf_psi'     , 'ds_geo[1]') \\"
  forLoop += f"\n.Define  ('ds_rf_cos_k'   , 'ds_geo[2]') \\"
  forLoop += f"\n.Define  ('ptfrac_pi'     , 'ds_geo[3]') \\"
  forLoop += f"\n.Define  ('ptfrac_kss'    , 'ds_geo[4]') \\"
  forLoop += f"\n.Define  ('efrac_kss_kk'  , 'ds_geo[5]') \\"
  forLoop += f"\n.Define  ('m_kos_pi'      , 'ds_geo[6]') \\"
  forLoop += f"\n.Define  ('m_kos_kss2pi'  , 'ds_geo[7]') \\"  
  forLoop += f"\n.Define  ('free_bs_e_hash_mu', 'get_e_hash_mu(bs_pt_lhcb_alt, bs_eta_lhcb_alt, bs_phi_lhcb_alt, k1_pt, k1_eta, k1_phi, k2_pt, k2_eta, k2_phi, pi_pt, pi_eta, pi_phi, mu_pt, mu_eta, mu_phi)') \\"
  forLoop += f"\n.Define  ('free_cos_theta_k_pi', 'ds_rf_cos_k') \\"



###############################
# take snapshot               #
###############################

#forLoop += f"\n.Filter(selec).Snapshot(\"tree\", destination)"
forLoop += f"\n.Filter(selec).Snapshot(\"tree\", destination, \"^(?!ds_geo$).*\")"
print(forLoop)

# loop over all to be skimmed files

for i,j in enumerate(range(0, len(inputfiles), filesPerJob)):

  fin = inputfiles[j:j+filesPerJob]
 
  #template
  temp = open("temp_skimmer.py", "rt")
  #file to write to
  cfg = open(f"{dt_in}_{args.selection}/skimmer_{i}.py","wt")


  fout    = f"/scratch/pahwagne/skimmed_{dt_out}_{args.selection}/skimmed_{dt_out}_{args.selection}_chunk_{i}.root"
 
  if args.hammered:
    pnfs_loc = f"root://t3dcachedb03.psi.ch:1094///pnfs/psi.ch/cms/trivcat/store/user/pahwagne/hammer/25/signal_default_{dt_out}/skimmed_{args.selection}_{dt_out}_chunk_{i}.root"
    #pnfs_loc = f"root://t3dcachedb03.psi.ch:1094///pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/{args.selection}/signal_default_{dt_out}_D1_sf_only/skimmed_{args.selection}_{dt_out}_chunk_{i}.root"
    #pnfs_loc = f"root://t3dcachedb03.psi.ch:1094///pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/{args.selection}/signal_default_{dt_out}_A1_sf_only/skimmed_{args.selection}_{dt_out}_chunk_{i}.root"
    #os.system(f"mkdir -p /pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/{args.selection}/signal_default_{dt_out}_D1_sf_only/")
    #os.system(f"mkdir -p /pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/hammer/{args.selection}/signal_default_{dt_out}/")
  else: 
    #pnfs_loc = f"root://t3dcachedb03.psi.ch:1094///pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/{args.selection}/{dt_out}/skimmed_{args.selection}_{dt_out}_chunk_{i}.root"
    #pnfs_loc = f"root://t3dcachedb03.psi.ch:1094///pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/{args.selection}/{dt_out}_D1_sf_only/skimmed_{args.selection}_{dt_out}_chunk_{i}.root"
    #pnfs_loc = f"root://t3dcachedb03.psi.ch:1094///pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/{args.selection}/{dt_out}_ricc_D_only/skimmed_{args.selection}_{dt_out}_chunk_{i}.root"
    pnfs_loc = f"root://t3dcachedb03.psi.ch:1094///pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/{args.selection}/{dt_out}_fullBPark/skimmed_{args.selection}_{dt_out}_chunk_{i}.root"
    #pnfs_loc = f"root://t3dcachedb03.psi.ch:1094///pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/{args.selection}/{dt_out}_A1_sf_only/skimmed_{args.selection}_{dt_out}_chunk_{i}.root"

    #os.system(f"mkdir -p /pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/{args.selection}/{dt_out}/")
    #os.system(f"mkdir -p /pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/{args.selection}/{dt_out}_D1_sf_only/")
    #os.system(f"mkdir -p /pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/{args.selection}/{dt_out}_ricc_D_only/")
    os.system(f"mkdir -p /pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/{args.selection}/{dt_out}_fullBPark/")
    #os.system(f"mkdir -p /pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/{args.selection}/{dt_out}_A1_sf_only/")


  for line in temp:
    if   "HOOK_FILE_IN"  in line: 
      for f in fin:
        cfg.write(line.replace("HOOK_FILE_IN", f))
      continue

    elif "HOOK_DATE_TIME"   in line: line = line.replace("HOOK_DATE_TIME"   , dt_new)
    elif "HOOK_SELECTION"   in line: line = line.replace("HOOK_SELECTION"   , baselines[args.selection])
    elif "HOOK_NEW_BRANCH"  in line: line = line.replace('"HOOK_NEW_BRANCH"', forLoop)
    elif "HOOK_FILE_OUT"    in line: line = line.replace("HOOK_FILE_OUT"    , fout)
  
    cfg.write(line)

  temp.close()
  cfg.close()

  to_write = '\n'.join([
         '#!/bin/bash',
         'eval "$(conda shell.bash hook)"',
         #'conda activate /work/pahwagne/environments/skim_env',
         #'conda activate /work/pahwagne/environments/hammer3p8',
         'conda activate /work/pahwagne/environments/tf',
         f'mkdir -p /scratch/pahwagne/skimmed_{dt_out}_{args.selection}',
         f'python /work/pahwagne/RDsTools/skim/{dt_in}_{args.selection}/skimmer_{i}.py',
         f'xrdcp {fout} {pnfs_loc}',
         f'rm -r {fout}',
         '',
     ])
  
  with open(f"{dt_in}_{args.selection}/skimmer_{i}.sh", "wt") as flauncher:
    flauncher.write(to_write)
  
  
  command_sh_batch = ' '.join([
  
        'sbatch',
        f'-p {queue}',
        '--account=t3',
        f'-o {dt_in}_{args.selection}/logs/log_{i}.txt',
        f'-e {dt_in}_{args.selection}/errs/err_{i}.txt',
        #'--mem=1500M',
        '--mem=6000M',
        #'--cpus-per-task=4',
        f'--job-name=SKIM_{args.channel}',
        f'--time={time}',
        f'{dt_in}_{args.selection}/skimmer_{i}.sh',
     ])
  
  print(command_sh_batch)
  os.system(command_sh_batch)







