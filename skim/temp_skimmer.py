import json
import json
import ROOT
import os
import sys
import numpy as np

#ROOT.EnableImplicitMT(int(os.environ.get("SLURM_CPUS_PER_TASK", 1)))
selec= "HOOK_SELECTION"

# skim it!

#create rdf
chain = ROOT.TChain("tree")
chain.Add("HOOK_FILE_IN")

#output
destination = "HOOK_FILE_OUT"
print("saving to:", destination)
print("====> Create rdf")
df = ROOT.RDataFrame(chain)
print("====> rdf DONE")

#lead python to the correct header folder
ROOT.gInterpreter.AddIncludePath(
    "/work/pahwagne/environments/tf/lib/python3.10/site-packages/correctionlib/include"
)

ROOT.gSystem.Load(
    "/work/pahwagne/environments/tf/lib/python3.10/site-packages/correctionlib/lib/libcorrectionlib.so"
)

################################# 
# PU correction + sys.          #
################################# 

pu_weights           = np.loadtxt("/work/pahwagne/RDsTools/pileup/pu_weights.txt")
pu_weights_str       = ", ".join(map(str, pu_weights   )) # of type: '0.01, 0.34, 0.89'

pu_weights_up        = np.loadtxt("/work/pahwagne/RDsTools/pileup/pu_weights_up.txt")
pu_weights_up_str    = ", ".join(map(str, pu_weights_up   )) # of type: '0.01, 0.34, 0.89'

pu_weights_down      = np.loadtxt("/work/pahwagne/RDsTools/pileup/pu_weights_down.txt")
pu_weights_down_str  = ", ".join(map(str, pu_weights_down   )) # of type: '0.01, 0.34, 0.89'


ROOT.gInterpreter.Declare(rf'''double get_w_pu(int npv){{

    float weights_cpp[] = {{{pu_weights_str}}};
    return weights_cpp[npv];
    }}
    '''
    )

ROOT.gInterpreter.Declare(rf'''double get_w_pu_up(int npv){{

    float weights_cpp[] = {{{pu_weights_up_str}}};
    return weights_cpp[npv];
    }}
    '''
    )

ROOT.gInterpreter.Declare(rf'''double get_w_pu_down(int npv){{

    float weights_cpp[] = {{{pu_weights_down_str}}};
    return weights_cpp[npv];
    }}
    '''
    )


################################# 
# Trigger SF correction + sys.  #
################################# 

# NEW scale factors obtained with  morphing
scale_factors        = np.loadtxt("/work/pahwagne/RDsTools/corrections/trigger_sf/ricc/trigger_sf_fullBPark_morphed_with_correct_l1_prescales.txt")
scale_factors_err_hi = np.loadtxt("/work/pahwagne/RDsTools/corrections/trigger_sf/ricc/trigger_sf_err_hi_fullBPark_morphed_with_correct_l1_prescales.txt")
scale_factors_err_lo = np.loadtxt("/work/pahwagne/RDsTools/corrections/trigger_sf/ricc/trigger_sf_err_lo_fullBPark_morphed_with_correct_l1_prescales.txt")
pt_edges             = np.loadtxt("/work/pahwagne/RDsTools/corrections/trigger_sf/ricc/pt_edges_fullBPark_morphed_with_correct_l1_prescales.txt")
dxy_edges            = np.loadtxt("/work/pahwagne/RDsTools/corrections/trigger_sf/ricc/dxy_edges_fullBPark_morphed_with_correct_l1_prescales.txt")

# old sclae factors 
scale_factors_old    = np.loadtxt("/work/pahwagne/RDsTools/corrections/trigger_sf/ricc/trigger_sf_fullBPark_morphed.txt")
scale_factors_err_hi_old = np.loadtxt("/work/pahwagne/RDsTools/corrections/trigger_sf/ricc/trigger_sf_err_hi_fullBPark_morphed.txt")
scale_factors_err_lo_old = np.loadtxt("/work/pahwagne/RDsTools/corrections/trigger_sf/ricc/trigger_sf_err_lo_fullBPark_morphed.txt")
pt_edges_old             = np.loadtxt("/work/pahwagne/RDsTools/corrections/trigger_sf/ricc/pt_edges_fullBPark_morphed.txt")
dxy_edges_old            = np.loadtxt("/work/pahwagne/RDsTools/corrections/trigger_sf/ricc/dxy_edges_fullBPark_morphed.txt")

#scale_factors_old        = np.loadtxt("/work/pahwagne/RDsTools/corrections/trigger_sf/ricc/trigger_sf_fullBPark.txt")
#scale_factors_err_hi_old = np.loadtxt("/work/pahwagne/RDsTools/corrections/trigger_sf/ricc/trigger_sf_err_hi_fullBPark.txt")
#scale_factors_err_lo_old = np.loadtxt("/work/pahwagne/RDsTools/corrections/trigger_sf/ricc/trigger_sf_err_lo_fullBPark.txt")
#pt_edges_old             = np.loadtxt("/work/pahwagne/RDsTools/corrections/trigger_sf/ricc/pt_edges_fullBPark.txt")
#dxy_edges_old            = np.loadtxt("/work/pahwagne/RDsTools/corrections/trigger_sf/ricc/dxy_edges_fullBPark.txt")

#scale_factors        = np.loadtxt("/work/pahwagne/RDsTools/corrections/trigger_sf/ricc/trigger_sf_D_only.txt")
#scale_factors_err_hi = np.loadtxt("/work/pahwagne/RDsTools/corrections/trigger_sf/ricc/trigger_sf_err_hi_D_only.txt")
#scale_factors_err_lo = np.loadtxt("/work/pahwagne/RDsTools/corrections/trigger_sf/ricc/trigger_sf_err_lo_D_only.txt")
#scale_factors_err    = np.loadtxt("/work/pahwagne/RDsTools/corrections/trigger_sf/AM/trigger_sf_err_D_only.txt")
#pt_edges             = np.loadtxt("/work/pahwagne/RDsTools/corrections/trigger_sf/ricc/pt_edges_D_only.txt")
#dxy_edges            = np.loadtxt("/work/pahwagne/RDsTools/corrections/trigger_sf/ricc/dxy_edges_D_only.txt")


#debug
#scale_factors     = np.loadtxt("/work/pahwagne/RDsTools/corrections/trigger_sf/trigger_sf_D1.txt")
#scale_factors_err = np.loadtxt("/work/pahwagne/RDsTools/corrections/trigger_sf/trigger_sf_err_D1.txt")
#pt_edges          = np.loadtxt("/work/pahwagne/RDsTools/corrections/trigger_sf/pt_edges_D1.txt")
#dxy_edges         = np.loadtxt("/work/pahwagne/RDsTools/corrections/trigger_sf/dxy_edges_D1.txt")

#scale_factors     = np.loadtxt("/work/pahwagne/RDsTools/corrections/trigger_sf/trigger_sf_A1.txt")
#scale_factors_err = np.loadtxt("/work/pahwagne/RDsTools/corrections/trigger_sf/trigger_sf_err_A1.txt")
#pt_edges          = np.loadtxt("/work/pahwagne/RDsTools/corrections/trigger_sf/pt_edges_A1.txt")
#dxy_edges         = np.loadtxt("/work/pahwagne/RDsTools/corrections/trigger_sf/dxy_edges_A1.txt")


#convert into string such that it can be handed to the cpp process line
pt_edges_str  = ", ".join(map(str, pt_edges     )) # of type: '0.01, 0.34, 0.89'
dxy_edges_str = ", ".join(map(str, dxy_edges    )) # of type: '0.01, 0.34, 0.89'

#scale_factors is a matrix!
lenx = scale_factors.shape[0]
leny = scale_factors.shape[1]

scale_factors_str        = "{"
scale_factors_err_hi_str = "{"
scale_factors_err_lo_str = "{"
#scale_factors_err_str    = "{"

############################################
for i,row in enumerate(scale_factors):
  sub = "{"

  for j,val in enumerate(row):

    sub += str(val)
    if j != len(row)-1: sub += ","

  sub += "}"
  scale_factors_str  += sub

  if i != (len(scale_factors)-1): scale_factors_str += ","

scale_factors_str += "}"

############################################
for i,row in enumerate(scale_factors_err_hi):
  sub = "{"

  for j,val in enumerate(row):

    sub += str(val)
    if j != len(row)-1: sub += ","

  sub += "}"
  scale_factors_err_hi_str  += sub

  if i != (len(scale_factors_err_hi)-1): scale_factors_err_hi_str += ","

scale_factors_err_hi_str += "}"

############################################
for i,row in enumerate(scale_factors_err_lo):
  sub = "{"

  for j,val in enumerate(row):

    sub += str(val)
    if j != len(row)-1: sub += ","

  sub += "}"
  scale_factors_err_lo_str  += sub

  if i != (len(scale_factors_err_lo)-1): scale_factors_err_lo_str += ","

scale_factors_err_lo_str += "}"


print(scale_factors_str)
print(pt_edges_str)
print(dxy_edges_str)

#################################

pt_edges_str_old  = ", ".join(map(str, pt_edges_old     )) # of type: '0.01, 0.34, 0.89'
dxy_edges_str_old = ", ".join(map(str, dxy_edges_old    )) # of type: '0.01, 0.34, 0.89'

#scale_factors is a matrix!
lenx_old = scale_factors_old.shape[0]
leny_old = scale_factors_old.shape[1]

scale_factors_str_old        = "{"
scale_factors_err_hi_str_old = "{"
scale_factors_err_lo_str_old = "{"
#scale_factors_err_str    = "{"

############################################
for i,row in enumerate(scale_factors_old):
  sub = "{"

  for j,val in enumerate(row):

    sub += str(val)
    if j != len(row)-1: sub += ","

  sub += "}"
  scale_factors_str_old  += sub

  if i != (len(scale_factors_old)-1): scale_factors_str_old += ","

scale_factors_str_old += "}"

############################################
for i,row in enumerate(scale_factors_err_hi_old):
  sub = "{"

  for j,val in enumerate(row):

    sub += str(val)
    if j != len(row)-1: sub += ","

  sub += "}"
  scale_factors_err_hi_str_old  += sub

  if i != (len(scale_factors_err_hi_old)-1): scale_factors_err_hi_str_old += ","

scale_factors_err_hi_str_old += "}"

############################################
for i,row in enumerate(scale_factors_err_lo_old):
  sub = "{"

  for j,val in enumerate(row):

    sub += str(val)
    if j != len(row)-1: sub += ","

  sub += "}"
  scale_factors_err_lo_str_old  += sub

  if i != (len(scale_factors_err_lo_old)-1): scale_factors_err_lo_str_old += ","

scale_factors_err_lo_str_old += "}"


print(scale_factors_str_old)
print(pt_edges_str_old)
print(dxy_edges_str_old)

ROOT.gInterpreter.Declare(rf'''double get_trigger_sf(float mu_pt, float dxy_mu_sig_pv){{

    float scale_factors_cpp[{lenx}][{leny}] = {scale_factors_str};
    float pt_edges_cpp [{lenx + 1}] = {{{pt_edges_str}}};
    float dxy_edges_cpp[{leny + 1}] = {{{dxy_edges_str}}};

    int index_pt  = 0;
    int index_dxy = 0;

    for(int i=0; i<{lenx}; ++i){{

    if ((mu_pt > pt_edges_cpp[i]) && (mu_pt < pt_edges_cpp[i+1])){{
        index_pt = i;
        break;
      }} 
    }}

    for(int i=0; i<{leny}; ++i){{

    float dxy_mu_sig_pv_abs = dxy_mu_sig_pv;
    if (dxy_mu_sig_pv_abs < 0){{dxy_mu_sig_pv_abs = -1 * dxy_mu_sig_pv_abs ;}}

    if ((dxy_mu_sig_pv_abs > dxy_edges_cpp[i]) && (dxy_mu_sig_pv_abs < dxy_edges_cpp[i+1])){{
        index_dxy = i;
        break;
      }}
    }}


    return scale_factors_cpp[index_pt][index_dxy];
    }}
    '''
    )

ROOT.gInterpreter.Declare(rf'''double get_trigger_sf_err_hi(float mu_pt, float dxy_mu_sig_pv){{

    float scale_factors_err_hi_cpp[{lenx}][{leny}] = {scale_factors_err_hi_str};
    float pt_edges_cpp [{lenx + 1}] = {{{pt_edges_str}}};
    float dxy_edges_cpp[{leny + 1}] = {{{dxy_edges_str}}};

    int index_pt  = 0;
    int index_dxy = 0;

    for(int i=0; i<{lenx}; ++i){{

    if ((mu_pt > pt_edges_cpp[i]) && (mu_pt < pt_edges_cpp[i+1])){{
        index_pt = i;
        break;
      }} 
    }}

    for(int i=0; i<{leny}; ++i){{

    float dxy_mu_sig_pv_abs = dxy_mu_sig_pv;
    if (dxy_mu_sig_pv_abs < 0){{dxy_mu_sig_pv_abs = -1 * dxy_mu_sig_pv_abs ;}}

    if ((dxy_mu_sig_pv_abs > dxy_edges_cpp[i]) && (dxy_mu_sig_pv_abs < dxy_edges_cpp[i+1])){{
        index_dxy = i;
        break;
      }}
    }}


    return scale_factors_err_hi_cpp[index_pt][index_dxy];
    }}
    '''
    )

ROOT.gInterpreter.Declare(rf'''double get_trigger_sf_err_lo(float mu_pt, float dxy_mu_sig_pv){{

    float scale_factors_err_lo_cpp[{lenx}][{leny}] = {scale_factors_err_lo_str};
    float pt_edges_cpp [{lenx + 1}] = {{{pt_edges_str}}};
    float dxy_edges_cpp[{leny + 1}] = {{{dxy_edges_str}}};

    int index_pt  = 0;
    int index_dxy = 0;

    for(int i=0; i<{lenx}; ++i){{

    if ((mu_pt > pt_edges_cpp[i]) && (mu_pt < pt_edges_cpp[i+1])){{
        index_pt = i;
        break;
      }} 
    }}

    for(int i=0; i<{leny}; ++i){{

    float dxy_mu_sig_pv_abs = dxy_mu_sig_pv;
    if (dxy_mu_sig_pv_abs < 0){{dxy_mu_sig_pv_abs = -1 * dxy_mu_sig_pv_abs ;}}

    if ((dxy_mu_sig_pv_abs > dxy_edges_cpp[i]) && (dxy_mu_sig_pv_abs < dxy_edges_cpp[i+1])){{
        index_dxy = i;
        break;
      }}
    }}


    return scale_factors_err_lo_cpp[index_pt][index_dxy];
    }}
    '''
    )


ROOT.gInterpreter.Declare(rf'''double get_trigger_sf_old(float mu_pt, float dxy_mu_sig_pv){{

    float scale_factors_cpp_old[{lenx_old}][{leny_old}] = {scale_factors_str_old};
    float pt_edges_cpp_old [{lenx_old + 1}] = {{{pt_edges_str_old}}};
    float dxy_edges_cpp_old[{leny_old + 1}] = {{{dxy_edges_str_old}}};

    int index_pt  = 0;
    int index_dxy = 0;

    for(int i=0; i<{lenx_old}; ++i){{

    if ((mu_pt > pt_edges_cpp_old[i]) && (mu_pt < pt_edges_cpp_old[i+1])){{
        index_pt = i;
        break;
      }} 
    }}

    for(int i=0; i<{leny_old}; ++i){{

    float dxy_mu_sig_pv_abs = dxy_mu_sig_pv;
    if (dxy_mu_sig_pv_abs < 0){{dxy_mu_sig_pv_abs = -1 * dxy_mu_sig_pv_abs ;}}

    if ((dxy_mu_sig_pv_abs > dxy_edges_cpp_old[i]) && (dxy_mu_sig_pv_abs < dxy_edges_cpp_old[i+1])){{
        index_dxy = i;
        break;
      }}
    }}


    return scale_factors_cpp_old[index_pt][index_dxy];
    }}
    '''
    )

ROOT.gInterpreter.Declare(rf'''double get_trigger_sf_err_hi_old(float mu_pt, float dxy_mu_sig_pv){{

    float scale_factors_err_hi_cpp_old[{lenx_old}][{leny_old}] = {scale_factors_err_hi_str_old};
    float pt_edges_cpp_old[{lenx_old + 1}] = {{{pt_edges_str_old}}};
    float dxy_edges_cpp_old[{leny_old + 1}] = {{{dxy_edges_str_old}}};

    int index_pt  = 0;
    int index_dxy = 0;

    for(int i=0; i<{lenx_old}; ++i){{

    if ((mu_pt > pt_edges_cpp_old[i]) && (mu_pt < pt_edges_cpp_old[i+1])){{
        index_pt = i;
        break;
      }} 
    }}

    for(int i=0; i<{leny_old}; ++i){{

    float dxy_mu_sig_pv_abs = dxy_mu_sig_pv;
    if (dxy_mu_sig_pv_abs < 0){{dxy_mu_sig_pv_abs = -1 * dxy_mu_sig_pv_abs ;}}

    if ((dxy_mu_sig_pv_abs > dxy_edges_cpp_old[i]) && (dxy_mu_sig_pv_abs < dxy_edges_cpp_old[i+1])){{
        index_dxy = i;
        break;
      }}
    }}


    return scale_factors_err_hi_cpp_old[index_pt][index_dxy];
    }}
    '''
    )

ROOT.gInterpreter.Declare(rf'''double get_trigger_sf_err_lo_old(float mu_pt, float dxy_mu_sig_pv){{

    float scale_factors_err_lo_cpp_old[{lenx_old}][{leny_old}] = {scale_factors_err_lo_str_old};
    float pt_edges_cpp_old [{lenx_old + 1}] = {{{pt_edges_str_old}}};
    float dxy_edges_cpp_old[{leny_old + 1}] = {{{dxy_edges_str_old}}};

    int index_pt  = 0;
    int index_dxy = 0;

    for(int i=0; i<{lenx_old}; ++i){{

    if ((mu_pt > pt_edges_cpp_old[i]) && (mu_pt < pt_edges_cpp_old[i+1])){{
        index_pt = i;
        break;
      }} 
    }}

    for(int i=0; i<{leny_old}; ++i){{

    float dxy_mu_sig_pv_abs = dxy_mu_sig_pv;
    if (dxy_mu_sig_pv_abs < 0){{dxy_mu_sig_pv_abs = -1 * dxy_mu_sig_pv_abs ;}}

    if ((dxy_mu_sig_pv_abs > dxy_edges_cpp_old[i]) && (dxy_mu_sig_pv_abs < dxy_edges_cpp_old[i+1])){{
        index_dxy = i;
        break;
      }}
    }}


    return scale_factors_err_lo_cpp_old[index_pt][index_dxy];
    }}
    '''
    )


#ROOT.gInterpreter.Declare(rf'''double get_trigger_sf_err(float mu_pt, float dxy_mu_sig_pv){{
#
#    float scale_factors_err_cpp[{lenx}][{leny}] = {scale_factors_err_str};
#    float pt_edges_cpp [{lenx + 1}] = {{{pt_edges_str}}};
#    float dxy_edges_cpp[{leny + 1}] = {{{dxy_edges_str}}};
#
#    int index_pt  = 0;
#    int index_dxy = 0;
#
#    for(int i=0; i<{lenx}; ++i){{
#
#    if ((mu_pt > pt_edges_cpp[i]) && (mu_pt < pt_edges_cpp[i+1])){{
#        index_pt = i;
#        break;
#      }} 
#    }}
#
#    for(int i=0; i<{leny}; ++i){{
#
#    float dxy_mu_sig_pv_abs = dxy_mu_sig_pv;
#    if (dxy_mu_sig_pv_abs < 0){{dxy_mu_sig_pv_abs = -1 * dxy_mu_sig_pv_abs ;}}
#
#    if ((dxy_mu_sig_pv_abs > dxy_edges_cpp[i]) && (dxy_mu_sig_pv_abs < dxy_edges_cpp[i+1])){{
#        index_dxy = i;
#        break;
#      }}
#    }}
#
#
#    return scale_factors_err_cpp[index_pt][index_dxy];
#    }}
#    '''
#    )



################################# 
# Bs lifetime correction + sys. #
################################# 

# load Bs MC lifetime
with open("/work/pahwagne/RDsTools/corrections/bs_lifetime/lifetimeMC.json") as f:
    tau_mc = json.load(f)
    print(f"====> MC lifetime tau is: {tau_mc}")

#PDG lifetime of Bs
tau_pdg      = 1.526e-12
tau_pdg_up   = (1.526 + 0.015) * 1e-12
tau_pdg_down = (1.526 - 0.015) * 1e-12

ROOT.gInterpreter.Declare(r'''double get_time(float pv_x, float pv_y, float pv_z, float sv_x, float sv_y, float sv_z, float beta){

    //remark sv and pv quantities are in cm
    float distance = sqrt(pow(sv_x - pv_x,2) + pow(sv_y - pv_y,2) + pow(sv_z - pv_z,2));
  
    //convert distance to meters
    distance *= 0.01; 
  
    //remark boost is in atural units, i.e. a number in [0,1] (the beta)
    float gamma = 1.0 / sqrt(1 - pow(beta,2));
  
    // use c in SI units to get a time in seconds
    float c = 299792458.0;
    float t = distance / (gamma * beta * c);
  
    return t;

    }
    '''
    )

ROOT.gInterpreter.Declare(rf'''double get_w_bs_tau(double time){{

    float w = (1 / {tau_pdg}) * exp(-time/{tau_pdg}) / ( (1/{tau_mc}) * exp(-time/{tau_mc}) );
    return w;
    }}
    '''
    )
ROOT.gInterpreter.Declare(rf'''double get_w_bs_tau_up(double time){{
    
    float w = (1 / {tau_pdg_up}) * exp(-time/{tau_pdg_up}) / ( (1/{tau_mc}) * exp(-time/{tau_mc}));
    return w;
    }}
    '''
    )
ROOT.gInterpreter.Declare(rf'''double get_w_bs_tau_down(double time){{

    float w = (1 / {tau_pdg_down}) * exp(-time/{tau_pdg_down}) / ( (1/{tau_mc}) * exp(-time/{tau_mc})); 
    return w;
    }}
    '''
    )

#################
# Bs kinematics #
#################

#load the weights and edges

with open('/work/pahwagne/RDsTools/corrections/bs_kinematics/fonll_over_pythia.json') as f:
    bs_kin = json.load(f)
with open('/work/pahwagne/RDsTools/corrections/bs_kinematics/fonll_over_pythia_up.json') as f:
    bs_kin_up = json.load(f)
with open('/work/pahwagne/RDsTools/corrections/bs_kinematics/fonll_over_pythia_down.json') as f:
    bs_kin_down = json.load(f)

with open('/work/pahwagne/RDsTools/corrections/bs_kinematics/bins_pt.json') as f:
    pt_edges = json.load(f)
with open('/work/pahwagne/RDsTools/corrections/bs_kinematics/bins_y.json') as f:
    y_edges = json.load(f)


############################################
pt_edges_str = ", ".join(map(str, pt_edges     )) # of type: '0.01, 0.34, 0.89'
y_edges_str  = ", ".join(map(str, y_edges    )) # of type: '0.01, 0.34, 0.89'

lenx_bs_kin = bs_kin.shape[0]
leny_bs_kin = bs_kin.shape[1]


bs_kin_str = "{"

for i,row in enumerate(bs_kin):
  sub = "{"

  for j,val in enumerate(row):

    sub += str(val)
    if j != len(row)-1: sub += ","

  sub += "}"
  bs_kin_str  += sub

  if i != (len(bs_kin)-1): bs_kin_str += ","

bs_kin_str += "}"

############################################

bs_kin_str_up = "{"

for i,row in enumerate(bs_kin_up):
  sub = "{"

  for j,val in enumerate(row):

    sub += str(val)
    if j != len(row)-1: sub += ","

  sub += "}"
  bs_kin_str_up  += sub

  if i != (len(bs_kin)-1): bs_kin_str_up += ","

bs_kin_str_up += "}"

############################################

bs_kin_str_down = "{"

for i,row in enumerate(bs_kin_down):
  sub = "{"

  for j,val in enumerate(row):

    sub += str(val)
    if j != len(row)-1: sub += ","

  sub += "}"
  bs_kin_str_down  += sub

  if i != (len(bs_kin)-1): bs_kin_str_down += ","

bs_kin_str_down += "}"

############################################

ROOT.gInterpreter.Declare(r'''double get_rapidity(float eta, float phi, float pt, float m){

  //change coords to x y z
  float p_x = pt * cos (phi);
  float p_y = pt * sin (phi);
  float p_z = pt * sinh(eta);

  float e   = sqrt(pow(p_x,2) + pow(p_y,2) + pow(p_z,2) + pow(m,2));

  float y   = 0.5 * log((e + p_z) / (e - p_z));

  return y;
  }'''
  )

ROOT.gInterpreter.Declare(rf'''double get_w_bs_kin(float b_pt, float b_abs_y){{

    float scale_factors_cpp[{lenx_bs_kin}][{leny_bs_kin}] = {bs_kin_str};
    float pt_edges_cpp [{lenx_bs_kin + 1}] = {{{pt_edges_str}}};
    float y_edges_cpp[{leny_bs_kin + 1}] = {{{y_edges_str}}};

    int index_pt  = 0;
    int index_y = 0;

    for(int i=0; i<{lenx_bs_kin}; ++i){{

    if ((b_pt > pt_edges_cpp[i]) && (b_pt < pt_edges_cpp[i+1])){{
        index_pt = i;
        break;
      }} 
    }}

    for(int i=0; i<{leny_bs_kin}; ++i){{

    if ((b_abs_y > y_edges_cpp[i]) && (b_abs_y < y_edges_cpp[i+1])){{
        index_y = i;
        break;
      }}
    }}


    return scale_factors_cpp[index_pt][index_y];
    }}
    '''
    )

ROOT.gInterpreter.Declare(rf'''double get_w_bs_kin_up(float b_pt, float b_abs_y){{

    float scale_factors_cpp[{lenx_bs_kin}][{leny_bs_kin}] = {bs_kin_str_up};
    float pt_edges_cpp [{lenx_bs_kin + 1}] = {{{pt_edges_str}}};
    float y_edges_cpp[{leny_bs_kin + 1}] = {{{y_edges_str}}};

    int index_pt  = 0;
    int index_y = 0;

    for(int i=0; i<{lenx_bs_kin}; ++i){{

    if ((b_pt > pt_edges_cpp[i]) && (b_pt < pt_edges_cpp[i+1])){{
        index_pt = i;
        break;
      }} 
    }}

    for(int i=0; i<{leny_bs_kin}; ++i){{

    if ((b_abs_y > y_edges_cpp[i]) && (b_abs_y < y_edges_cpp[i+1])){{
        index_y = i;
        break;
      }}
    }}


    return scale_factors_cpp[index_pt][index_y];
    }}
    '''
    )

ROOT.gInterpreter.Declare(rf'''double get_w_bs_kin_down(float b_pt, float b_abs_y){{

    float scale_factors_cpp[{lenx_bs_kin}][{leny_bs_kin}] = {bs_kin_str_down};
    float pt_edges_cpp [{lenx_bs_kin + 1}] = {{{pt_edges_str}}};
    float y_edges_cpp[{leny_bs_kin + 1}] = {{{y_edges_str}}};

    int index_pt  = 0;
    int index_y = 0;

    for(int i=0; i<{lenx_bs_kin}; ++i){{

    if ((b_pt > pt_edges_cpp[i]) && (b_pt < pt_edges_cpp[i+1])){{
        index_pt = i;
        break;
      }} 
    }}

    for(int i=0; i<{leny_bs_kin}; ++i){{

    if ((b_abs_y > y_edges_cpp[i]) && (b_abs_y < y_edges_cpp[i+1])){{
        index_y = i;
        break;
      }}
    }}


    return scale_factors_cpp[index_pt][index_y];
    }}
    '''
    )


####################
# wrong sign hypo  #
####################

ROOT.gInterpreter.Declare(r'''
double get_dsMu_m(
    float k1_pt, float k1_eta, float k1_phi, float k1_m,
    float k2_pt, float k2_eta, float k2_phi, float k2_m,
    float pi_pt, float pi_eta, float pi_phi, float pi_m,
    float mu_pt, float mu_eta, float mu_phi, float hypo
) {

    // originals 
    ROOT::Math::PtEtaPhiMVector k1(k1_pt, k1_eta, k1_phi, k1_m);
    ROOT::Math::PtEtaPhiMVector k2(k2_pt, k2_eta, k2_phi, k2_m);
    ROOT::Math::PtEtaPhiMVector pi(pi_pt, pi_eta, pi_phi, pi_m);

    // mass hypothesis for mu
    ROOT::Math::PtEtaPhiMVector mu(mu_pt, mu_eta, mu_phi, hypo);

    // invariant mass 
    return (k1 + k2 + pi + mu).M();
}
''')

ROOT.gInterpreter.Declare(r'''
double get_KPiPi_m(
    float k1_pt, float k1_eta, float k1_phi,
    float k2_pt, float k2_eta, float k2_phi, float k2_m,
    float pi_pt, float pi_eta, float pi_phi, float pi_m
) {

    // pion mass hypothesis for k1
    ROOT::Math::PtEtaPhiMVector k1(k1_pt, k1_eta, k1_phi, pi_m);

    // originals 
    ROOT::Math::PtEtaPhiMVector k2(k2_pt, k2_eta, k2_phi, k2_m);
    ROOT::Math::PtEtaPhiMVector pi(pi_pt, pi_eta, pi_phi, pi_m);

    // invariant mass 
    return (k1 + k2 + pi).M();
}
''')

ROOT.gInterpreter.Declare(r'''
double get_pKPi_m(
    float k1_pt, float k1_eta, float k1_phi,
    float k2_pt, float k2_eta, float k2_phi, float k2_m,
    float pi_pt, float pi_eta, float pi_phi, float pi_m
) {

    // proton mass hypothesis for k1
    ROOT::Math::PtEtaPhiMVector k1(k1_pt, k1_eta, k1_phi, 0.938272);

    // originals 
    ROOT::Math::PtEtaPhiMVector k2(k2_pt, k2_eta, k2_phi, k2_m);
    ROOT::Math::PtEtaPhiMVector pi(pi_pt, pi_eta, pi_phi, pi_m);

    // invariant mass 
    return (k1 + k2 + pi).M();
}
''')



ROOT.gInterpreter.Declare(r'''
double get_KPi_m(
    float k1_pt, float k1_eta, float k1_phi,
    float k2_pt, float k2_eta, float k2_phi, float k2_m,
    float pi_m
) {

    // pion mass hypothesis for k1
    ROOT::Math::PtEtaPhiMVector k1(k1_pt, k1_eta, k1_phi, pi_m);

    // originals 
    ROOT::Math::PtEtaPhiMVector k2(k2_pt, k2_eta, k2_phi, k2_m);

    // invariant mass 
    return (k1 + k2).M();
}
''')


####################
# dxy err morphing #
####################



ROOT.gInterpreter.Declare(r'''
  #include <correction.h>
  #include <memory>

  auto corrSet = correction::CorrectionSet::from_file("/work/pahwagne/RDsTools/corrections/trigger_sf/ricc/quantile_morph_and_trigger_sf_14sep26/dxy_morphing/sigma_dxy_morph_splot_fixed_muonid_fixed_decay_length.json")->at("mu_bs_dxy_e_morph");

  double get_corr_dxy(double pt, double abs_eta, double dxy_err) {
      return corrSet->evaluate({pt, abs_eta, dxy_err});
  }
  
'''
)


##########
# DALITZ #
##########
dalitz_header_dir = "/work/pahwagne/RDsTools/corrections/ds_dalitz_weight/cpp/"   
dalitz_json       = "/work/pahwagne/RDsTools/corrections/ds_dalitz_weight/ds_dalitz_weights_x10.json"

ROOT.gInterpreter.AddIncludePath(dalitz_header_dir)
ROOT.gInterpreter.Declare('#include <cmath>')
ROOT.gInterpreter.Declare('#include "DsDalitzWeight.h"')


ROOT.gInterpreter.Declare(rf'''
DsDalitzWeight& get_dalitz_weighter(){{
    static DsDalitzWeight dw("{dalitz_json}");
    return dw;
}}

double get_dalitz_weight(double k1_pt, double k1_eta, double k1_phi, int k1_charge,
                         double k2_pt, double k2_eta, double k2_phi, int k2_charge,
                         double pi_pt, double pi_eta, double pi_phi, int pi_charge){{

    // failed gen matching (e.g. default -99 values)
    if (k1_pt <= 0 || k2_pt <= 0 || pi_pt <= 0) return 1.0;

    // kaons must have opposite charge, otherwise this is not a Ds -> K K pi candidate
    if (k1_charge * k2_charge >= 0) return 1.0;

    // assign K+ and K- by charge
    double kp_pt, kp_eta, kp_phi, km_pt, km_eta, km_phi;
    if (k1_charge > 0){{
        kp_pt = k1_pt; kp_eta = k1_eta; kp_phi = k1_phi;
        km_pt = k2_pt; km_eta = k2_eta; km_phi = k2_phi;
    }} else {{
        kp_pt = k2_pt; kp_eta = k2_eta; kp_phi = k2_phi;
        km_pt = k1_pt; km_eta = k1_eta; km_phi = k1_phi;
    }}

    return get_dalitz_weighter().weightPtEtaPhi(kp_pt, kp_eta, kp_phi,
                                                km_pt, km_eta, km_phi,
                                                pi_pt, pi_eta, pi_phi,
                                                pi_charge > 0 ? +1 : -1);
}}
''')


######################
# BS KINEMATICS RICC #
######################

bspt_header_dir = "/work/pahwagne/RDsTools/corrections/bs_kinematics_ricc/bs_pt_weight/cpp/"      
bspt_json       = "/work/pahwagne/RDsTools/corrections/bs_kinematics_ricc/bs_pt_weight/bs_pt_weights_all_evt.json"

ROOT.gInterpreter.AddIncludePath(bspt_header_dir)
ROOT.gInterpreter.Declare('#include <string>')
ROOT.gInterpreter.Declare('#include <vector>')
ROOT.gInterpreter.Declare('#include "BsPtWeight.h"')

ROOT.gInterpreter.Declare(rf'''
BsPtWeight& get_bs_pt_weighter(){{
    static BsPtWeight bw("{bspt_json}");
    return bw;
}}

const std::vector<std::string>& get_bs_pt_variations(){{
    static const std::vector<std::string> vars(get_bs_pt_weighter().variations().begin(),
                                               get_bs_pt_weighter().variations().end());
    return vars;
}}

// nominal
double get_bs_pt_weight(double bs_pt){{
    if (!(bs_pt > 0)) return 1.0;                 // no gen match / nan
    return get_bs_pt_weighter().weightPt(bs_pt);
}}

''')


############################
# additional branches RICC #
############################

ROOT.gInterpreter.Declare(r'''
#include "Math/Vector4D.h"
#include "Math/Vector3D.h"
#include "Math/VectorUtil.h"
#include "ROOT/RVec.hxx"
#include <cmath>

ROOT::VecOps::RVec<double> get_ds_geometry(
    float k1_pt, float k1_eta, float k1_phi, int k1_charge,
    float k2_pt, float k2_eta, float k2_phi, int k2_charge,
    float pi_pt, float pi_eta, float pi_phi, int pi_charge
) {
    using P4   = ROOT::Math::PtEtaPhiMVector;
    using XYZT = ROOT::Math::PxPyPzEVector;
    using V3   = ROOT::Math::XYZVector;
    using ROOT::Math::VectorUtil::boost;

    // PDG masses
    const double mK  = 0.493677;
    const double mPi = 0.13957039;

    // --- charge-based kaon assignment (kaons are pt-sorted in the tree) ---
    // K_ss = kaon with the same charge as the pion, K_os = the other one.
    // If both kaons carry the pion's charge (wrong-sign combos), k1 is taken as K_ss.
    const bool k1_is_ss = (k1_charge * pi_charge > 0);

    const float kss_pt  = k1_is_ss ? k1_pt  : k2_pt;
    const float kss_eta = k1_is_ss ? k1_eta : k2_eta;
    const float kss_phi = k1_is_ss ? k1_phi : k2_phi;
    const float kos_pt  = k1_is_ss ? k2_pt  : k1_pt;
    const float kos_eta = k1_is_ss ? k2_eta : k1_eta;
    const float kos_phi = k1_is_ss ? k2_phi : k1_phi;

    XYZT kss(P4(kss_pt, kss_eta, kss_phi, mK));
    XYZT kos(P4(kos_pt, kos_eta, kos_phi, mK));
    XYZT pi (P4(pi_pt,  pi_eta,  pi_phi,  mPi));

    XYZT kk = kss + kos;
    XYZT ds = kk + pi;

    // --- Ds rest frame ---
    auto bDs    = ds.BoostToCM();
    XYZT pi_ds  = boost(pi,  bDs);
    XYZT kss_ds = boost(kss, bDs);

    V3 z     = ds.Vect().Unit();          // Ds lab flight direction
    V3 piDir = pi_ds.Vect().Unit();

    // 1) cos theta*_pi
    const double cos_pi = z.Dot(piDir);

    // 2) psi: azimuth of K_ss about the pi axis, measured from the (z, pi) plane
    V3 e1 = (z - z.Dot(piDir) * piDir).Unit();
    V3 e2 = piDir.Cross(e1);
    V3 k  = kss_ds.Vect();
    const double psi = std::atan2(k.Dot(e2), k.Dot(e1));

    // 3) cos angle between K_ss and pi in the KK rest frame
    auto bKK    = kk.BoostToCM();
    XYZT kss_kk = boost(kss, bKK);
    XYZT pi_kk  = boost(pi,  bKK);
    const double cos_k = kss_kk.Vect().Unit().Dot(pi_kk.Vect().Unit());

    // 4-5) pt fractions
    const double ds_pt      = ds.Pt();
    const double ptfrac_pi  = pi.Pt()  / ds_pt;
    const double ptfrac_kss = kss.Pt() / ds_pt;

    // 6) energy fraction of K_ss in the KK pair
    const double efrac_kss = kss.E() / (kss.E() + kos.E());

    // 7) m(K_os pi)
    const double m_kos_pi = (kos + pi).M();

    // 8) m(K_os, K_ss) with the pion mass assigned to K_ss
    XYZT kss_as_pi(P4(kss_pt, kss_eta, kss_phi, mPi));
    const double m_kos_kss2pi = (kos + kss_as_pi).M();

    return {cos_pi, psi, cos_k, ptfrac_pi, ptfrac_kss, efrac_kss, m_kos_pi, m_kos_kss2pi};
}
''')


ROOT.gInterpreter.Declare(r'''
#include "Math/Vector4D.h"
#include <cmath>

double get_e_hash_mu(
    float bs_pt, float bs_eta, float bs_phi,
    float k1_pt, float k1_eta, float k1_phi,
    float k2_pt, float k2_eta, float k2_phi,
    float pi_pt, float pi_eta, float pi_phi,
    float mu_pt, float mu_eta, float mu_phi
) {
    using P4   = ROOT::Math::PtEtaPhiMVector;
    using XYZT = ROOT::Math::PxPyPzEVector;

    // PDG masses
    const double mBs = 5.36693;
    const double mK  = 0.493677;
    const double mPi = 0.13957039;
    const double mMu = 0.1056583755;

    XYZT bs(P4(bs_pt, bs_eta, bs_phi, mBs));
    XYZT k1(P4(k1_pt, k1_eta, k1_phi, mK));
    XYZT k2(P4(k2_pt, k2_eta, k2_phi, mK));
    XYZT pi(P4(pi_pt, pi_eta, pi_phi, mPi));
    XYZT mu(P4(mu_pt, mu_eta, mu_phi, mMu));

    // W* = Bs - Ds
    XYZT q = bs - (k1 + k2 + pi);
    const double q2 = q.M2();

    // undefined for q^2 <= 0
    if (q2 <= 0.) return -999.;

    // E_mu in the W* rest frame: (q . p_mu) / sqrt(q^2)
    return q.Dot(mu) / std::sqrt(q2);
}
''')



print("====> Define branch and create snapshot")
"HOOK_NEW_BRANCH"

print("====> Snapshot DONE")
