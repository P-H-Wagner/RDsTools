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

parser = argparse.ArgumentParser()
#parser.add_argument('channel') # sig or hb or data
#parser.add_argument("-t", "--trigger",   required = True, help = "Specify trigger mu7 or mu9")
parser.add_argument("-c", "--channel",   required = True, help = "Specify which channel to evalue (sig, hb, ..)")
parser.add_argument("-s", "--sel",   required = True)
#parser.add_argument("-p", "--prod",   required = True, help = "Specify production year '24' or '25'")
parser.add_argument("-n", "--nFiles", help = "Specify #files to process")
parser.add_argument("-m", "--model", help = "Specify nn model (overwrite helper.py)")
parser.add_argument("--sign"             ,   required = False, help = "Specify channel")
args = parser.parse_args()

if args.model:
  modelpath = args.model
else:
  modelpath = nn_model

channel   = args.channel
sel       = args.sel

######################################

#800 jobs per user on short queue
#nMaxJobs = 1000

#default
queue = 'short' 
time = 45 

filesPerJob = 1

######################################

#queue = 'standard'
#time = 60
nevents = -1
if args.nFiles: 
  nFiles = int(args.nFiles)
else: 
  nFiles = -1

######################################

def filesFromFolder(direc):
  filenames = os.listdir(direc)
  return [direc + filename for filename in filenames ]

def filesFromTxt(txtFile):
  with open(txtFile) as dataFiles: 
    filenames = [line[0:-1] for line in dataFiles] #-2 to remove the newline character \n
  return [filename for filename in filenames ]

#######################################

# Input files

inputfiles = []

baseline_selection = baselines[args.sel] 

#lumps everything together
if channel == "data":
  #bdt is evaluated on the skimmed datasets :) 
  for f in data_flatNanos:
    base = f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/{args.sel}/{f}_fullBPark/"
    print(f"adding file {base}")
    inputfiles +=  filesFromFolder(base) 

if f"bph" in channel  and "WS" in args.sign:

  #split by part
  for f in split_by_parts[channel]:
    base = f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/{args.sel}/{f}WS_fullBPark/"
    inputfiles +=  filesFromFolder(base)
    print(f"====> adding file {base} ")

  naming = channel + "WS"



if f"bph" in channel and "RS" in args.sign:

  #split by part
  for f in split_by_parts[channel]:
    base = f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/{args.sel}/{f}_fullBPark/"
    inputfiles +=  filesFromFolder(base)
    print(f"====> adding file {base} ")

  naming = channel + ""


if channel == "sig": 
  base = f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/hammer/25/{sig_hammer_flatNano}/" 
  print(f"====> adding file {base} ")
  inputfiles +=  filesFromFolder(base) 


  base = f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/hammer/25/{sig_hammer_flatNano2}/" 
  print(f"====> adding file {base} ")
  inputfiles +=  filesFromFolder(base) 
  naming = "sig"


if channel == "hb": 
  base = f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/{args.sel}/{hb_flatNanos[0]}_fullBPark/"
  print(f"====> adding file {base} ")
  inputfiles +=  filesFromFolder(base) 

  base = f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/flatNano/skimmed/{args.sel}/{hb_flatNanos[1]}_fullBPark/"
  print(f"====> adding file {base} ")
  inputfiles +=  filesFromFolder(base) 
  naming = "hb"

#####################################

if nFiles != -1:
  #process not the whole dataset but only nFiles
  inputfiles = inputfiles[0:nFiles] #50 files give ca 200k events

os.makedirs(f"/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/score_trees/{naming}_{modelpath}/", exist_ok=True)
os.makedirs(f"evaluation/{modelpath}/{naming}/"     , exist_ok=True)
os.makedirs(f"evaluation/{modelpath}/{naming}/logs" , exist_ok=True)
os.makedirs(f"evaluation/{modelpath}/{naming}/errs" , exist_ok=True)


for i,j in enumerate(range(0, len(inputfiles), filesPerJob)):

  fin = inputfiles[j:j+filesPerJob]
 
  #template
  temp = open("temp_evaluate_kfold.py", "rt")
  #file to write to
  cfg = open(f"evaluation/{modelpath}/{naming}/eval_chunk_{i}.py", "wt")
  #file to save things
  fout = f"/scratch/pahwagne/score_trees/{naming}/{naming}_{modelpath}_flatChunk_{i}.root"  


  file_list = ', '.join(f'"{f}"' for f in fin)
  placeholders = {
    "HOOK_FILES":      file_list,
    "HOOK_MODELPATH":  modelpath,
    "HOOK_SELEC":      baseline_selection,
    "HOOK_CHANNEL":    channel,
    "HOOK_FILE_OUT":   fout,
    "HOOK_CHUNK":      str(i) 
  }

  for line in temp:
    for key, val in placeholders.items():
      line = line.replace(key, val)
    cfg.write(line)

  temp.close()
  cfg.close()

  to_write = '\n'.join([
         '#!/bin/bash',
         f'eval "$(conda shell.bash hook)"',
         'conda activate tf',
         f'cd /work/pahwagne/RDsTools/classification/evaluation/{modelpath}/{naming}' ,
         f'mkdir -p /scratch/pahwagne/score_trees/{naming}/',
         'ls /scratch/pahwagne/',
         f'python eval_chunk_{i}.py',
         f'xrdcp /scratch/pahwagne/score_trees/{naming}/{naming}_{modelpath}_flatChunk_{i}.root root://t3dcachedb03.psi.ch:1094///pnfs/psi.ch/cms/trivcat/store/user/pahwagne/score_trees/{naming}_{modelpath}/{naming}_{modelpath}_flatChunk_{i}.root',
         f'rm /scratch/pahwagne/score_trees/{naming}/{naming}_{modelpath}_flatChunk_{i}.root',
     ])

  with open(f"evaluation/{modelpath}/{naming}/submitter_chunk_{i}.sh", "wt") as flauncher:
    flauncher.write(to_write)


  command_sh_batch = ' '.join([

        'sbatch',
        '-p '+queue,
        '--account=t3',
        f'-o evaluation/{modelpath}/{naming}/logs/chunk_{i}.log',
        f'-e evaluation/{modelpath}/{naming}/errs/chunk_{i}.err',
        '--mem=6000M',
        f'--job-name=EVAL_{i}',
        f'--time={time}',
        f'evaluation/{modelpath}/{naming}/submitter_chunk_{i}.sh',
     ])

  print(command_sh_batch)
  os.system(command_sh_batch)







