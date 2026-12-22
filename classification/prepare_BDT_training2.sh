#!/bin/bash

#datetime is the first argument after .sh iteself
dt=$1
sel=$2

echo $dt
echo $sel

#dt=$(date +"%Y_%m_%d_%H_%M_%S")

scratch="/scratch/pahwagne/$dt/"
pnfs="/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/bdt_training/$dt/"
pnfs_w_redir="root://t3dcachedb03.psi.ch:1094///pnfs/psi.ch/cms/trivcat/store/user/pahwagne/bdt_training/$dt/"

mkdir -p $scratch
mkdir -p $pnfs
ls -ld $scratch   

python prepare_BDT_training_2.py --datetime=$dt --sel=$sel 
xrdcp -r  $scratch/* $pnfs_w_redir

rm -r $scratch
