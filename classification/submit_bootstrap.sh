#!/bin/bash
# Submits the whole pNN training to slurm, as 3 dependent steps:
#
#   1) prepare : load data, normalisation fit, training sample -> scratch -> pnfs pnn_bootstrap/<out>_*  (1 job, CPU)
#   2) runs    : one array job per training run, reads from pnfs -> <out>/run{r}  (N jobs, GPU, in parallel)
#   3) pool    : load all runs, pool the weights, plots                         (1 job, starts when all runs are done)
#
# Usage:
#   ./submit_pnn.sh            20 runs, seeds only
#   ./submit_pnn.sh 20 -b      20 runs, seeds + bootstrap
#   ./submit_pnn.sh 10         10 runs

N_RUNS=${1:-20}
BOOT=${2:-}

# TODO: your GPU partition and the longest training time of one run (5 folds)
GPU_OPTIONS="--partition=gpu --gres=gpu:1 --time=03:00:00"

OUT=pnn_$(date +%Y_%m_%d_%H_%M_%S)
mkdir -p logs

# 1) prepare (no GPU needed, but memory for the data)
jid_prep=$(sbatch --parsable --job-name=pnn_prepare --mem=64G --time=02:00:00 pnn_bootstrap.sh prepare ${OUT} ${BOOT})

# 2) one job per run, start when the preparation finished without error
jid_runs=$(sbatch --parsable --job-name=pnn_run --array=0-$((N_RUNS - 1)) ${GPU_OPTIONS} --dependency=afterok:${jid_prep} pnn_bootstrap.sh run ${OUT})

# 3) pool, start when ALL runs finished without error
jid_pool=$(sbatch --parsable --job-name=pnn_pool --mem=64G --time=03:00:00 --dependency=afterok:${jid_runs} pnn_bootstrap.sh pool ${OUT})

echo "output folder : ${OUT}"
echo "prepare       : ${jid_prep}"
echo "runs (array)  : ${jid_runs}  (${N_RUNS} runs)"
echo "pool          : ${jid_pool}"
echo "check with    : squeue -u ${USER}"
