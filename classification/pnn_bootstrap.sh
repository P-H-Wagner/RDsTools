#!/bin/bash
#SBATCH --job-name=pnn
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=03:00:00

# One job of the pNN training, submitted by submit_pnn.sh
#
#   pnn_job.sh prepare <out> [-b]   load data, write the prepared data to scratch, copy it to pnfs, remove it from scratch
#   pnn_job.sh run     <out>        train run ${SLURM_ARRAY_TASK_ID}, reads the prepared data from pnfs
#   pnn_job.sh pool    <out>        load all runs + the prepared data from pnfs, pool, plots

MODE=$1
OUT=$2
shift 2

# prepared data on pnfs: <out>_df_train.pkl, <out>_df_wrong.pkl, <out>_df_correct.pkl, <out>_meta.json
PNFS_DIR=/pnfs/psi.ch/cms/trivcat/store/user/pahwagne/pnn_bootstrap
PNFS_URL=root://t3dcachedb03.psi.ch:1094///pnfs/psi.ch/cms/trivcat/store/user/pahwagne/pnn_bootstrap/

# TODO: your environment
source ~/.bashrc
conda activate tf
export PYTHONNOUSERSITE=1

cd /work/pahwagne/RDsTools/classification

echo "host: $(hostname), job: ${SLURM_JOB_ID}, array index: ${SLURM_ARRAY_TASK_ID}, mode: ${MODE}, out: ${OUT}"

if [ "${MODE}" == "prepare" ]; then

  # unique scratch folder for this job: output name + job id
  SCRATCH=/scratch/pahwagne/pnn_prepare_${OUT}_${SLURM_JOB_ID}
  mkdir -p ${SCRATCH}

  python pnn_bootstrap.py --prepare  -o ${OUT} -c ${SCRATCH}/${OUT} "$@" || { rm -rf ${SCRATCH}; exit 1; }

  # copy to pnfs (no -f: an existing file is never overwritten, the copy fails instead)
  for f in ${SCRATCH}/${OUT}_*; do
    echo "copying ${f} to ${PNFS_URL}"
    xrdcp ${f} ${PNFS_URL} || { echo "copy of ${f} failed"; rm -rf ${SCRATCH}; exit 1; }
  done

  # remove from scratch
  rm -rf ${SCRATCH}

elif [ "${MODE}" == "run" ]; then

  conda activate gpu #change env to be gpu compatible
  nvidia-smi 2>/dev/null | head -15
  python pnn_bootstrap.py --run ${SLURM_ARRAY_TASK_ID} -o ${OUT} -c ${PNFS_DIR}/${OUT} "$@" 

elif [ "${MODE}" == "pool" ]; then

  python pnn_bootstrap.py -p ${OUT} -c ${PNFS_DIR}/${OUT} "$@"

else

  echo "unknown mode: ${MODE} (prepare, run or pool)"
  exit 1

fi
