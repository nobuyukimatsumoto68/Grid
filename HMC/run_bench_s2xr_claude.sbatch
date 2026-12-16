#!/usr/bin/env bash
# =============================================================================
# _claude -- one benchmark run of HMC/S2xR_MobiusRHMC_bench_claude on LQ2 (opp QOS, qed3.lq2_gpu).
# Plan: HMC/S2xR_MobiusRHMC_bench_impl_plan_claude.md (chunk C3).
#
# Submit through HMC/submit_stageA_claude.sh (dry-run by default; --apply submits), or directly:
#   sbatch --ntasks=N --gres=gpu:N -t HH:MM:SS -J <tag> \
#          --export=ALL,COEFF=<file.h5>,GRIDDIM=L.L.Nt.10,MPI=1.1.a.b,MODE=setup|mres,ARGS="..." \
#          HMC/run_bench_s2xr_claude.sbatch
#   N must equal the product of MPI. 1 GPU = 1.1.1.1; 2 GPUs = 1.1.2.1 (Nt) or 1.1.1.2 (patch); 4 = 1.1.2.2.
#
# Launch follows Grid systems/SDCC-A100/bench.slurm: one rank per GPU via a select-GPU wrapper,
# --shm 2048 --shm-mpi 0 --accelerator-threads 16. LQ2 nodes are shared (OverSubscribe=FORCE:4), so the
# wrapper picks the rank's GPU from the job's own CUDA_VISIBLE_DEVICES list, not a fixed 0..3 map.
# The wrapper goes to node-local /tmp, per job id (no cleanup: /tmp is reclaimed; no rm by rule).
# opp: free (UsageFactor 0), not preempted, 8 h max; short walls backfill better.
# =============================================================================
#SBATCH -J s2xr_bench
#SBATCH -A qed3.lq2_gpu
#SBATCH -p lq2_gpu
#SBATCH --qos=opp
#SBATCH -N 1
#SBATCH --ntasks=1
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=16
#SBATCH -t 01:00:00
#SBATCH -o /lustre2/qed3/nmatsum/typeB_bench/logs/%x_%j_claude.log
set -u
: "${COEFF:?COEFF (coupling .h5) not set}"
: "${GRIDDIM:?GRIDDIM (L.L.Nt.10) not set}"
MPI=${MPI:-1.1.1.1}
MODE=${MODE:-setup}
ARGS=${ARGS:-}
NT=${SLURM_NTASKS:-1}
BIN=/project/qed3/Grid/build/bench_claude/S2xR_MobiusRHMC_bench_claude

NMPI=1; for x in ${MPI//./ }; do NMPI=$((NMPI*x)); done
[ "$NMPI" = "$NT" ] || { echo "FAIL: MPI $MPI has $NMPI ranks but the job has $NT tasks"; exit 1; }
[ -f "$COEFF" ]     || { echo "FAIL: coupling file $COEFF not found"; exit 1; }
[ -x "$BIN" ]       || { echo "FAIL: binary $BIN not built"; exit 1; }

module purge
module load gompi/2023a cuda/12.2.1 hdf5/1.14.2_gompi_2023a

export OMP_NUM_THREADS=8
export OMPI_MCA_btl=^uct,openib
export UCX_TLS=cuda,gdr_copy,rc,rc_x,sm,cuda_copy,cuda_ipc
export UCX_RNDV_SCHEME=put_zcopy
export UCX_RNDV_THRESH=16384
export UCX_IB_GPU_DIRECT_RDMA=no
export UCX_MEMTYPE_CACHE=n

WRAP=/tmp/s2xr_select_gpu_${SLURM_JOB_ID}_claude
cat > "$WRAP" << 'EOF'
#!/bin/bash
IFS=, read -ra G <<< "$CUDA_VISIBLE_DEVICES"
export CUDA_VISIBLE_DEVICES=${G[$SLURM_LOCALID]}
echo "rank $SLURM_PROCID local $SLURM_LOCALID -> GPU $CUDA_VISIBLE_DEVICES"
exec "$@"
EOF
chmod 700 "$WRAP"

echo "=================== S2xR bench  job ${SLURM_JOB_ID}  $(date)  host $(hostname)"
echo "COEFF=$COEFF  GRIDDIM=$GRIDDIM  MPI=$MPI  MODE=$MODE  ARGS=$ARGS"
echo "rev $(git -C /project/qed3/Grid rev-parse --short HEAD)  CUDA_VISIBLE_DEVICES=$CUDA_VISIBLE_DEVICES"
nvidia-smi -L
echo "=================== RUN  $(date)"
T0=$(date +%s)
# 2026-12-16: plain srun FAILED (job 1389962, MPI_Init_thread "OMPI was not built with SLURM's PMI support"):
# Slurm MpiDefault is unset, and gompi/2023a OpenMPI 4.1.5 uses external PMIx 4.2.6 -> launch with --mpi=pmix.
# srun -n "$NT" "$WRAP" "$BIN" --grid "$GRIDDIM" --mpi "$MPI" --coeff "$COEFF" --mode "$MODE" \
#      --shm 2048 --shm-mpi 0 --accelerator-threads 16 $ARGS
srun --mpi=pmix -n "$NT" "$WRAP" "$BIN" --grid "$GRIDDIM" --mpi "$MPI" --coeff "$COEFF" --mode "$MODE" \
     --shm 2048 --shm-mpi 0 --accelerator-threads 16 $ARGS
RC=$?
echo "=================== END  rc=$RC  wall $(( $(date +%s)-T0 )) s  $(date)"
exit $RC
