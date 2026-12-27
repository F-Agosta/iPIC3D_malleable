#!/bin/bash

#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH -A eupadmin
# Do NOT use --mem=0 here: it allocates all node memory and can block other
# jobs (e.g. DMR expander jobs) from being scheduled on the node.
#SBATCH --mem=16G
#SBATCH --partition=compute
#SBATCH --time=01:00:00
#SBATCH --job-name=ipic3d-dmr-smoke
#SBATCH -o dmr-smoke-%j.out
#SBATCH -e dmr-smoke-%j.err

# DMR smoke test for iPIC3D (see DMR_LOOP_DESIGN.md).
#
# Single-node mode (default): starts with --ntasks processes on ONE node and
# shrinks to a single process at the scheduled cycle via SHOULD_MINIMIZE:
#   DMR_SCHEDULE="20@1"                      (default)
# This is the only reconfiguration expressible on one node with this
# partition (OverSubscribe=NO): expand needs a second node for the expander
# job and node-to-node SSH, and DMR's shrink only removes whole nodes.
#
# Multi-node mode (needs working passwordless SSH between compute nodes):
#   sbatch --ntasks=2 ...
#   DMR_SCHEDULE="20@4 40@8 60@4" sbatch ... # 2 -> 4 -> 8 -> 4
#
# Usage:
#   sbatch --export=NONE restart-repartition-test/dmr_smoke.sh
#   DMR_SCHEDULE="20@1" DMR_NCYCLES=10000 sbatch --export=NONE ... (defaults)
#
# Results in restart-repartition-test/runs/dmr-smoke/:
#   save/ConservedQuantities.txt   one continuous cycle column across generations
#   save/gen%03d/                  per-generation field output (proc*.hdf, settings.hdf)
#   restart/                       the shared checkpoint directory
# NOTE: the run must last much longer than Slurm's scheduling latency; at
# ~16 ms/cycle, DMR_NCYCLES=10000 gives minutes of headroom.

set -euo pipefail

ROOT="${IPIC_ROOT:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
TEST_ROOT="$ROOT/restart-repartition-test"
RUNS="$TEST_ROOT/runs/dmr-smoke"

module purge
module load OpenMPI/5.0.x

export UCX_IB_MLX5_DEVX=n
export DMR_PATH="${DMR_PATH:-/home/francesco.agosta/applications/dmr}"
export PATH="$DMR_PATH/scripts:$PATH"
# dmr_wrapper builds its state file as "$TMPDIR/$DMR_STATE_ID"; Slurm sets
# TMPDIR for batch jobs, but keep a fallback so the wrapper never sees it unset
export TMPDIR="${TMPDIR:-/tmp}"
# set from scratch: an inherited LD_LIBRARY_PATH (e.g. an old libstdc++
# from an editor session) can shadow the system one and break the executable
export LD_LIBRARY_PATH="$DMR_PATH/lib:/home/francesco.agosta/applications/hdf5/lib"

EXE="$ROOT/build-dmr/iPIC3D"
INPUT="$RUNS/dmr.inp"

# run length and resize schedule (cycle@target process count)
NCYCLES="${DMR_NCYCLES:-10000}"
SCHEDULE="${DMR_SCHEDULE:-20@1}"

if [[ ! -x "$EXE" ]]; then
    echo "Executable not found: $EXE (build with USE_DMR=ON)" >&2
    exit 1
fi

if [[ -f "$RUNS/save/ConservedQuantities.txt" ]]; then
    echo "Results from a previous run exist in $RUNS/save - move or clean them first." >&2
    exit 1
fi

mkdir -p "$RUNS/save" "$RUNS/restart"

# generate the single input file shared by all generations
set_key() {
    local f=$1 k=$2 v=$3
    if grep -qE "^[[:space:]]*${k}[[:space:]]*=" "$f"; then
        sed -i.bak -E "s|^[[:space:]]*${k}[[:space:]]*=.*|${k} = ${v}|" "$f"
        rm -f "$f.bak"
    else
        printf '%s = %s\n' "$k" "$v" >> "$f"
    fi
}
cp "$TEST_ROOT/inputs/minimal.inp" "$INPUT"
set_key "$INPUT" SaveDirName          "$RUNS/save"
set_key "$INPUT" RestartDirName       "$RUNS/restart"
set_key "$INPUT" RestartSaveDirName   "$RUNS/restart"
set_key "$INPUT" AutoTopology         1        # XLEN = nprocs, per generation
set_key "$INPUT" XLEN "$SLURM_NTASKS"            # ignored: AutoTopology overrides
set_key "$INPUT" YLEN 1
set_key "$INPUT" ZLEN 1
set_key "$INPUT" ncycles              "$NCYCLES" # global end cycle in DMR mode
set_key "$INPUT" DMRSchedule          "$SCHEDULE"
set_key "$INPUT" RestartOutputCycle   0          # checkpoints at resize points only
set_key "$INPUT" CallFinalize          1          # final generation checkpoints at the end
set_key "$INPUT" WriteMethod           shdf5
set_key "$INPUT" FieldOutputCycle      5
set_key "$INPUT" ParticlesOutputCycle  0
set_key "$INPUT" DiagnosticsOutputCycle 5

# host list with slot counts for the initial launch (single node)
HOSTS_WITH_COUNTS=$(scontrol show hostnames $SLURM_JOB_NODELIST | awk -v slots=$SLURM_NTASKS '{print $1":"slots}' | paste -sd, -)

# PRRTE installs its daemon (prted) in a separate prefix from Open MPI; the
# remote nodes are reached over SSH (the DMR wrapper disables the Slurm
# launcher), where no modules are loaded. --prefix gives the non-interactive
# SSH shell the path to prted (RUNPATH resolves its libraries).
PRTE_PREFIX=/opt/share/prrte/4.0.x

echo "=== DMR smoke: initial np=$SLURM_NTASKS schedule='$SCHEDULE' (job $SLURM_JOB_ID) ==="
dmr_wrapper mpirun --prefix $PRTE_PREFIX --host "$HOSTS_WITH_COUNTS" "$EXE" "$INPUT"

echo "=== done; results in $RUNS ==="
echo "generations:"
ls -d "$RUNS"/save/gen* 2>/dev/null || true
echo "last rows of ConservedQuantities.txt:"
tail -n 3 "$RUNS/save/ConservedQuantities.txt"
