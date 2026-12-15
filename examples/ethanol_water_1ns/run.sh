#!/usr/bin/env bash
# Build and run one independent replica: bash run.sh 1
#SBATCH --job-name=ethanol_msd
#SBATCH --partition=nodes
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=06:00:00
#SBATCH --array=1-3
#SBATCH --output=slurm-%A_%a.out
set -euo pipefail
cd -- "${SLURM_SUBMIT_DIR:-$(dirname -- "${BASH_SOURCE[0]}")}"
replica=${SLURM_ARRAY_TASK_ID:-${1:?replica number}}
gmx=${GMX_BIN:-gmx}; threads=${SLURM_CPUS_PER_TASK:-8}; export OMP_NUM_THREADS=$threads
seed=$((20261214 + replica)); out=output/replica_$replica
mkdir -p "$out"; cp inputs/* "$out"; sed "s/@SEED@/$seed/" mdp/nvt.mdp > "$out/nvt.mdp"
for s in em npt relax production; do cp mdp/$s.mdp "$out"; done
cd "$out"
# Each replica starts from its own random placement and its own velocities.
$gmx insert-molecules -ci ethanol.gro -nmol 20 -box 4.1 4.1 4.1 -seed $seed -radius 0.2 -o solutes.gro
$gmx solvate -cp solutes.gro -cs spc216.gro -maxsol 2000 -o start.gro
previous=start.gro
for s in em nvt npt relax production; do
 cont=(); [[ $s == npt ]] && cont=(-t nvt.cpt); [[ $s == relax ]] && cont=(-t npt.cpt); [[ $s == production ]] && cont=(-t relax.cpt)
 $gmx grompp -f $s.mdp -c $previous -p system.top -o $s.tpr -po $s.out.mdp "${cont[@]}"
 $gmx mdrun -deffnm $s -ntmpi 1 -ntomp "$threads" -nb cpu
 previous=$s.gro
done
