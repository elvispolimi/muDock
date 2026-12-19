#!/bin/bash
#SBATCH --job-name=simplempi
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=1
#SBATCH --exclusive
#SBATCH --output=output.%j.txt

# Load the same toolchain/libraries muDock was built with
source /opt/nfs/home/asbrogio/spack/opt/spack/linux-broadwell/environment-modules-5.7.0-onaxkwusctshhxrjnzq6y3tpihufyy4u/init/bash
module restore mudock

# Use only the internal cluster network (eth1, 192.168.1.x): nodes cannot
# reach each other on eth0 (10.75.4.x), which makes mpirun hang.
export PRTE_MCA_prte_if_include=192.168.1.0/24
export OMPI_MCA_btl_tcp_if_include=192.168.1.0/24

#-l the-molecular-docking-dataset/imbalance.adtmol2 \

# cmake -S . -B build-simgpu -DCMAKE_BUILD_TYPE=Release -DMUDOCK_ENABLE_MPI=ON -DMUDOCK_SIMULATE_GPU=ON
# cmake --build build-simgpu -j
mpirun --bind-to none build-simgpu/application/muDock \
       -p data/1fkb/1fkb_pocket.pdb \
       -l the-molecular-docking-dataset/out_sweep/out_50000/adtmol2/dataset.adtmol2 \
       --score adt \
       --search genetic \
       --population 100 \
       --generations 10 \
       --tournament_len 1 \
       --use CPP:CPU:0-7 \
       > /dev/null


# One worker per MPI rank. --bind-to none keeps the rank's reader/parser threads off a single core.
# mpirun --bind-to none build/application/muDock \
#        -p data/1fkb/1fkb_pocket.pdb \
#        -l the-molecular-docking-dataset/out_sweep/out_50000/adtmol2/dataset.adtmol2 \
#        --score adt \
#        --search genetic \
#        --population 100 \
#        --generations 10 \
#        --tournament_len 1 \
#        --use CPP:CPU:0-7 \
#        > /dev/null