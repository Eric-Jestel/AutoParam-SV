#!/bin/bash 

# argument 1: Q-Chem-input-file
# argument 2: Q-Chem-out-file
# argument 3: -nt

path=/network/rit/lab/ChenRNALab/bin/Q-Chem6.2
source $path/qcenv.sh 
export QCSCRATCH=/tmp/scratch
module load mpi/openmpi-x86_64

$path/bin/qchem -nt $3 $1 $2
