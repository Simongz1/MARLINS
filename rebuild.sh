#!/bin/bash -l
n=$1
ml purge
ml conda
conda activate moose
unset CPATH
make -j $n
