#!/bin/bash

#$ -V
#$ -cwd
#$ -N TEST		
#$ -t 1-300
#$ -tc 30
#$ -l h_rt=00:20:00
#$ -l h_vmem=10g
#$ -pe sharedmem 2
#$ -j y
#$ -o ~/std_out/


# std_out on Eddie: ~/std_out/


Param=`cat  000_parameter_grid.txt | awk "NR==$SGE_TASK_ID"`

Rscript 0_Sex_specific.R $Param
