#!/bin/bash

#$ -V
#$ -cwd
#$ -N Set_3		
#$ -t 1-2500
#$ -tc 100
#$ -l h_rt=04:00:00
#$ -l h_vmem=15g
#$ -pe sharedmem 2
#$ -j y
#$ -o ~/std_out/


# std_out on Eddie: ~/std_out/


Param=`cat  000_parameter_grid.txt | awk "NR==$SGE_TASK_ID"`

Rscript 0_Sex_specific.R $Param
