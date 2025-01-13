#!/bin/bash

#$ -V
#$ -cwd
#$ -N Vw_sim
#$ -t 1-2500
#$ -tc 20
#$ -l mem_free=250g,s_vmem=350g,h_vmem=450g
#$ -pe smp64 4
#$ -j y
#$ -o /ceph/users/marun/Sex_specific_sel/b_Interim_files/std_out


# std_out on Eddie: /exports/eddie/scratch/msamant/Va_simulations/b_Interim_files/std_out/
# std_out on AC3: /data/obbard/Va_simulations/analyses/b_Interim_files/std_out/


Param=`cat 000_parameter_grid.txt | awk "NR==$SGE_TASK_ID"`

Rscript 0_Sex_specific.R $Param
