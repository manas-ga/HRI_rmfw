# Rscript /mnt/c/Academics/Post-doc/Sex_specific_sel/Misc_scripts/ssl_param.R

########################################################################
##### Script to write a text file containing the grid of parameters ####
########################################################################

# Col 1 = R

nsims = 50
MU_list = c(5e-7, 7e-7, 9e-7, 1.1e-6, 1.3e-6)
R_list = c(1e-9, 1e-8, 1e-7, 1e-6, 1e-5)

param_matrix = matrix(NA, nrow = length(MU_list)*length(R_list), ncol = 2)

# Col 1 (recombination rate)

param_matrix[,1] = rep(R_list)

# Col 2 (mutation rate)

count = 1

for (MU in MU_list){
  for (R in R_list){
    param_matrix[count, 2] = MU
    count = count + 1
    
  }
}

param_matrix_full = c()


# Repeat param_matrix nsims times

for (i in 1:nsims){
  param_matrix_full = rbind(param_matrix_full, param_matrix)
}




write.table(param_matrix_full, file = "/mnt/c/Academics/Post-doc/Sex_specific_sel/000_parameter_grid.txt", sep = " ", col.names = FALSE, row.names = FALSE)
