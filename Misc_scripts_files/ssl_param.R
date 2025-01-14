# Rscript /mnt/c/Users/msamant/Documents/GitHub/HRI_rmfw/Misc_scripts_files/ssl_param.R

########################################################################
##### Script to write a text file containing the grid of parameters ####
########################################################################

# Col 1 = R

nsims = 50

R_list = c(1e-7, 1e-9, 1e-8, 1e-6, 1e-5, 1e-7, 1e-7, 1e-7, 1e-7)
MU_list = c(7e-7, 7e-7, 7e-7, 7e-7, 7e-7, 5e-7, 9e-7, 1.1e-6, 1.3e-6)

param_matrix = cbind(R_list, MU_list)



param_matrix_full = c()


# Repeat param_matrix nsims times

for (i in 1:nsims){
  param_matrix_full = rbind(param_matrix_full, param_matrix)
}




write.table(param_matrix_full, file = "/mnt/c/Users/msamant/Documents/GitHub/HRI_rmfw/000_parameter_grid.txt", sep = " ", col.names = FALSE, row.names = FALSE)
