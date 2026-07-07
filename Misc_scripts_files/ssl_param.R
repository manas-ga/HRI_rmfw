# Rscript /mnt/c/Users/msamant/Documents/GitHub/HRI_rmfw/Misc_scripts_files/ssl_param.R

########################################################################
##### Script to write a text file containing the grid of parameters ####
########################################################################

# Arg 1 = NE_R
# Arg 2 = RHO

nsims = 30 # Number of simulations for each parameter combination

# Different levels of the two parameters
#NE_R_list = c(1e-5, 1e-4, 1e-3, 1e-2, 1e-1)
#RHO_list = c(0.8, 0.9, 1.0, 1.1, 1.2)

NE_R_list = c(1e-5)
RHO_list = c(0.8)

# Create a full factorial grid of these two params
param_matrix = lapply(RHO_list, FUN = function(x){data.frame("NE_R_list" = NE_R_list, "RHO_list" = x)})
param_matrix = do.call(rbind, param_matrix)

# Repeat this grid nsims times
param_matrix_full = lapply(1:nsims, FUN = function(x){param_matrix})
param_matrix_full = do.call(rbind, param_matrix_full)

write.table(param_matrix_full, file = "/mnt/c/Users/msamant/Documents/GitHub/HRI_rmfw/000_parameter_grid.txt", sep = " ", col.names = FALSE, row.names = FALSE)
