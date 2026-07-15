
# Rscript /mnt/c/Users/msamant/Documents/GitHub/HRI_rmfw/4_analysis_plots.R

base_path = "C:/Users/msamant/Documents/GitHub/HRI_rmfw"
output_path = "C:/Users/msamant/Documents/GitHub/HRI_rmfw/Manuscript_files/figures"
options(scipen=999)

################
### Packages ###
################

library(ggplot2)
library(cowplot)
library(latex2exp)

### load data ###

d1 = read.csv(file.path(base_path, "c_Output/combined_data/Set_1_output.csv"), header=T) # Ne = 2500, scale = 0.05
d2 = read.csv(file.path(base_path, "c_Output/combined_data/Set_2_output.csv"), header=T) # Ne = 625, scale = 0.05
d3 = read.csv(file.path(base_path, "c_Output/combined_data/Set_3_output.csv"), header=T) # Ne = 2500, scale = 0.005

### function to make rmf_plots ###

make_rmf_plots = function(d, # data
                          w=6, # width of the plot
                          h=4){ # height of the plot
  
  d$NE_R = as.factor(d$NE*d$R)
  p = ggplot(d, aes(y = covmf/sqrt(male_vA*female_vA), fill = NE_R, x = as.factor(RHO))) +
    theme_bw() + geom_boxplot() + 
    labs(y = TeX(r"($r^{(A)}_{mf,w}$)"), fill = TeX(r"($N_er$)"), x = TeX(r"($\rho$)")) +
    theme(text = element_text(size = 15)) +
    ggtitle(TeX(paste0("$N_e = $", unique(d$NE), ", $E[eta] = $",  unique(d$SCALE)*unique(d$SHAPE)))) + theme(plot.title = element_text(hjust = 0.5))
  
  pdf(file = file.path(output_path, paste0("rmfw_", unique(d$NE), "_", unique(d$SCALE)*unique(d$SHAPE), ".pdf")), onefile = FALSE, h = h, w = w)
  plot(p)
  dev.off()
  
  return(p)
  
}

# Set_1
make_rmf_plots(d1)

# Set_2
make_rmf_plots(d2)

# Set_3
make_rmf_plots(d3)
