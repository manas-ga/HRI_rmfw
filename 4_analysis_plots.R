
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

d1 = read.csv(file.path(base_path, "Manuscript_files/combined_data/Set_1_output.csv"), header=T) # Ne = 2500, scale = 0.05
d2 = read.csv(file.path(base_path, "Manuscript_files/combined_data/Set_2_output.csv"), header=T) # Ne = 625, scale = 0.05
d3 = read.csv(file.path(base_path, "Manuscript_files/combined_data/Set_3_output.csv"), header=T) # Ne = 2500, scale = 0.005
d4 = read.csv(file.path(base_path, "Manuscript_files/combined_data/Set_4_output.csv"), header=T) # Ne = 8000, scale = 0.05

# combine the data with large effect sizes
d_main = rbind(d1, d2, d4)

### function to make rmf_plots ###

make_rmf_plots = function(d, # data
                          font_size = 15,
                          labels){ # a vector of three labels (eg. c("A", "B", "C"))
  
  d$NE_R = as.factor(d$NE*d$R)
  
  # remove simulations with extremely low recombination rates
  
  d = d[d$NE_R!="0.00001",]
  
  d$rmf = d$covmf/sqrt(d$male_vA*d$female_vA)
  d$rmf_genic = d$covmf_genic/sqrt(d$male_vA_genic*d$female_vA_genic)
  
  ################
  ### rmf plot ###
  ################
  
  p_rmf = ggplot(d, aes(y = rmf, fill = NE_R, x = as.factor(RHO))) +
    theme_bw() + geom_boxplot() + 
    labs(y = TeX(r"($r^{(A)}_{mf,w}$)"), fill = TeX(r"($N_er$)"), x = TeX(r"($\rho$)")) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    theme(text = element_text(size = font_size)) + theme(legend.position = "bottom")
  
  
  #######################################
  ### Median genic/genetic covariance ###
  #######################################
  
  # averaged Cmf for each treatment
  d_av = aggregate(cbind(covmf, covmf_genic) ~ NE_R + RHO + NE, data = d, FUN = median)
  # paste cmf and cmf_genic one below another
  
  d_av = data.frame("NE_R" = d_av$NE_R,
                    "RHO" = d_av$RHO,
                    "NE" = d_av$NE,
                    "median_cmf" = c(d_av$covmf, d_av$covmf_genic),
                    "type" = c(rep("genetic", nrow(d_av)), rep("genic", nrow(d_av))))
  
  
  p_cmf_med = ggplot(d_av, aes(y = median_cmf, x = RHO, color = NE_R, shape = type, group = NE_R)) +
    theme_bw() + geom_point(position = position_dodge(width = 0.1), size = 2) + 
    geom_line(aes(group = interaction(RHO, NE_R)), position = position_dodge(width = 0.1)) +
    labs(y = TeX(r"(Median $C^{(A)}_{mf,w}$ or $C^{(a)}_{mf,w}$)"), color = TeX(r"($N_er$)"), x = TeX(r"($\rho$)")) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    theme(text = element_text(size = font_size)) + theme(legend.position = "bottom")
  
 
  #########################
  ### Negative fraction ###
  #########################
  
  # function
  
  calc_negative_fraction= function(v){ # v is a vector of reals
                         return(sum(v<0)/length(v))
  }
  
  # Aggregate data for NE, RHO and NE_R
  d_neg = aggregate(covmf ~ NE_R + RHO + NE, data = d, FUN = calc_negative_fraction)
  
  p_neg = ggplot(d_neg, aes(y = covmf, x = RHO, color = NE_R)) +
    theme_bw() + 
    geom_point(position = position_dodge(width = 0.05), size = 2) +
    theme(text = element_text(size = font_size)) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    labs(y = TeX(r"(Fraction sims with $r^{(A)}_{mf,w}<0$)"), color = TeX(r"($N_er$)"), x = TeX(r"($\rho$)")) + theme(legend.position = "bottom")
  

  p_rmf
  p_cmf_med
  p_neg
  
  #########################
  ### combine the plots ###
  #########################
  
  p = plot_grid(p_rmf + theme(legend.position = "none"), #
                p_cmf_med + theme(legend.position = "none"), 
                p_neg + theme(legend.position = "none"), 
                ncol = 3, labels = labels)
  
  # title
  title = ggdraw() + draw_label(TeX(paste0("$N_e = $", unique(d$NE), ", $E[eta] = $",  unique(d$SCALE)*unique(d$SHAPE))), hjust = 0.5, size = font_size*1.5)
  
  # Extract legend
  
  legend = get_plot_component(p_cmf_med + guides(color = guide_legend(nrow = 1)) + theme(legend.position = "bottom"), "guide-box-bottom") 
  
  # Add title and legend
  p = plot_grid(title, p, ncol = 1, rel_heights = c(0.1,1))
  
 
  return(list(plot=p, legend=legend))
  
}



# Set 2: Ne = 625, scale = 0.05
p2 = make_rmf_plots(d2, labels = c("A", "B", "C"))

# Set 1: Ne = 2500, scale = 0.05
p1 = make_rmf_plots(d1, labels = c("A", "B", "C"))

# Set 4: Ne = 8000, scale = 0.05
p4 = make_rmf_plots(d4, labels = c("D", "E", "F"))

# Set 3: Ne = 2500, scale = 0.005
p3 = make_rmf_plots(d3, labels = c("D", "E", "F"))



p_combined_main = plot_grid(p2$plot, p4$plot, p1$legend, ncol = 1, rel_heights = c(1,1,0.1))

p_combined_supp = plot_grid(p1$plot, p3$plot, p1$legend, ncol = 1, rel_heights = c(1,1,0.1))



pdf(file = file.path(output_path, "main_rmfw_plot.pdf"), onefile = FALSE, h = 8, w = 12)
plot(p_combined_main)
dev.off()

pdf(file = file.path(output_path, "supp_rmfw_plot.pdf"), onefile = FALSE, h = 8, w = 12)
plot(p_combined_supp)
dev.off()



