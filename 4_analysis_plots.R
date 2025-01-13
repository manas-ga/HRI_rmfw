base_path = "/mnt/c/Users/msamant/Documents/GitHub/HRI_rmfw"

################
### Packages ###
################

library(ggplot2)
library(cowplot)
library(latex2exp)

### load data ###

d = read.csv(file.path(base_path, "c_Output/Data_rmf_combined.csv"), header=T)

# This the combined data obtained by combining individual output files of each simulation


# Delete row names in every alternate line

d = d[grep("Set_ID", d$Set_ID, invert=TRUE),]

# Change variables to numeric, since they get converted to characters during upstream text manipulation

d$n_sites_female = as.numeric(d$n_sites_female)
d$n_sites_male = as.numeric(d$n_sites_male)
d$female_vA = as.numeric(d$female_vA)
d$male_vA = as.numeric(d$male_vA)
d$covmf = as.numeric(d$covmf)
d$map_length = as.numeric(d$SEQUENCE_LENGTH)*as.numeric(d$R)
d$map_length = factor(d$map_length)

d$rmf = d$covmf/(sqrt(d$female_vA*d$male_vA))
d$n_sites_total = d$n_sites_female + d$n_sites_male
d$MU = factor(d$MU, levels = c("5e-07", "7e-07", "9e-07", "1.1e-06", "1.3e-06"))
d$Interference = d$covmf/d$female_vA*100

################################################
#### Standard histogram (R=1e-07, MU=7e-07) ####
################################################

# plot histogram of rmf when map length = 0.1

d_0.1 = d[d$map_length=="0.1"&d$MU==7e-07,]

rmf_hist_0.1 = ggplot(d_0.1, aes(x=rmf)) + 
  theme_bw() + 
  geom_histogram(binwidth = 0.035, color="black", fill="#B494C5") + 
  theme(text = element_text(size = 18)) + 
  labs(x = TeX(r"(Intersexual additive genetic correlation for fitness  $r_{mf,W}$)")) + 
  geom_vline(xintercept = 0, linewidth = 1.0) +
  geom_vline(xintercept = mean(d_0.1$rmf), linewidth = 1.0, linetype = "dashed")

####################################################
#### Effect of recombination rate (at MU=7e-07) ####
####################################################

d_ml = d[d$MU==7e-07,]

# rmf vs map length (for standard mutation rate = 7e-07)

p_rmf_ml = ggplot(d_ml, aes(y=rmf, x = map_length)) + 
  theme_bw() + 
  geom_boxplot(fill = "#B494C5") + 
  theme(text = element_text(size = 18)) + 
  labs(x = "Map length (M)", y = TeX(r"(Intersexual additive genetic correlation for fitness  $r_{mf,W}$)")) + 
  theme(legend.position="none") 

# n_sites vs map length

p_sites_ml = ggplot(d_ml, aes(y=n_sites_total, x = map_length)) + 
  theme_bw() + 
  geom_boxplot(fill = "#B494C5") + 
  theme(text = element_text(size = 20)) + 
  labs(x = "Map length (M)", y = "Segregating sites") + 
  theme(legend.position="none") 

# female_vA vs map length

p_female_vA_ml = ggplot(d_ml, aes(y=female_vA, x = map_length)) + 
  theme_bw() + 
  geom_boxplot(fill = "#B494C5") + 
  theme(text = element_text(size = 20)) + 
  labs(x = "Map length (M)", y = TeX(r"($V_{f,W}$)")) + 
  theme(legend.position="none")

# male_vA vs map length

p_male_vA_ml = ggplot(d_ml, aes(y=male_vA, x = map_length)) + 
  theme_bw() + 
  geom_boxplot(fill = "#B494C5") + 
  theme(text = element_text(size = 20)) + 
  labs(x = "Map length (M)", y = TeX(r"($V_{m,W}$)")) + 
  theme(legend.position="none")

# COV_mf vs mutation rate

p_covmf_ml = ggplot(d_ml, aes(y=covmf, x = map_length)) + 
  theme_bw() + 
  geom_boxplot(fill = "#B494C5") + 
  theme(text = element_text(size = 20)) + 
  labs(x = "Map length (M)", y = TeX(r"($COV_{mf,W}$)")) + 
  theme(legend.position="none")

# Combining plots of female_vA, male_vA, covmf, seg_sites

p_ml_combined = plot_grid(p_female_vA_ml, p_male_vA_ml, p_covmf_ml, p_sites_ml, nrow = 2, ncol = 2, labels = "AUTO")


# Rate of adaptation vs map length

p_roa_ml = ggplot(d_ml, aes(y=Interference, x = map_length)) +
  theme_bw() +
  geom_boxplot() +
  geom_boxplot(fill = "#B494C5") +
  theme(text = element_text(size = 18)) +
  labs(x = "Map length (M)", y = "Percentage change in the rate of adaptaion in females") +
  scale_y_continuous(breaks = seq(-90, 20, 10)) 

##############################################
#### Effect of mutation rate (at R=1e-07) ####
##############################################

d_mu = d[d$R==1e-07,]

# rmf vs mutation rate (for standard mutation rate = 7e-07)

p_rmf_mu = ggplot(d_mu, aes(y=rmf, x = MU)) + 
  theme_bw() + 
  geom_boxplot(fill = "#B494C5") + 
  theme(text = element_text(size = 18)) + 
  labs(x = "Mutation rate", y = TeX(r"(Intersexual additive genetic correlation for fitness  $r_{mf,W}$)")) + 
  theme(legend.position="none")

# n_sites vs mutation rate

p_sites_mu = ggplot(d_mu, aes(y=n_sites_total, x = MU)) + 
  theme_bw() + 
  geom_boxplot(fill = "#B494C5") + 
  theme(text = element_text(size = 20)) + 
  labs(x = "Mutation rate", y = "Segregating sites") + 
  theme(legend.position="none")

# female_vA vs mutation rate

p_female_vA_mu = ggplot(d_mu, aes(y=female_vA, x = MU)) + 
  theme_bw() + 
  geom_boxplot(fill = "#B494C5") + 
  theme(text = element_text(size = 20)) + 
  labs(x = "Mutation rate", y = TeX(r"($V_{f,W}$)")) + 
  theme(legend.position="none")

# male_vA vs mutation rate

p_male_vA_mu = ggplot(d_mu, aes(y=male_vA, x = MU)) + 
  theme_bw() + 
  geom_boxplot(fill = "#B494C5") + 
  theme(text = element_text(size = 20)) + 
  labs(x = "Mutation rate", y = TeX(r"($V_{m,W}$)")) + 
  theme(legend.position="none")

# COV_mf vs mutation rate

p_covmf_mu = ggplot(d_mu, aes(y=covmf, x = MU)) + 
  theme_bw() + 
  geom_boxplot(fill = "#B494C5") + 
  theme(text = element_text(size = 20)) + 
  labs(x = "Mutation rate", y = TeX(r"($COV_{mf,W}$)")) + 
  theme(legend.position="none")

# Combining plots of female_vA, male_vA, covmf, seg_sites

p_mu_combined = plot_grid(p_female_vA_mu, p_male_vA_mu, p_covmf_mu, p_sites_mu, nrow = 2, ncol = 2, labels = "AUTO")


# Rate of adaptation vs mutation rate

p_roa_mu = ggplot(d_mu, aes(y=Interference, x = MU)) +
  theme_bw() +
  geom_boxplot() +
  geom_boxplot(fill = "#B494C5") +
  theme(text = element_text(size = 18)) +
  labs(x = "Mutation rate", y = "Percentage change in the rate of adaptaion in females") +
  scale_y_continuous(breaks = seq(-50, 30, 10))


### Save plots ###

pdf(file.path(base_path, "c_Output/Fig1_rmf_hist_0.1.pdf"), onefile = F)
rmf_hist_0.1
dev.off()

pdf(file.path(base_path, "c_Output/Fig2_rmf_map_length.pdf"), onefile = F)
p_rmf_ml
dev.off()

pdf(file.path(base_path, "c_Output/Fig3_rmf_mu.pdf"), onefile = F)
p_rmf_mu
dev.off()

pdf(file.path(base_path, "c_Output/Fig4_roa_map_length.pdf"), onefile = F)
p_roa_ml
dev.off()

pdf(file.path(base_path, "c_Output/Fig5_roa_mu.pdf"), onefile = F)
p_roa_mu
dev.off()

pdf(file.path(base_path, "c_Output/FigS1_Combined_map_length.pdf"), onefile = F, w = 11, h = 11)
p_ml_combined
dev.off()

pdf(file.path(base_path, "c_Output/FigS2_Combined_mu.pdf"), onefile = F, w = 11, h = 11)
p_mu_combined
dev.off()




