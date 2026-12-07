rm(list = ls())

library(ggplot2)
library(matlib)
library(latex2exp)

### On Manas's PC

if(Sys.info()["nodename"]=="SCE-BIO-C06645"){
  
  if(Sys.info()["sysname"]=="Linux"){
    
    base_path = "/mnt/c/Users/msamant/Documents/GitHub/HRI_rmfw" ## Local Wsl
    file_storage_path = base_path
    output_path = file.path(base_path, "Manuscript_files/figures")
    
  }else{
    
    base_path = "C:/users/msamant/Documents/GitHub/HRI_rmfw" ## Local windows
    file_storage_path = base_path
    output_path = file.path(base_path, "Manuscript_files/figures")
  }
  
}




############################################
### Plot the condition for negative Cmfw ###
############################################

# Two locus system
# Locus 1 is female biased
# Locus 2 is male biased

npoints = 10000
rho = seq(-1,1, length=npoints)

# We assume that both loci are at the same diversity pq/2
l1 = 0.01 # Diagonal element 1 of L
l2 = 0.01 # Diagonal element 2 of L

af = 0.01 # effect size in females at locus 1 
am = 0.01 # effect size in males in locus 2

maxD = sqrt(l1*l2) # Maximum theoretical limit for D

D12 = -(rho)*(l1*af/am + l2*am/af)/((rho)^2 + 1) # Theoretical condition for negative Cmfw (Equation 16)

# Identify points which correspond to either SA or SC selection and also lie within the bounds for D12
SA_rho = which(rho<0&D12>-maxD)
SC_rho = which(rho>0&D12<maxD)

pdf(file.path(output_path,"Cmfw_negative_condition.pdf"), onefile = FALSE, w = 5, h = 5)

plot(D12 ~ rho, cex = 0.00001, xlab = expression("SA selection" %<-% rho %->% "SC selection"), ylab = expression(D[12]))
polygon(x = c(rho[SA_rho], 0), y = c(D12[SA_rho], maxD), col = "blue", density = 20, lty = 4)
polygon(x = c(rho[SC_rho], 0), y = c(D12[SC_rho], -maxD), col = "red", density = 20, lty = 4)
abline(-maxD, 0, lty = 2, lwd = 2)
abline(maxD, 0, lty = 2, lwd = 2)
abline(v=0, lty = 1, lwd = 1, col = "grey")
abline(h=0, lty = 1, lwd = 1, col = "grey")

points(D12 ~ rho, cex = 0.00001, xlab = expression(rho), ylab = expression(D[12]))



# plot two example points to be explored in more detail below
D_examples = c(-0.005, 0.005)
rho_examples = c(0.2, -0.2)
points(y=D_examples, x=rho_examples, pch = 16)
dev.off()

##############################################
### geometric plots for a specific example ###
##############################################



####################################################
### Define a function for making geometric plots ###
####################################################

geometric_plots_rmf = function(l1=l1, l2=l2, # genetic diversities at the two loci
                               af, 
                               am, 
                               rho, # degree of sex bias (rho=1: greatest bias = complete sex-limited expression; rho = 0: no bias; rho>1: sexual antagonism)
                               D,
                               labels # a vector of three labels for the tree plots
                               ){

# Construct the sex-specific alphas

alpha_f = c(af, (rho)*am)
alpha_m = c((rho)*af, am)

# Construct L

L = matrix(c(l1, D, D, l2), 2, 2)

if(! D^2 < l1*l2){stop("L is not positive definite")}

cmf = t(alpha_f)%*%L%*%alpha_m
cmf

cmf_genic = sum(alpha_f*diag(L)*alpha_m)
cmf_LD = cmf - cmf_genic

vf = t(alpha_f)%*%L%*%alpha_f
vm = t(alpha_m)%*%L%*%alpha_m

rmf = cmf/sqrt(vf*vm)

eigenL = eigen(L)
V = eigenL$vectors
Lambda = eigenL$values


# We want for representation purposes for the first element of both eigenvectors to be positive
# Check whether this is true, if not multiply by -1

V[,1] = if(V[1,1]>0){V[,1]}else{-V[,1]}
V[,2] = if(V[1,2]>0){V[,2]}else{-V[,2]}

# After this step two eigenvectors are in the first (V_B) and the fourth (V_A) quadrant.
# Again for representation purposes, we want the eigenvector in the fourth quadrant V_A to become the x-axis of the rotated coordinate system 

# II.I
#......
#III.IV

# If V1 is in the first quadrant (i.e. V1 == V_B), swap the order of V1 and V2 as well as lambda1 and lambda2

if(prod(eigenL$vectors[,1])>0){
  V = cbind(V[,2], V[,1])
  Lambda = c(Lambda[2], Lambda[1])
  
}



Lambda_1_2 = diag(sqrt(Lambda))

alpha_f_proj1 = c(t(V)%*%alpha_f)
alpha_m_proj1 = c(t(V)%*%alpha_m)

alpha_f_proj2 = c(Lambda_1_2%*%alpha_f_proj1)
alpha_m_proj2 = c(Lambda_1_2%*%alpha_m_proj1)

theta = acos(sum(alpha_f*alpha_m)/sqrt(sum(alpha_f*alpha_f)*sum(alpha_m*alpha_m)))*180/pi
phi = acos(sum(alpha_f_proj2*alpha_m_proj2)/sqrt(sum(alpha_f_proj2*alpha_f_proj2)*sum(alpha_m_proj2*alpha_m_proj2)))*180/pi

# For plotting
# Multiply eigenvectors by the corresponding square rooted eigenvalue

V1 = V[,1]*sqrt(eigenL$values[1])
V2 = V[,2]*sqrt(eigenL$values[2])



### plot A ###

# Plot original alpha_m and alpha_f
plot(c(-0.02, 0.02), c(-0.02, 0.02), type = "n", xlab = "Locus 1", ylab = "Locus 2", asp = 1, cex.lab = 2, cex.axis = 2, main = TeX(paste0("\\theta = ", round(theta, 2))), cex.main = 2)
abline(h = 0, v = 0, col = "darkgray", lty = 3) # Add coordinate axes
vectors(rbind(alpha_f, alpha_m), col = c("black", "black"), lwd =1, cex.lab = 3, labels = c(expression(alpha[f]), expression(alpha[m])))
vectors(rbind(V1, V2), col = c("darkgray", "darkgray"), lwd =1, cex.lab = 3, labels = c(expression(V[1]), expression(V[2])), lty=5)
mtext(labels[1], side = 3, line = 1, adj = -0.18, cex = 2, font = 2)


### plot B ###

# Plot rotated and scaled alpha_m and alpha_f
plot(c(-0.002, 0.002), c(-0.002, 0.002), type = "n", xlab = TeX(paste0("Eigenvector A ($\\lambda_A = $", Lambda[1], ")")), ylab = TeX(paste0("Eigenvector B ($\\lambda_B = $", Lambda[2], ")")), asp = 1, cex.lab = 2, cex.axis = 2, main = TeX(paste0("\\varphi = ", round(phi, 2))), cex.main = 2)
abline(h = 0, v = 0, col = "darkgray", lty = 5) # Add coordinate axes

vectors(rbind(alpha_f_proj1/5, alpha_m_proj1/5), col = c("black", "black"), lwd =1, cex.lab = 3, labels = c(expression(alpha[f]^"'"), expression(alpha[m]^"'")))

vectors(rbind(alpha_f_proj2, alpha_m_proj2), col = c("darkgrey", "darkgrey"), lwd =1, cex.lab = 3, labels = c(expression(alpha[f]^"''"), expression(alpha[m]^"''")))
mtext(labels[2], side = 3, line = 1, adj = -0.18, cex = 2, font = 2)


### plot C ###

barplot(height = c(cmf_genic, cmf_LD, cmf), names.arg = c(expression(C["mf,w"]^"(a)"), expression(C["mf,w"]^"(d)"), expression(C["mf,w"]^"(A)")), density = 20, width = 0.2, xlim = c(0,1), space = 0.5, cex.lab = 1.6, cex.axis = 1.8, cex.names = 2.5, las = 2)
abline(0,0, lty = 1)
mtext(labels[3], side = 3, line = 1, adj = -0.18, cex = 2, font = 2)


return(list(rmf = rmf, theta=theta, phi=phi, cmf_genic=cmf_genic, cmf_LD=cmf_LD, cmf=cmf))


}

pdf(file.path(output_path, paste0("Cmfw_geometric.pdf")), w = 15, h = 12)

par(mfrow = c(2,3),
    mar = c(10, 5, 5, 5),   # inner margins (each plot)
    oma = c(1, 1, 5, 1))

# We select a specific case in the above case

# rho determines the degree of sex-bias (rho=1: greatest bias = complete sex-limited expression; rho = 0: no bias; rho>1: sexual antagonism)

### Example 1:
# Sexually concordant selection with negative LD

geometric_plots_rmf(l1 = l1, l2 = l2, af = af, am = am, rho = rho_examples[1], D = D_examples[1], labels = c("A", "B", "C"))

### Example 2:
# Sexually antagonistic selection with negative LD

geometric_plots_rmf(l1 = l1, l2 = l2, af = af, am = am, rho = rho_examples[2], D = D_examples[2], c("D", "E", "F"))

## Add row titles
mtext("Sexually concordant selection & negative LD", side = 3, outer = TRUE,
      line = 1, adj = 0.5, cex = 2.5, font = 2)


mtext("Sexually antagonistic selection & positive LD", side = 1, outer = TRUE,  line = -44, adj = 0.5, cex = 2.5, font = 2)

dev.off()
