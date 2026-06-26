rm(list = ls())
library(ggplot2)
library(matlib)
# Two locus system
# Locus 1 is female biased
# Locus 2 is male biased

f = 0.01 # effect size in females at locus 1
m = 0.01 # effect size in males in locus 2

# rho determines the degree of sex-bias (rho=1: greatest bias = complete sex-limited expression; rho = 0: no bias)

rho = 0.5

# Construct the sex-specific alphas

alpha_f = c(f, (1-rho)*m)
alpha_m = c((1-rho)*f, m)

# We assume that both loci are at the same diversity pq/2

div1 = 0.1
div2 = 0.1
D = -0.09

# Construct L

L = matrix(c(div1, D, D, div2), 2, 2)

if(! D^2 < div1*div2){stop("L is not positive definite")}




cmf = t(alpha_f)%*%L%*%alpha_m
cmf

vf = t(alpha_f)%*%L%*%alpha_f
vm = t(alpha_m)%*%L%*%alpha_m

rmf = cmf/sqrt(vf*vm)

eigenL = eigen(L)
V = eigenL$vectors

# We want for representation purposes for the first element of both eigenvectors to be positive
# Check whether this is true, if not multiply by -1

V[,1] = if(V[1,1]>0){V[,1]}else{-V[,1]}
V[,2] = if(V[1,2]>0){V[,2]}else{-V[,2]}



Lambda = diag(eigenL$values)
Lambda_1_2 = diag(sqrt(eigenL$values))

alpha_f_proj1 = c(t(V)%*%alpha_f)
alpha_m_proj1 = c(t(V)%*%alpha_m)

alpha_f_proj2 = c(Lambda_1_2%*%alpha_f_proj1)
alpha_m_proj2 = c(Lambda_1_2%*%alpha_m_proj1)

theta = acos(sum(alpha_f*alpha_m)/sqrt(sum(alpha_f*alpha_f)*sum(alpha_m*alpha_m)))*180/pi
phi = acos(sum(alpha_f_proj2*alpha_m_proj2)/sqrt(sum(alpha_f_proj2*alpha_f_proj2)*sum(alpha_m_proj2*alpha_m_proj2)))*180/pi

#p = ggplot() + theme_bw() + geom_point(data = as.data.frame(y = alpha_f[2], x = alpha_f[1]), mapping = aes(y=y, x = x))

# For plotting
# Multiply eigenvectors by the correponding square rooted eigenvalue
# Also divide by a factor of 10

V1 = V[,1]*sqrt(eigenL$values[1])
V2 = V[,2]*sqrt(eigenL$values[2])


# Plot original alpha_m and alpha_f
plot(c(-0.02, 0.02), c(-0.02, 0.02), type = "n", xlab = "Locus 1", ylab = "Locus 2", asp = 1)
abline(h = 0, v = 0, col = "gray", lty = 2) # Add coordinate axes
vectors(rbind(alpha_f, alpha_m, V1, V2), col = c("red", "blue", "black", "black"), lwd =1, cex.lab = 0.75, labels = c(expression(alpha[f]), expression(alpha[m])))

# Plot rotated alpha_m and alpha_f
plot(c(-0.02, 0.02), c(-0.02, 0.02), type = "n", xlab = "Eigenvector 1", ylab = "Eigenvector 2", asp = 1)
abline(h = 0, v = 0, col = "gray", lty = 2) # Add coordinate axes
vectors(rbind(alpha_f_proj1, alpha_m_proj1), col = c("red", "blue"), lwd =1, cex.lab = 0.75, labels = c(expression(alpha[f]^"'"), expression(alpha[m]^"'")))

# Plot rotated and scaled alpha_m and alpha_f
plot(c(-0.003, 0.003), c(-0.003, 0.003), type = "n", xlab = "Eigenvector 1", ylab = "Eigenvector 2", asp = 1)
abline(h = 0, v = 0, col = "gray", lty = 2) # Add coordinate axes
vectors(rbind(alpha_f_proj2, alpha_m_proj2), col = c("red", "blue"), lwd =1, cex.lab = 0.75, labels = c(expression(alpha[f]^"''"), expression(alpha[m]^"''")))

rmf
theta
phi
