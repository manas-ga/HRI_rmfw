# This script verifies the last step in Equation Eq:cov_isserlis (where we prove the expression for Cmfw using the trait based model)
# Number of traits
Nt = 50

gamma_m = matrix(rnorm(Nt^2), Nt, Nt)
gamma_m = gamma_m + t(gamma_m)

gamma_f = matrix(rnorm(Nt^2), Nt, Nt)
gamma_f = gamma_f + t(gamma_f)

B = matrix(rnorm(Nt^2), Nt, Nt)

a1 = 0
a2 = 0

for(i in 1:Nt){
  for (j in 1:Nt){
    for (k in 1:Nt){
      for (l in 1:Nt){
        a1 = a1 + gamma_f[i,j]*gamma_m[k,l]*B[i,k]*B[j,l]
        a2 = a2 + gamma_f[i,j]*gamma_m[k,l]*B[i,l]*B[j,k]
      }
    }
  }
}

a3 = sum(diag(gamma_f%*%B%*%gamma_m%*%t(B)))

a1
a2
a3



