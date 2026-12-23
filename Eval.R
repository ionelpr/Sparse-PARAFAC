# Eval: performance measures of an estimated solution, given the true component matrices.
# Output, for each mode: cez (c_z), cn (c_n), tcc (t_cc), madpz (m_z), cnz (m_n).

source("unitNorm.R")
require(ThreeWay)

Eval = function(gencp, cpsModBest){
  ### Error of loading-matrix reconstruction
  
  A <- gencp$Atrue; B <- gencp$Btrue; C <- gencp$Ctrue;
  I <- gencp$I; J <- gencp$J; K <- gencp$K; S <- gencp$S;
  Wa <- gencp$Wa; Wb <- gencp$Wb; Wc <- gencp$Wc;
  Aest <- cpsModBest$A; Best <- cpsModBest$B; Cest <- cpsModBest$C;
  Vabc <- cpsModBest$Vabc # squared norms of the components, one row per mode: 3 x S
  
  Wa.est = (Aest != 0)*1
  Wb.est = (Best != 0)*1
  Wc.est = (Cest != 0)*1
  
  perm <- perms(S)
  nperm <- nrow(perm)
  rec <- rep(NA, nperm)
  
  for (np in 1:nperm){
    p <- perm[np,]
    rec[np] <- sum( abs(diag(t(Aest[,p]) %*% A)) / sqrt( diag(gencp$Va) * Vabc[1,p] ) ) / S
  } 
  
  pm <- perm[which.max(rec),]
  
  signs = c()
  for(s in 1:S){
    
    signs[s] = sum( diag( t(Aest[,pm[s]]) %*% A[,s]  / sqrt( gencp$Va[s,s] * Vabc[1,pm[s]] ) ))
    if(signs[s]<0) { Aest[,pm[s]] = -Aest[,pm[s]]; Best[,pm[s]] = -Best[,pm[s]] }
  }
  
  for(s in 1:S){
    
    signs[s] = sum( diag( t(Best[,pm[s]]) %*% B[,s]  / sqrt( gencp$Vb[s,s] * Vabc[2,pm[s]] ) ))
    if(signs[s]<0) {Best[,pm[s]] = -Best[,pm[s]]; Cest[,pm[s]] = -Cest[,pm[s]]}
    
  }
  
  
  # Tucker's Congruence Coefficient (on un-normalized matrices)
  recA.max <- sum((diag(t(Aest[,pm]) %*% A)) / sqrt( diag(gencp$Va) * Vabc[1,pm] ) ) / S
  recB.max <- sum((diag(t(Best[,pm]) %*% B)) / sqrt( diag(gencp$Vb) * Vabc[2,pm] ) ) / S
  recC.max <- sum((diag(t(Cest[,pm]) %*% C)) / sqrt( diag(gencp$Vc) * Vabc[3,pm] ) ) / S

  
  # Correctly estimated zeros (c_z)
  # Using the permutation according to the best rec
  cezA <- (sum(Wa == 0 & Wa.est[,pm] == 0) / sum(Wa==0)) * 100
  cezB <- (sum(Wb == 0 & Wb.est[,pm] == 0) / sum(Wb==0)) * 100
  cezC <- (sum(Wc == 0 & Wc.est[,pm] == 0) / sum(Wc==0)) * 100
  
  # Correctly estimated non-zeros (c_n):
  # percentage of true non-zero scores estimated as non-zero (same permutation as above)
  cnA <- (sum(Wa == 1 & Wa.est[,pm] != 0) / sum(Wa==1)) * 100
  cnB <- (sum(Wb == 1 & Wb.est[,pm] != 0) / sum(Wb==1)) * 100
  cnC <- (sum(Wc == 1 & Wc.est[,pm] != 0) / sum(Wc==1)) * 100

  # Mean absolute difference on the positions of the true non-zeros (m_n in the text)
  cnzA <- mean(abs(unitNorm(A)$M - unitNorm(Aest[,pm])$M)[Wa==1])
  cnzB <- mean(abs(unitNorm(B)$M - unitNorm(Best[,pm])$M)[Wb==1])
  cnzC <- mean(abs(unitNorm(C)$M - unitNorm(Cest[,pm])$M)[Wc==1])
  
  # Mean absolute difference on the positions of the true zeros (m_z in the text)
  
  madpzA <- mean(abs(unitNorm(A)$M - unitNorm(Aest[,pm])$M)[Wa==0])
  madpzB <- mean(abs(unitNorm(B)$M - unitNorm(Best[,pm])$M)[Wb==0])
  madpzC <- mean(abs(unitNorm(C)$M - unitNorm(Cest[,pm])$M)[Wc==0])
  
  out <- list(cezA = cezA, cezB = cezB, cezC = cezC, cnA = cnA, cnB = cnB, cnC = cnC, tccA = recA.max, tccB = recB.max, tccC = recC.max, madpzA = madpzA, madpzB = madpzB, madpzC = madpzC, cnzA = cnzA, cnzB = cnzB, cnzC = cnzC)
  return(out)
}

