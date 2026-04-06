library(leafcutter)

test_dirichlet_multinomial_glm_mc <- function() {

  N=100 # number of samples
  depth=50 # number in each sample
  K=4 # number of classes
  P=3 # number of covariates

  softmax=function(g) exp(g)/sum(exp(g))

  beta=matrix(rnorm(K*P),K,P) # true coefficient matrix
  x=lapply(1:N, function(g) runif(P)) # covariates
  # observed counts
  y=lapply(x, function(g) rmultinom(1, depth, softmax(beta %*% g))) 
  y=t(do.call(cbind,y)) 
  x=do.call(rbind,x)
  
  an=dirichlet_multinomial_anova_mc(x,x[,1:2],y,robust=F)

  an=dirichlet_multinomial_anova_mc(x,x[,1:2],y,robust=T)
  
  # check result looks reasonable
  #plot( as.numeric(beta), as.numeric(dm$beta) )
  #abline(0,1)
}

test_dirichlet_multinomial_glm_mc()

test_dirichlet_multinomial_glm <- function() {

  N=100 # number of samples
  depth=50 # number in each sample
  K=4 # number of classes
  P=3 # number of covariates

  softmax=function(g) exp(g)/sum(exp(g))

  beta=matrix(rnorm(K*P),K,P) # true coefficient matrix
  x=lapply(1:N, function(g) runif(P)) # covariates
  # observed counts
  y=lapply(x, function(g) rmultinom(1, depth, softmax(beta %*% g))) 
  y=t(do.call(cbind,y)) 
  x=do.call(rbind,x)
  dm=dirichlet_multinomial_glm(x,y)
  
  # check result looks reasonable
  #plot( as.numeric(beta), as.numeric(dm$beta) )
  #abline(0,1)
}


testbbglm=function() {
  nsamp=100
  ns=rpois(nsamp,lambda=10)
  ys=rbinom(nsamp,ns,logistic(.3+.3*rnorm(nsamp)))
  xNull=cbind(numeric(nsamp)+1)
  xFull=cbind(xNull,runif(nsamp))
  betaBinomialGLM(ys,ns,xFull,xNull)
}

compare_bb_and_dm=function() {
  set.seed(1)
  nsamp=100
  ns=rpois(nsamp,lambda=10)
  ys=rbinom(nsamp,ns,logistic(.3+.3*rnorm(nsamp)))
  y=cbind(ys,ns-ys)
  xNull=cbind(numeric(nsamp)+1)
  xFull=cbind(xNull,runif(nsamp))
  
  dm_fit=dirichlet_multinomial_anova(xFull,xNull,y)
  bb_fit=betaBinomialGLM(ys,ns,xFull,xNull)
  
  stopifnot( abs( (dm_fit$fit_full$par$conc - bb_fit$concUnderFull)/dm_fit$fit_full$par$conc ) < 1e-2 )
  stopifnot( abs( (dm_fit$fit_null$par$conc - bb_fit$concUnderNull)/dm_fit$fit_null$par$conc ) < 1e-2 )
  stopifnot( abs( dm_fit$loglr - bb_fit$loglr[1] ) < 1e-3 )
}


test_differential_splicing_multi <- function() {
  set.seed(1)
  N=30
  depth=50
  K=4

  # 3 groups
  x = factor(rep(c("A", "B", "C"), each=10))

  # counts for 1 cluster
  beta0 = rnorm(K)
  betaB = c(2, -2, 0, 0)
  betaC = c(-2, 2, 0, 0)

  counts = matrix(0, K, N)
  for(i in 1:N) {
    g = if(x[i]=="A") beta0 else if(x[i]=="B") beta0+betaB else beta0+betaC
    prob = exp(g)/sum(exp(g))
    counts[,i] = rmultinom(1, depth, prob)
  }

  rownames(counts) = paste0("chr1:100:", 200+1:K, ":clu1")
  colnames(counts) = paste0("sample", 1:N)

  res = differential_splicing_multi(counts, x)
  stopifnot(!is.null(res))
  stopifnot(res[[1]]$lrtp < 1e-3)

  es = leaf_cutter_effect_sizes_multi(res)
  stopifnot(nrow(es) == K)
  stopifnot(all(c("baseline", "logef_B", "deltapsi_B", "logef_C", "deltapsi_C") %in% colnames(es)))

  cat("test_differential_splicing_multi passed\n")
}

test_differential_splicing_multi()
