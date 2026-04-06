library(leafcutter)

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
