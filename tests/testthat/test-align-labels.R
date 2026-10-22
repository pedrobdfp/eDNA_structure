perms_all <- function(n) {
  if (n == 1) return(matrix(1L))
  p <- perms_all(n - 1)
  do.call(rbind, lapply(seq_len(n), function(i) cbind(i, ifelse(p >= i, p + 1L, p))))
}

test_that(".assign_max finds the optimal one-to-one assignment", {
  set.seed(1)
  for (K in 2:6) {
    A <- perms_all(K)
    for (r in 1:50) {
      M <- matrix(rexp(K * K), K)
      if (r %% 3 == 0) M <- round(M)            # ties
      h <- eDNAstructure:::.assign_max(M)
      expect_equal(sort(h), seq_len(K))
      expect_equal(sum(M[cbind(seq_len(K), h)]),
                   max(apply(A, 1, function(p) sum(M[cbind(seq_len(K), p)]))))
    }
  }
})

test_that(".match_chains undoes a whole-chain relabelling", {
  set.seed(2)
  N <- 60; K <- 4
  z <- sample(K, N, replace = TRUE)
  G0 <- diag(K)[z, ] * 0.9 + 0.1 / K
  q  <- c(3, 1, 4, 2)                        # chain 3 names everything differently
  G  <- list(G0, G0, G0[, q], G0)
  cm <- eDNAstructure:::.match_chains(G)
  expect_equal(min(cm$agreement), 1)
  fixed <- lapply(seq_along(G), function(c) G[[c]][, cm$relabel[c, ]])
  ref <- cm$reference
  for (c in seq_along(G)) expect_equal(fixed[[c]], fixed[[ref]])
})

test_that(".match_chains cannot merge genuinely different partitions", {
  set.seed(3)
  N <- 80; K <- 3
  z1 <- sample(K, N, replace = TRUE)
  z2 <- z1; flip <- 1:20; z2[flip] <- (z1[flip] %% K) + 1   # chain 2 regroups 20 samples
  G <- list(diag(K)[z1, ], diag(K)[z2, ])
  cm <- eDNAstructure:::.match_chains(G)
  expect_equal(cm$agreement[2, 1], 60 / 80)
})
