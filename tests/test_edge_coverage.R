library(lmQCM)
library(Biobase)

# 1. Two overlapping cliques sharing 1 hub gene (node 5)
# Module 1: {1..5}, seed (1, 2) = 0.95; Module 2: {5..10}, unique seed (5, 6) = 0.88
W <- matrix(0, nrow = 10, ncol = 10)
W[1:4, 1:4] <- 0.90
W[1, 2] <- W[2, 1] <- 0.95
W[5, 1:4] <- W[1:4, 5] <- 0.84
W[5:10, 5:10] <- 0.78
W[6, 7:10] <- W[7:10, 6] <- 0.82
W[5, 6] <- W[6, 5] <- 0.88
diag(W) <- 0

C_legacy <- localMaximumQCM(W, gamma = 0.55, t = 1, lambda = 1)
C_edge   <- localMaximumQCM(W, gamma = 0.55, t = 1, lambda = 1, edgeCoverage = TRUE)
stopifnot(length(C_legacy) == 1L, identical(sort(unname(C_legacy[[1]])), 1:5))
stopifnot(length(C_edge) == 2L,
          identical(sort(unname(C_edge[[1]])), 1:5),
          identical(sort(unname(C_edge[[2]])), 5:10))

# 2. Seed edge (5, 6) bridging two different earlier modules {1..5} and {6..10}
W2 <- matrix(0, nrow = 13, ncol = 13)
W2[1:4, 1:4] <- 0.91; W2[1, 2] <- W2[2, 1] <- 0.96
W2[5, 1:4] <- W2[1:4, 5] <- 0.86
W2[7:10, 7:10] <- 0.90; W2[9, 10] <- W2[10, 9] <- 0.94
W2[6, 7:10] <- W2[7:10, 6] <- 0.85
W2[c(5, 6, 11, 12, 13), c(5, 6, 11, 12, 13)] <- 0.80
W2[5, 11:13] <- W2[11:13, 5] <- 0.83
W2[6, 11:13] <- W2[11:13, 6] <- 0.83
W2[5, 6] <- W2[6, 5] <- 0.89
diag(W2) <- 0

C2_legacy <- localMaximumQCM(W2, gamma = 0.55, t = 1, lambda = 1)
C2_edge   <- localMaximumQCM(W2, gamma = 0.55, t = 1, lambda = 1, edgeCoverage = TRUE)
stopifnot(length(C2_legacy) == 2L, length(C2_edge) == 3L)
stopifnot(identical(sort(unname(C2_edge[[3]])), c(5L, 6L, 11L, 12L, 13L)))

# 3. Invalid edgeCoverage values raise an explicit error
err_na <- tryCatch(localMaximumQCM(W, edgeCoverage = NA), error = function(e) e)
stopifnot(inherits(err_na, "error"))
err_num <- tryCatch(localMaximumQCM(W, edgeCoverage = 1), error = function(e) e)
stopifnot(inherits(err_num, "error"))

# 4. Top-level lmQCM() preserves default output when edgeCoverage = FALSE
#    and forwards edgeCoverage = TRUE end-to-end on a real expression matrix
data(sample.ExpressionSet)
expr <- fastFilter(assayData(sample.ExpressionSet)$exprs, 0.2, 0.2)
res_default <- lmQCM(expr)
res_false   <- lmQCM(expr, edgeCoverage = FALSE)
stopifnot(identical(res_default@clusters.id, res_false@clusters.id))

H <- qr.Q(qr(diag(12) - 1/12))[, 1:11]
f1 <- H[, 1]
f2 <- 0.55 * H[, 1] + sqrt(1 - 0.55^2) * H[, 2]
g5 <- 0.62 * f1 + 0.55 * f2; g5 <- g5 / sqrt(sum(g5^2))
E <- rbind(
  g1  = 0.96 * f1 + 0.28 * H[, 3],
  g2  = 0.96 * f1 + 0.27 * H[, 3] + 0.07 * H[, 4],
  g3  = 0.94 * f1 + 0.34 * H[, 5],
  g4  = 0.94 * f1 + 0.34 * H[, 6],
  g5  = g5,
  g6  = 0.45 * g5 + 0.89 * f2,
  g7  = 0.88 * f2 + 0.47 * H[, 7],
  g8  = 0.88 * f2 + 0.47 * H[, 8],
  g9  = 0.88 * f2 + 0.47 * H[, 9],
  g10 = 0.88 * f2 + 0.47 * H[, 10]
)
colnames(E) <- paste0("S", 1:12)
res_E_false <- lmQCM(E, gamma = 0.55, minClusterSize = 4, positiveCorrelation = TRUE, edgeCoverage = FALSE)
res_E_true  <- lmQCM(E, gamma = 0.55, minClusterSize = 4, positiveCorrelation = TRUE, edgeCoverage = TRUE)
stopifnot(length(res_E_false@clusters.id) == 1L,
          length(res_E_true@clusters.id) == 2L,
          nrow(res_E_true@eigengene.matrix) == 2L)
