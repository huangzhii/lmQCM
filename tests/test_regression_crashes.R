library(lmQCM)
library(Biobase)

# 1. Full-clique growth (length(remainInd) == 1) does not crash colSums()
W5 <- matrix(0.9, nrow = 5, ncol = 5)
diag(W5) <- 0
C5 <- localMaximumQCM(W5, gamma = 0.55, t = 1, lambda = 1)
stopifnot(length(C5) == 1L, length(C5[[1]]) == 5L, identical(sort(unname(C5[[1]])), 1:5))

# 2. 2-node graph (length(remainInd) == 0 immediately)
W2 <- matrix(c(0, 0.8, 0.8, 0), nrow = 2)
C2 <- localMaximumQCM(W2, gamma = 0.55, t = 1, lambda = 1)
stopifnot(length(C2) == 1L, identical(sort(unname(C2[[1]])), 1:2))

# 3. Empty C or 0 clusters >= minClusterSize returns empty list (no 1:0 crash)
stopifnot(identical(merging_lmQCM(list(), beta = 0.4, minClusterSize = 10), list()))
stopifnot(identical(merging_lmQCM(list(1:5, 6:9), beta = 0.4, minClusterSize = 10), list()))

# 4. normalization = TRUE works under default positiveCorrelation = FALSE (falls back with warning on D < 0)
data(sample.ExpressionSet)
expr <- fastFilter(assayData(sample.ExpressionSet)$exprs, 0.2, 0.2)
res_norm_default <- suppressWarnings(lmQCM(expr, gamma = 0.4, minClusterSize = 3, normalization = TRUE))
res_norm_pos <- lmQCM(expr, gamma = 0.4, minClusterSize = 3, positiveCorrelation = TRUE, normalization = TRUE)
stopifnot(identical(res_norm_default@clusters.id, res_norm_pos@clusters.id))
stopifnot(length(res_norm_default@clusters.id) == 11L)

# 4b. Zero-weight matrix returns empty list instead of self-loop cluster
W0 <- matrix(0, nrow = 4, ncol = 4)
stopifnot(identical(localMaximumQCM(W0), list()))

# 5. Empty top-level lmQCM() result returns valid 0-row QCMObject
res_empty <- lmQCM(expr, gamma = 0.55, minClusterSize = 10, positiveCorrelation = TRUE, normalization = TRUE)
stopifnot(length(res_empty@clusters.id) == 0L,
          length(res_empty@clusters.names) == 0L,
          nrow(res_empty@eigengene.matrix) == 0L,
          ncol(res_empty@eigengene.matrix) == ncol(expr))

# 6. NULL and duplicate rownames do not break eigengene calculation
expr_noname <- unname(expr)
res_noname <- lmQCM(expr_noname, gamma = 0.4, minClusterSize = 3, positiveCorrelation = TRUE, normalization = TRUE)
stopifnot(identical(res_noname@clusters.id, res_norm_pos@clusters.id),
          isTRUE(all.equal(unname(as.matrix(res_noname@eigengene.matrix)),
                           unname(as.matrix(res_norm_pos@eigengene.matrix)))))

expr_dup <- expr
rownames(expr_dup) <- rep("DUP", nrow(expr_dup))
res_dup <- lmQCM(expr_dup, gamma = 0.4, minClusterSize = 3, positiveCorrelation = TRUE, normalization = TRUE)
stopifnot(isTRUE(all.equal(unname(as.matrix(res_dup@eigengene.matrix)),
                           unname(as.matrix(res_norm_pos@eigengene.matrix)))))
