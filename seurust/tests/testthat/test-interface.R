test_that("fast_dist accepts integer and double neighbor ids", {
  set.seed(3)
  x <- matrix(rnorm(40), nrow = 10)
  y <- matrix(rnorm(60), nrow = 15)
  n_int <- lapply(1:10, function(i) sample.int(15, 5))
  names(n_int) <- paste0("cell", 1:10)
  n_dbl <- lapply(n_int, as.double)

  got_int <- seurust::fast_dist(x, y, n_int)
  got_dbl <- seurust::fast_dist(x, y, n_dbl)
  expect_identical(got_int, got_dbl)
  expect_named(got_int, names(n_int))
  expect_equal(got_int[[2]], sqrt(colSums((t(y[n_int[[2]], ]) - x[2, ])^2)))

  expect_identical(seurust::fast_dist(x, y, n_int[1:3]), list())
  expect_error(seurust::fast_dist(x, y, c(list(16L), n_int[-1])), "outside")
  expect_error(seurust::fast_dist(x, y, c(list(NA_integer_), n_int[-1])), "outside")
})

test_that("fast_dist matches Seurat for integer and double ids", {
  seurat_fast_dist <- seurat_native("fast_dist")
  set.seed(4)
  x <- matrix(rnorm(80), nrow = 20)
  y <- matrix(rnorm(100), nrow = 25)
  n_int <- lapply(1:20, function(i) sample.int(25, 6))
  expect_equal(seurust::fast_dist(x, y, n_int), seurat_fast_dist(x, y, n_int), tolerance = 1e-12)
  n_dbl <- lapply(n_int, as.double)
  expect_equal(seurust::fast_dist(x, y, n_dbl), seurat_fast_dist(x, y, n_dbl), tolerance = 1e-12)
})

test_that("GraphToNeighborHelper reads neighbors from rows", {
  g <- Matrix::sparseMatrix(
    i = c(1, 1, 2, 2, 3, 3),
    j = c(2, 3, 1, 3, 1, 2),
    x = c(0.5, 0.2, 0.9, 0.1, 0.3, 0.4),
    dims = c(3, 3)
  )
  out <- seurust::GraphToNeighborHelper(g)
  expect_equal(out[[1]], matrix(c(3, 3, 1, 2, 1, 2), nrow = 3))
  expect_equal(out[[2]], matrix(c(0.2, 0.1, 0.3, 0.5, 0.9, 0.4), nrow = 3))

  ragged <- Matrix::sparseMatrix(i = c(1, 1, 2), j = c(2, 3, 1), x = 1, dims = c(3, 3))
  expect_error(seurust::GraphToNeighborHelper(ragged), "equal number of neighbors")
})

test_that("GraphToNeighborHelper matches Seurat on an asymmetric kNN graph", {
  seurat_helper <- seurat_native("GraphToNeighborHelper")
  g <- knn_graph()$graph
  expect_false(Matrix::isSymmetric(g))
  expect_identical(seurust::GraphToNeighborHelper(g), seurat_helper(g))
})

test_that("RowMergeMatrices accepts both sparse layouts", {
  set.seed(5)
  m1 <- Matrix::rsparsematrix(8, 4, 0.4)
  m2 <- Matrix::rsparsematrix(6, 3, 0.4)
  rn1 <- paste0("g", 1:8)
  rn2 <- paste0("g", 5:10)
  all_rn <- union(rn1, rn2)
  from_csc <- seurust::RowMergeMatrices(m1, m2, rn1, rn2, all_rn)
  from_csr <- seurust::RowMergeMatrices(
    as(m1, "RsparseMatrix"), as(m2, "RsparseMatrix"), rn1, rn2, all_rn
  )
  expect_s4_class(from_csc, "dgCMatrix")
  expect_identical(from_csc, from_csr)
  expect_equal(dim(from_csc), c(10L, 7L))
  expect_equal(as.matrix(from_csc[5:8, 1:4]), as.matrix(m1[5:8, ]))
  expect_equal(as.matrix(from_csc[5:10, 5:7]), as.matrix(m2))

  seurat_merge <- seurat_native("RowMergeMatrices")
  expect_identical(
    from_csc,
    seurat_merge(as(m1, "RsparseMatrix"), as(m2, "RsparseMatrix"), rn1, rn2, all_rn)
  )
})

test_that("DirectSNNToFile returns a dgCMatrix, writes the edge file, and warns deprecated", {
  nn <- cbind(1:60, knn_graph()$idx)
  path <- tempfile(fileext = ".txt")
  path2 <- tempfile(fileext = ".txt")
  on.exit(unlink(c(path, path2)))
  expect_warning(
    snn <- seurust::DirectSNNToFile(nn, prune = 1 / 15, display_progress = FALSE, filename = path),
    "deprecated"
  )
  expect_s4_class(snn, "dgCMatrix")
  expect_identical(snn, seurust::ComputeSNN(nn, prune = 1 / 15))

  edges <- read.delim(path, header = FALSE)
  lower <- Matrix::summary(Matrix::tril(snn, k = -1))
  expect_equal(nrow(edges), nrow(lower))

  expect_warning(
    seurust::WriteEdgeFile(snn, filename = path2, display_progress = FALSE),
    "deprecated"
  )
  expect_identical(readLines(path2), readLines(path))

  storage.mode(nn) <- "integer"
  expect_identical(seurust::ComputeSNN(nn, prune = 1 / 15), snn)
})

test_that("DirectSNNToFile and WriteEdgeFile match Seurat byte-for-byte", {
  skip_if_not_installed("Seurat")
  # Seurat 5.6 dropped this internal entry point. seurust still implements it;
  # the previous test covers that behavior without a Seurat reference.
  if (!exists("DirectSNNToFile", envir = asNamespace("Seurat"), inherits = FALSE)) {
    skip("Installed Seurat no longer provides DirectSNNToFile")
  }
  seurat_direct <- seurat_native("DirectSNNToFile")
  nn <- cbind(1:60, knn_graph(seed = 7)$idx)
  f_seurat <- tempfile()
  f_rust <- tempfile()
  on.exit(unlink(c(f_seurat, f_rust)))
  expected <- seurat_direct(nn, 1 / 15, FALSE, f_seurat)
  got <- suppressWarnings(seurust::DirectSNNToFile(nn, 1 / 15, FALSE, f_rust))
  expect_equal(got, expected, tolerance = 1e-12)
  expect_identical(readLines(f_rust), readLines(f_seurat))

  suppressWarnings(seurust::WriteEdgeFile(expected, f_rust, FALSE))
  expect_identical(readLines(f_rust), readLines(f_seurat))
})

test_that("dense kernels match base R", {
  set.seed(6)
  a <- matrix(rnorm(120 * 70), nrow = 120)
  b <- matrix(rnorm(120 * 40), nrow = 120)
  expect_equal(seurust::FastCov(a), cov(a), tolerance = 1e-12)
  expect_true(isSymmetric(seurust::FastCov(a)))
  expect_equal(seurust::FastCov(a, center = FALSE), crossprod(a) / 119, tolerance = 1e-12)
  expect_equal(seurust::FastCovMats(a, b), cov(a, b), tolerance = 1e-12)
  expect_identical(seurust::FastRBind(a, a[1:5, ]), rbind(a, a[1:5, ]))
  expect_error(seurust::FastRBind(a, b), "columns")
  expect_error(seurust::FastCovMats(a, b[1:10, ]), "rows")

  ai <- matrix(sample.int(9, 60, replace = TRUE), nrow = 12)
  expect_equal(seurust::FastCov(ai), cov(ai), tolerance = 1e-12)
  expect_equal(seurust::RowVar(ai), apply(ai, 1, var), tolerance = 1e-12)
})

test_that("dense kernels match Seurat", {
  seurat_cov <- seurat_native("FastCov")
  seurat_cov_mats <- seurat_native("FastCovMats")
  seurat_rbind <- seurat_native("FastRBind")
  set.seed(8)
  a <- matrix(rnorm(300 * 90), nrow = 300)
  b <- matrix(rnorm(300 * 50), nrow = 300)
  expect_equal(seurust::FastCov(a), seurat_cov(a), tolerance = 1e-12)
  expect_equal(seurust::FastCovMats(a, b), seurat_cov_mats(a, b), tolerance = 1e-12)
  expect_identical(seurust::FastRBind(a, a), seurat_rbind(a, a))
})

test_that("numeric vector arguments accept integers", {
  set.seed(9)
  mat <- Matrix::rsparsematrix(20, 30, 0.3)
  mu <- sample.int(3, 20, replace = TRUE)
  expect_warning(
    v1 <- seurust::SparseRowVar2(mat, mu, FALSE),
    "deprecated"
  )
  v2 <- suppressWarnings(seurust::SparseRowVar2(mat, as.double(mu), FALSE))
  expect_equal(v1, v2)
})

test_that("row_sum_dgcmatrix and row_mean_dgcmatrix match Matrix across serial and parallel sizes", {
  set.seed(10)
  for (cfg in list(list(r = 80L, c = 60L, d = 0.2), list(r = 3000L, c = 1000L, d = 0.08))) {
    mat_int <- as(
      Matrix::rsparsematrix(cfg$r, cfg$c, cfg$d, rand.x = function(n) rpois(n, 3) + 1),
      "dgCMatrix"
    )
    expect_equal(
      seurust::row_sum_dgcmatrix(mat_int@x, mat_int@i, nrow(mat_int), ncol(mat_int)),
      as.numeric(Matrix::rowSums(mat_int)),
      tolerance = 1e-12
    )
    expect_equal(
      seurust::row_mean_dgcmatrix(mat_int@x, mat_int@i, nrow(mat_int), ncol(mat_int)),
      as.numeric(Matrix::rowMeans(mat_int)),
      tolerance = 1e-12
    )

    mat_frac <- as(
      Matrix::rsparsematrix(cfg$r, cfg$c, cfg$d, rand.x = function(n) rexp(n, 1) + 0.1),
      "dgCMatrix"
    )
    expect_equal(
      seurust::row_sum_dgcmatrix(mat_frac@x, mat_frac@i, nrow(mat_frac), ncol(mat_frac)),
      as.numeric(Matrix::rowSums(mat_frac)),
      tolerance = 1e-12
    )
    expect_equal(
      seurust::row_mean_dgcmatrix(mat_frac@x, mat_frac@i, nrow(mat_frac), ncol(mat_frac)),
      as.numeric(Matrix::rowMeans(mat_frac)),
      tolerance = 1e-12
    )
  }
})

test_that("LogNorm matches exact formula for integer, fractional, empty-col, and named matrices", {
  set.seed(11)
  ref_log_norm <- function(mat, scale_factor) {
    cs <- Matrix::colSums(mat)
    x <- mat@x
    for (j in seq_len(ncol(mat))) {
      s <- mat@p[j] + 1L
      e <- mat@p[j + 1L]
      if (s <= e) {
        x[s:e] <- log1p(x[s:e] / cs[j] * scale_factor)
      }
    }
    x
  }

  # Large enough (> 16,384 nnz) to exercise parallel + 32-entry LUT paths, with Dimnames
  mat_int <- as(
    Matrix::rsparsematrix(400, 300, 0.2, rand.x = function(n) rpois(n, 4) + 1),
    "dgCMatrix"
  )
  rownames(mat_int) <- paste0("g", seq_len(nrow(mat_int)))
  colnames(mat_int) <- paste0("c", seq_len(ncol(mat_int)))
  out_int <- seurust::LogNorm(mat_int, scale_factor = 1e4, display_progress = FALSE)
  expect_s4_class(out_int, "dgCMatrix")
  expect_identical(dimnames(out_int), dimnames(mat_int))
  expect_equal(out_int@x, ref_log_norm(mat_int, 1e4), tolerance = 1e-12)

  # Fractional + large values + empty column
  mat_frac <- as(
    Matrix::rsparsematrix(200, 150, 0.2, rand.x = function(n) rexp(n, 0.2) + 0.05),
    "dgCMatrix"
  )
  mat_frac[, 10] <- 0
  mat_frac <- Matrix::drop0(mat_frac)
  out_frac <- seurust::LogNorm(mat_frac, scale_factor = 1e4, display_progress = FALSE)
  expect_equal(out_frac@x, ref_log_norm(mat_frac, 1e4), tolerance = 1e-12)
})

test_that("Standardize matches base scale across serial and parallel sizes", {
  set.seed(12)
  for (dims in list(c(50L, 15L), c(600L, 80L))) {
    mat <- matrix(rnorm(dims[1] * dims[2]), nrow = dims[1], ncol = dims[2])
    got <- seurust::Standardize(mat, display_progress = FALSE)
    want <- unname(scale(mat))
    attr(want, "scaled:center") <- NULL
    attr(want, "scaled:scale") <- NULL
    expect_equal(got, want, tolerance = 1e-12)
  }
})
