####### Tests for mice.impute.cons() (positional constraint interface)
####### Phuong Nguyen

test_that("length and levels", {
  skip_if_not_installed("nnet")
  set.seed(101)
  n  <- 200
  y  <- factor(sample(c("ADC", "SQC", "LAC", "SMC"), n, replace = TRUE),
               levels = c("ADC", "SQC", "LAC", "SMC"))
  ry <- rep(TRUE, n); ry[1:40] <- FALSE
  x  <- matrix(rnorm(n * 3), ncol = 3)

  imp <- mice.impute.cons(y, ry, x)

  expect_equal(length(imp), sum(!ry))
  expect_type(imp, "character")
  expect_true(all(imp %in% levels(y)))
})

test_that("wy default and explicit wy", {
  skip_if_not_installed("nnet")
  set.seed(102)
  n  <- 150
  y  <- factor(sample(c("A", "B", "C"), n, replace = TRUE))
  ry <- rep(TRUE, n); ry[1:30] <- FALSE
  x  <- matrix(rnorm(n * 2), ncol = 2)

  imp_default <- mice.impute.cons(y, ry, x, wy = NULL)
  expect_equal(length(imp_default), 30)

  wy <- rep(FALSE, n); wy[1:10] <- TRUE
  imp_explicit <- mice.impute.cons(y, ry, x, wy = wy)
  expect_equal(length(imp_explicit), 10)
})

test_that("nothing to impute", {
  set.seed(103)
  n  <- 50
  y  <- factor(sample(c("A", "B"), n, replace = TRUE))
  ry <- rep(TRUE, n)            # nothing missing
  x  <- matrix(rnorm(n * 2), ncol = 2)

  imp <- mice.impute.cons(y, ry, x)
  expect_equal(length(imp), 0L)
})

test_that("constrained categories are never drawn", {
  skip_if_not_installed("nnet")
  set.seed(104)
  n  <- 300
  y  <- factor(sample(c("ADC", "SQC", "LAC", "SMC"), n, replace = TRUE),
               levels = c("ADC", "SQC", "LAC", "SMC"))
  ry <- rep(TRUE, n); ry[1:80] <- FALSE
  x  <- matrix(rnorm(n * 3), ncol = 3)

  imp <- mice.impute.cons(y, ry, x, constrain = c("SMC", "LAC"))

  expect_equal(length(imp), 80)
  expect_false(any(imp %in% c("SMC", "LAC")))
  expect_true(all(imp %in% c("ADC", "SQC")))
})

test_that("one observed class", {
  set.seed(105)
  n  <- 60
  y  <- factor(rep("A", n), levels = c("A", "B", "C"))
  y[1:15] <- NA
  ry <- !is.na(y)
  x  <- matrix(rnorm(n * 2), ncol = 2)

  imp <- mice.impute.cons(y, ry, x)
  expect_equal(length(imp), 15)
  expect_true(all(imp == "A"))
})

test_that("one observed class, constrained", {
  set.seed(106)
  n  <- 60
  y  <- factor(rep("A", n), levels = c("A", "B", "C"))
  y[1:15] <- NA
  ry <- !is.na(y)
  x  <- matrix(rnorm(n * 2), ncol = 2)

  imp <- mice.impute.cons(y, ry, x, constrain = "A")
  expect_equal(length(imp), 15)
  expect_true(all(is.na(imp)))
})

test_that("all categories constrained", {
  skip_if_not_installed("nnet")
  set.seed(107)
  n  <- 120
  y  <- factor(sample(c("A", "B", "C"), n, replace = TRUE),
               levels = c("A", "B", "C"))
  ry <- rep(TRUE, n); ry[1:30] <- FALSE
  x  <- matrix(rnorm(n * 2), ncol = 2)

  imp <- mice.impute.cons(y, ry, x, constrain = c("A", "B", "C"))
  expect_equal(length(imp), 30)
  expect_true(all(is.na(imp)))
})

test_that("binary outcome", {
  skip_if_not_installed("nnet")
  set.seed(108)
  n  <- 200
  y  <- factor(sample(c("yes", "no"), n, replace = TRUE), levels = c("no", "yes"))
  ry <- rep(TRUE, n); ry[1:50] <- FALSE
  x  <- matrix(rnorm(n * 2), ncol = 2)

  imp <- mice.impute.cons(y, ry, x)
  expect_equal(length(imp), 50)
  expect_true(all(imp %in% c("no", "yes")))
})

test_that("single missing row", {
  skip_if_not_installed("nnet")
  set.seed(109)
  n  <- 120
  y  <- factor(sample(c("A", "B", "C"), n, replace = TRUE),
               levels = c("A", "B", "C"))
  ry <- rep(TRUE, n); ry[1] <- FALSE      # exactly one missing
  x  <- matrix(rnorm(n * 2), ncol = 2)

  imp <- mice.impute.cons(y, ry, x)
  expect_equal(length(imp), 1L)
  expect_true(imp %in% levels(y))
})

test_that("same seed, same draws", {
  skip_if_not_installed("nnet")
  n  <- 200
  y  <- factor(sample(c("A", "B", "C", "D"), n, replace = TRUE),
               levels = c("A", "B", "C", "D"))
  ry <- rep(TRUE, n); ry[1:50] <- FALSE
  x  <- matrix(rnorm(n * 3), ncol = 3)

  set.seed(2026); a <- mice.impute.cons(y, ry, x)
  set.seed(2026); b <- mice.impute.cons(y, ry, x)
  expect_identical(a, b)
})
