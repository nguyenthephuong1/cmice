####### Tests for mice.impute.cons_named() (named-category interface)
####### Phuong Nguyen

test_that("integer mixed into exclude", {
  # c(3L, "D") becomes c("3", "D"), so "3" is reported as an unknown label
  set.seed(1)
  y  <- factor(sample(c("A", "B", "C", "D"), 100, replace = TRUE))
  ry <- !is.na(y); ry[1:20] <- FALSE
  x  <- matrix(rnorm(100 * 2), ncol = 2)

  expect_error(
    mice.impute.cons_named(y, ry, x, exclude = c(3L, "D")),
    regexp = "labels not in levels\\(y\\)"
  )
})

test_that("integer exclude", {
  set.seed(1)
  y  <- factor(sample(c("A", "B", "C", "D"), 100, replace = TRUE))
  ry <- !is.na(y); ry[1:20] <- FALSE
  x  <- matrix(rnorm(100 * 2), ncol = 2)

  expect_error(
    mice.impute.cons_named(y, ry, x, exclude = c(1L, 2L)),
    regexp = "must be a character vector"
  )
})

test_that("unknown label", {
  set.seed(2)
  y  <- factor(sample(c("ADC", "SQC", "SMC"), 100, replace = TRUE))
  ry <- !is.na(y); ry[1:20] <- FALSE
  x  <- matrix(rnorm(100 * 2), ncol = 2)

  expect_error(
    mice.impute.cons_named(y, ry, x, exclude = c("SMc")),
    regexp = "labels not in levels\\(y\\).*SMc"
  )
})

test_that("excluded category is never drawn", {
  skip_if_not_installed("nnet")
  skip_if_not_installed("mice")

  set.seed(3)
  n <- 200
  y  <- factor(sample(c("ADC", "SQC", "LAC", "SMC"), n, replace = TRUE),
               levels = c("ADC", "SQC", "LAC", "SMC"))
  ry <- !is.na(y); ry[1:50] <- FALSE
  x  <- matrix(rnorm(n * 3), ncol = 3)

  imp <- mice.impute.cons_named(y, ry, x, exclude = c("SMC"))

  expect_equal(length(imp), 50)
  expect_false(any(as.character(imp) == "SMC"))
  expect_true(all(as.character(imp) %in% c("ADC", "SQC", "LAC")))
})

test_that("empty exclude", {
  skip_if_not_installed("nnet")
  set.seed(4)
  n <- 150
  y  <- factor(sample(c("A", "B", "C"), n, replace = TRUE))
  ry <- !is.na(y); ry[1:30] <- FALSE
  x  <- matrix(rnorm(n * 2), ncol = 2)

  imp <- mice.impute.cons_named(y, ry, x, exclude = character(0))
  expect_equal(length(imp), 30)
  expect_true(all(as.character(imp) %in% levels(y)))
})
