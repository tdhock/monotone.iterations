library(testthat)
requireNamespace("monotone.iterations") # load C routines in pkg.
test_that("1 iteration for isoreg_dp", {
  x <- c(1:4, 3)
  computed <- .C(
    "isoreg_dp_weights_iterations",
    n = as.integer(length(x)),
    x = as.double(x),
    w = as.double(rep(1, length(x))),
    iterations = as.integer(rep(-1, length(x))),
    PACKAGE = "monotone.iterations"
  )
  expected <- list(
    n = 5L,
    x = c(1, 2, 3, 3.5, 3.5),
    w = c(1, 1, 1, 2, 1),
    iterations = as.integer(c(0, 0, 0, 0, 1))
  )
  expect_identical(computed, expected)
})

test_that("correct mean output for C funs", {
  x <- c(1:4, 2)
  for (C_fun_name in c(
    "isoreg_dp_weights_iterations",
    "isomean_iterations",
    "monotoneC_iterations",
    "intcox_pava_iterations",
    "fitm_iterations",
    "pooled_pava_iterations"
  )) {
    L <- .C(
      C_fun_name,
      n = as.integer(length(x)),
      x = as.double(x),
      w = as.double(rep(1, length(x))),
      iterations = as.integer(rep(-1, length(x))),
      PACKAGE = "monotone.iterations"
    )
    computed <- L$x
    expected <- c(1, 2, 3, 3, 3)
    expect_identical(computed, expected)
    expect_true(all(L$iterations >= 0))
    expect_true(any(L$iterations > 0))
  }
})

test_that("correct mean output", {
  x <- c(1:4, 2)
  legacy_numbers <- c(
    isoreg_dp_weights = 15,
    intcox_pava = 16,
    sffdr_pava = 17
  )
  for (legacy_name in names(legacy_numbers)) {
    computed <- legacy(x, number = legacy_numbers[[legacy_name]])
    expected <- c(1, 2, 3, 3, 3)
    expect_identical(computed, expected, info = legacy_name)
  }
})
