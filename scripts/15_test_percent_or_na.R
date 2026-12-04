#!/usr/bin/env Rscript

source("scripts/explore_cpgx.R")

probar_percent_or_na <- function() {
  original <- function(num, den) ifelse(den == 0, NA_real_, 100 * num / den)

  stopifnot(all.equal(percent_or_na(c(1, 2, 3), 10), c(10, 20, 30), tolerance = 1e-10),
            all(is.na(percent_or_na(c(1, 2, 3), 0))),
            all.equal(percent_or_na(10, c(20, 0, 40)), c(50, NA_real_, 25), tolerance = 1e-10),
            all.equal(percent_or_na(c(1, 2, 3), c(2, 4, 6)), c(50, 50, 50), tolerance = 1e-10),
            all(is.na(percent_or_na(c(1, 2, 3, 4), c(2, 0, NA, 8))[c(2, 3)])),
            identical(percent_or_na(numeric(), numeric()), numeric()))

  incompatible <- tryCatch(percent_or_na(c(1, 2), c(1, 2, 3)), error = identity)
  empty_incompatible <- tryCatch(percent_or_na(numeric(), 1), error = identity)
  stopifnot(inherits(incompatible, "error"), inherits(empty_incompatible, "error"))

  stopifnot(!isTRUE(all.equal(original(c(1, 2, 3), 10), c(10, 20, 30))))
  message("OK: percent_or_na cubre reciclado explícito, ceros, NA, vacíos e incompatibilidades.")
}

if (sys.nframe() == 0L) probar_percent_or_na()
