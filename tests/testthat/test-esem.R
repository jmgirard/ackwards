# (Shared helpers .make_esem_data() and .make_ordinal_data() live in helper-data.R)

# ── Basic ESEM validity ────────────────────────────────────────────────────────

test_that("the reused-statistics arguments match the installed lavaan (0.7 rename)", {
  skip_if_not_installed("lavaan")
  # lavaan 0.7 renamed its arguments to snake_case (sample.cov= -> sample_cov=).
  # The chosen names must be formals of the installed lavaan, except the
  # rescaling, which is an option that lavaan takes through `...`.
  stats <- list(cov = 1, th = 2, nobs = 3, wls_v = 4, nacov = 5)
  arg_names <- grep("rescale", names(.esem_stats_args(stats, "x1")), invert = TRUE, value = TRUE)
  lav_names <- c(names(formals(lavaan::lavaan)), names(formals(lavaan::efa)))
  expect_identical(setdiff(arg_names, lav_names), character(0))
  # Both branches, pinned by explicit formals (version-independent):
  expect_identical(
    .esem_stats_args(stats, "x1", c("model", "sample_cov")),
    list(
      sample_cov = 1, sample_nobs = 3, wls_v = 4, nacov = 5,
      sample_cov_rescale = FALSE, ov_names = "x1", sample_th = 2
    )
  )
  expect_identical(
    .esem_stats_args(stats, "x1", c("model", "sample.cov")),
    list(
      sample.cov = 1, sample.nobs = 3, WLS.V = 4, NACOV = 5,
      sample.cov.rescale = FALSE, ov.names = "x1", sample.th = 2
    )
  )
  # Continuous items have no thresholds.
  stats$th <- NULL
  expect_false("sample_th" %in% names(.esem_stats_args(stats, "x1", "sample_cov")))
})

test_that("levels that reuse the statistics equal levels fit from raw data", {
  skip_if_not_installed("lavaan")
  # keep_fits = TRUE fits every level from the raw data, so it is the reference.
  # Not cached(): the two sides must be fit separately.
  data <- list(polychoric = .make_ordinal_data(), pearson = .make_esem_data())
  # Missing responses, so the two missing= rules give different statistics.
  data <- lapply(data, function(d) {
    d[1:10, 1] <- NA
    d[21:30, 4] <- NA
    d
  })
  # Record, for each deeper level, whether efa() was given the raw data.
  real_efa <- lavaan::efa
  real_formals <- names(formals(real_efa))
  real_rot <- .esem_rotation_args
  got_data <- logical(0)
  local_mocked_bindings(
    .esem_rotation_args = function(rotation) real_rot(rotation, real_formals),
    .esem_lapply = function(X, FUN) lapply(X, FUN)
  )
  local_mocked_bindings(
    efa = function(...) {
      args <- list(...)
      if (args$nfactors > 1L) got_data <<- c(got_data, !is.null(args$data))
      do.call(real_efa, args)
    },
    .package = "lavaan"
  )
  fit <- function(cor, estimator, missing, keep_fits) {
    suppressMessages(suppressWarnings(ackwards(
      data[[cor]],
      k_max = 3, engine = "esem", cor = cor, estimator = estimator,
      missing = missing, keep_fits = keep_fits, seed = 1
    )))
  }
  for (cor in names(data)) {
    for (estimator in c("WLSMV", "ULSMV")) {
      for (missing in c("pairwise", "listwise")) {
        info <- paste(cor, estimator, missing)
        got_data <- logical(0)
        reused <- fit(cor, estimator, missing, FALSE)
        expect_identical(got_data, c(FALSE, FALSE), info = info)
        got_data <- logical(0)
        raw <- fit(cor, estimator, missing, TRUE)
        expect_identical(got_data, c(TRUE, TRUE), info = info)
        expect_length(reused$levels, 3L)
        expect_equal(reused$levels, raw$levels, tolerance = 1e-10, info = info)
        expect_equal(reused$edges, raw$edges, tolerance = 1e-10, info = info)
      }
    }
  }
  # ML's statistics are cheap, so no level reuses them.
  got_data <- logical(0)
  fit("pearson", "ML", "listwise", FALSE)
  expect_identical(got_data, c(TRUE, TRUE))
})

test_that("keep_fits = TRUE stores lavaan fits that still hold the raw data", {
  skip_if_not_installed("lavaan")
  d <- .make_ordinal_data()
  x <- cached(ackwards(
    d,
    k_max = 2, engine = "esem", cor = "polychoric", keep_fits = TRUE, seed = 1
  ))
  fit <- x$fits[["2"]]
  expect_equal(dim(lavaan::lavPredict(fit)), c(nrow(d), 2L))
  expect_s3_class(suppressWarnings(lavaan::modindices(fit)), "data.frame")
})

test_that("ackwards() with method = 'esem' returns a valid ackwards object", {
  skip_if_not_installed("lavaan")
  d <- .make_esem_data()
  x <- cached(ackwards(d, k_max = 3, engine = "esem"))

  expect_s3_class(x, "ackwards")
  validate_ackwards(x)
  expect_equal(x$engine, "esem")
  expect_equal(x$cor, "pearson")
  expect_equal(length(x$levels), 3L)
  expect_true(all(vapply(x$levels, `[[`, logical(1), "converged")))
})

test_that("ESEM levels have correct structure and label formats", {
  skip_if_not_installed("lavaan")
  d <- .make_esem_data()
  x <- cached(ackwards(d, k_max = 3, engine = "esem"))

  for (ki in 1:3) {
    lev <- x$levels[[as.character(ki)]]
    expect_equal(ncol(lev$loadings), ki, info = paste("ncol loadings level", ki))
    expect_equal(nrow(lev$loadings), 6L, info = paste("nrow loadings level", ki))
    expect_equal(lev$labels, paste0("m", ki, "f", seq_len(ki)))
    expect_equal(colnames(lev$loadings), lev$labels)
    expect_true(isTRUE(lev$converged))
  }

  # Edge matrices
  expect_equal(length(x$edges$matrices), 2L)
  expect_named(x$edges$matrices, c("1:2", "2:3"))
  for (i in 1:2) {
    E <- x$edges$matrices[[paste0(i, ":", i + 1)]]
    expect_equal(nrow(E), i, info = paste("rows of", i, ":", i + 1))
    expect_equal(ncol(E), i + 1, info = paste("cols of", i, ":", i + 1))
    expect_true(all(abs(E) <= 1 + 1e-9), info = "correlations in [-1, 1]")
  }
})

# ── loadings_se ───────────────────────────────────────────────────────────────

test_that("ESEM levels have a loadings_se matrix with correct dimensions", {
  skip_if_not_installed("lavaan")
  d <- .make_esem_data()
  x <- cached(ackwards(d, k_max = 3, engine = "esem"))

  for (ki in seq_len(x$k_max)) {
    lev <- x$levels[[as.character(ki)]]
    expect_false(is.null(lev$loadings_se),
      info = paste("loadings_se non-NULL at level", ki)
    )
    expect_true(is.matrix(lev$loadings_se),
      info = paste("loadings_se is matrix at level", ki)
    )
    expect_equal(dim(lev$loadings_se), c(6L, ki),
      info = paste("loadings_se dims at level", ki)
    )
  }
})

test_that("PCA and EFA engines have loadings_se = NULL", {
  skip_if_not_installed("psych")
  d <- .make_esem_data()
  xp <- cached(ackwards(d, k_max = 2, engine = "pca"))
  xe <- cached(ackwards(d, k_max = 2, engine = "efa"))

  for (ki in 1:2) {
    expect_null(xp$levels[[as.character(ki)]]$loadings_se,
      info = paste("PCA loadings_se NULL level", ki)
    )
    expect_null(xe$levels[[as.character(ki)]]$loadings_se,
      info = paste("EFA loadings_se NULL level", ki)
    )
  }
})

# ── Fit indices ───────────────────────────────────────────────────────────────

test_that("ESEM fit indices are named correctly (chi, dof, p_value, CFI, TLI, RMSEA, SRMR, BIC)", {
  skip_if_not_installed("lavaan")
  d <- .make_esem_data()
  x <- cached(ackwards(d, k_max = 3, engine = "esem"))

  expected_names <- c("chi", "dof", "p_value", "CFI", "TLI", "RMSEA", "SRMR", "BIC")
  for (ki in seq_len(x$k_max)) {
    expect_named(x$levels[[as.character(ki)]]$fit, expected_names,
      info = paste("fit names at level", ki)
    )
  }
})

# ── Scoring ───────────────────────────────────────────────────────────────────

test_that("ESEM levels use tenBerge scoring (linear, method = 'tenBerge')", {
  skip_if_not_installed("lavaan")
  d <- .make_esem_data()
  x <- cached(ackwards(d, k_max = 3, engine = "esem"))

  for (ki in seq_len(x$k_max)) {
    sc <- x$levels[[as.character(ki)]]$scoring
    expect_true(isTRUE(sc$linear), info = paste("level", ki, "linear"))
    expect_equal(sc$method, "tenBerge", info = paste("level", ki, "method"))
    expect_equal(sc$basis, "pearson", info = paste("level", ki, "basis"))
    expect_equal(dim(sc$weights), c(6L, ki), info = paste("level", ki, "weight dims"))
  }
})

test_that("ESEM factor_cor is identity (orthogonal rotation)", {
  skip_if_not_installed("lavaan")
  d <- .make_esem_data()
  x <- cached(ackwards(d, k_max = 3, engine = "esem"))

  for (ki in seq_len(x$k_max)) {
    Phi <- unname(x$levels[[as.character(ki)]]$factor_cor)
    expect_equal(Phi, diag(ki),
      tolerance = 1e-6,
      info = paste("factor_cor is I at level", ki)
    )
  }
})

# ── Algebra-vs-scores cross-check ─────────────────────────────────────────────

test_that("ESEM algebra and scores paths agree (algebra-vs-scores cross-check)", {
  skip_if_not_installed("lavaan")
  d <- .make_esem_data()
  x <- cached(ackwards(d, k_max = 3, engine = "esem"))

  # Scope: continuous (Pearson) paths only. For polychoric ESEM the algebra side
  # uses lavaan's polychoric R while the scores route applies Pearson
  # standardization to the raw ordinal data — they diverge by design and the
  # cross-check oracle (DESIGN.md §5.4) does not apply there.
  E_scores <- compute_edges(
    levels      = x$levels,
    R           = x$r,
    edge_method = "scores",
    pairs       = "adjacent",
    data        = d
  )$matrices

  for (key in names(x$edges$matrices)) {
    E_alg <- x$edges$matrices[[key]]
    E_sc <- E_scores[[key]]
    expect_lt(
      max(abs(abs(E_alg) - abs(E_sc))), 1e-4,
      label = paste("ESEM algebra vs scores for pair", key)
    )
  }
})

# ── Convergence truncation ────────────────────────────────────────────────────

test_that("ESEM warns and truncates when deep levels fail to converge", {
  skip_if_not_installed("lavaan")
  # With 6 variables, lavaan::efa() errors for k >= 4 ("maximum number of
  # factors is 3"). Requesting k = 5 exercises the warn-and-truncate path.
  d <- .make_esem_data()
  warn_msgs <- character(0L)
  withCallingHandlers(
    x <- ackwards(d, k_max = 5, engine = "esem"),
    warning = function(w) {
      warn_msgs <<- c(warn_msgs, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )

  # Engine emits a truncation warning and ackwards() emits a hierarchy warning
  expect_true(any(grepl("ESEM failed", warn_msgs)),
    info = "engine-level warning for failed levels"
  )
  expect_true(any(grepl("[Tt]runcated|truncated|did not converge", warn_msgs)),
    info = "ackwards-level hierarchy truncation warning"
  )

  # Object still builds to deepest converged level (k_eff = 3)
  expect_s3_class(x, "ackwards")
  validate_ackwards(x)
  expect_equal(x$k_max, 3L)
  expect_true(all(vapply(x$levels, `[[`, logical(1), "converged")))
})

# ── tidy / glance / print ─────────────────────────────────────────────────────

test_that("print, tidy, glance work for ESEM objects", {
  skip_if_not_installed("lavaan")
  d <- .make_esem_data()
  x <- cached(ackwards(d, k_max = 3, engine = "esem"))

  expect_no_error(print(x))
  expect_s3_class(generics::tidy(x), "data.frame")
  expect_s3_class(generics::glance(x), "data.frame")
  expect_equal(nrow(generics::glance(x)), 1L)
})

test_that("tidy(x, what = 'fit') returns 8 indices per level for ESEM", {
  skip_if_not_installed("lavaan")
  d <- .make_esem_data()
  x <- cached(ackwards(d, k_max = 3, engine = "esem"))
  td <- generics::tidy(x, what = "fit")
  expect_s3_class(td, "data.frame")
  expect_equal(nrow(td), 3L * 8L) # 3 levels × 8 indices (incl. BIC)
  expect_equal(sort(unique(td$level)), 1:3)
})

# ── M27: loading SEs/CIs folded into tidy(what = "loadings") ─────────────────

test_that("tidy(what='loadings') for ESEM has se/ci_lower/ci_upper populated", {
  skip_if_not_installed("lavaan")
  d <- .make_esem_data()
  x <- cached(ackwards(d, k_max = 3, engine = "esem"))
  ld <- generics::tidy(x, what = "loadings")
  expect_true(all(c("se", "ci_lower", "ci_upper") %in% names(ld)))
  expect_true(all(is.finite(ld$se)))
  expect_true(all(ld$se >= 0))
  # CIs bracket the loading
  expect_true(all(ld$ci_lower <= ld$loading))
  expect_true(all(ld$ci_upper >= ld$loading))
})

test_that("tidy(what='loadings', conf_level=0.99) widens intervals vs 0.95", {
  skip_if_not_installed("lavaan")
  d <- .make_esem_data()
  x <- cached(ackwards(d, k_max = 2, engine = "esem"))
  ld95 <- generics::tidy(x, what = "loadings", conf_level = 0.95)
  ld99 <- generics::tidy(x, what = "loadings", conf_level = 0.99)
  width95 <- ld95$ci_upper - ld95$ci_lower
  width99 <- ld99$ci_upper - ld99$ci_lower
  expect_true(all(width99 >= width95, na.rm = TRUE))
})

test_that("tidy(what='loadings') for PCA/EFA has se/ci cols present but all NA", {
  skip_if_not_installed("psych")
  x_pca <- cached(ackwards(psych::bfi[, 1:25], k_max = 2))
  x_efa <- cached(ackwards(psych::bfi[, 1:25], k_max = 2, engine = "efa"))
  for (x in list(x_pca, x_efa)) {
    ld <- generics::tidy(x, what = "loadings")
    expect_true(all(c("se", "ci_lower", "ci_upper") %in% names(ld)))
    expect_true(all(is.na(ld$se)))
    expect_true(all(is.na(ld$ci_lower)))
    expect_true(all(is.na(ld$ci_upper)))
  }
})

test_that("conf_level passed with wrong what= errors", {
  skip_if_not_installed("psych")
  x <- cached(ackwards(psych::bfi[, 1:25], k_max = 2))
  expect_error(tidy(x, what = "edges", conf_level = 0.90), "conf_level")
})

# ── M27: wide fit table ───────────────────────────────────────────────────────

test_that("tidy(what='fit', format='wide') gives one row per non-anchor level", {
  skip_if_not_installed("lavaan")
  d <- .make_esem_data()
  x <- cached(ackwards(d, k_max = 3, engine = "esem"))
  wide <- generics::tidy(x, what = "fit", format = "wide")
  expect_s3_class(wide, "data.frame")
  # Anchor (k = 1) dropped: levels 2 and 3 only.
  expect_equal(nrow(wide), 2L)
  expect_false(1L %in% wide$level)
  expect_equal(sort(wide$level), c(2L, 3L))
  expect_true("level" %in% names(wide))
  expect_true(all(c("CFI", "TLI", "RMSEA", "SRMR") %in% names(wide)))
})

test_that("tidy(what='fit', format='long') is byte-identical to the default", {
  skip_if_not_installed("lavaan")
  d <- .make_esem_data()
  x <- cached(ackwards(d, k_max = 3, engine = "esem"))
  expect_identical(
    generics::tidy(x, what = "fit"),
    generics::tidy(x, what = "fit", format = "long")
  )
})

test_that("format passed with wrong what= errors", {
  skip_if_not_installed("psych")
  x <- cached(ackwards(psych::bfi[, 1:25], k_max = 2))
  expect_error(tidy(x, what = "edges", format = "wide"), "format")
})

# ── M32: statistic column rename; cutoffs flag removed ───────────────────────

test_that("tidy(what='fit') uses a statistic column, not index", {
  skip_if_not_installed("lavaan")
  d <- .make_esem_data()
  x <- cached(ackwards(d, k_max = 3, engine = "esem"))
  td <- generics::tidy(x, what = "fit")
  expect_true("statistic" %in% names(td))
  expect_false("index" %in% names(td))
  expect_true(all(c("CFI", "TLI", "RMSEA", "SRMR") %in% td$statistic))
})

test_that("tidy(what='fit') has no meets column; cutoffs= is no longer a formal arg", {
  skip_if_not_installed("lavaan")
  d <- .make_esem_data()
  x <- cached(ackwards(d, k_max = 3, engine = "esem"))
  td <- generics::tidy(x, what = "fit")
  expect_false("meets" %in% names(td))
  # cutoffs is no longer a formal parameter, so it's silently absorbed by
  # `...` (same as any unrecognized argument) rather than erroring; the
  # result is identical to calling without it.
  td_with_cutoffs <- generics::tidy(x, what = "fit", cutoffs = TRUE)
  expect_identical(td, td_with_cutoffs)
})

test_that("tidy(what='fit', format='wide') has no *_meets columns", {
  skip_if_not_installed("lavaan")
  d <- .make_esem_data()
  x <- cached(ackwards(d, k_max = 3, engine = "esem"))
  wide <- generics::tidy(x, what = "fit", format = "wide")
  expect_false(any(grepl("_meets$", names(wide))))
})


# ── estimator argument ────────────────────────────────────────────────────────

test_that("estimator argument is validated", {
  skip_if_not_installed("lavaan")
  d <- .make_esem_data()
  expect_error(
    ackwards(d, k_max = 2, engine = "esem", estimator = "bad"),
    "estimator"
  )
})

# ── M32: effective estimator recorded in $meta ────────────────────────────────

test_that("$meta$estimator records the effective ESEM estimator (auto and explicit)", {
  skip_if_not_installed("lavaan")
  d <- .make_esem_data()
  x_default <- cached(ackwards(d, k_max = 2, engine = "esem"))
  expect_equal(x_default$meta$estimator, "ML") # cor = "pearson" auto-selects ML
  suppressWarnings(
    x_mlr <- cached(ackwards(d, k_max = 2, engine = "esem", estimator = "MLR"))
  )
  expect_equal(x_mlr$meta$estimator, "MLR")
})

test_that("$meta$estimator records WLSMV (polychoric auto) and ULSMV (explicit)", {
  skip_if_not_installed("lavaan")
  d <- .make_ordinal_data()
  # cor = "polychoric" auto-selects WLSMV.
  suppressWarnings(
    x_wlsmv <- cached(ackwards(d, k_max = 3, engine = "esem", cor = "polychoric"))
  )
  expect_equal(x_wlsmv$meta$estimator, "WLSMV")
  suppressWarnings(
    x_ulsmv <- ackwards(
      d,
      k_max = 3, engine = "esem", cor = "polychoric", estimator = "ULSMV"
    )
  )
  expect_equal(x_ulsmv$meta$estimator, "ULSMV")
})

test_that("$meta$estimator is NA for PCA and EFA", {
  skip_if_not_installed("psych")
  x_pca <- cached(ackwards(psych::bfi[, 1:10], k_max = 2, engine = "pca"))
  x_efa <- cached(ackwards(psych::bfi[, 1:10], k_max = 2, engine = "efa"))
  expect_true(is.na(x_pca$meta$estimator))
  expect_true(is.na(x_efa$meta$estimator))
})

test_that("summary() footnotes the scaled-fit reporting for WLSMV/ULSMV/MLR only", {
  skip_if_not_installed("lavaan")
  d <- .make_esem_data()
  x_ml <- cached(ackwards(d, k_max = 3, engine = "esem"))
  suppressWarnings(
    x_mlr <- cached(ackwards(d, k_max = 3, engine = "esem", estimator = "MLR"))
  )
  # cli writes to stderr (the "message" stream) in non-interactive sessions;
  # capture that stream, not stdout.
  out_ml <- paste(capture.output(print(summary(x_ml)), type = "message"), collapse = " ")
  out_mlr <- paste(capture.output(print(summary(x_mlr)), type = "message"), collapse = " ")
  expect_false(grepl("scaled", out_ml, ignore.case = TRUE))
  expect_true(grepl("scaled", out_mlr, ignore.case = TRUE))

  # The ordinal WLSMV path (the most common scaled case) also triggers it.
  d_ord <- .make_ordinal_data()
  suppressWarnings(
    x_wlsmv <- cached(ackwards(d_ord, k_max = 3, engine = "esem", cor = "polychoric"))
  )
  out_wlsmv <- paste(
    capture.output(print(summary(x_wlsmv)), type = "message"),
    collapse = " "
  )
  expect_true(grepl("scaled", out_wlsmv, ignore.case = TRUE))
})

# ── Polychoric basis: PCA and EFA ─────────────────────────────────────────────

test_that("cor = 'polychoric' works for PCA engine", {
  skip_if_not_installed("psych")
  d <- .make_ordinal_data()
  x <- cached(ackwards(d, k_max = 3, engine = "pca", cor = "polychoric"))

  expect_s3_class(x, "ackwards")
  validate_ackwards(x)
  expect_equal(x$cor, "polychoric")
  expect_equal(length(x$levels), 3L)

  # Scoring basis recorded correctly
  for (ki in seq_len(x$k_max)) {
    expect_equal(x$levels[[as.character(ki)]]$scoring$basis, "polychoric",
      info = paste("level", ki, "basis")
    )
  }

  # R stored in result is a p×p correlation matrix
  expect_true(is.matrix(x$r))
  expect_equal(dim(x$r), c(6L, 6L))
  expect_true(all(abs(x$r) <= 1 + 1e-9))
})

test_that("cor = 'polychoric' works for EFA engine", {
  skip_if_not_installed("psych")
  d <- .make_ordinal_data()
  x <- cached(ackwards(d, k_max = 3, engine = "efa", cor = "polychoric"))

  expect_s3_class(x, "ackwards")
  validate_ackwards(x)
  expect_equal(x$cor, "polychoric")
  expect_equal(length(x$levels), 3L)

  for (ki in seq_len(x$k_max)) {
    expect_equal(x$levels[[as.character(ki)]]$scoring$basis, "polychoric",
      info = paste("level", ki, "basis")
    )
  }
})

# ── Polychoric basis: ESEM ────────────────────────────────────────────────────

test_that("cor = 'polychoric' with method = 'esem' uses WLSMV and returns valid object", {
  skip_if_not_installed("lavaan")
  skip_if_not_installed("psych") # needed for detect_ordinal helper path
  d <- .make_ordinal_data()
  suppressWarnings(
    x <- cached(ackwards(d, k_max = 3, engine = "esem", cor = "polychoric"))
  )

  expect_s3_class(x, "ackwards")
  validate_ackwards(x)
  expect_equal(x$cor, "polychoric")
  expect_equal(length(x$levels), 3L)

  # loadings_se populated
  for (ki in seq_len(x$k_max)) {
    lev <- x$levels[[as.character(ki)]]
    expect_false(is.null(lev$loadings_se),
      info = paste("loadings_se non-NULL level", ki)
    )
    expect_equal(x$levels[[as.character(ki)]]$scoring$basis, "polychoric",
      info = paste("basis polychoric level", ki)
    )
  }
})

# ── M31: cor = "polychoric" + incompatible estimator guard ───────────────────

test_that("cor = 'polychoric' with estimator = 'ML'/'MLR' errors loudly", {
  skip_if_not_installed("lavaan")
  skip_if_not_installed("psych")
  d <- .make_ordinal_data()
  expect_error(
    ackwards(d, k_max = 3, engine = "esem", cor = "polychoric", estimator = "ML"),
    "incompatible"
  )
  expect_error(
    ackwards(d, k_max = 3, engine = "esem", cor = "polychoric", estimator = "MLR"),
    "incompatible"
  )
})

test_that("cor = 'polychoric' with estimator = 'WLSMV'/'ULSMV' is unaffected by the guard", {
  skip_if_not_installed("lavaan")
  skip_if_not_installed("psych")
  d <- .make_ordinal_data()
  expect_no_error(
    suppressWarnings(
      ackwards(d, k_max = 3, engine = "esem", cor = "polychoric", estimator = "WLSMV")
    )
  )
  expect_no_error(
    suppressWarnings(
      ackwards(d, k_max = 3, engine = "esem", cor = "polychoric", estimator = "ULSMV")
    )
  )
})

test_that("estimator = 'WLSMV' with a continuous cor is allowed (not guarded)", {
  skip_if_not_installed("lavaan")
  d <- .make_esem_data()
  expect_no_error(
    suppressWarnings(
      ackwards(d, k_max = 2, engine = "esem", cor = "pearson", estimator = "WLSMV")
    )
  )
})

# ── Ordinal warning suppressed when cor = "polychoric" ───────────────────────

test_that("ordinal warning is NOT emitted when cor = 'polychoric'", {
  skip_if_not_installed("psych")
  d <- .make_ordinal_data()
  expect_no_warning(
    suppressMessages(ackwards(d, k_max = 2, engine = "pca", cor = "polychoric")),
    message = "ordinal"
  )
})

# ── Heywood / improper-solution warning ───────────────────────────────────────

test_that("ESEM warns on improper solution (Heywood case) but still builds", {
  skip_if_not_installed("lavaan")
  # 8 variables with small unique variance (eps = 0.05), 2 true factors.
  # Asking for k = 3 overfactors the data and pushes a residual to the
  # Heywood boundary at k = 3. lavaan clamps negative theta to 0 by default,
  # and our check fires at <= 0. k = 1 and k = 2 must converge, or the
  # hierarchy aborts before k = 3. The earlier eps = 0.001 gave R a condition
  # number of about 5200, and on Linux x86_64, lavaan 0.7.3 stopped at 10000
  # iterations without converging at k = 2. With
  # eps = 0.05, k = 1 and k = 2 converge in 2 to 3 iterations on macOS arm64 and
  # Linux x86_64, under lavaan 0.7.2 and 0.7.3 (measured 2026-10-18).
  # The skip_if below guards against future lavaan versions that may change this
  # bounding behaviour, which would make the fixture no longer trigger the warning.
  set.seed(42)
  n <- 200
  f1 <- rnorm(n)
  f2 <- rnorm(n)
  eps <- 0.05
  d <- as.data.frame(cbind(
    x1 = sqrt(1 - eps) * f1 + sqrt(eps) * rnorm(n),
    x2 = sqrt(1 - eps) * f1 + sqrt(eps) * rnorm(n),
    x3 = sqrt(1 - eps) * f1 + sqrt(eps) * rnorm(n),
    x4 = sqrt(1 - eps) * f1 + sqrt(eps) * rnorm(n),
    x5 = sqrt(1 - eps) * f2 + sqrt(eps) * rnorm(n),
    x6 = sqrt(1 - eps) * f2 + sqrt(eps) * rnorm(n),
    x7 = sqrt(1 - eps) * f2 + sqrt(eps) * rnorm(n),
    x8 = sqrt(1 - eps) * f2 + sqrt(eps) * rnorm(n)
  ))
  # Pre-check: verify this version of lavaan still produces theta <= 0 here.
  lav_fit <- tryCatch(
    suppressWarnings({
      raw <- lavaan::efa(data = d, nfactors = 3L, rotation = "varimax")
      if (inherits(raw, "efaList")) raw[[1L]] else raw
    }),
    error = function(e) NULL
  )
  theta_ok <- !is.null(lav_fit) && tryCatch(
    {
      any(diag(lavaan::lavInspect(lav_fit, "theta")) <= 0)
    },
    error = function(e) FALSE
  )
  skip_if(!theta_ok, "lavaan no longer produces theta <= 0 for this fixture")

  # The warning must name k = 3, the deepest level. `seed` fixes lavaan's
  # random rotation starts.
  expect_warning(
    x <- suppressMessages(ackwards(d, k_max = 3, engine = "esem", seed = 42)),
    "k = 3: [^H]*Heywood"
  )
  # Built depth equals the requested depth (the Heywood level is not truncated)
  expect_s3_class(x, "ackwards")
  expect_equal(x$k_max, 3L)
})

# ── cor = "spearman" + engine = "esem" inconsistency warning ─────────────────

test_that("cor = 'spearman' with engine = 'esem' warns about inconsistent bases", {
  skip_if_not_installed("lavaan")
  rlang::local_options(rlib_warning_verbosity = "verbose")
  d <- .make_esem_data()
  expect_warning(
    suppressMessages(ackwards(d, k_max = 2, engine = "esem", cor = "spearman")),
    "inconsistent bases"
  )
})

test_that("the esem + spearman warning does not call a WLSMV fit Pearson-ML", {
  skip_if_not_installed("lavaan")
  # The warning fires once per session; force it so test order cannot hide it.
  rlang::local_options(rlib_warning_verbosity = "verbose")
  d <- .make_esem_data()
  w <- NULL
  withCallingHandlers(
    suppressMessages(ackwards(d,
      k_max = 2, engine = "esem", cor = "spearman", estimator = "WLSMV"
    )),
    warning = function(cnd) {
      if (grepl("inconsistent bases", conditionMessage(cnd))) {
        w <<- conditionMessage(cnd)
      }
      invokeRestart("muffleWarning")
    }
  )
  expect_match(w, "Pearson covariances of the raw data", fixed = TRUE)
  expect_no_match(w, "Pearson-ML", fixed = TRUE)
})

# ── M26: cached sample statistics + parallel dispatch ─────────────────────────

test_that(".esem_lapply falls back to serial lapply when future.apply is absent", {
  # Force the is_installed() check to report future.apply missing.
  testthat::local_mocked_bindings(
    is_installed = function(...) FALSE,
    .package = "rlang"
  )
  out <- .esem_lapply(1:3, function(x) x^2)
  expect_identical(out, list(1, 4, 9))
})

test_that(".esem_lapply uses future.apply when available", {
  skip_if_not_installed("future.apply")
  out <- .esem_lapply(1:3, function(x) x^2)
  expect_identical(out, list(1, 4, 9))
})

test_that("ESEM results are identical across serial and parallel future plans", {
  skip_if_not_installed("lavaan")
  skip_if_not_installed("future")
  skip_if_not_installed("future.apply")
  # macOS is skipped because this block FORKS, and `?mclapply` strongly
  # discourages forking alongside multi-threaded libraries -- R's threaded
  # BLAS/LAPACK included. lavaan's WLSMV standardized solution segfaulted in the
  # forked child on r-oldrel-macos-arm64 at 0.1.1. `supportsMulticore()` answers
  # only whether the platform *can* fork, so the skip must be explicit.
  # See test-fork-safety.R, which enforces this at every forking call site.
  skip_on_os(c("mac", "windows"))
  skip_if(!future::supportsMulticore(), "multicore plan unavailable here")

  d <- .make_ordinal_data()

  future::plan(future::sequential)
  serial <- suppressMessages(suppressWarnings(
    ackwards(d, k_max = 3, engine = "esem", cor = "polychoric", seed = 42)
  ))

  future::plan(future::multicore, workers = 2)
  on.exit(future::plan(future::sequential), add = TRUE)
  par <- suppressMessages(suppressWarnings(
    ackwards(d, k_max = 3, engine = "esem", cor = "polychoric", seed = 42)
  ))

  for (ki in seq_along(serial$levels)) {
    expect_equal(
      serial$levels[[ki]]$loadings,
      par$levels[[ki]]$loadings,
      info = paste("loadings level", ki)
    )
  }
  expect_equal(tidy(serial)$r, tidy(par)$r)
})

# ── glance() fit columns for ESEM ─────────────────────────────────────────────

test_that("glance() for ESEM has CFI/TLI/RMSEA/SRMR/BIC at deepest level (ML: BIC available)", {
  skip_if_not_installed("lavaan")
  d <- .make_esem_data()
  # Default cor = "pearson" -> estimator = "ML", which has a proper
  # log-likelihood, so BIC is a real number here.
  x <- cached(ackwards(d, k_max = 3, engine = "esem"))
  g <- generics::glance(x)
  expect_true(all(c("CFI", "TLI", "RMSEA", "SRMR", "BIC") %in% names(g)))
  expect_false(is.na(g$CFI))
  expect_false(is.na(g$TLI))
  expect_false(is.na(g$RMSEA))
  expect_false(is.na(g$SRMR))
  expect_false(is.na(g$BIC))
  expect_equal(g$deepest_converged, 3L)
})

test_that("ESEM under WLSMV: p_value uses the scaled test when df > 0; BIC genuinely NA", {
  skip_if_not_installed("lavaan")
  skip_if_not_installed("psych") # needed for detect_ordinal helper path
  d <- .make_ordinal_data()
  suppressWarnings(
    x <- cached(ackwards(d, k_max = 3, engine = "esem", cor = "polychoric"))
  )

  for (ki in seq_len(x$k_max)) {
    fv <- x$levels[[as.character(ki)]]$fit
    if (fv[["dof"]] > 0) {
      # lavaan's naive WLSMV p-value has no valid reference distribution
      # (lavaan's own summary() reports it as "Unknown"/NA); ackwards falls
      # back to the mean-and-variance-adjusted scaled test, which does.
      expect_false(is.na(fv[["p_value"]]), info = paste("p_value level", ki))
      expect_true(fv[["p_value"]] >= 0 && fv[["p_value"]] <= 1,
        info = paste("p_value range level", ki)
      )
    } else {
      # A saturated model (df = 0, e.g. k = 3 on 6 items here) has no
      # chi-square test to perform under any estimator -- NA is correct.
      expect_true(is.na(fv[["p_value"]]), info = paste("saturated level", ki))
    }
    # WLSMV has no proper log-likelihood -> BIC is genuinely unavailable.
    expect_true(is.na(fv[["BIC"]]), info = paste("BIC level", ki))
  }

  g <- generics::glance(x)
  expect_true(is.na(g$BIC))
})

test_that("ESEM under ULSMV: p_value uses the scaled test when df > 0; BIC genuinely NA", {
  skip_if_not_installed("lavaan")
  skip_if_not_installed("psych")
  d <- .make_ordinal_data()
  suppressWarnings(
    x <- cached(ackwards(d, k_max = 3, engine = "esem", cor = "polychoric", estimator = "ULSMV"))
  )
  for (ki in seq_len(x$k_max)) {
    fv <- x$levels[[as.character(ki)]]$fit
    if (fv[["dof"]] > 0) {
      expect_false(is.na(fv[["p_value"]]), info = paste("p_value level", ki))
      expect_true(fv[["p_value"]] >= 0 && fv[["p_value"]] <= 1)
    } else {
      expect_true(is.na(fv[["p_value"]]), info = paste("saturated level", ki))
    }
    # ULSMV, like WLSMV, is limited-information -> no BIC.
    expect_true(is.na(fv[["BIC"]]), info = paste("BIC level", ki))
  }
})

test_that("ESEM under MLR: fit row reports the scaled (not naive) test + indices; BIC real", {
  skip_if_not_installed("lavaan")
  d <- .make_esem_data()
  x <- cached(ackwards(d, k_max = 3, engine = "esem", estimator = "MLR"))

  # Reference: fit level 2 directly and confirm ackwards reports the *scaled*
  # variant, i.e. it matches chisq.scaled/cfi.scaled and (when they differ)
  # not the naive chisq/cfi.
  fit2 <- lavaan::efa(
    data = as.data.frame(d), nfactors = 2L, rotation = "varimax",
    estimator = "MLR", missing = "listwise"
  )[[1L]]
  fm <- lavaan::fitMeasures(
    fit2, c("chisq", "chisq.scaled", "cfi", "cfi.scaled", "bic")
  )
  fv2 <- x$levels[["2"]]$fit
  expect_equal(fv2[["chi"]], unname(fm[["chisq.scaled"]]), tolerance = 1e-6)
  expect_equal(fv2[["CFI"]], unname(fm[["cfi.scaled"]]), tolerance = 1e-6)
  # MLR retains a proper log-likelihood -> BIC is a real number.
  expect_false(is.na(fv2[["BIC"]]))
  expect_equal(fv2[["BIC"]], unname(fm[["bic"]]), tolerance = 1e-6)
  expect_false(is.na(generics::glance(x)$BIC))
})

test_that("ESEM with a continuous cor + WLSMV is allowed and yields a populated fit row", {
  skip_if_not_installed("lavaan")
  d <- .make_esem_data()
  suppressWarnings(
    x <- cached(ackwards(d, k_max = 3, engine = "esem", cor = "pearson", estimator = "WLSMV"))
  )
  fv <- x$levels[["2"]]$fit
  expect_named(fv, c("chi", "dof", "p_value", "CFI", "TLI", "RMSEA", "SRMR", "BIC"))
  # A non-saturated level carries real fit indices.
  expect_false(is.na(fv[["CFI"]]))
  expect_false(is.na(fv[["RMSEA"]]))
  # Continuous WLSMV is still a limited-information estimator -> no BIC.
  expect_true(is.na(fv[["BIC"]]))
})

test_that("correct is accepted and ignored on the ESEM path (M49 review)", {
  skip_if_not_installed("psych")
  skip_if_not_installed("lavaan")
  # `correct` is a psych::polychoric() continuity correction; ESEM computes its
  # own polychoric inside lavaan, so a non-default `correct` is simply ignored
  # (no error, no effect on the path).
  expect_no_error(suppressWarnings(suppressMessages(
    ackwards(psych::bfi[, 1:6], k_max = 2, engine = "esem", cor = "polychoric", correct = 0)
  )))
})
