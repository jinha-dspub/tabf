test_that("evaluef handles risk, protective, null, non-rare, and missing CI", {
  # Risk estimate > 1 with CI > 1 (VanderWeele & Ding 2017: OR = 1.14, LCL = 1.04)
  ev1 <- evaluef(1.14, 1.04, 1.24)
  expect_equal(ev1$evalue_point, round(1.14 + sqrt(1.14 * 0.14), 2))
  expect_equal(ev1$evalue_ci, round(1.04 + sqrt(1.04 * 0.04), 2))
  expect_equal(ev1$label, "1.54 (CI 1.24)")

  # CI crossing 1 -> evalue_ci = 1.00
  ev_null <- evaluef(1.20, 0.95, 1.52)
  expect_equal(ev_null$evalue_ci, 1.00)

  # Protective estimate < 1 (OR = 0.50, CI 0.40-0.63 -> 1/0.50 = 2.0 -> 2 + sqrt(2) = 3.41)
  ev_prot <- evaluef(0.50, 0.40, 0.63)
  expect_equal(ev_prot$evalue_point, 3.41)
  expect_equal(ev_prot$evalue_ci, round((1 / 0.63) + sqrt((1 / 0.63) * ((1 / 0.63) - 1)), 2))

  # Non-rare outcome conversion (sqrt(OR))
  ev_common <- evaluef(4.0, 2.25, 7.1, rare = FALSE)
  expect_equal(ev_common$evalue_point, round(2 + sqrt(2), 2))
  expect_equal(ev_common$evalue_ci, round(1.5 + sqrt(1.5 * 0.5), 2))

  # No CI supplied -> evalue_ci is NA, label omits CI
  ev_noci <- evaluef(2.0)
  expect_true(is.na(ev_noci$evalue_ci))
  expect_equal(ev_noci$label, "3.41")
})

test_that("renderTabf supports df, kable, and html formats", {
  df <- tibble::tibble(Variables = c("Sex", ""), Values = c("Male", "Female"), Rate = c("10.0%", "12.5%"))
  expect_s3_class(renderTabf(df, format = "df"), "tbl_df")
  expect_s3_class(renderTabf(df, format = "html"), "htmlTable")
  if (requireNamespace("knitr", quietly = TRUE)) {
    kb <- renderTabf(df, format = "kable", caption = "Test table")
    expect_s3_class(kb, "knitr_kable")
  }
})

test_that("tabf, oddf, and oddsTabf work standalone and respect custom model_names + formats", {
  set.seed(42)
  n <- 300
  df <- data.frame(
    y = rbinom(n, 1, 0.35),
    grp = factor(sample(c("Ref", "Mid", "High"), n, replace = TRUE), levels = c("Ref", "Mid", "High")),
    sex = factor(sample(c("M", "F"), n, replace = TRUE)),
    age = rnorm(n, 42, 10)
  )

  # tabf without attaching tidyverse
  t1 <- tabf(df, stratas = "y", catVars = c("grp", "sex"), conVars = "age")
  expect_true(is.data.frame(t1))
  expect_true("p.value" %in% names(t1))

  # oddf plain vs html
  m1 <- glm(y ~ grp, data = df, family = binomial())
  m2 <- glm(y ~ grp + sex + age, data = df, family = binomial())

  o_html <- oddf(m1, plain = FALSE)
  o_plain <- oddf(m1, plain = TRUE)
  expect_false(any(grepl("<span", o_plain$OR95CI)))

  # oddsTabf default backward-compatible html + custom model_names without NA leaks
  ot_html <- oddsTabf(m1, m2, model_names = c("Crude", "Adjusted"))
  expect_s3_class(ot_html, "htmlTable")

  ot_df <- oddsTabf(m1, m2, model_names = c("Crude", "Adjusted"), format = "df", evalue = TRUE)
  expect_s3_class(ot_df, "tbl_df")
  expect_true(all(c("Crude", "Adjusted", "E-value (CI)") %in% names(ot_df)))
  expect_false(any(is.na(ot_df$Crude)))
  expect_false(any(is.na(ot_df$Adjusted)))
})

test_that("svyTabf computes survey-weighted Table 1 with Rao-Scott and Wald F tests", {
  skip_if_not_installed("survey")
  set.seed(123)
  n <- 400
  df <- data.frame(
    grp = factor(sample(c("Low", "Normal", "High"), n, replace = TRUE), levels = c("Low", "Normal", "High")),
    sex = factor(sample(c("Male", "Female"), n, replace = TRUE)),
    age = rnorm(n, 40, 8),
    wt = runif(n, 0.5, 2.5)
  )
  des <- survey::svydesign(ids = ~1, weights = ~wt, data = df)

  # Stratified with Total
  st1 <- svyTabf(des, stratas = "grp", catVars = "sex", conVars = "age", total = TRUE, format = "df")
  expect_s3_class(st1, "tbl_df")
  expect_true("p.value" %in% names(st1))
  expect_true(any(grepl("^Total \\(n = 400\\)$", names(st1))))
  expect_equal(nrow(st1), 3) # 2 sex levels + 1 age row

  # Univariate (stratas = NULL)
  st_uni <- svyTabf(des, stratas = NULL, catVars = "sex", conVars = "age", format = "df")
  expect_false("p.value" %in% names(st_uni))
  expect_equal(ncol(st_uni), 3)

  # Kable + HTML outputs
  if (requireNamespace("knitr", quietly = TRUE)) {
    expect_s3_class(svyTabf(des, stratas = "grp", catVars = "sex", format = "kable"), "knitr_kable")
  }
  expect_s3_class(svyTabf(des, stratas = "grp", catVars = "sex", format = "html"), "htmlTable")
})

test_that("rerif matches analytical values and numerical finite-difference Delta-method SEs", {
  set.seed(2026)
  n <- 2000
  e1 <- rbinom(n, 1, 0.4)
  e2 <- rbinom(n, 1, 0.3)
  lp <- -2.2 + 0.5 * e1 + 0.7 * e2 + 0.6 * e1 * e2
  y <- rbinom(n, 1, plogis(lp))
  df <- data.frame(y = y, e1 = e1, e2 = e2)
  fit <- glm(y ~ e1 * e2, data = df, family = binomial())

  res <- rerif(fit, "e1", "e2", digits = 3, format = "df")
  expect_s3_class(res, "tbl_df")
  expect_equal(nrow(res), 6)

  # Verify RERI, AP, S SEs via numerical finite differences
  b <- stats::coef(fit)[c("e1", "e2", "e1:e2")]
  V <- stats::vcov(fit)[c("e1", "e2", "e1:e2"), c("e1", "e2", "e1:e2")]
  num_grad <- function(fn, x, eps = 1e-6) {
    vapply(seq_along(x), function(i) {
      xp <- x; xm <- x
      xp[i] <- xp[i] + eps; xm[i] <- xm[i] - eps
      (fn(xp) - fn(xm)) / (2 * eps)
    }, numeric(1))
  }
  fn_reri <- function(x) exp(sum(x)) - exp(x[1]) - exp(x[2]) + 1
  fn_ap   <- function(x) fn_reri(x) / exp(sum(x))
  fn_logs <- function(x) log((exp(sum(x)) - 1) / ((exp(x[1]) - 1) + (exp(x[2]) - 1)))

  se_reri_num <- sqrt(as.numeric(t(num_grad(fn_reri, b)) %*% V %*% num_grad(fn_reri, b)))
  se_ap_num   <- sqrt(as.numeric(t(num_grad(fn_ap, b)) %*% V %*% num_grad(fn_ap, b)))
  se_logs_num <- sqrt(as.numeric(t(num_grad(fn_logs, b)) %*% V %*% num_grad(fn_logs, b)))

  z <- stats::qnorm(0.975)
  expect_equal(res$LCL[4], unname(round(fn_reri(b) - z * se_reri_num, 4)), tolerance = 1e-3)
  expect_equal(res$LCL[5], unname(round(fn_ap(b) - z * se_ap_num, 4)), tolerance = 1e-3)
  expect_equal(res$LCL[6], unname(round(exp(fn_logs(b) - z * se_logs_num), 4)), tolerance = 1e-3)

  # Also works on svyglm
  skip_if_not_installed("survey")
  df$wt <- runif(n, 0.5, 2.0)
  des <- survey::svydesign(ids = ~1, weights = ~wt, data = df)
  sfit <- survey::svyglm(y ~ e1 * e2, design = des, family = quasibinomial())
  sres <- rerif(sfit, "e1", "e2", format = "df")
  expect_equal(nrow(sres), 6)
  expect_true(sres$Estimate[4] > 0)
})

test_that("poolTabf compares multiple glm/svyglm models with term filtering and E-values", {
  skip_if_not_installed("survey")
  set.seed(77)
  n <- 600
  df <- data.frame(
    y = rbinom(n, 1, 0.3),
    wh = factor(sample(c("35-40", "<35", ">52"), n, replace = TRUE), levels = c("35-40", "<35", ">52")),
    age = rnorm(n, 45, 10),
    wt1 = runif(n, 0.5, 2.0),
    wt2 = runif(n, 0.8, 1.5)
  )
  des1 <- survey::svydesign(ids = ~1, weights = ~wt1, data = df)
  des2 <- survey::svydesign(ids = ~1, weights = ~wt2, data = df)

  m_crude <- survey::svyglm(y ~ wh, design = des1, family = quasibinomial())
  m_norm  <- survey::svyglm(y ~ wh + age, design = des1, family = quasibinomial())
  m_eq    <- survey::svyglm(y ~ wh + age, design = des2, family = quasibinomial())
  m_unwt  <- glm(y ~ wh + age, data = df, family = binomial())

  pt <- poolTabf(
    m_crude, m_norm, m_eq, m_unwt,
    model_names = c("Crude", "Primary (wt_norm)", "Equal (wt_equal)", "Unweighted"),
    terms = "wh",
    evalue = TRUE,
    format = "df"
  )
  expect_s3_class(pt, "tbl_df")
  expect_equal(nrow(pt), 3) # 3 wh levels only (age filtered out!)
  expect_true(all(c("Variables", "Values", "Crude", "Primary (wt_norm)", "Equal (wt_equal)", "Unweighted", "E-value (CI)") %in% names(pt)))
  expect_equal(pt$`E-value (CI)`[1], "\u2014") # Reference level
})
