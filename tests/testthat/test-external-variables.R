library(nlme)

test_that("Fisher_info, varcomp_vcov, and g_mlm work with external variables and subsetting (issue #56)", {
  H4 <- data.frame(
    SUBJCODE = c("6807", "6807", "6807", "6807", "6817", "6817", "6817", "6817",
                 "6818", "6818", "6818", "6818", "6820", "6820", "6820", "6820",
                 "6821", "6821", "6821", "6821", "6824", "6824", "6824", "6824",
                 "6828", "6828", "6828", "6828", "6831", "6831", "6831", "6831",
                 "6842", "6842", "6842", "6842", "6853", "6853", "6853", "6853"),
    Treatment = c("Blue", "Red", "Green", "Yellow", "Green", "Blue", "Red", "Yellow",
                  "Yellow", "Blue", "Green", "Red", "Yellow", "Green", "Red", "Blue",
                  "Green", "Blue", "Red", "Yellow", "Yellow", "Red", "Blue", "Green",
                  "Green", "Blue", "Red", "Yellow", "Green", "Red", "Yellow", "Blue",
                  "Yellow", "Blue", "Green", "Red", "Yellow", "Green", "Red", "Blue"),
    BLDBP = c(68.7, 68.7, 68.7, 68.7, 86.3, 86.3, 86.3, 86.3, 79.8, 79.8,
              79.8, 79.8, 62.3, 62.3, 62.3, 62.3, 70.8, 70.8, 70.8, 70.8,
              93.2, 93.2, 93.2, 93.2, 75.0, 75.0, 75.0, 75.0, 72.7, 72.7,
              72.7, 72.7, 78.8, 78.8, 78.8, 78.8, 74.2, 74.2, 74.2, 74.2),
    DBP = c(75.2, 74.5, 73.5, 76.3, 80.8, 81.0, 80.7, 75.3, 86.3, 79.2,
            71.2, 82.7, 63.5, 64.8, 64.0, NA, 59.5, 67.2, 65.3, 66.3,
            79.8, 83.2, 90.2, 76.8, 72.5, 69.5, 69.3, 70.2, 72.0, NA,
            NA, NA, 74.3, 73.8, 74.5, 81.2, 73.5, 67.0, 79.3, 74.8),
    hei = c("l1", "l1", "l2", "l2", "l2", "l1", "l1", "l2", "l2", "l1",
            "l2", "l1", "l2", "l2", "l1", "l1", "l2", "l1", "l1", "l2",
            "l2", "l1", "l1", "l2", "l2", "l1", "l1", "l2", "l2", "l1",
            "l2", "l1", "l2", "l1", "l2", "l1", "l2", "l2", "l1", "l1"),
    pro = c("l1", "l2", "l1", "l2", "l1", "l1", "l2", "l2", "l2", "l1",
            "l1", "l2", "l2", "l1", "l2", "l1", "l1", "l1", "l2", "l2",
            "l2", "l2", "l1", "l1", "l1", "l1", "l2", "l2", "l1", "l2",
            "l2", "l1", "l2", "l1", "l1", "l2", "l2", "l1", "l2", "l1"),
    Period2 = c(1, 2, 3, 4, 1, 2, 3, 4, 1, 2, 3, 4, 1, 2, 3, 4, 1, 2, 3, 4,
                1, 2, 3, 4, 1, 2, 3, 4, 1, 2, 3, 4, 1, 2, 3, 4, 1, 2, 3, 4),
    stringsAsFactors = TRUE
  )

  # nlme::asOneFormula evaluates variables outside `data` in .GlobalEnv
  ext_names <- c("lmeInfo_test_logDBP", "lmeInfo_test_logBLDBP",
                 "lmeInfo_test_tl", "lmeInfo_test_tl2", "lmeInfo_test_ext_hei")
  on.exit(rm(list = intersect(ext_names, ls(envir = .GlobalEnv)), envir = .GlobalEnv), add = TRUE)

  logDBP <- log(H4$DBP + 1)
  logBLDBP <- log(H4$BLDBP + 1)
  tl <- !is.na(logDBP) & !is.na(logBLDBP)
  tl2 <- H4$Treatment != "Blue"

  assign("lmeInfo_test_logDBP", logDBP, envir = .GlobalEnv)
  assign("lmeInfo_test_logBLDBP", logBLDBP, envir = .GlobalEnv)
  assign("lmeInfo_test_tl", tl, envir = .GlobalEnv)
  assign("lmeInfo_test_tl2", tl2, envir = .GlobalEnv)
  assign("lmeInfo_test_ext_hei", H4$hei, envir = .GlobalEnv)

  H4_in <- H4
  H4_in$lmeInfo_test_logDBP <- logDBP
  H4_in$lmeInfo_test_logBLDBP <- logBLDBP
  H4_in$lmeInfo_test_ext_hei <- H4$hei

  fit_out <- lme(lmeInfo_test_logDBP ~ lmeInfo_test_logBLDBP + hei + pro,
                 data = H4,
                 random = ~ 1 | SUBJCODE,
                 correlation = corAR1(0.16, form = ~ Period2 | SUBJCODE),
                 subset = lmeInfo_test_tl)
  fit_in <- lme(lmeInfo_test_logDBP ~ lmeInfo_test_logBLDBP + hei + pro,
                data = H4_in,
                random = ~ 1 | SUBJCODE,
                correlation = corAR1(0.16, form = ~ Period2 | SUBJCODE),
                subset = lmeInfo_test_tl)

  expect_equal(extract_varcomp(fit_out), extract_varcomp(fit_in))
  expect_equal(Fisher_info(fit_out, type = "expected"), Fisher_info(fit_in, type = "expected"))
  expect_equal(Fisher_info(fit_out, type = "average"), Fisher_info(fit_in, type = "average"))
  expect_equal(varcomp_vcov(fit_out), varcomp_vcov(fit_in))
  expect_equal(
    g_mlm(fit_out, p_const = c(0, 0, 1, 0), r_const = c(1, 0, 1), infotype = "expected"),
    g_mlm(fit_in, p_const = c(0, 0, 1, 0), r_const = c(1, 0, 1), infotype = "expected")
  )

  # keep.data = FALSE
  fit_kd <- lme(lmeInfo_test_logDBP ~ lmeInfo_test_logBLDBP + hei + pro,
                data = H4,
                random = ~ 1 | SUBJCODE,
                correlation = corAR1(0.16, form = ~ Period2 | SUBJCODE),
                subset = lmeInfo_test_tl,
                keep.data = FALSE)
  expect_equal(Fisher_info(fit_kd), Fisher_info(fit_in))

  # na.omit and na.exclude without subset, and combined with subset
  for (na_act in list(na.omit, na.exclude)) {
    m_out <- lme(lmeInfo_test_logDBP ~ lmeInfo_test_logBLDBP + hei + pro,
                 data = H4, random = ~ 1 | SUBJCODE,
                 correlation = corAR1(0.16, form = ~ Period2 | SUBJCODE),
                 na.action = na_act)
    m_in <- lme(lmeInfo_test_logDBP ~ lmeInfo_test_logBLDBP + hei + pro,
                data = H4_in, random = ~ 1 | SUBJCODE,
                correlation = corAR1(0.16, form = ~ Period2 | SUBJCODE),
                na.action = na_act)
    expect_equal(Fisher_info(m_out, type = "expected"), Fisher_info(m_in, type = "expected"))
    expect_equal(Fisher_info(m_out, type = "average"), Fisher_info(m_in, type = "average"))
  }

  m_both_out <- lme(lmeInfo_test_logDBP ~ lmeInfo_test_logBLDBP + hei + pro,
                    data = H4, random = ~ 1 | SUBJCODE,
                    subset = lmeInfo_test_tl2, na.action = na.omit)
  m_both_in <- lme(lmeInfo_test_logDBP ~ lmeInfo_test_logBLDBP + hei + pro,
                   data = H4_in, random = ~ 1 | SUBJCODE,
                   subset = lmeInfo_test_tl2, na.action = na.omit)
  expect_equal(Fisher_info(m_both_out), Fisher_info(m_both_in))

  # External varIdent grouping variable + separate_variances = TRUE
  m_vi_out <- lme(lmeInfo_test_logDBP ~ lmeInfo_test_logBLDBP + hei + pro,
                  data = H4, random = ~ 1 | SUBJCODE,
                  weights = varIdent(form = ~ 1 | lmeInfo_test_ext_hei),
                  subset = lmeInfo_test_tl)
  m_vi_in <- lme(lmeInfo_test_logDBP ~ lmeInfo_test_logBLDBP + hei + pro,
                 data = H4_in, random = ~ 1 | SUBJCODE,
                 weights = varIdent(form = ~ 1 | lmeInfo_test_ext_hei),
                 subset = lmeInfo_test_tl)
  expect_equal(extract_varcomp(m_vi_out, separate_variances = TRUE),
               extract_varcomp(m_vi_in, separate_variances = TRUE))
  expect_equal(Fisher_info(m_vi_out, separate_variances = TRUE),
               Fisher_info(m_vi_in, separate_variances = TRUE))

  # gls with external variables, subset, na.omit, and varIdent
  g_out <- gls(lmeInfo_test_logDBP ~ lmeInfo_test_logBLDBP + hei + pro,
               data = H4,
               correlation = corAR1(0.16, form = ~ Period2 | SUBJCODE),
               weights = varIdent(form = ~ 1 | lmeInfo_test_ext_hei),
               subset = lmeInfo_test_tl2, na.action = na.omit)
  g_in <- gls(lmeInfo_test_logDBP ~ lmeInfo_test_logBLDBP + hei + pro,
              data = H4_in,
              correlation = corAR1(0.16, form = ~ Period2 | SUBJCODE),
              weights = varIdent(form = ~ 1 | lmeInfo_test_ext_hei),
              subset = lmeInfo_test_tl2, na.action = na.omit)
  expect_equal(Fisher_info(g_out, separate_variances = TRUE),
               Fisher_info(g_in, separate_variances = TRUE))
  expect_equal(g_mlm(g_out, p_const = c(0, 0, 1, 0), r_const = c(0, 1, 0)),
               g_mlm(g_in, p_const = c(0, 0, 1, 0), r_const = c(0, 1, 0)))
})

test_that("lme with external random-effect covariate works with subsetting", {
  data(Orthodont)
  ext_names <- c("lmeInfo_test_age_c", "lmeInfo_test_orth_sub")
  on.exit(rm(list = intersect(ext_names, ls(envir = .GlobalEnv)), envir = .GlobalEnv), add = TRUE)

  age_c <- Orthodont$age - 11
  orth_sub <- Orthodont$Sex == "Male"
  assign("lmeInfo_test_age_c", age_c, envir = .GlobalEnv)
  assign("lmeInfo_test_orth_sub", orth_sub, envir = .GlobalEnv)

  Orthodont_in <- Orthodont
  Orthodont_in$lmeInfo_test_age_c <- age_c

  m_re_out <- lme(distance ~ lmeInfo_test_age_c,
                  data = Orthodont,
                  random = ~ 1 + lmeInfo_test_age_c | Subject,
                  subset = lmeInfo_test_orth_sub)
  m_re_in <- lme(distance ~ lmeInfo_test_age_c,
                 data = Orthodont_in,
                 random = ~ 1 + lmeInfo_test_age_c | Subject,
                 subset = lmeInfo_test_orth_sub)

  expect_equal(Fisher_info(m_re_out, type = "expected"), Fisher_info(m_re_in, type = "expected"))
  expect_equal(Fisher_info(m_re_out, type = "average"), Fisher_info(m_re_in, type = "average"))
})
