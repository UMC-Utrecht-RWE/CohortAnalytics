# Run from the repository root: Rscript tests/testthat/test_core_function.R
# The expected result was generated from the local D4 input files for analysis 2.
library(data.table)

root <- if (dir.exists("tests/testthat/data")) "." else "../.."

testthat::test_that("analysis 2 computes the expected cohort rates", {
  data_dir <- file.path(root, "tests/testthat/data")
  aesifup <- as.data.table(readRDS(file.path(
    data_dir,
    "D4_StudyCohortFup_Main.RDS"
  )))
  weights <- as.data.table(readRDS(file.path(
    data_dir,
    "D4_PS_Weights_IPTW_Main.RDS"
  )))

  setnames(
    aesifup,
    c("fup_length_days_est2", "fup_length_pm_est2", "event_est2"),
    c("fup", "pm", "eventCount")
  )
  aesifup[, `:=`(
    eventCount = as.integer(as.character(eventCount)),
    id = match_id
  )]
  setnames(weights, "stabilized_trunc_iptw", "ip_weight")
  keys <- intersect(
    names(aesifup),
    c("person_id", "T0", "T1", "group", "match_id")
  )
  aesifup <- merge(
    aesifup,
    weights[, c(keys, "ip_weight"), with = FALSE],
    by = keys,
    all.x = TRUE
  )
  aesifup[, group := factor(group, levels = c("CONTROL", "EXPOSED"))]
  aesifup[, person_id_num := as.numeric(as.factor(person_id))]
  setorder(aesifup, person_id_num)
  aesifup[, pm_offset := log(pm)]

  actual <- CohortAnalytics::compute_rates_cohort(
    aesifup_input = aesifup,
    fupCol = "fup",
    pyrCol = "pm",
    pyr_offset = "pm_offset",
    eventCol = "eventCount",
    iptw = "ip_weight",
    idCol = "person_id_num",
    timeVar = NULL,
    incidence_model = "logbinomial",
    target_aesi = "SV_HOSP_RSV_LRTI",
    type = "incidence",
    CImethod = "wilson",
    risk_type = "incidence",
    CumulativeInc = FALSE,
    comparison_measures = TRUE,
    scale_IR = 100000,
    model_based_control = FALSE,
    weighted_IR = FALSE,
    end_risk = NULL,
    output_format = "data.frame",
    minimum_count_for_comparative = 3
  )

  expected <- read.csv(
    file.path(data_dir, "test_core_function_expected.csv"),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  testthat::expect_equal(actual, expected, tolerance = 1e-6)
})
