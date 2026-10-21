test_that("Prune method works", {
  # Data manipulation
  data(epileptic)

  epileptic_dfs <- split_wide_df(
    epileptic,
    ids = "id",
    times = "time",
    static = c(
      "with.time",
      "with.status",
      "treat",
      "age",
      "gender",
      "learn.dis"
    ),
    dynamic = c("dose"),
    measurement_name = "value"
  )

  static <- epileptic_dfs$df_static
  dynamic <- epileptic_dfs$df_dynamic

  landmarking_object <- LandmarkAnalysis(
    data_static = static,
    data_dynamic = dynamic,
    event_indicator = "with.status",
    ids = "id",
    event_time = "with.time",
    times = "time",
    measurements = "value"
  )
  landmarking_object <- landmarking_object |>
    compute_risk_sets(landmarks = 365.25)

  landmarking_object <- landmarking_object |>
    fit_longitudinal(
      landmarks = 365.25,
      method = "lme4",
      formula = value ~ treat + age + gender + learn.dis + (1 | id),
      dynamic_covariates = c("dose")
    ) |>
    predict_longitudinal(
      landmarks = 365.25,
      method = "lme4",
      allow.new.levels = TRUE,
      dynamic_covariates = c("dose")
    ) |>
    fit_survival(
      formula = Surv(event_time, event_status) ~
        treat + age + gender + learn.dis + dose,
      landmarks = 365.25,
      horizons = 2 * 365.25,
      method = "coxph",
      dynamic_covariates = c("dose")
    ) |>
    predict_survival(
      landmarks = 365.25,
      horizons = 2 * 365.25,
      type = "survival"
    )

  expect_error(
    prune(
      landmarking_object,
      landmark = 365.26
    ),
    "The risk set at landmark time 365.26 has not been computed"
  )

  expect_message(
    {
      landmarking_object <- prune(
        landmarking_object,
        landmark = 365.25
      )
    },
    "Pruning landmark time 365.25."
  )

  expect_length(
    unlist(list(
      landmarking_object@risk_sets,
      landmarking_object@survival_predictions,
      landmarking_object@survival_fits,
      landmarking_object@survival_datasets,
      landmarking_object@longitudinal_predictions,
      landmarking_object@longitudinal_fits
    )),
    0
  )
})

test_that("Prune invalidates superlandmark slots referencing the pruned landmark", {
  data(epileptic)

  epileptic_dfs <- split_wide_df(
    epileptic,
    ids = "id",
    times = "time",
    static = c(
      "with.time",
      "with.status",
      "treat",
      "age",
      "gender",
      "learn.dis"
    ),
    dynamic = c("dose"),
    measurement_name = "value"
  )

  superlandmark_landmarks <- c(365.25, 548, 730.5)
  unrelated_landmark <- 180
  w <- 365.25

  landmarking_object <- LandmarkAnalysis(
    data_static = epileptic_dfs$df_static,
    data_dynamic = epileptic_dfs$df_dynamic,
    event_indicator = "with.status",
    ids = "id",
    event_time = "with.time",
    times = "time",
    measurements = "value"
  ) |>
    compute_risk_sets(c(superlandmark_landmarks, unrelated_landmark)) |>
    fit_superlandmark(
      formula = Surv(event_time, event_status) ~
        treat * splines::ns(LM, 2) + age + strata(LM),
      landmarks = superlandmark_landmarks,
      w = w
    ) |>
    predict_superlandmark(landmarks = superlandmark_landmarks, w = w)

  model_name <- "365.25,548,730.5-365.25"
  expect_true(model_name %in% names(landmarking_object@superlandmark_fits))

  # Pruning a landmark that is NOT part of the superlandmark model's landmark
  # set leaves the superlandmark model untouched.
  landmarking_object <- suppressMessages(
    prune(landmarking_object, landmark = unrelated_landmark)
  )
  expect_true(model_name %in% names(landmarking_object@superlandmark_fits))
  expect_true(model_name %in% names(landmarking_object@superlandmark_datasets))
  expect_true(
    model_name %in% names(landmarking_object@superlandmark_predictions)
  )

  # Pruning a landmark that IS part of the superlandmark model's landmark set
  # invalidates it across every superlandmark slot.
  landmarking_object <- suppressMessages(
    prune(landmarking_object, landmark = 730.5)
  )
  expect_length(
    unlist(list(
      landmarking_object@superlandmark_fits,
      landmarking_object@superlandmark_datasets,
      landmarking_object@superlandmark_predictions
    )),
    0
  )
})
