test_that("marginaleffects 1.0 uses semiBRM predictions", {
  skip_if_not_installed("marginaleffects", "1.0.0")
  nd <- .d_test[1:5, ]
  pred <- marginaleffects::get_predict(.fit_test, newdata = nd, type = "response")
  expect_true("estimate" %in% names(pred))
  expect_false("rowid" %in% names(pred))
  expect_equal(nrow(pred), nrow(nd))

  nd$rowid <- seq_len(nrow(nd))
  pred_id <- marginaleffects::get_predict(.fit_test, newdata = nd, type = "response")
  expect_equal(pred_id$rowid, nd$rowid)

  sl <- marginaleffects::avg_slopes(.fit_test, variables = "x2")
  expect_s3_class(sl, "data.frame")
  expect_true(is.finite(sl$estimate[[1L]]))
})
