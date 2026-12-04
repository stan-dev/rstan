test_that("cxxfunctionplus() keeps the compile error and removes its sink", {
  skip_on_cran()
  n_sinks <- sink.number()
  err <- tryCatch(
    cxxfunctionplus(methods::signature(), body = "this is not C++;",
                    plugin = "Rcpp", module_name = ""),
    error = function(e) e
  )
  expect_s3_class(err, "error")
  expect_false(grepl("invalid connection", conditionMessage(err)))
  expect_match(conditionMessage(err), "error", ignore.case = TRUE)
  expect_equal(sink.number(), n_sinks)
})
