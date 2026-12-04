test_that("cxxfunctionplus() keeps the compile error and removes its sink", {
  skip_on_cran()
  skip_if_not(pkgbuild::has_build_tools())
  n_sinks <- sink.number()
  # a failing version can leave its sink open; remove it for later tests
  on.exit(while (sink.number() > n_sinks) sink(), add = TRUE)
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
