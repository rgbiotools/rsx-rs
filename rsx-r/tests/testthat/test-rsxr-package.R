test_that("rsx_version reports a semantic version", {
  v <- rsx_version()
  expect_type(v, "character")
  expect_match(v, "^[0-9]+\\.[0-9]+\\.[0-9]+")
})
