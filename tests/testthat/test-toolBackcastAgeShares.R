test_that("toolBackcastAgeShares moves shares back and keeps the oldest class", {
  ageShares <- matrix(0, nrow = 1, ncol = 15, dimnames = list("cell", paste0("class", 1:15)))
  ageShares[1, c("class1", "class2", "class3", "class15")] <- c(0.2, 0.4, 0.1, 0.3)

  backcast <- toolBackcastAgeShares(ageShares, 15)

  # 15 years drop class1 and the younger half of class2; the older half of class2 and the younger half of class3
  # form the new class1, the older half of class3 the new class2
  expected <- ageShares
  expected[1, ] <- c(0.25, 0.05, rep(0, 12), 0.3)
  expect_equal(backcast, expected)
  expect_identical(toolBackcastAgeShares(ageShares, 0), ageShares)
  expect_error(toolBackcastAgeShares(ageShares, 7), "multiple of 5")
})
