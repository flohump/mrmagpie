test_that("toolFitAgeInventory reaches the country target and keeps the cell totals", {
  cells <- c("0p25.0p25.AAA", "0p75.0p25.AAA", "5p25.5p25.BBB")
  ageAreas <- new.magpie(cells, NULL, c("class1", "class2"), fill = 0, sets = c("x", "y", "iso", "year", "data"))
  ageAreas[, , "class1"] <- c(3, 2, 1)
  ageAreas[, , "class2"] <- c(1, 2, 5)
  target <- new.magpie("AAA", NULL, c("class1", "class2"), fill = 0.5)

  fitted <- toolFitAgeInventory(ageAreas, target)

  # the fit keeps the odds ratio 3 of the two cells: class1 of cell 1 solves x^2 / (4 - x)^2 = 3
  class1Cell1 <- 4 * sqrt(3) / (1 + sqrt(3))
  expect_equal(as.vector(fitted["AAA", , "class1"]), c(class1Cell1, 4 - class1Cell1), tolerance = 1e-5)
  expect_equal(as.vector(dimSums(fitted, dim = 3)), c(4, 4, 6))
  expect_identical(fitted["BBB", , ], ageAreas["BBB", , ])
})
