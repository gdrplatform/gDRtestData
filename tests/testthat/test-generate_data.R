test_that("generate_response_data computes each drug at its own concentration", {
  cell_lines <- create_synthetic_cell_lines()
  drugs <- create_synthetic_drugs()
  params <- generate_drug_params(drugs, cell_lines)
  clid <- cell_lines$clid[2]
  drug_effect <- function(gnumber, conc) {
    e_inf <- params$e_inf[gnumber, clid]
    ec50 <- params$ec50[gnumber, clid]
    hill <- params$hill_coef[gnumber, clid]
    e_inf + (1 - e_inf) * ec50 ^ hill / (conc ^ hill + ec50 ^ hill)
  }

  df_layout <- prepareData(cell_lines[2, ], drugs[2, ], conc = 1)
  df_2 <- cbind(drugs[26, ], Concentration = c(0, 0.5))
  colnames(df_2) <- paste0(colnames(df_2), "_2")
  df_layout <- data.table::as.data.table(merge.data.frame(df_layout, df_2, by = NULL))
  res <- generate_response_data(df_layout, noise_level = 0, params = params)

  drug_1 <- round(100 * drug_effect(drugs$Gnumber[2], 1), 1)
  drug_2 <- drug_effect(drugs$Gnumber[26], 0.5)
  expect_equal(unique(res[Concentration == 0 & Concentration_2 == 0.5, ReadoutValue]), 100 * drug_2)
  expect_equal(unique(res[Concentration == 1 & Concentration_2 == 0, ReadoutValue]), drug_1)
  expect_equal(unique(res[Concentration == 1 & Concentration_2 == 0.5, ReadoutValue]), drug_1 * drug_2)
  expect_identical(unique(res[Concentration_2 == 0, Gnumber_2]), "vehicle")

  # the same parameters give the same responses, whatever the state of the random generator
  set.seed(10)
  res_2 <- generate_response_data(df_layout, noise_level = 0, params = params)
  expect_identical(res_2, res)
  expect_error(generate_response_data(df_layout, params = list(ec50 = params$ec50)), "hill_coef")
})
