library(dplyr)
library(tidyr)
library(tibble)
library(survival)
library(glmnet)
library(tidymodels)
library(censored)
library(arrow)

source("./scripts/_lib.R")


metadata <- readr::read_tsv("./data/output_data/metadata.tsv")


#
# cross_norm_meth <-
#   c(
#     "qn",
#     "npn",
#     "no",
#     "z",
#     "tdm"
#   )


cross_norm_meth <-
  c("qn", "npn")

#pcnt <- seq(0, 100, 10)

pcnt <- seq(0, 50, 10)


# act_func <- c("GELU", "ReLU", "TanH")

act_func <- c("GELU", "ReLU")

files <- list.files("./results/ae_matrix/")


results_cox <-
  cross_norm_meth %>%
  map_dfr(\(i) {

    files_norm <-
      files[sub("^(?:[^_]*_){1}([^_]*)_.*", "\\1", files) == i]

    pcnt %>%
      map_dfr(\(e) {

        files_pcnt <-
          files[files %in% files_norm &
                  sub("^(?:[^_]*_){2}([^_]*)_.*", "\\1", files) == e]

        act_func %>%
          map_dfr(\(t) {

            files_act <-
              files[files %in% files_pcnt &
                      sub("^(?:[^_]*_){3}([^_]*)_.*", "\\1", files) == t]

            if (length(files_act) != 1) {
              stop(
                paste(
                  "Expected exactly one file for:",
                  i, e, t,
                  "- Found:", length(files_act)
                )
              )
            }

            latent_counts <-
              read_parquet(
                paste0("./results/ae_matrix/", files_act)
              )

            cox_regression_lasso(
              metadata = metadata,
              latent_counts = latent_counts
            ) %>%
              mutate(
                cross = i,
                pcnt = e,
                act = t,
                full_name = paste0(i, "_", e, "_", t)


              )

          })

      })

  })
results_cox %>%
  group_by(cross, pcnt) %>%
  slice_max(order_by = c_index, n = 1)


results_cox %>%
  group_by(cross, pcnt) %>%
  slice_min(order_by = c_index, n = 1)
