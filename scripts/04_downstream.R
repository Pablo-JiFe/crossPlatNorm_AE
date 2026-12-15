library(dplyr)
library(tidyr)
library(tibble)
library(survival)
library(glmnet)
library(tidymodels)
library(censored)
library(arrow)
library(sigPCA)


source("./scripts/_lib.R")

train_grid_rec            <- readRDS("./data/output_data/train_grid_rec.RDS")
metadata <- readr::read_tsv("./data/output_data/metadata.tsv")


ae <- c("BVAE")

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

pcnt <- seq(0, 20, 10)


# act_func <- c("GELU", "ReLU", "TanH")

act_func <- c("GELU", "ReLU")

files <- list.files("./results/ae_matrix/")


results <-
  ae %>%
  map_dfr(\(a) {

    files_ae <-
      files[sub("^.*_([^_]*)\\.parquet$", "\\1", files) == a]

    cross_norm_meth %>%
      map_dfr(\(i) {
        files_norm <-
          files_ae[files_ae %in% files &
                     sub("^(?:[^_]*_){1}([^_]*)_.*", "\\1", files_ae) == i]
        print("files_norm")

        pcnt %>%
          map_dfr(\(e) {
            files_pcnt <-
              files_norm[files_norm %in% files &
                      sub("^(?:[^_]*_){2}([^_]*)_.*", "\\1", files_norm) == e]

            print("files_pcnt")

            act_func %>%
              map_dfr(\(t) {
                files_act <-
                  files_pcnt[files_pcnt %in% files &
                          sub("^(?:[^_]*_){3}([^_]*)_.*", "\\1", files_pcnt) == t]

                print("files_act")

                if (length(files_act) != 1) {
                  stop(paste(
                    "Expected exactly one file for:",
                    a,
                    i,
                    e,
                    t,
                    "- Found:",
                    length(files_act)
                  ))
                }

                latent_counts <-
                  read_parquet(paste0("./results/ae_matrix/", files_act))

                rbind(
                  cox_regression_lasso(metadata = metadata, latent_counts = latent_counts) %>%
                    pivot_longer(
                      cols = c(c_index, ph, prop_pen),
                      names_to = "test",
                      values_to = "value"
                    )  %>%
                    mutate(overall = "Cox"),

                  pc_res(metadata = metadata, latent_counts = latent_counts) %>%
                    pivot_longer(
                      cols = everything(),
                      names_to = "test",
                      values_to = "value"
                    ) %>%
                    mutate(overall = "PCA")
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
  })


results %>%
  filter(test == "c_index")

results %>%
  filter(test == "cumVar_PC1PC2_test") %>%
  slice_max(order_by = value,
            n = 10,
            with_ties = TRUE)


latent_counts <-
  read_parquet(paste0("./results/ae_matrix/conc_npn_20_ReLU_lat_BVAE.parquet"))


obj <- pc_obj(metadata = metadata, latent_counts = latent_counts)



obj$pca_train$x %>%
  as.data.frame() %>%
  rownames_to_column("sampleID") %>%
  left_join(metadata, by = "sampleID") %>%
  mutate(
    rnaseq = ifelse(sampleID %in% train_grid_rec[[2]], "YES", "NO"),
    why = ifelse(PC1 < 0, "yes", "no")
  ) %>%
  ggplot(aes(x = PC1, y = PC2, colour =  PAM50)) +
  geom_jitter()


obj$pca_test %>%
  as.data.frame() %>%
  rownames_to_column("sampleID") %>%
  left_join(metadata, by = "sampleID") %>%
  mutate(
    rnaseq = ifelse(sampleID %in% train_grid_rec[[2]], "YES", "NO"),
    why = ifelse(PC1 < 0, "yes", "no")
  ) %>%
  ggplot(aes(x = PC1, y = PC2, colour =  PAM50)) +
  geom_jitter()


ggplot(
  obj$pca_train$x %>%
    as.data.frame() %>%
    rownames_to_column("sampleID") %>%
    left_join(metadata, by = "sampleID") %>%
    mutate(rnaseq = ifelse(sampleID %in% train_grid_rec[[2]], "YES", "NO")),
  aes(x = PC1, y = PC2, colour = rnaseq)
) +
  geom_jitter()

