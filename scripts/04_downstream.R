library(dplyr)
library(tidyr)
library(tibble)
library(survival)
library(glmnet)
library(tidymodels)
library(censored)
library(arrow)
library(sigPCA)
library(future)
library(kernlab)
library(themis)
library(tidymodels)
library(ranger)


source("./scripts/_lib.R")

train_grid_rec            <- readRDS("./data/output_data/train_grid_rec.RDS")
test_grid_rec <- readRDS("./data/output_data/test_grid_rec.RDS")

metadata <- readr::read_tsv("./data/output_data/metadata.tsv")
metadata <-
  metadata %>%
  mutate(PAM50_sim = ifelse(substr(start = 1, stop = 3, PAM50) == "Lum", "Lum", PAM50),
         stage_sim = case_when(
           substr(start = 7, stop = 9, AJCC_Stage_nature2012) == "IIA" | substr(start = 7, stop = 9, AJCC_Stage_nature2012) == "IIB" ~ "Stage II",
           substr(start = 7, stop = 8, AJCC_Stage_nature2012) == "IB" | substr(start = 7, stop = 8, AJCC_Stage_nature2012) == "IA" ~ "Stage I",
           substr(start = 7, stop = 9, AJCC_Stage_nature2012) == "III" ~ "StageIII",
           TRUE ~ AJCC_Stage_nature2012
         )
           )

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
                    mutate(overall = "PCA"),
                  svm(metadata = metadata, latent_counts = latent_counts, cluster = "PAM50_sim") %>%
                    pivot_longer(
                      cols = c(correct_PAM50_sim, youden_j),
                      names_to = "test",
                      values_to = "value"
                    ),
                  svm(metadata = metadata, latent_counts = latent_counts, cluster = "rnaseq", train_grid = train_grid_rec, test_grid = test_grid_rec, pcnt = e) %>%
                    pivot_longer(
                      cols = c(correct_rnaseq, youden_j),
                      names_to = "test",
                      values_to = "value"
                    ),
                  random_forest(metadata = metadata, latent_counts = latent_counts) %>%
                    mutate(overall = "RandFor")
                  ) %>%
              mutate(
                ae = a,
                cross = i,
                pcnt = e,
                act = t,
                comp = ifelse(pcnt %in% c(0,100), 1, 0),
                full_name = paste0(i, "_", e, "_", t)
              )
              })

          })

      })
  })


results_summ <-
  results  %>%
  filter(comp == 0) %>%
  group_by(cross, act, ae, test) %>%
  filter(test %in% c("c_index", "accuracy", "correct_PAM50_sim", "cumVar_PC1PC2_test", "n_sig_pc_tr", "roc_auc")) %>%
  summarise(value = median(value)) %>%
  mutate(calc = "median") %>%
  bind_rows(results  %>%
              group_by(cross, act, ae, test) %>%
              filter(test %in% c("ph"), comp == 0) %>%
              summarise(
                value = sum(value > 0.05),
                .groups = "drop"
              ) %>%
              mutate(calc = "sum")
            )




results_summ %>%
  ungroup() %>%
  group_by(test) %>%
  mutate(rank_test = rank(value, na.last = TRUE)) %>%
  ungroup() %>%
  group_by(cross, act) %>%
  summarise(rank_sum = sum(rank_test)) %>%
  arrange(desc(rank_sum)) %>%
  bind_rows(
    results %>%
      filter(comp == 0) %>%
      group_by(cross, act, ae, test) %>%
      filter(test %in% c("youden_j") & overall == "SVM_rnaseq") %>%
      mutate(
        pen = (1 - value) ^ 2
      ) %>%
      summarise(penal =  median(pen, na.rm = TRUE)) %>%
      select(-test) %>%
      rename(rank_sum = penal)
  ) %>%
  ungroup() %>%
  group_by(cross, act) %>%
  summarise(pen_sc = prod(rank_sum)) %>%
  arrange(desc(pen_sc))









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
  geom_point()


obj$pca_test %>%
  as.data.frame() %>%
  rownames_to_column("sampleID") %>%
  left_join(metadata, by = "sampleID") %>%
  mutate(
    rnaseq = ifelse(sampleID %in% train_grid_rec[[2]], "YES", "NO"),
    why = ifelse(PC1 < 0, "yes", "no")
  ) %>%
  ggplot(aes(x = PC1, y = PC2, colour =  PAM50)) +
  geom_point()




obj$pca_train$x %>%
  as.data.frame() %>%
  rownames_to_column("sampleID") %>%
  left_join(metadata, by = "sampleID") %>%
  mutate(
    rnaseq = ifelse(sampleID %in% train_grid_rec[[2]], "YES", "NO"),
    why = ifelse(PC1 < 0, "yes", "no")
  ) %>%
  ggplot(aes(x = PC1, y = PC2, colour =  SURVIVAL)) +
  geom_point()


obj$pca_test %>%
  as.data.frame() %>%
  rownames_to_column("sampleID") %>%
  left_join(metadata, by = "sampleID") %>%
  mutate(
    rnaseq = ifelse(sampleID %in% train_grid_rec[[2]], "YES", "NO"),
    why = ifelse(PC1 < 0, "yes", "no")
  ) %>%
  ggplot(aes(x = PC1, y = PC2, colour =  SURVIVAL)) +
  geom_point()




ggplot(
  obj$pca_train$x %>%
    as.data.frame() %>%
    rownames_to_column("sampleID") %>%
    left_join(metadata, by = "sampleID") %>%
    mutate(rnaseq = ifelse(sampleID %in% train_grid_rec[[2]], "YES", "NO")),
  aes(x = PC1, y = PC2, colour = rnaseq)
) +
  geom_point()
