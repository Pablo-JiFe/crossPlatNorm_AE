library(rsample)
library(purrr)
library(arrow)
library(dplyr)
library(tidyr)
library(tibble)


rna_seq_shared            <- read_parquet("./data/output_data/rnaSeq_raw.parquet")
cpms                      <- read_parquet("./data/output_data/cpms_TMM.parquet")
vst_counts                <- read_parquet("./data/output_data/vst_counts.parquet")
log_fpkm                  <- read_parquet("./data/output_data/log_fpkm.parquet")
microarray_shared         <- read_parquet("./data/output_data/microarray_counts.parquet")
fpkm_data_tcga_shared     <- read_parquet("./data/output_data/fpkm.parquet")
metadata_tcga              <- readr::read_tsv("./data/output_data/metadata.tsv")


# SURVIVAL --------------------------------------------------------------


set.seed(123)

tcga_rec_split <- initial_split(
  metadata_tcga,
  prop = 0.8,
  strata = SURVIVAL)

metadata_rec_train <- training(tcga_rec_split)

metadata_rec_test  <- testing(tcga_rec_split)

train_rec_id <- metadata_rec_train$sampleID
test_rec_id <- metadata_rec_test$sampleID

length(train_rec_id)
length(test_rec_id)


table(metadata_rec_train$SURVIVAL)
table(metadata_rec_test$SURVIVAL)

intersect(train_rec_id, test_rec_id)


# Train grid

set.seed(123)

train_grid_rec <-
  lapply(1:11, function(i){

  pcnt <- (i - 1) / 10

  n_samp <- length(train_rec_id) * pcnt

  sample(train_rec_id, size = n_samp)

  }
)

set.seed(123)

test_grid_rec <-
  lapply(1:11, function(i){

    pcnt <- (i - 1) / 10

    n_samp <- length(test_rec_id) * pcnt

    sample(test_rec_id, size = n_samp)

  }
  )


metadata_tcga <-
  metadata_tcga %>%
  mutate(split = ifelse(sampleID %in% train_rec_id,"TRAIN", "TEST"))

metadata_tcga %>%
  count(split, SURVIVAL)

readr::write_tsv(metadata_tcga, "./data/output_data/metadata.tsv")
saveRDS(train_grid_rec, "./data/output_data/train_grid_rec.RDS")
saveRDS(test_grid_rec, "./data/output_data/test_grid_rec.RDS")
saveRDS(train_rec_id, "./data/output_data/train_rec_id.RDS")
saveRDS(test_rec_id, "./data/output_data/test_rec_id.RDS")

rm(list = ls())
gc()
