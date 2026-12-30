library(arrow)
library(dplyr)
library(tidyr)
library(tibble)
library(purrr)
library(ggplot2)



rna_seq_shared            <- read_parquet("./data/output_data/rnaSeq_raw.parquet") %>%
  column_to_rownames("gene_name")
cpms                      <- read_parquet("./data/output_data/cpms_TMM.parquet") %>%
  column_to_rownames("gene_name")
vst_counts                <- read_parquet("./data/output_data/vst_counts.parquet") %>%
  column_to_rownames("gene_name")
log_fpkm                  <- read_parquet("./data/output_data/log_fpkm.parquet") %>%
  column_to_rownames("gene_name")
microarray_shared         <- read_parquet("./data/output_data/microarray_counts.parquet") %>%
  column_to_rownames("gene_name")
fpkm_data_tcga_shared     <- read_parquet("./data/output_data/fpkm.parquet") %>%
  column_to_rownames("gene_name")
train_grid            <- readRDS("./data/output_data/train_grid_rec.RDS")
train_rec_id              <- readRDS("./data/output_data/train_rec_id.RDS")
test_rec_id               <- readRDS("./data/output_data/test_rec_id.RDS")
test_grid_rec             <- readRDS("./data/output_data/test_grid_rec.RDS")



rna_train <- rna_seq_shared[, colnames(rna_seq_shared) %in% train_rec_id]
cpms_train <- cpms[, colnames(cpms) %in% train_rec_id]
micro_train <- microarray_shared[, colnames(microarray_shared) %in% train_rec_id]

rna_test <- rna_seq_shared[, colnames(rna_seq_shared) %in% test_rec_id]
cpms_test <- cpms[, colnames(cpms) %in% test_rec_id]
micro_test <- microarray_shared[, colnames(microarray_shared) %in% test_rec_id]

norm_list <-
  crossnoRm::norm_both_grid(
    rna_train_raw = rna_train,
    rna_train_norm = cpms_train,
    microarray_train = micro_train,
    rna_test_norm = cpms_test,
    rna_test_raw = rna_test,
    microarray_test = micro_test,
    train_grid = train_grid,
    test_grid = test_grid_rec,
    save = "parquet",
    directory = "./data/output_data/norm_df/"
  )
