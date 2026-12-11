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
metadata_tcga             <- readr::read_tsv("./data/output_data/metadata.tsv")
train_grid_rec            <- readRDS("./data/output_data/train_grid_rec.RDS")
train_rec_id              <- readRDS("./data/output_data/train_rec_id.RDS")
test_rec_id               <- readRDS("./data/output_data/test_rec_id.RDS")

source("./scripts/_lib.R")

qn_list <- lapply(1:length(train_grid_rec), function(i){
  names_rnaseq <- train_grid_rec[[i]]
  if (is_empty(names_rnaseq) |
      (length(names_rnaseq) == length(train_rec_id))) {
    print("single dataset")
    qn_func <- single_qn

  } else{
    print("double dataset")
    qn_func <- double_qn

    }

  rna_seq_raw_train <- rna_seq_shared[, colnames(rna_seq_shared) %in% c(names_rnaseq, "gene_name")]
  rna_seq_norm_train <- log_fpkm[, colnames(log_fpkm) %in% c(names_rnaseq, "gene_name")]

  microarray_train <- microarray_shared[, !colnames(microarray_shared) %in% c(names_rnaseq, test_rec_id)]

  print(dim(rna_seq_raw_train))
  print(dim(microarray_train))

  qn <- qn_func(rna = rna_seq_norm_train, microarray = microarray_train, test_id = test_rec_id)

  list(quantile_norm = qn, second = "preliminar")

}
)

rm(list = ls())
gc()
