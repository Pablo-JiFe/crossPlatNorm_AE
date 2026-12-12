library(arrow)
library(dplyr)
library(tidyr)
library(tibble)
library(purrr)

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
test_grid_rec             <- readRDS("./data/output_data/test_grid_rec.RDS")


source("./scripts/_lib.R")


rna_seq_raw_test <- rna_seq_shared[, colnames(rna_seq_shared) %in% c(test_rec_id, "gene_name")]
rna_seq_norm_test <- log_fpkm[, colnames(log_fpkm) %in% c(test_rec_id, "gene_name")]

microarray_test <- microarray_shared[, colnames(microarray_shared) %in% c(test_rec_id, "gene_name")]

qn_list <- list()
qn_list_test <- list()

for (i in (1:length(train_grid_rec))){

  names_rnaseq <- train_grid_rec[[i]]
  names_rnaseq_test <- test_grid_rec[[i]]

  if (is_empty(names_rnaseq) |
      (length(names_rnaseq) == length(train_rec_id))) {
    print("single dataset")
    qn_func <- single_qn
    tdm_func <- leave_single
    npn_func <- npn_single
    z_func <- z_score_single
    no_func <- leave_single

  } else{
    print("double dataset")
    qn_func <- double_qn
    tdm_func <- tdm_double
    npn_func <- npn_double
    z_func <- z_score_double
    no_func <- conc_sets
  }

  rna_seq_raw_train <- rna_seq_shared[, colnames(rna_seq_shared) %in% c(names_rnaseq, "gene_name")]
  rna_seq_norm_train <- log_fpkm[, colnames(log_fpkm) %in% c(names_rnaseq, "gene_name")]

  rna_seq_raw_test <- rna_seq_shared[, colnames(rna_seq_shared) %in% c(names_rnaseq_test, "gene_name")]
  rna_seq_norm_test <- log_fpkm[, colnames(log_fpkm) %in% c(names_rnaseq_test, "gene_name")]

  #---------------------------------------------------------------------------

  microarray_train <- microarray_shared[, !colnames(microarray_shared) %in% c(names_rnaseq, test_rec_id)]
  microarray_test <- microarray_shared[, !colnames(microarray_shared) %in% c(names_rnaseq_test, train_rec_id)]

  print(dim(rna_seq_raw_train))
  print(dim(microarray_train))

  qn <- qn_func(rna = rna_seq_norm_train, microarray = microarray_train, test_id = test_rec_id)
  tdm <- tdm_func(rna = rna_seq_raw_train, microarray = microarray_train, test_id = test_rec_id)
  npn <- npn_func(rna = rna_seq_norm_train, microarray = microarray_train, test_id = test_rec_id)
  z <- z_func(rna = rna_seq_norm_train, microarray = microarray_train, test_id = test_rec_id)
  no_norm <- no_func(rna = rna_seq_norm_train, microarray = microarray_train, test_id = test_rec_id)





  qn_test <- qn_func(rna = rna_seq_norm_test, microarray = microarray_train, test_id = test_rec_id, test = microarray_test)
  tdm_test <- tdm_func(rna = rna_seq_raw_test, microarray = microarray_train, test_id = test_rec_id, test = microarray_test)
  npn_test <- npn_func(rna = rna_seq_norm_test, microarray = microarray_test, test_id = test_rec_id, test = TRUE)
  z_test <- z_func(rna = rna_seq_norm_test, microarray = microarray_test, test_id = test_rec_id, test = TRUE)
  no_norm_test <- no_func(rna = rna_seq_norm_test, microarray = microarray_test, test_id = test_rec_id, test = TRUE)



  qn_list[[i]] <- list(quantile_norm = qn, tdm_norm = tdm, npn_norm = npn, z_norm = z, no_norm = no_norm)
  qn_list_test[[i]] <- list(quantile_norm = qn_test, tdm_norm = tdm_test, npn_norm = npn_test, z_norm = z_test, no_norm = no_norm_test)



}




qn_list_val <- lapply(1:length(train_grid_rec), function(i){
  names_rnaseq <- train_grid_rec[[i]]
  if (is_empty(names_rnaseq) |
      (length(names_rnaseq) == length(train_rec_id))) {
    print("single dataset")
    qn_func <- single_qn
    tdm_func <- leave_single
    npn_func <- npn_single
    z_func <- z_score_single
    no_func <- leave_single

  } else{
    print("double dataset")
    qn_func <- double_qn
    tdm_func <- tdm_double
    npn_func <- npn_double
    z_func <- z_score_double
    no_func <- conc_sets
  }

  microarray_train_fake <- microarray_shared[, colnames(microarray_shared) %in% c(names_rnaseq, "gene_name")]

  microarray_train <- microarray_shared[, !colnames(microarray_shared) %in% c(names_rnaseq, test_rec_id)]

  print(dim(microarray_train_fake))
  print(dim(microarray_train))


  qn <- qn_func(rna = microarray_train_fake, microarray = microarray_train, test_id = test_rec_id)
  tdm <- tdm_func(rna = rna_seq_raw_train, microarray = microarray_train, test_id = test_rec_id)
  npn <- npn_func(rna = microarray_train_fake, microarray = microarray_train, test_id = test_rec_id)
  z <- z_func(rna = microarray_train_fake, microarray = microarray_train, test_id = test_rec_id)
  no_norm <- no_func(rna = microarray_train_fake, microarray = microarray_train, test_id = test_rec_id)


  return(list(quantile_norm = qn, tdm_norm = tdm, npn_norm = npn, z_norm = z, no_norm = no_norm))

}
)


rm(list = ls())
gc()
