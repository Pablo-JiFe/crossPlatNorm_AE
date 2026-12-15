library(arrow)
library(dplyr)
library(tidyr)
library(tibble)
library(purrr)

rna_seq_shared            <- read_parquet("./data/output_data/rnaSeq_raw.parquet")
cpms                      <- read_parquet("./data/output_data/cpms_TMM.parquet")
microarray_shared         <- read_parquet("./data/output_data/microarray_counts.parquet")
train_grid_rec            <- readRDS("./data/output_data/train_grid_rec.RDS")
train_rec_id              <- readRDS("./data/output_data/train_rec_id.RDS")
test_rec_id               <- readRDS("./data/output_data/test_rec_id.RDS")
test_grid_rec             <- readRDS("./data/output_data/test_grid_rec.RDS")


source("./scripts/_lib.R")

if (dir.exists("./data/output_data/norm_df/")) {
  "norm_df directory already exists"
} else{
  dir.create("./data/output_data/norm_df/")
}

if (dir.exists("./data/output_data/norm_df/train/")) {
  "norm_df/train/ directory already exists"
} else{
  dir.create("./data/output_data/norm_df/train/")
}

if (dir.exists("./data/output_data/norm_df/test/")) {
  "norm_df/test/ directory already exists"
} else{
  dir.create("./data/output_data/norm_df/test/")
}

if (dir.exists("./results/ae_matrix")) {
  "results/ae_matrix/ directory already exists"
} else{
  dir.create("./results/ae_matrix/")
}


source("./scripts/_lib.R")




norm_meth <- cpms


# rna_seq_raw_test <- rna_seq_shared[, colnames(rna_seq_shared) %in% c(test_rec_id, "gene_name")]
rna_seq_norm_test <- norm_meth[, colnames(norm_meth) %in% c(test_rec_id, "gene_name")]

microarray_test <- microarray_shared[, colnames(microarray_shared) %in% c(test_rec_id, "gene_name")]

qn_list <- list()
qn_list_test <- list()

for (i in (1:length(train_grid_rec))){

  pcnt <- (i - 1) * 10

  cat("##########################################################")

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
  rna_seq_norm_train <- norm_meth[, colnames(norm_meth) %in% c(names_rnaseq, "gene_name")]

  rna_seq_raw_test <- rna_seq_shared[, colnames(rna_seq_shared) %in% c(names_rnaseq_test, "gene_name")]
  rna_seq_norm_test <- norm_meth[, colnames(norm_meth) %in% c(names_rnaseq_test, "gene_name")]

  #---------------------------------------------------------------------------

  microarray_train <- microarray_shared[, !colnames(microarray_shared) %in% c(names_rnaseq, test_rec_id)]
  microarray_test <- microarray_shared[, !colnames(microarray_shared) %in% c(names_rnaseq_test, train_rec_id)]

  print(dim(rna_seq_raw_train))
  print(dim(microarray_train))

  cat("---------TRAIN----------\n")

  qn <- qn_func(rna = rna_seq_norm_train, microarray = microarray_train, test_id = test_rec_id)
  tdm <- tdm_func(rna = rna_seq_raw_train, microarray = microarray_train, test_id = test_rec_id)
  npn <- npn_func(rna = rna_seq_norm_train, microarray = microarray_train, test_id = test_rec_id)
  z <- z_func(rna = rna_seq_norm_train, microarray = microarray_train, test_id = test_rec_id)
  no_norm <- no_func(rna = rna_seq_norm_train, microarray = microarray_train, test_id = test_rec_id)

  write_parquet(qn %>%
                  as.data.frame() %>%
                  rownames_to_column("gene_name"), paste0("./data/output_data/norm_df/train/", "train_qn_", pcnt, ".parquet"))
  write_parquet(tdm %>%
                  as.data.frame() %>%
                  rownames_to_column("gene_name"), paste0("./data/output_data/norm_df/train/", "train_tdmn_", pcnt, ".parquet"))
  write_parquet(npn %>%
                  as.data.frame() %>%
                  rownames_to_column("gene_name"), paste0("./data/output_data/norm_df/train/", "train_npn_", pcnt, ".parquet"))
  write_parquet(z %>%
                  as.data.frame() %>%
                  rownames_to_column("gene_name"), paste0("./data/output_data/norm_df/train/", "train_z_", pcnt, ".parquet"))
  write_parquet(no_norm %>%
                  as.data.frame() %>%
                  rownames_to_column("gene_name"), paste0("./data/output_data/norm_df/train/", "train_no_", pcnt, ".parquet"))


  cat("---------TEST----------\n")

  qn_test <- qn_func(rna = rna_seq_norm_test, microarray = microarray_train, test_id = test_rec_id, test = microarray_test)
  tdm_test <- tdm_func(rna = rna_seq_raw_test, microarray = microarray_train, test_id = test_rec_id, test = microarray_test)
  npn_test <- npn_func(rna = rna_seq_norm_test, microarray = microarray_test, test_id = test_rec_id, test = TRUE)
  z_test <- z_func(rna = rna_seq_norm_test, microarray = microarray_test, test_id = test_rec_id, test = TRUE)
  no_norm_test <- no_func(rna = rna_seq_norm_test, microarray = microarray_test, test_id = test_rec_id, test = microarray_test)

  stopifnot(!all(dim(qn_test) == dim(qn)))
  stopifnot(!all(dim(tdm_test) == dim(tdm)))
  stopifnot(!all(dim(npn_test) == dim(npn)))
  stopifnot(!all(dim(z_test) == dim(z)))
  stopifnot(!all(dim(no_norm_test) == dim(no_norm)))
  print("Different_dimensions")


  write_parquet(qn_test  %>%
                  as.data.frame() %>%
                  rownames_to_column("gene_name"), paste0("./data/output_data/norm_df/test/", "test_qn_", pcnt, ".parquet"))
  write_parquet(tdm_test %>%
                  as.data.frame() %>%
                  rownames_to_column("gene_name"), paste0("./data/output_data/norm_df/test/", "test_tdmn_", pcnt, ".parquet"))
  write_parquet(npn_test %>%
                  as.data.frame() %>%
                  rownames_to_column("gene_name"), paste0("./data/output_data/norm_df/test/", "test_npn_", pcnt, ".parquet"))
  write_parquet(z_test   %>%
                  as.data.frame() %>%
                  rownames_to_column("gene_name"), paste0("./data/output_data/norm_df/test/", "test_z_", pcnt, ".parquet"))
  write_parquet(no_norm_test  %>%
                  as.data.frame() %>%
                  rownames_to_column("gene_name"), paste0("./data/output_data/norm_df/test/", "test_no_", pcnt, ".parquet"))


  qn_list[[i]] <- list(quantile_norm = qn, tdm_norm = tdm, npn_norm = npn, z_norm = z, no_norm = no_norm)
  qn_list_test[[i]] <- list(quantile_norm = qn_test, tdm_norm = tdm_test, npn_norm = npn_test, z_norm = z_test, no_norm = no_norm_test)


}

cross_norm_meth <-
  c(
    "qn",
    "npn",
    "no",
    "z",
    "tdm"
  )

  lapply(1:length(train_grid_rec), function(i){
    pcnt <- (i - 1) * 10
    x <- paste0("train_", cross_norm_meth, "_", pcnt)
  }
  ) %>%
    unlist()

  lapply(1:length(train_grid_rec), function(i){
    pcnt <- (i - 1) * 10
    x <- paste0("test_", cross_norm_meth, "_", pcnt)
  }
  ) %>%
    unlist()


rm(list = ls())
gc()
