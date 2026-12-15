
library(arrow)
library(dplyr)
library(tidyr)
library(tibble)
library(purrr)
library(ggplot2)
library(waddR)



rna_seq_shared            <- read_parquet("./data/output_data/rnaSeq_raw.parquet")
cpms                      <- read_parquet("./data/output_data/cpms_TMM.parquet")
vst_counts                <- read_parquet("./data/output_data/vst_counts.parquet")
log_fpkm                  <- read_parquet("./data/output_data/log_fpkm.parquet")
microarray_shared         <- read_parquet("./data/output_data/microarray_counts.parquet")
fpkm_data_tcga_shared     <- read_parquet("./data/output_data/fpkm.parquet")
train_grid_rec            <- readRDS("./data/output_data/train_grid_rec.RDS")
train_rec_id              <- readRDS("./data/output_data/train_rec_id.RDS")
test_rec_id               <- readRDS("./data/output_data/test_rec_id.RDS")
test_grid_rec             <- readRDS("./data/output_data/test_grid_rec.RDS")


source("./scripts/_lib.R")


rna_seq_raw_test <- rna_seq_shared[, colnames(rna_seq_shared) %in% c(test_rec_id, "gene_name")]
rna_seq_norm_test <- log_fpkm[, colnames(log_fpkm) %in% c(test_rec_id, "gene_name")]

microarray_test <- microarray_shared[, colnames(microarray_shared) %in% c(test_rec_id, "gene_name")]

qn_list_val <- list()
qn_list_val_micro <- list()


norm_meth_rna <- c("cpms",
                   "vst_counts",
                   "log_fpkm")

for (i in (c(1, 5, 7, 11))){

  pcnt <- (i - 1) * 10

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


  rna_seq_raw_train <- rna_seq_shared[, colnames(rna_seq_shared) %in% c(names_rnaseq, "gene_name")]


  #---------------------------------------------------------------------------

  microarray_train <- microarray_shared[, !colnames(microarray_shared) %in% c(names_rnaseq, test_rec_id)]
  micro_seq_norm_train <- microarray_shared[, colnames(microarray_shared) %in% c(names_rnaseq, "gene_name")]
  no_names_rnaseq <- colnames(microarray_train)[!colnames(microarray_train)%in%"gene_name"]


  print(dim(rna_seq_raw_train))
  print(dim(microarray_train))

  print("rna_seq_process")

  for (t in norm_meth_rna) {

    norm <- get(x = t)

    rna_seq_norm_train <- norm[, colnames(norm) %in% c(names_rnaseq, "gene_name")]

  qn <- qn_func(rna = rna_seq_norm_train, microarray = microarray_train, test_id = test_rec_id) %>%
    as.data.frame() %>%
    mutate(norm_meth = t,
           cross_norm_meth = "qn",
           pcnt = pcnt) %>%
    dplyr::select(- all_of(no_names_rnaseq))
  npn <- npn_func(rna = rna_seq_norm_train, microarray = microarray_train, test_id = test_rec_id) %>%
    as.data.frame() %>%
    mutate(norm_meth = t,
           cross_norm_meth = "npn",
           pcnt = pcnt) %>%
    dplyr::select(- all_of(no_names_rnaseq))
  z <- z_func(rna = rna_seq_norm_train, microarray = microarray_train, test_id = test_rec_id) %>%
    as.data.frame() %>%
    mutate(norm_meth = t,
           cross_norm_meth = "z",
           pcnt = pcnt) %>%
    dplyr::select(- all_of(no_names_rnaseq))
  no_norm <- no_func(rna = rna_seq_norm_train, microarray = microarray_train, test_id = test_rec_id) %>%
    as.data.frame() %>%
    mutate(norm_meth = t,
           cross_norm_meth = "no",
           pcnt = pcnt) %>%
    dplyr::select(- all_of(no_names_rnaseq))

  qn_list_val[[paste(i, t)]] <- list(quantile_norm = qn, npn_norm = npn, z_norm = z, no_norm = no_norm)

  print(t)

  print(dim(qn))
  }

  print("micro_fake_process")

  qn <- qn_func(rna = micro_seq_norm_train, microarray = microarray_train, test_id = test_rec_id) %>%
    as.data.frame() %>%
    mutate(norm_meth = "micro",
           cross_norm_meth = "qn",
           pcnt = pcnt) %>%
    dplyr::select(- all_of(no_names_rnaseq))
  npn <- npn_func(rna = micro_seq_norm_train, microarray = microarray_train, test_id = test_rec_id) %>%
    as.data.frame() %>%
    mutate(norm_meth = "micro",
           cross_norm_meth = "npn",
           pcnt = pcnt) %>%
    dplyr::select(- all_of(no_names_rnaseq))
  z <- z_func(rna = micro_seq_norm_train, microarray = microarray_train, test_id = test_rec_id) %>%
    as.data.frame() %>%
    mutate(norm_meth = "micro",
           cross_norm_meth = "z",
           pcnt = pcnt) %>%
    dplyr::select(- all_of(no_names_rnaseq))
  no_norm <- no_func(rna = micro_seq_norm_train, microarray = microarray_train, test_id = test_rec_id) %>%
    as.data.frame() %>%
    mutate(norm_meth = "micro",
           cross_norm_meth = "no",
           pcnt = pcnt) %>%
    dplyr::select(- all_of(no_names_rnaseq))



  qn_list_val_micro[[i]] <- list(quantile_norm = qn, npn_norm = npn, z_norm = z, no_norm = no_norm)

}

set.seed(123)

rand_genes <- sample(rna_seq_raw_train$gene_name, size = 100, replace = FALSE)

combined_df <- qn_list_val %>%
  map_dfr(\(i) {
    map_dfr(i, \(mat) {

      if(!any(substr(start = 1, stop = 4, colnames(mat)) == "TCGA")){
        return(NULL)
      }else{
      as.data.frame(mat) %>%
        rownames_to_column("gene") %>%
        filter(gene %in% rand_genes) %>%
        tidyr::pivot_longer(
          cols = starts_with("TCGA-"),
          names_to = "pt",
          values_to = "value"
        )
      }

    }, .id = "norm_type")
  }, .id = "dataset")


combined_micro <- qn_list_val_micro %>%
  map_dfr(\(i) {
    map_dfr(i, \(mat) {

      if(!any(substr(start = 1, stop = 4, colnames(mat)) == "TCGA")){
        return(NULL)
      }else{
        as.data.frame(mat) %>%
          rownames_to_column("gene") %>%
          filter(gene %in% rand_genes) %>%
          tidyr::pivot_longer(
            cols = starts_with("TCGA-"),
            names_to = "pt",
            values_to = "value"
          )
      }

    }, .id = "norm_type")
  }, .id = "dataset")

full_com <-
  rbind(
    combined_df,
    combined_micro
  )

dim(full_com)

full_com %>%
  ggplot(aes(x = gene, y = value, colour = norm_meth)) +
  geom_point(alpha = 0.4) +
  facet_wrap(~ cross_norm_meth + pcnt, scales = "free_y", ncol = 3)


cross_norm_meth <-
  c(
    "qn",
    "npn",
    "no",
    "z"
  )


lapply(cross_norm_meth, FUN = function(i){

  wassers(full_com = full_com, norm = norm_meth_rna, cross_norm = i, pcnt = unique(full_com$pcnt))

}) %>%
  bind_rows()

full_com %>%
  filter(
    norm_meth %in% c("vst_counts", "cpms"),
    cross_norm_meth %in% c("qn", "npn")
  ) %>%
  ggplot(aes(x = gene, y = value, colour = norm_meth)) +
  geom_jitter(
    alpha = 0.3
  ) +
  facet_wrap(~ cross_norm_meth + pcnt, scales = "free_y", ncol = 3)


rm(list = ls())
gc()
