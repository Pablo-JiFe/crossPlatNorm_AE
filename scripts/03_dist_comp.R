library(crossnoRm)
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

list_rna <- list(
  raw_fpkm = fpkm_data_tcga_shared,
  cpms = cpms,
  vst = vst_counts,
  logfpkm = log_fpkm,
  raw = rna_seq_shared
)

dits <-
  dist_comp(
    rna_list = list_rna,
    microarray = microarray_shared[, colnames(microarray_shared) %in% test_rec_id],
    microarray_ref = microarray_shared[, colnames(microarray_shared) %in% train_rec_id],
    train_grid = train_grid,
    test_grid = test_grid_rec,
    add_id = "dist"
  )

x <-
  as.data.frame(dits[-c(1, 3)])

colnames(x) <- unlist(x[rownames(x) %in% "cross_norm", ])
x %>%
  t() %>%
  as.data.frame() %>%
  mutate(cross_norm = gsub("(.*)_(.*)_(.*)_(.*)_(.*)", "\\4", cross_norm),
         rna_norm = as.character(rna_norm),
         pcnt = as.numeric(pcnt),
         w = as.numeric(w)) %>%
  group_by(cross_norm, rna_norm) %>%
  summarize(w = median(w)) %>%
  ungroup() %>%
  group_by(cross_norm) %>%
  slice_min(order_by = w, n = 1, with_ties = TRUE)


x %>%
  t() %>%
  as.data.frame() %>%
  mutate(cross_norm = gsub("(.*)_(.*)_(.*)_(.*)_(.*)", "\\4", cross_norm),
         rna_norm = as.character(rna_norm),
         pcnt = as.numeric(pcnt),
         w = as.numeric(w),
         w_org = as.numeric(w_org)) %>%
  group_by(cross_norm, rna_norm) %>%
  summarize(med_w_org = median(w_org),
            max_w = max(w_org),
            min_w = min(w_org)) %>%
  ungroup() %>%
  group_by(cross_norm) %>%
  slice_max(order_by = med_w_org, n = 1, with_ties = TRUE)

