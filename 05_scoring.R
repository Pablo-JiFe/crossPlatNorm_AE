library(arrow)
library(dplyr)
library(tidyr)
library(tibble)
library(purrr)
library(ggplot2)
library(crossnoRm)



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
metadata <- readr::read_tsv("./data/output_data/metadata.tsv")
metadata <-
  metadata %>%
  mutate(
    PAM50_sim = ifelse(substr(start = 1, stop = 3, PAM50) == "Lum", "Lum", PAM50),
    stage_sim = case_when(
      substr(start = 7, stop = 9, AJCC_Stage_nature2012) == "IIA" |
        substr(start = 7, stop = 9, AJCC_Stage_nature2012) == "IIB" ~ "Stage II",
      substr(start = 7, stop = 8, AJCC_Stage_nature2012) == "IB" |
        substr(start = 7, stop = 8, AJCC_Stage_nature2012) == "IA" ~ "Stage I",
      substr(start = 7, stop = 9, AJCC_Stage_nature2012) == "III" ~ "StageIII",
      TRUE ~ AJCC_Stage_nature2012
    )
  )



down <-
  ranked_downstream(
    metadata = metadata,
    files = TRUE,
    file_names = list.files("results/ae_matrix/"),
    train_ids = train_rec_id,
    test_ids = test_rec_id,
    train_grid = train_grid,
    test_grid = test_grid_rec,
    col_event = "SURVIVAL",
    col_time = "SURVIVAL_MON",
    class = "PAM50_sim",
    files_dir = "results/ae_matrix/",
    AE = "BVAE",
    act = c("GELU", "RELU"),
    norm = c("qn", "npn")
  )


x <- read_parquet("results/ae_matrix/conc_qn_3_ReLU_lat_BVAE.parquet")

x_rna_train <-
  x %>%
  filter(sampleID %in% train_rec_id) %>%
  mutate(rnaseq = sampleID %in% train_grid[[3]]) %>%
  column_to_rownames("sampleID")


pca_x <- prcomp(x_rna_train %>%
         select(-rnaseq))
pca_x$x %>%
  as.data.frame() %>%
  rownames_to_column("sampleID") %>%
  left_join(x_rna_train %>% as.data.frame() %>%  rownames_to_column("sampleID"), by = "sampleID") %>%
  ggplot(aes(x = PC1, y = PC2,colour = rnaseq )) +
  geom_point()
