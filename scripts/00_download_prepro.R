suppressPackageStartupMessages({
library(TCGAbiolinks)
library(dplyr)
library(tidyr)
library(tibble)
library(UCSCXenaTools)
library(edgeR)
library(SummarizedExperiment)
library(DESeq2)
library(arrow)
}
)

source("./scripts/_lib.R")

if (dir.exists("./data/")) {
  "data directory already exists"
} else{
  dir.create("./data/")
}

if (dir.exists("./data/raw/")) {
  "data raw directory already exists"
} else{
  dir.create("./data/raw/")
}


# 1.- Loading data --------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)

# Assign to an R object
directory <- args[1]

down <- args[2]

if(stringr::str_to_lower(down) == "yes"){
  down <- TRUE
}else if(stringr::str_to_lower(down) == "no"){
  down <- FALSE
}else if(stringr::str_to_lower(down) != "no" | stringr::str_to_lower(down) != "yes"){
  stop("Incorrect iput, rerun 'bash run_download.sh' and type yes or no on the download prompt")
}

# Optional: Verify it exists before proceeding
if (is.na(directory) || !dir.exists(directory)) {
  print("No directory provided, utilizing ./data/raw/")
  directory <- "./data/raw/"
} else if (substr(
  start = stringr::str_length(directory),
  stop = stringr::str_length(directory),
  directory
) != "/") {
  directory <- paste0(directory, "/")
}

print(paste("Working with directory:", directory))

work_dir <- getwd()

setwd(directory)

# 1.1 Query con base a RNA-Seq y a 3 casos y 3 controles

tcga_rna <- GDCquery(
  "TCGA-BRCA",
  data.category = "Transcriptome Profiling",
  access = "open",
  experimental.strategy = "RNA-Seq",
  workflow.type = "STAR - Counts"
)

if(down){
GDCdownload(
  tcga_rna,
  method = "api",
  files.per.chunk = 5,
  directory = directory
)
}else{
    "Skipping TCGA download"
  }

# 1.2 Prepare data for usage

tcga_brca_matrix <- GDCprepare(tcga_rna, directory = directory)

setwd(work_dir)

# 1.3 Count matrix

brca_matrix <- assay(tcga_brca_matrix, "unstranded")

brca_matrix_fpkm <- assay(tcga_brca_matrix, "fpkm_uq_unstrand")

genes <- rowData(tcga_brca_matrix)[colnames(rowData(tcga_brca_matrix)) %in% c("gene_name")]

rm("tcga_brca_matrix")

# Assign genes as names

brca_matrix <- merge(brca_matrix, genes, by = 0)

brca_matrix <- brca_matrix %>%
  dplyr::select(-c(Row.names))

brca_matrix_fpkm <- merge(brca_matrix_fpkm, genes, by = 0)

brca_matrix_fpkm <- brca_matrix_fpkm %>%
  dplyr::select(-c(Row.names))

# 1.4.2 Convert the dots to slashes

colnames(brca_matrix) <- gsub("\\.", "-", colnames(brca_matrix))

colnames(brca_matrix_fpkm) <- gsub("\\.", "-", colnames(brca_matrix_fpkm))


# Microarray --------------------------------------------------------------


xena_query <- XenaGenerate(subset = XenaHostNames == "tcgaHub") %>%
  XenaFilter(filterDatasets = "TCGA.BRCA.sampleMap/AgilentG4502A_07_3")

xena_download <- XenaQuery(xena_query) %>%
  XenaDownload(destdir = directory)

brca_microarray <- XenaPrepare(xena_download)

hub <- XenaHub(hostName = "tcgaHub", datasets = "TCGA.BRCA.sampleMap/AgilentG4502A_07_3")

XenaBrowse(hub, type = "dataset")

# 1.5.- Eliminate duplicated patients and non primary tumor samples -----------------------------------


# 1.5 Extract sample type from TCGA barcode

# 1.5.2 Select the 14th - 16th value which correspond to sample type codes https://gdc.cancer.gov/resources-tcga-users/tcga-code-tables/sample-type-codes
# this to then select only the samples that correspond to primary tumors

sample_type_full <- substr(colnames(brca_matrix), 14, 16)
sample_type_full_fpkm <- substr(colnames(brca_matrix_fpkm), 14, 16)

sample_type_full_mic <- substr(colnames(brca_microarray), 14, 16)


# 1.5.3 Maintain only primary tumor samples so as to avoid duplicates

# 1.5.3.1 Keep only counts that correspond to primary tumor

brca_matrix <- brca_matrix[, sample_type_full == "01A" |
                             colnames(brca_matrix) %in% "gene_name"]
brca_matrix_fpkm <- brca_matrix_fpkm[, sample_type_full == "01A" |
                                       colnames(brca_matrix_fpkm) %in% "gene_name"]

brca_microarray <- brca_microarray[, sample_type_full_mic == "01" |
                                     colnames(brca_microarray) %in% "sample"]

# Deduplicate patients

brca_matrix_unique <- dedupl_patients(brca_matrix)
brca_matrix_unique_fpkm <- dedupl_patients(brca_matrix_fpkm)

# Keep highest variance version of dupl genes -----------------------------
##RNA SEQ

counts_data_tcga <- delet_dup_gen(brca_matrix_unique, gene_col = "gene_name")
fpkm_data_tcga <- delet_dup_gen(brca_matrix_unique_fpkm, gene_col = "gene_name")

## Microarray

counts_data_micro <- delet_dup_gen(brca_microarray, gene_col = "sample")

# Shared genes and patients -----------------------------------------------

rna_seq_shared <- counts_data_tcga[counts_data_tcga$gene_name %in% counts_data_micro$gene_name, colnames(counts_data_tcga) %in% colnames(counts_data_micro)]

microarray_shared <- counts_data_micro[counts_data_micro$gene_name %in% counts_data_tcga$gene_name, colnames(counts_data_micro) %in% colnames(counts_data_tcga)]

fpkm_data_tcga_shared <- fpkm_data_tcga[fpkm_data_tcga$gene_name %in% rna_seq_shared$gene_name, colnames(fpkm_data_tcga) %in% colnames(rna_seq_shared)]


log_fpkm <- cbind(fpkm_data_tcga_shared$gene_name,
                  log1p(fpkm_data_tcga_shared[, !colnames(fpkm_data_tcga_shared) %in% "gene_name"])) %>%
  dplyr::rename("gene_name" = `fpkm_data_tcga_shared$gene_name`)

# Independent normalization -----------------------------------------------


dge <- DGEList(counts = rna_seq_shared %>%
                 column_to_rownames("gene_name"))
dge <- calcNormFactors(dge, method = "TMM")

cpms <- cpm(dge, log = TRUE) %>%
  as.data.frame() %>%
  rownames_to_column("gene_name")

vst_counts <- vst(as.matrix(rna_seq_shared %>%
                              column_to_rownames("gene_name"))) %>%
  as.data.frame() %>%
  rownames_to_column("gene_name")


# Metadata ----------------------------------------------------------------

# 2.1 Generate and Query

data_query <- XenaGenerate(subset = XenaDatasets == "TCGA.BRCA.sampleMap/BRCA_clinicalMatrix") %>%
  XenaQuery()

# 2.2 Download

xe_download <- XenaDownload(data_query, destdir = directory)

# 2.3 Prepare (Load) the data

brca_clinical <- XenaPrepare(xe_download)

# 2.4 Create the Recurrence variables


refined_data <-
  brca_clinical %>%
  mutate(
    SURVIVAL = ifelse(vital_status == "DECEASED", 1, 0),
    SURVIVAL_MON = ifelse(
      !is.na(days_to_death) & days_to_death >= 0,
      days_to_death,
      # If they died they have this parameter
      days_to_last_followup # Else they have this parameter
    ) / 30.4166667,
    RECURRENCE = ifelse(
      new_neoplasm_event_type %in% c("Locoregional Recurrence", "Distant Metastasis"),
      1,
      0
    ),
    RECURRENCE_MON = ifelse(
      RECURRENCE == 1,
      days_to_new_tumor_event_after_initial_treatment,
      coalesce(days_to_last_followup, days_to_death)
    ) / 30.4166667,
    HER2 = lab_proc_her2_neu_immunohistochemistry_receptor_status,
    LYMPH = as.numeric(lymph_node_examined_count),
    PAM50 = PAM50Call_RNAseq,
    AGE = as.numeric(Age_at_Initial_Pathologic_Diagnosis_nature2012),
    RADIO = radiation_therapy,
    SURGERY = factor(breast_carcinoma_primary_surgical_procedure_name),
    NEO = history_of_neoadjuvant_treatment,
    OTHER_TX = additional_pharmaceutical_therapy,
    TARG_TX = targeted_molecular_therapy,
    HER2 = HER2_Final_Status_nature2012,
    MENO = menopause_status,
    HIST = histological_type,
    INTCLUST = Integrated_Clusters_with_PAM50__nature2012,
    PAM50_sim = ifelse(substr(start = 1, stop = 3, PAM50) == "Lum", "Lum", PAM50)
  ) %>%
  filter(sampleID %in% colnames(rna_seq_shared))


#

if (dir.exists("./data/output_data/")) {
  "Output adata directory already exists"
} else{
  dir.create("./data/output_data/")
}


if (dir.exists("./results/")) {
  "results directory already exists"
} else{
  dir.create("./results/")
}

if (dir.exists("./plots/")) {
  "plots directory already exists"
} else{
  dir.create("./plots/")
}


if (all(dim(microarray_shared) == dim(rna_seq_shared)) &
    all(dim(rna_seq_shared)  == dim(fpkm_data_tcga_shared)) &
    all(dim(fpkm_data_tcga_shared) == dim(cpms)) &
    all(dim(cpms) == dim(log_fpkm)) &
    all(dim(log_fpkm) == dim(vst_counts))) {
  print("All databases same dimension")
} else{
  stop("not all databases have the same dimensions")
}


if (all(rna_seq_shared$gene_name %in% microarray_shared$gene_name) &
    all(microarray_shared$gene_name %in% fpkm_data_tcga_shared$gene_name) &
    all(fpkm_data_tcga_shared$gene_name %in% cpms$gene_name) &
    all(cpms$gene_name %in% log_fpkm$gene_name) &
    all(log_fpkm$gene_name %in% vst_counts$gene_name) &
    all(vst_counts$gene_name %in% rna_seq_shared$gene_name)) {
  print("All databases contain the same genes")
} else{
  stop("not all databases have the same genes")
}



write_parquet(rna_seq_shared, "./data/output_data/rnaSeq_raw.parquet")
write_parquet(as.data.frame(cpms), "./data/output_data/cpms_TMM.parquet")
write_parquet(as.data.frame(vst_counts),
              "./data/output_data/vst_counts.parquet")
write_parquet(log_fpkm, "./data/output_data/log_fpkm.parquet")
write_parquet(fpkm_data_tcga_shared, "./data/output_data/fpkm.parquet")
write_parquet(microarray_shared,
              "./data/output_data/microarray_counts.parquet")

readr::write_tsv(refined_data, "./data/output_data/metadata.tsv")


rm(list = ls())
gc()
