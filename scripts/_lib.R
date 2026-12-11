#####################################################################################
#-----------------------------------------------------------------------------------#
#----------------------------- Preprocessing functions -----------------------------#
#-----------------------------------------------------------------------------------#
#####################################################################################



delet_dup_gen <- function(obj,
                          gene_col = "",
                          row_names = FALSE) {
  if (!is.data.frame(obj)) {
    stop("Object required to be data frame or tibble")
  }

  if (gene_col == "" && row_names) {
    data <- tibble::rownames_to_column(obj, var = "gene_name")
  } else if (gene_col != "" && row_names) {
    stop(
      "Both column name for genes and indication that gene names were found in rownames were given; ",
      "either set row_names = FALSE or gene_col = \"\""
    )
  } else if (gene_col != "" && !row_names) {
    data <- dplyr::rename(obj, gene_name = dplyr::all_of(gene_col))
  } else {
    stop(
      "No indication of where to find gene names was given; ",
      "either set the column of the name in gene_col or set row_names = TRUE"
    )
  }

  numeric_data <- data %>%
    dplyr::select(dplyr::where(is.numeric))

  data$variance <- apply(numeric_data, 1, stats::var, na.rm = TRUE)


  # Only maintain the version of each duplicate gene with higher variance
  data %>%
    dplyr::group_by(gene_name) %>%
    dplyr::slice_max(order_by = variance,
                     n = 1,
                     with_ties = FALSE) %>%
    dplyr::ungroup() %>%
    filter(!variance == 0) %>%
    dplyr::select(-variance) %>% # Delete variance, and both of the ensembl ids columns
    filter(!is.na(gene_name)) # Delete those that had a NA in symbol

}



dedupl_patients <-
  function(obj){
    if (!is.data.frame(obj)) {
      stop("Object required to be data frame or tibble")
    }

    obj2 <- obj

    # 1.5.4.2 Keep the names up until the -01 so as to have it in the same nomenclature as the metadata

    colnames(obj2) <- substr(colnames(obj2), 1, 15)

    # 1.5.4.3 We can see that there are 5 patients with 2 samples of the same tumor

    no_dup_pt <- length(names(obj)[substr(colnames(obj), 1, 15) %in% names(obj2)[duplicated(names(obj2))]])

    if(no_dup_pt == 0){
      stop("No duplicated patients")
    }else{
    paste("Number of duplicated patients: ", print(no_dup_pt))
    }

    # 1.5.5 So we keep only the patient sample with highest variance

    # 1.5.5.2 Calculate variance

    sample_variance <- apply(obj2[,!colnames(obj2) %in% "gene_name"], 2, var, na.rm = TRUE)

    # 1.5.5.3 Match variance with the names

    df <- data.frame(
      sample = colnames(obj2)[!colnames(obj2) %in% "gene_name"],
      equivalent = colnames(obj[,!colnames(obj) %in% "gene_name"]),
      variance = sample_variance # column with the variance
    )

    # 1.5.5.3 Group by and keep only the sample with highest variance

    selected_samples <- df %>%
      group_by(sample) %>% # Group by the reduced name (TCGA-XX-XXXX-01)
      slice_max(order_by = variance,
                n = 1,
                with_ties = FALSE) %>% # Keep only the highest variance
      pull(equivalent) # Extract the complete name (TCGA-XX-XXXX-01A-XXX-XXXX-XX)

    # 1.6 Keep only the counts of the unique

    obj_unique <- obj[, c(selected_samples, "gene_name")]

    # 1.7 Convert back to names compatible with metadata

    colnames(obj_unique) <- substr(colnames(obj_unique), 1, 15)
    return(obj_unique)
  }


#####################################################################################
#-----------------------------------------------------------------------------------#
#----------------------------- Normalization functions -----------------------------#
#-----------------------------------------------------------------------------------#
#####################################################################################

library(preprocessCore)
library(huge)
library(TDM)

#---------------------------------- Single database --------------------------------#

single_qn <-
  function(rna, microarray, test_id, ref = FALSE){

    if(ncol(rna) == 1 | ref){
      obj <- microarray
    }else if(ncol(microarray) == 1){
      obj <- rna
    }

    if(any(colnames(obj) %in% test_id)){
      stop("Leakage from test data")
    }else{
      "No leakage"
    }


    obj_matrix <- as.matrix(obj %>%
                column_to_rownames("gene_name"))

    QN_matrix <- preprocessCore::normalize.quantiles(x = obj_matrix, keep.names = TRUE)

    dimnames(QN_matrix) <- dimnames(obj_matrix)

    if (all(dim(QN_matrix) == dim(obj_matrix))) {
      return(QN_matrix)
    }else{
      stop("Different dimension between output and input")
    }

  }



#---------------------------------- Double database --------------------------------#


double_qn <-
  function(rna, microarray, test_id){

    if(any(colnames(rna)[!colnames(rna) %in% "gene_name"] %in% colnames(microarray)[!colnames(microarray) %in% "gene_name"]) |
       any(colnames(microarray)[!colnames(microarray) %in% "gene_name"] %in% colnames(rna)[!colnames(rna) %in% "gene_name"])){
      stop("Some patients are shared between RNA and microarray sets")
    }else if(any(c(colnames(rna), colnames(microarray)) %in% test_id)){
      stop("Leakage from test data")
    }
    else{
      print("Different RNA and Microarray patients")
    }

    reference <-
      single_qn(rna = rna, microarray = microarray, test_id = test_id, ref = TRUE)

    rna_matrix <- as.matrix(rna %>%
                              column_to_rownames("gene_name"))

    if(all(rownames(as.data.frame(rna_matrix)) == rownames(as.data.frame(reference)))){
      print("Genes in same order")
    }else{
      rna_matrix <- as.data.frame(rna_matrix)
      rna_matrix <- rna_matrix[match(rownames(as.data.frame(reference)), rownames(rna_matrix)),]
      rna_matrix <- as.matrix(rna_matrix)
    }


    reference_vec <- (reference[, colSums(is.na(reference)) == 0, drop = FALSE])[,1]

    QN_rna_matrix <- preprocessCore::normalize.quantiles.use.target(x = rna_matrix, target = reference_vec)
    dimnames(QN_rna_matrix) <- dimnames(rna_matrix)

    if(all(dim(QN_rna_matrix) == dim(rna_matrix))) {

      qn_normalized <-
        QN_rna_matrix %>%
        as.data.frame() %>%
        rownames_to_column("gene_name") %>%
        left_join(
          reference %>%
            as.data.frame() %>%
            rownames_to_column("gene_name"),
          by = "gene_name"
        ) %>%
        column_to_rownames("gene_name")

      return(qn_normalized)

    }else{
      stop("Different dimension between output and input")
    }

  }

