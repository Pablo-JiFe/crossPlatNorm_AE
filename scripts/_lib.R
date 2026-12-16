#####################################################################################
#-----------------------------------------------------------------------------------#
#----------------------------- Preprocessing functions -----------------------------#
#-----------------------------------------------------------------------------------#
#####################################################################################



delet_dup_gen <- function(obj,
                          gene_col = "",
                          row_names = FALSE) {
  if (!is..frame(obj)) {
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

  data$variance <- apply(numeric_data, 1, stats::var, na.rm = FALSE)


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
  function(obj) {
    if (!is..frame(obj)) {
      stop("Object required to be data frame or tibble")
    }

    obj2 <- obj

    # 1.5.4.2 Keep the names up until the -01 so as to have it in the same nomenclature as the metadata

    colnames(obj2) <- substr(colnames(obj2), 1, 15)

    # 1.5.4.3 We can see that there are 5 patients with 2 samples of the same tumor

    no_dup_pt <- length(names(obj)[substr(colnames(obj), 1, 15) %in% names(obj2)[duplicated(names(obj2))]])

    if (no_dup_pt == 0) {
      stop("No duplicated patients")
    } else{
      paste("Number of duplicated patients: ", print(no_dup_pt))
    }

    # 1.5.5 So we keep only the patient sample with highest variance

    # 1.5.5.2 Calculate variance

    sample_variance <- apply(obj2[, !colnames(obj2) %in% "gene_name"], 2, var, na.rm = TRUE)

    # 1.5.5.3 Match variance with the names

    df <- data.frame(
      sample = colnames(obj2)[!colnames(obj2) %in% "gene_name"],
      equivalent = colnames(obj[, !colnames(obj) %in% "gene_name"]),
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
library(data.table)


npn_transform <- function(obj) {
  obj_matrix <- obj %>%
    as.data.frame() %>%
    column_to_rownames("gene_name") %>%
    as.matrix()

  npn_matrix <- huge.npn(t(obj_matrix), npn.func = "shrinkage")

  npn_matrix <- t(npn_matrix)
  dimnames(npn_matrix) <- dimnames(obj_matrix)

  return(npn_matrix)
}


z_score <-
  function(obj) {
    mean_gene <-
      rowMeans(obj[, !colnames(obj) %in% "gene_name"])
    sd_gene <-
      apply(obj[, !colnames(obj) %in% "gene_name"], 1, sd, na.rm = TRUE)


    scaled <- apply(obj %>%
                      as.data.frame() %>%
                      column_to_rownames("gene_name"), 2, function(i) {
                        (i - mean_gene) / sd_gene
                      })
    print("z_score ended")
    return(scaled)

  }

#---------------------------------- Single database --------------------------------#

single_qn <-
  function(rna,
           microarray,
           test_id,
           ref = FALSE,
           test = NULL) {
    if (is.null(test) | ref) {
      if (ncol(rna) == 1 | ref) {
        obj <- microarray
      } else if (ncol(microarray) == 1) {
        obj <- rna
      }

    } else{
      if (ncol(rna) == 1 | ref) {
        obj <- test
      } else if (ncol(microarray) == 1) {
        obj <- rna
      }


    }


    if (any(colnames(obj) %in% test_id) & is_null(test)) {
      stop("Leakage from test data")
    } else{
      "No leakage"
    }


    obj_matrix <- as.matrix(obj %>%
                              as.data.frame() %>%
                              column_to_rownames("gene_name"))


    QN_matrix <- preprocessCore::normalize.quantiles(x = obj_matrix, keep.names = TRUE)

    dimnames(QN_matrix) <- dimnames(obj_matrix)

    if (all(dim(QN_matrix) == dim(obj_matrix))) {
      print("single_qn ended")
      return(QN_matrix)
    } else{
      stop("Different dimension between output and input")
    }

  }




npn_single <-
  function(rna, microarray, test_id, test = NULL) {
    if (ncol(rna) == 1) {
      obj <- microarray
    } else if (ncol(microarray) == 1) {
      obj <- rna
    }

    if (any(colnames(obj) %in% test_id) & is_null(test)) {
      stop("Leakage from test data")
    } else{
      "No leakage"
    }

    npn <- npn_transform(obj)

    print("npn_single ended")
    return(npn)

  }



leave_single <-
  function(rna, microarray, test_id, test = NULL) {
    if (is.null(test)) {
      if (ncol(rna) == 1) {
        obj <- microarray
      } else if (ncol(microarray) == 1) {
        obj <- rna
      }

    } else{
      if (ncol(rna) == 1) {
        obj <- test
      } else if (ncol(microarray) == 1) {
        obj <- rna
      }
    }


    if (any(colnames(obj) %in% test_id) & is_null(test)) {
      stop("Leakage from test data")
    } else{
      "No leakage"
    }


    obj <-
      obj %>%
      as.data.frame() %>%
      column_to_rownames("gene_name")

    print("leave_single ended")
    return(obj)

  }


z_score_single <-
  function(rna, microarray, test_id, test = NULL) {
    if (ncol(rna) == 1) {
      obj <- microarray
    } else if (ncol(microarray) == 1) {
      obj <- rna
    }

    if (any(colnames(obj) %in% test_id) & is_null(test)) {
      stop("Leakage from test data")
    } else{
      "No leakage"
    }

    obj <-
      obj %>%
      as.data.frame()

    sc_obj <-
      z_score(obj)

    print("z_score_single ended")
    return(sc_obj)

  }

#---------------------------------- Double database --------------------------------#

conc_sets <-
  function(rna, microarray, test_id, test = NULL) {
    if (any(colnames(rna)[!colnames(rna) %in% "gene_name"] %in% colnames(microarray)[!colnames(microarray) %in% "gene_name"]) |
        any(colnames(microarray)[!colnames(microarray) %in% "gene_name"] %in% colnames(rna)[!colnames(rna) %in% "gene_name"])) {
      stop("Some patients are shared between RNA and microarray sets")
    } else if (any(c(colnames(rna), colnames(microarray)) %in% test_id) &
               is_null(test)) {
      stop("Leakage from test data")
    } else{
      print("Different RNA and Microarray patients")
    }

    conc <-
      microarray %>%
      left_join(rna, by = "gene_name") %>%
      as.data.frame() %>%
      column_to_rownames("gene_name")

    return(conc)
  }




double_qn <-
  function(rna, microarray, test_id, test = NULL) {
    if (any(colnames(rna)[!colnames(rna) %in% "gene_name"] %in% colnames(microarray)[!colnames(microarray) %in% "gene_name"]) |
        any(colnames(microarray)[!colnames(microarray) %in% "gene_name"] %in% colnames(rna)[!colnames(rna) %in% "gene_name"])) {
      stop("Some patients are shared between RNA and microarray sets")
    } else if (any(c(colnames(rna), colnames(microarray)) %in% test_id) &
               is_null(test)) {
      stop("Leakage from test data")
    } else{
      print("Different RNA and Microarray patients")
    }

    reference <-
      single_qn(
        rna = rna,
        microarray = microarray,
        test_id = test_id,
        ref = TRUE,
        test = test
      )

    rna_matrix <- as.matrix(rna %>%
                              as.data.frame() %>%
                              column_to_rownames("gene_name"))

    if (all(rownames(as.data.frame(rna_matrix)) == rownames(as.data.frame(reference)))) {
      print("Genes in same order")
    } else{
      rna_matrix <- as.data.frame(rna_matrix)
      rna_matrix <- rna_matrix[match(rownames(as.data.frame(reference)), rownames(rna_matrix)), ]
      rna_matrix <- as.matrix(rna_matrix)
    }


    reference_vec <- (reference[, colSums(is.na(reference)) == 0, drop = FALSE])[, 1]

    QN_rna_matrix <- preprocessCore::normalize.quantiles.use.target(x = rna_matrix, target = reference_vec)
    dimnames(QN_rna_matrix) <- dimnames(rna_matrix)

    if (is_null(test)) {
      qn_normalized <-
        QN_rna_matrix %>%
        as.data.frame() %>%
        rownames_to_column("gene_name") %>%
        left_join(reference %>%
                    as.data.frame() %>%
                    rownames_to_column("gene_name"),
                  by = "gene_name")  %>%
        as.data.frame() %>%
        column_to_rownames("gene_name")

    } else{
      qn_normalized <-
        QN_rna_matrix %>%
        as.data.frame() %>%
        rownames_to_column("gene_name") %>%
        left_join(test %>%
                    as.data.frame(), by = "gene_name") %>%
        as.data.frame() %>%
        column_to_rownames("gene_name")
    }

    print("double_qn ended")
    return(qn_normalized)


  }

tdm_double <-
  function(rna, microarray, test_id, test = NULL) {
    if (any(colnames(rna)[!colnames(rna) %in% "gene_name"] %in% colnames(microarray)[!colnames(microarray) %in% "gene_name"]) |
        any(colnames(microarray)[!colnames(microarray) %in% "gene_name"] %in% colnames(rna)[!colnames(rna) %in% "gene_name"])) {
      stop("Some patients are shared between RNA and microarray sets")
    } else if (any(c(colnames(rna), colnames(microarray)) %in% test_id) &
               is_null(test)) {
      stop("Leakage from test data")
    } else{
      print("Different RNA and Microarray patients")
    }

    rna <-
      rna %>%
      dplyr::relocate("gene_name") %>%
      dplyr::rename("gene" = "gene_name")

    microarray <-
      microarray %>%
      dplyr::relocate("gene_name") %>%
      dplyr::rename("gene" = "gene_name")


    if (all(rna$gene == microarray$gene)) {
      print("Genes in same order")
    } else{
      rna <- as.data.frame(rna)
      rna <- rna[match(rownames(as.data.frame(microarray)), rownames(rna)), ]
      rna <- as.matrix(rna)
    }

    rna <- data.table::as..table(rna)
    microarray <- data.table::as..table(microarray)

    stopifnot(data.table::is..table(rna),
              data.table::is..table(microarray))

    tdm_obj <- tdm_transform(
      target_data = rna,
      ref_data = microarray,
      negative = FALSE,
      filter_p = FALSE,
      inv_reference = TRUE,
      log_target = TRUE
    )


    if (is_null(test)) {
      tdm_comp <-
        microarray %>%
        left_join(tdm_obj, by = "gene") %>%
        as.data.frame() %>%
        column_to_rownames("gene")
    } else{
      tdm_comp <-
        test %>%
        dplyr::rename("gene" = "gene_name") %>%
        left_join(tdm_obj, by = "gene") %>%
        as.data.frame() %>%
        column_to_rownames("gene")
    }




    print("tdm_double ended")
    return(tdm_comp)
  }



npn_double <-
  function(rna, microarray, test_id, test = NULL) {
    if (any(colnames(rna)[!colnames(rna) %in% "gene_name"] %in% colnames(microarray)[!colnames(microarray) %in% "gene_name"]) |
        any(colnames(microarray)[!colnames(microarray) %in% "gene_name"] %in% colnames(rna)[!colnames(rna) %in% "gene_name"])) {
      stop("Some patients are shared between RNA and microarray sets")

    } else if (any(c(colnames(rna), colnames(microarray)) %in% test_id) &
               is_null(test)) {
      stop("Leakage from test data")

    } else{
      print("Different RNA and Microarray patients")

    }

    npn_rna <- npn_transform(rna) %>%
      as.data.frame() %>%
      rownames_to_column("gene_name")

    npn_microarray <- npn_transform(microarray) %>%
      as.data.frame() %>%
      rownames_to_column("gene_name")

    npn <- conc_sets(
      rna = npn_rna,
      microarray = npn_microarray,
      test_id = test_id,
      test = test
    )

    print("npn_double ended")
    return(npn)

  }



z_score_double <-
  function(rna, microarray, test_id, test = NULL) {
    if (any(colnames(rna)[!colnames(rna) %in% "gene_name"] %in% colnames(microarray)[!colnames(microarray) %in% "gene_name"]) |
        any(colnames(microarray)[!colnames(microarray) %in% "gene_name"] %in% colnames(rna)[!colnames(rna) %in% "gene_name"])) {
      stop("Some patients are shared between RNA and microarray sets")
    } else if (any(c(colnames(rna), colnames(microarray)) %in% test_id) &
               is_null(test)) {
      stop("Leakage from test data")
    } else{
      print("Different RNA and Microarray patients")
    }

    z_rna <-
      z_score(rna) %>%
      as.data.frame() %>%
      rownames_to_column("gene_name")

    z_microarray <-
      z_score(microarray) %>%
      as.data.frame() %>%
      rownames_to_column("gene_name")

    if (is_null(test)) {
      conc <- conc_sets(z_rna, z_microarray, test_id, test = NULL)
    } else{
      conc <- conc_sets(z_rna, z_microarray, test_id, test = TRUE)
    }

    print("z_score_double ended")
    return(conc)

  }

#####################################################################################
#-----------------------------------------------------------------------------------#
#----------------------------- Wasserstein cm function -----------------------------#
#-----------------------------------------------------------------------------------#
#####################################################################################


wassers <- function(full_com, norm, cross_norm, pcnt) {
  stopifnot(
    is..frame(full_com),
    is.character(norm),
    length(norm) > 0,
    is.character(cross_norm),
    length(cross_norm) == 1,
    is.numeric(pcnt),
    length(pcnt) > 0
  )

  y <- dplyr::filter(full_com, norm_meth == "micro", cross_norm_meth == cross_norm)

  res_list <- lapply(pcnt, function(pcnt_val) {
    y_pcnt <-
      y %>%
      dplyr::filter(pcnt == pcnt_val)

    per_norm <- lapply(norm, function(norm_val) {
      x_sub <-
        full_com %>%
        dplyr::filter(norm_meth == norm_val,
                      cross_norm_meth == cross_norm,
                      pcnt == pcnt_val)

      data.frame(
        comp = norm_val,
        cross = cross_norm,
        pcnt = pcnt_val,
        w = wasserstein_metric(x_sub$value, y_pcnt$value, p = 2),
        stringsAsFactors = FALSE
      )
    })

    df_pcnt <- dplyr::bind_rows(per_norm)

    df_pcnt %>%
      slice_min(order_by = w,
                n = 2,
                with_ties = TRUE)
  })

  dplyr::bind_rows(res_list)
}

#####################################################################################
#-----------------------------------------------------------------------------------#
#----------------------------- Downstream analysis fun -----------------------------#
#-----------------------------------------------------------------------------------#
#####################################################################################


cox_regression_lasso <-
  function(metadata, latent_counts) {
    print("Cox_regressiom")

    metadata_train <-
      metadata %>%
      filter(split == "TRAIN")

    metadata_test <-
      metadata %>%
      filter(split == "TEST")

    n_latent <- ncol(latent_counts) - 1

    train_surv <-
      latent_counts %>%
      right_join(metadata_train %>%
                   dplyr::select(SURVIVAL, SURVIVAL_MON, sampleID),
                 by = "sampleID") %>%
      column_to_rownames("sampleID") %>%
      drop_na(SURVIVAL_MON)

    train_surv <- train_surv %>%
      mutate(SURVIVAL_MON = pmax(SURVIVAL_MON, 1e-3))

    train_surv$surv_obj <- Surv(train_surv$SURVIVAL_MON, train_surv$SURVIVAL)

    test_surv <-
      latent_counts %>%
      right_join(metadata_test %>%
                   dplyr::select(SURVIVAL, SURVIVAL_MON, sampleID),
                 by = "sampleID") %>%
      column_to_rownames("sampleID") %>%
      drop_na(SURVIVAL_MON)


    test_surv$surv_obj <- Surv(test_surv$SURVIVAL_MON, test_surv$SURVIVAL)

    stopifnot(nrow(train_surv) == sum(metadata$split[!is.na(metadata$SURVIVAL_MON)] == "TRAIN"))
    stopifnot(nrow(test_surv) == sum(metadata$split[!is.na(metadata$SURVIVAL_MON)] == "TEST"))

    lr_rec <-
      recipe(surv_obj ~ . , data = train_surv) %>%
      update_role(SURVIVAL, SURVIVAL_MON, new_role = "Result")

    lr_mod <- proportional_hazards(mixture = tune(), penalty = tune()) %>%
      set_engine("glmnet", cox.ties = "breslow")


    lr_wf <- workflow() %>%
      add_model(lr_mod) %>%
      add_recipe(lr_rec)

    set.seed(123)


    folds <- vfold_cv(train_surv, v = 10, strata = SURVIVAL)


    grid <- grid_regular(penalty(range = c(-4, 1)), mixture(range = c(0, 1)), levels = 10)

    res_ml <- tune_grid(
      lr_wf,
      resamples = folds,
      grid = grid,
      metrics = metric_set(concordance_survival),
      control = control_grid(save_pred = TRUE)
    )


    best_params <- select_best(res_ml, metric = "concordance_survival")

    final_wf <- finalize_workflow(lr_wf, best_params)

    final_fit <- fit(final_wf, data = train_surv)


    coef_tbl <- tidy(final_fit) %>%
      filter(estimate != 0) %>%
      arrange(desc(abs(estimate)))

    if (nrow(coef_tbl) == 0) {
      data.frame(c_index = 0,
                 ph = 0,
                 prop_pen = 0)
    } else{
      st_pred <- predict(final_fit, new_data = test_surv, type = "linear_pred")

      c_results <- concordance(surv_obj ~ st_pred$.pred_linear_pred,
                               data = test_surv,
                               reverse = TRUE)


      prepped_recipe <- extract_recipe(final_fit)
      processed_train <- bake(prepped_recipe, new_data = train_surv)

      active_genes <- coef_tbl %>%
        filter(term != "penalty") %>%
        pull(term)


      diag_formula <- as.formula(paste("surv_obj ~", paste(active_genes, collapse = " + ")))

      diag_model <- coxph(diag_formula, data = processed_train)

      ph_test <- cox.zph(diag_model)

      print("Cox_regressiomdone")

      data.frame(
        c_index = c_results$concordance,
        ph = min(ph_test$table[, colnames(ph_test$table) == "p"]),
        prop_pen = length(active_genes) / n_latent
      )

    }
  }


pc_obj <-
  function(metadata, latent_counts) {
    metadata_train <-
      metadata %>%
      filter(split == "TRAIN")

    metadata_test <-
      metadata %>%
      filter(split == "TEST")

    train_surv <-
      latent_counts %>%
      filter(sampleID %in% metadata_train$sampleID) %>%
      column_to_rownames("sampleID")

    test_surv <-
      latent_counts %>%
      filter(sampleID %in% metadata_test$sampleID) %>%
      column_to_rownames("sampleID")

    stopifnot(nrow(train_surv) == sum(metadata$split == "TRAIN"))
    stopifnot(nrow(test_surv) == sum(metadata$split == "TEST"))

    pca_train <- prcomp(train_surv)

    pca_test <- predict(pca_train, newdata = test_surv)

    return(
      list(
        pca_train = pca_train,
        pca_test = pca_test,
        train_surv = train_surv,
        test_surv = test_surv
      )
    )

  }

pc_res <-
  function(metadata, latent_counts) {
    print("PCA")

    pca_obj <- pc_obj(metadata, latent_counts)

    pca_train <- pca_obj$pca_train

    pca_test <- pca_obj$pca_test

    train_surv <- pca_obj$train_surv

    test_surv <- pca_obj$test_surv

    stopifnot(nrow(train_surv) == sum(metadata$split == "TRAIN"))
    stopifnot(nrow(test_surv) == sum(metadata$split == "TEST"))

    sig_pca_train <- sigPCA::sigPCA(train_surv)

    total_var_train <- sum(apply(train_surv, 2, var))
    total_var_test <- sum(apply(test_surv, 2, var))

    var_explained <-
      (pca_train$sdev^2) / total_var_train

    cum_percent <- cumsum(var_explained) * 100

    var_explained_test <-
      apply(pca_test, 2, var) / total_var_test

    cum_percent_test <- cumsum(var_explained_test) * 100

    pc50_tr <- which(cum_percent >= 50)[1]
    pc50_test <- which(cum_percent_test >= 50)[1]

    if (is.na(pc50_tr))
      pc50_tr <- NA_integer_
    if (is.na(pc50_test))
      pc50_test <- NA_integer_

    print("PCAdone")

    data.frame(
      n_sig_pc_tr = length(sig_pca_train$significant_components),

      cumVar_PC1_train = cum_percent[1],
      cumVar_PC1PC2_train = cum_percent[2],

      cumVar_PC1_test = var_explained_test[1] * 100,
      cumVar_PC1PC2_test = sum(var_explained_test[1:2]) * 100,

      pc50_tr = pc50_tr,
      pc50_test = pc50_test
    )

  }

svm <- function(metadata,
                latent_counts,
                cluster = "",
                train_grid = NULL,
                test_grid = NULL,
                pcnt = "") {
  stopifnot(is.character(cluster), length(cluster) == 1, nzchar(cluster))

  print("SVM")

  colname <- paste0('correct_', cluster)
  overall <- paste0("SVM_", cluster)
  print(overall)
  print(colname)

  if ((!is.null(train_grid)) &
      (!is.null(test_grid)) & (pcnt == 0 | pcnt == 100)) {
    print("here")

    x <-
      data_frame("{colname}" := NaN, youden_j = NaN, overall = overall)

    return(x)

  } else{
    if (cluster == "ER_Status_nature2012") {
      metadata <-
        metadata %>%
        filter(.data[[cluster]] %in% c("Positive", "Negative"))
    } else if ((!is.null(train_grid)) & (!is.null(test_grid))) {
      grid_idx <- (pcnt / 10) + 1
      train_id <- train_grid[[grid_idx]]
      test_id <- test_grid[[grid_idx]]
      metadata <-
        metadata %>%
        mutate(rnaseq = ifelse(sampleID %in% c(train_id, test_id), "YES", "NO"))
    }

    metadata_train <- metadata %>%
      filter(split == "TRAIN")

    metadata_test <- metadata %>%
      filter(split == "TEST")


    train <- latent_counts %>%
      right_join(metadata_train %>% dplyr::select(all_of(cluster), sampleID), by = "sampleID") %>%
      column_to_rownames("sampleID") %>%
      drop_na(all_of(cluster)) %>%
      mutate(across(all_of(cluster), as.factor))


    test <- latent_counts %>%
      right_join(metadata_test %>% dplyr::select(all_of(cluster), sampleID), by = "sampleID") %>%
      column_to_rownames("sampleID") %>%
      drop_na(all_of(cluster)) %>%
      mutate(across(all_of(cluster), as.factor))

    stopifnot(nrow(train) == sum(metadata$split[!is.na(metadata[[cluster]])] == "TRAIN"))
    stopifnot(nrow(test) == sum(metadata$split[!is.na(metadata[[cluster]])] == "TEST"))

    set.seed(37)

    folds <- vfold_cv(train, v = 3, strata = all_of(cluster))

    fml <- reformulate(".", response = cluster)

    if (cluster == "ER_Status_nature2012") {
      recipe <- recipe(fml, data = train)
    } else{
      recipe <- recipe(fml, data = train) |>
        step_downsample(all_of(cluster))
    }


    svm_mod <- svm_rbf(mode = "classification",
                       cost = tune(),
                       rbf_sigma = tune()) |>
      set_engine("kernlab")

    svm_wflow <- workflow() |>
      add_model(svm_mod) |>
      add_recipe(recipe)

    svm_set <- extract_parameter_set_dials(svm_wflow)

    set.seed(12)
    search_res <- svm_wflow |>
      tune_bayes(
        resamples = folds,
        param_info = svm_set,
        initial = 5,
        iter = 10,
        metrics = metric_set(roc_auc),
        control = control_bayes(no_improve = 5, verbose = TRUE)
      )

    best_params <- select_best(search_res, metric = "roc_auc")
    final_wf <- finalize_workflow(svm_wflow, best_params)
    final_fit <- fit(final_wf, data = train)

    x <- augment(final_fit, test) %>%
      mutate(corr = .pred_class == .data[[cluster]],
             .pred_class = as.numeric(.pred_class))

    sensit <- augment(final_fit, test) %>%
      sens(truth = all_of(cluster), estimate = .pred_class)

    specif <- augment(final_fit, test) %>%
      spec(truth = all_of(cluster), estimate = .pred_class)

    youden_j <- (sensit$.estimate + specif$.estimate) - 1


    x %>%
      summarise(correct = mean(corr),
                overall = overall) %>%
      mutate(youden_j = youden_j) %>%
      dplyr::rename("{colname}" := correct)
  }
}



random_forest <-
  function(metadata, latent_counts) {
    print("rand_forrest")

    metadata <-
      metadata %>%
      mutate(SURVIVAL = factor(SURVIVAL))

    metadata_train <-
      metadata %>%
      filter(split == "TRAIN")

    metadata_test <-
      metadata %>%
      filter(split == "TEST")

    n_latent <- ncol(latent_counts) - 1

    train_surv <-
      metadata_train %>%
      dplyr::select(SURVIVAL, sampleID) %>%
      left_join(latent_counts, by = "sampleID") %>%
      column_to_rownames("sampleID") %>%
      drop_na(SURVIVAL)


    test_surv <-
      metadata_test %>%
      dplyr::select(SURVIVAL, sampleID) %>%
      left_join(latent_counts, by = "sampleID") %>%
      column_to_rownames("sampleID") %>%
      drop_na(SURVIVAL)

    stopifnot(nrow(train_surv) == sum(metadata$split[!is.na(metadata$SURVIVAL)] == "TRAIN"))
    stopifnot(nrow(test_surv) == sum(metadata$split[!is.na(metadata$SURVIVAL)] == "TEST"))

    rf_rec <-
      recipe(SURVIVAL ~ . , data = train_surv)

    rf_mod <-
      rand_forest(trees = 1000) %>%
      set_engine("ranger") %>%
      set_mode("classification")


    rf_wf <- workflow() %>%
      add_model(rf_mod) %>%
      add_recipe(rf_rec)


    # set.seed(123)
    #
    #
    # folds <- vfold_cv(
    #   train_surv,
    #   v = 10,
    #   strata = SURVIVAL
    # )
    #
    # rf_fit_rs <-
    #   rf_wf %>%
    #   fit_resamples(folds)
    #
    # collect_metrics(rf_fit_rs)

    final_fit <- fit(rf_wf, data = train_surv)

    test_pred <-
      predict(final_fit, test_surv) %>%
      bind_cols(predict(final_fit, test_surv, type = "prob")) %>%
      bind_cols(test_surv %>%
                  select(SURVIVAL))

    res <- test_pred %>%
      mutate(.pred_class = as.numeric(.pred_class)) %>%
      roc_auc(truth = SURVIVAL, .pred_class) %>%
      bind_rows(test_pred %>%
                  accuracy(truth = SURVIVAL, .pred_class)) %>%
      select(.metric, .estimate) %>%
      rename("test" = ".metric", "value" =  ".estimate")

    print("rand_forrestdone")

    return(res)

  }
