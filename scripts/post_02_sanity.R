
################################################################################
#                    NORMALIZATION FUNCTIONS: UNIT TESTS
################################################################################

library(dplyr)
library(tibble)
library(purrr)
library(preprocessCore)
library(huge)
library(TDM)

source("./scripts/_lib.R")

set.seed(1234)

################################################################################
# 1. TEST FRAMEWORK
################################################################################

test_results <- data.frame(
  function_name = character(),
  test = character(),
  status = character(),
  details = character(),
  stringsAsFactors = FALSE
)

record_test <- function(function_name, test, expr, expected_error = FALSE) {

  result <- tryCatch({

    force(expr)

    if (expected_error) {
      list(ok = FALSE, details = "Expected an error, but none occurred.")
    } else {
      list(ok = TRUE, details = "Passed")
    }

  }, error = function(e) {

    if (expected_error) {
      list(ok = TRUE, details = paste("Expected error:", conditionMessage(e)))
    } else {
      list(ok = FALSE, details = conditionMessage(e))
    }

  })

  status <- if (result$ok) "PASS" else "FAIL"

  test_results <<- rbind(
    test_results,
    data.frame(
      function_name = function_name,
      test = test,
      status = status,
      details = result$details
    )
  )

  cat(
    if (result$ok) "[PASS] " else "[FAIL] ",
    function_name, " | ", test, "\n",
    sep = ""
  )

  invisible(result$ok)
}


expect_true <- function(function_name, test, condition) {

  record_test(
    function_name,
    test,
    stopifnot(isTRUE(condition))
  )

}


expect_error <- function(function_name, test, expr) {

  record_test(
    function_name,
    test,
    expr,
    expected_error = TRUE
  )

}


################################################################################
# 2. SYNTHETIC DATA
################################################################################

n_genes <- 100

genes <- paste0("GENE_", sprintf("%03d", 1:n_genes))

rna_samples <- paste0("RNA_", sprintf("%02d", 1:30))

microarray_samples <- paste0("MA_", sprintf("%02d", 1:25))

rna_test_samples <- paste0("RNA_TEST_", sprintf("%02d", 1:12))

microarray_test_samples <- paste0("MA_TEST_", sprintf("%02d", 1:10))


make_expression <- function(n_genes, samples, distribution = "normal") {

  if (distribution == "normal") {

    mat <- matrix(
      rnorm(n_genes * length(samples), mean = 8, sd = 2),
      nrow = n_genes
    )

  } else if (distribution == "lognormal") {

    mat <- matrix(
      rlnorm(n_genes * length(samples), meanlog = 4, sdlog = 1),
      nrow = n_genes
    )

  }

  colnames(mat) <- samples

  mat

}


to_expression_df <- function(mat) {

  data.frame(
    gene_name = genes,
    as.data.frame(mat, check.names = FALSE),
    check.names = FALSE
  )

}


rna_matrix <- make_expression(
  n_genes,
  rna_samples,
  "lognormal"
)

microarray_matrix <- make_expression(
  n_genes,
  microarray_samples,
  "normal"
)

rna_test_matrix <- make_expression(
  n_genes,
  rna_test_samples,
  "lognormal"
)

microarray_test_matrix <- make_expression(
  n_genes,
  microarray_test_samples,
  "normal"
)


rna <- to_expression_df(rna_matrix)
microarray <- to_expression_df(microarray_matrix)

rna_test <- to_expression_df(rna_test_matrix)
microarray_test <- to_expression_df(microarray_test_matrix)


empty_rna <- data.frame(gene_name = genes)
empty_microarray <- data.frame(gene_name = genes)


test_id <- c(rna_test_samples, microarray_test_samples)


################################################################################
# 3. HELPER FUNCTIONS FOR EXPECTED RESULTS
################################################################################

# Expected gene-wise Z-score
expected_z <- function(obj) {

  mat <- as.matrix(
    obj %>%
      as.data.frame() %>%
      column_to_rownames("gene_name")
  )

  t(scale(t(mat)))

}


# Expected independent NPN
expected_npn <- function(obj) {

  mat <- as.matrix(
    obj %>%
      as.data.frame() %>%
      column_to_rownames("gene_name")
  )

  t(huge.npn(
    t(mat),
    npn.func = "shrinkage"
  ))

}


# Compare matrices independently of dimnames
same_values <- function(x, y, tolerance = 1e-8) {

  isTRUE(
    all.equal(
      unname(as.matrix(x)),
      unname(as.matrix(y)),
      tolerance = tolerance
    )
  )

}


################################################################################
# 4. z_score()
################################################################################

cat("\n\n========== z_score() ==========\n")


z <- z_score(rna)

expect_true(
  "z_score",
  "Correct dimensions",
  identical(dim(z), as.integer(c(n_genes, length(rna_samples))))
)

expect_true(
  "z_score",
  "Gene-wise means approximately zero",
  all(abs(rowMeans(z)) < 1e-8)
)

expect_true(
  "z_score",
  "Gene-wise standard deviations approximately one",
  all(abs(apply(z, 1, sd) - 1) < 1e-8)
)

expect_true(
  "z_score",
  "Identifiers preserved",
  identical(rownames(z), genes) &&
    identical(colnames(z), rna_samples)
)


# Failure: missing gene_name
expect_error(
  "z_score",
  "Missing gene_name",
  z_score(as.data.frame(rna_matrix))
)


################################################################################
# 5. single_qn()
################################################################################

cat("\n\n========== single_qn() ==========\n")


# Training: 0% RNA-seq
qn_0 <- single_qn(
  rna = empty_rna,
  microarray = microarray,
  test_id = test_id
)

expected_qn_0 <- normalize.quantiles(
  as.matrix(microarray_matrix),
  keep.names = TRUE
)

expect_true(
  "single_qn",
  "0% RNA-seq selects microarray",
  same_values(qn_0, expected_qn_0)
)


# Training: 100% RNA-seq
qn_100 <- single_qn(
  rna = rna,
  microarray = empty_microarray,
  test_id = test_id
)

expected_qn_100 <- normalize.quantiles(
  as.matrix(rna_matrix),
  keep.names = TRUE
)

expect_true(
  "single_qn",
  "100% RNA-seq selects RNA-seq",
  same_values(qn_100, expected_qn_100)
)


# Testing: 0% RNA-seq
qn_0_test <- single_qn(
  rna = empty_rna,
  microarray = microarray,
  test_id = test_id,
  test = microarray_test
)

expected_qn_0_test <- normalize.quantiles(
  as.matrix(microarray_test_matrix),
  keep.names = TRUE
)

expect_true(
  "single_qn",
  "0% test selects test microarray",
  same_values(qn_0_test, expected_qn_0_test)
)


# Testing: 100% RNA-seq
qn_100_test <- single_qn(
  rna = rna,
  microarray = empty_microarray,
  test_id = test_id,
  test = rna_test
)

expected_qn_100_test <- normalize.quantiles(
  as.matrix(rna_test_matrix),
  keep.names = TRUE
)

expect_true(
  "single_qn",
  "100% test selects test RNA-seq",
  same_values(qn_100_test, expected_qn_100_test)
)


# Leakage
expect_error(
  "single_qn",
  "Training leakage",
  single_qn(
    rna = empty_rna,
    microarray = microarray_test,
    test_id = test_id
  )
)


################################################################################
# 6. npn_single()
################################################################################

cat("\n\n========== npn_single() ==========\n")


npn_0 <- npn_single(
  rna = empty_rna,
  microarray = microarray,
  test_id = test_id
)

expect_true(
  "npn_single",
  "0% RNA-seq selects microarray",
  same_values(npn_0, expected_npn(microarray))
)


npn_100 <- npn_single(
  rna = rna,
  microarray = empty_microarray,
  test_id = test_id
)

expect_true(
  "npn_single",
  "100% RNA-seq selects RNA-seq",
  same_values(npn_100, expected_npn(rna))
)


expect_true(
  "npn_single",
  "Dimensions preserved",
  identical(dim(npn_0), dim(microarray_matrix)) &&
    identical(dim(npn_100), dim(rna_matrix))
)


expect_error(
  "npn_single",
  "Training leakage",
  npn_single(
    rna = empty_rna,
    microarray = microarray_test,
    test_id = test_id
  )
)


################################################################################
# 7. leave_single()
################################################################################

cat("\n\n========== leave_single() ==========\n")


no_0 <- leave_single(
  rna = empty_rna,
  microarray = microarray,
  test_id = test_id
)

expect_true(
  "leave_single",
  "0% RNA-seq selects unchanged microarray",
  same_values(no_0, microarray_matrix)
)


no_100 <- leave_single(
  rna = rna,
  microarray = empty_microarray,
  test_id = test_id
)

expect_true(
  "leave_single",
  "100% RNA-seq selects unchanged RNA-seq",
  same_values(no_100, rna_matrix)
)


no_0_test <- leave_single(
  rna = empty_rna,
  microarray = microarray,
  test_id = test_id,
  test = microarray_test
)

expect_true(
  "leave_single",
  "0% test selects unchanged test microarray",
  same_values(no_0_test, microarray_test_matrix)
)


no_100_test <- leave_single(
  rna = rna,
  microarray = empty_microarray,
  test_id = test_id,
  test = rna_test
)

expect_true(
  "leave_single",
  "100% test selects unchanged test RNA-seq",
  same_values(no_100_test, rna_test_matrix)
)


expect_error(
  "leave_single",
  "Training leakage",
  leave_single(
    rna = empty_rna,
    microarray = microarray_test,
    test_id = test_id
  )
)


################################################################################
# 8. z_score_single()
################################################################################

cat("\n\n========== z_score_single() ==========\n")


z_0 <- z_score_single(
  rna = empty_rna,
  microarray = microarray,
  test_id = test_id
)

expect_true(
  "z_score_single",
  "0% training correctly standardized",
  same_values(z_0, expected_z(microarray))
)


z_100 <- z_score_single(
  rna = rna,
  microarray = empty_microarray,
  test_id = test_id
)

expect_true(
  "z_score_single",
  "100% training correctly standardized",
  same_values(z_100, expected_z(rna))
)


z_0_test <- z_score_single(
  rna = empty_rna,
  microarray = microarray,
  test_id = test_id,
  test = microarray_test
)

expect_true(
  "z_score_single",
  "0% test correctly selects test microarray",
  same_values(z_0_test, expected_z(microarray_test))
)


z_100_test <- z_score_single(
  rna = rna,
  microarray = empty_microarray,
  test_id = test_id,
  test = rna_test
)

expect_true(
  "z_score_single",
  "100% test correctly selects test RNA-seq",
  same_values(z_100_test, expected_z(rna_test))
)


expect_error(
  "z_score_single",
  "Training leakage",
  z_score_single(
    rna = empty_rna,
    microarray = microarray_test,
    test_id = test_id
  )
)


################################################################################
# 9. conc_sets()
################################################################################

cat("\n\n========== conc_sets() ==========\n")


conc <- conc_sets(
  rna = rna,
  microarray = microarray,
  test_id = test_id
)


expect_true(
  "conc_sets",
  "Correct dimensions",
  identical(
    dim(conc),
    c(n_genes, length(rna_samples) + length(microarray_samples))
  )
)


expect_true(
  "conc_sets",
  "Correct sample order",
  identical(
    colnames(conc),
    c(microarray_samples, rna_samples)
  )
)


expect_true(
  "conc_sets",
  "Microarray values unchanged",
  same_values(
    conc[, microarray_samples, drop = FALSE],
    microarray_matrix
  )
)


expect_true(
  "conc_sets",
  "RNA-seq values unchanged",
  same_values(
    conc[, rna_samples, drop = FALSE],
    rna_matrix
  )
)


# Overlapping samples
overlap <- microarray
colnames(overlap)[2] <- rna_samples[1]


expect_error(
  "conc_sets",
  "Overlapping patient identifiers",
  conc_sets(
    rna = rna,
    microarray = overlap,
    test_id = test_id
  )
)


# Leakage
expect_error(
  "conc_sets",
  "Training leakage",
  conc_sets(
    rna = rna_test,
    microarray = microarray,
    test_id = test_id
  )
)


################################################################################
# 10. double_qn()
################################################################################

cat("\n\n========== double_qn() ==========\n")


qn_double <- double_qn(
  rna = rna,
  microarray = microarray,
  test_id = test_id
)


# Independently calculate expected reference and RNA-seq normalization
qn_reference <- normalize.quantiles(
  as.matrix(microarray_matrix),
  keep.names = TRUE
)

reference_vector <- qn_reference[, 1]

expected_qn_rna <- normalize.quantiles.use.target(
  x = as.matrix(rna_matrix),
  target = reference_vector
)


expect_true(
  "double_qn",
  "Correct output dimensions",
  identical(
    dim(qn_double),
    c(n_genes, length(microarray_samples) + length(rna_samples))
  )
)


expect_true(
  "double_qn",
  "RNA-seq normalized against microarray reference",
  same_values(
    qn_double[, rna_samples, drop = FALSE],
    expected_qn_rna
  )
)


expect_true(
  "double_qn",
  "Microarray training reference is QN-normalized",
  same_values(
    qn_double[, microarray_samples, drop = FALSE],
    qn_reference
  )
)


# Testing
qn_double_test <- double_qn(
  rna = rna_test,
  microarray = microarray,
  test_id = test_id,
  test = microarray_test
)


expect_true(
  "double_qn",
  "Test microarray remains unchanged",
  same_values(
    qn_double_test[, microarray_test_samples, drop = FALSE],
    microarray_test_matrix
  )
)


expect_true(
  "double_qn",
  "Test RNA-seq uses training reference",
  same_values(
    qn_double_test[, rna_test_samples, drop = FALSE],
    normalize.quantiles.use.target(
      x = as.matrix(rna_test_matrix),
      target = reference_vector
    )
  )
)


expect_error(
  "double_qn",
  "Training leakage",
  double_qn(
    rna = rna_test,
    microarray = microarray,
    test_id = test_id
  )
)


################################################################################
# 11. tdm_double()
################################################################################

cat("\n\n========== tdm_double() ==========\n")


# Training
tdm_train <- tdm_double(
  rna = rna,
  microarray = microarray,
  test_id = test_id
)


expect_true(
  "tdm_double",
  "Output contains all genes",
  nrow(tdm_train) == n_genes
)


expect_true(
  "tdm_double",
  "Output contains all training microarray samples",
  all(microarray_samples %in% colnames(tdm_train))
)


expect_true(
  "tdm_double",
  "Output contains all RNA-seq samples",
  all(rna_samples %in% colnames(tdm_train))
)


expect_true(
  "tdm_double",
  "Microarray training values remain unchanged",
  same_values(
    tdm_train[, microarray_samples, drop = FALSE],
    microarray_matrix
  )
)


# Testing
tdm_test <- tdm_double(
  rna = rna_test,
  microarray = microarray,
  test_id = test_id,
  test = microarray_test
)


expect_true(
  "tdm_double",
  "Test output contains test microarray",
  all(microarray_test_samples %in% colnames(tdm_test))
)


expect_true(
  "tdm_double",
  "Test output contains test RNA-seq",
  all(rna_test_samples %in% colnames(tdm_test))
)


expect_true(
  "tdm_double",
  "Test microarray values remain unchanged",
  same_values(
    tdm_test[, microarray_test_samples, drop = FALSE],
    microarray_test_matrix
  )
)


expect_error(
  "tdm_double",
  "Training leakage",
  tdm_double(
    rna = rna_test,
    microarray = microarray,
    test_id = test_id
  )
)


################################################################################
# 12. npn_double()
################################################################################

cat("\n\n========== npn_double() ==========\n")


npn_double_result <- npn_double(
  rna = rna,
  microarray = microarray,
  test_id = test_id
)


expected_npn_double <- cbind(
  expected_npn(microarray),
  expected_npn(rna)
)


expect_true(
  "npn_double",
  "Correct dimensions",
  identical(
    dim(npn_double_result),
    dim(expected_npn_double)
  )
)


expect_true(
  "npn_double",
  "Independent normalization followed by concatenation",
  same_values(
    npn_double_result,
    expected_npn_double
  )
)


expect_true(
  "npn_double",
  "Correct sample identifiers",
  identical(
    colnames(npn_double_result),
    c(microarray_samples, rna_samples)
  )
)


expect_error(
  "npn_double",
  "Overlapping patient identifiers",
  npn_double(
    rna = rna,
    microarray = overlap,
    test_id = test_id
  )
)


expect_error(
  "npn_double",
  "Training leakage",
  npn_double(
    rna = rna_test,
    microarray = microarray,
    test_id = test_id
  )
)


################################################################################
# 13. z_score_double()
################################################################################

cat("\n\n========== z_score_double() ==========\n")


z_double <- z_score_double(
  rna = rna,
  microarray = microarray,
  test_id = test_id
)


expected_z_double <- cbind(
  expected_z(microarray),
  expected_z(rna)
)


expect_true(
  "z_score_double",
  "Correct dimensions",
  identical(
    dim(z_double),
    dim(expected_z_double)
  )
)


expect_true(
  "z_score_double",
  "Independent standardization followed by concatenation",
  same_values(
    z_double,
    expected_z_double
  )
)


expect_error(
  "z_score_double",
  "Overlapping patient identifiers",
  z_score_double(
    rna = rna,
    microarray = overlap,
    test_id = test_id
  )
)


expect_error(
  "z_score_double",
  "Training leakage",
  z_score_double(
    rna = rna_test,
    microarray = microarray,
    test_id = test_id
  )
)



################################################################################
# 14. DEDICATED DATA LEAKAGE VALIDATION
################################################################################

cat("\n\n========== DATA LEAKAGE VALIDATION ==========\n")


#-------------------------------------------------------------------------------
# 14.1 CREATE CONTAMINATED DATASETS
#-------------------------------------------------------------------------------

# Positive controls:
# These datasets contain exclusively training patients.

rna_train_control <- rna
microarray_train_control <- microarray


# Negative controls:
# Introduce held-out patients into the training datasets.

rna_leak_control <- rna
colnames(rna_leak_control)[2] <- rna_test_samples[1]

microarray_leak_control <- microarray
colnames(microarray_leak_control)[2] <- microarray_test_samples[1]


# Additional controls containing all test patients
rna_all_leak <- rbind(
  rna,
  rna
)

# Use a proper column-based construction instead of duplicating genes
rna_all_leak <- rna
rna_all_leak <- cbind(
  rna_all_leak,
  as.data.frame(rna_test_matrix, check.names = FALSE)
)

microarray_all_leak <- cbind(
  microarray,
  as.data.frame(microarray_test_matrix, check.names = FALSE)
)


#-------------------------------------------------------------------------------
# 14.2 SINGLE-DATASET FUNCTIONS: LEAKAGE DETECTION
#-------------------------------------------------------------------------------

# 0% RNA-seq: microarray is the active dataset

expect_error(
  "LEAKAGE: single_qn",
  "Test microarray included in training",
  single_qn(
    rna = empty_rna,
    microarray = microarray_leak_control,
    test_id = test_id
  )
)

expect_error(
  "LEAKAGE: npn_single",
  "Test microarray included in training",
  npn_single(
    rna = empty_rna,
    microarray = microarray_leak_control,
    test_id = test_id
  )
)

expect_error(
  "LEAKAGE: leave_single",
  "Test microarray included in training",
  leave_single(
    rna = empty_rna,
    microarray = microarray_leak_control,
    test_id = test_id
  )
)

expect_error(
  "LEAKAGE: z_score_single",
  "Test microarray included in training",
  z_score_single(
    rna = empty_rna,
    microarray = microarray_leak_control,
    test_id = test_id
  )
)


# 100% RNA-seq: RNA-seq is the active dataset

expect_error(
  "LEAKAGE: single_qn",
  "Test RNA-seq included in training",
  single_qn(
    rna = rna_leak_control,
    microarray = empty_microarray,
    test_id = test_id
  )
)

expect_error(
  "LEAKAGE: npn_single",
  "Test RNA-seq included in training",
  npn_single(
    rna = rna_leak_control,
    microarray = empty_microarray,
    test_id = test_id
  )
)

expect_error(
  "LEAKAGE: leave_single",
  "Test RNA-seq included in training",
  leave_single(
    rna = rna_leak_control,
    microarray = empty_microarray,
    test_id = test_id
  )
)

expect_error(
  "LEAKAGE: z_score_single",
  "Test RNA-seq included in training",
  z_score_single(
    rna = rna_leak_control,
    microarray = empty_microarray,
    test_id = test_id
  )
)


#-------------------------------------------------------------------------------
# 14.3 DOUBLE-DATASET FUNCTIONS: LEAKAGE DETECTION
#-------------------------------------------------------------------------------

expect_error(
  "LEAKAGE: conc_sets",
  "Test RNA-seq included in training",
  conc_sets(
    rna = rna_leak_control,
    microarray = microarray,
    test_id = test_id
  )
)

expect_error(
  "LEAKAGE: conc_sets",
  "Test microarray included in training",
  conc_sets(
    rna = rna,
    microarray = microarray_leak_control,
    test_id = test_id
  )
)


expect_error(
  "LEAKAGE: double_qn",
  "Test RNA-seq included in training",
  double_qn(
    rna = rna_leak_control,
    microarray = microarray,
    test_id = test_id
  )
)

expect_error(
  "LEAKAGE: double_qn",
  "Test microarray included in training",
  double_qn(
    rna = rna,
    microarray = microarray_leak_control,
    test_id = test_id
  )
)


expect_error(
  "LEAKAGE: tdm_double",
  "Test RNA-seq included in training",
  tdm_double(
    rna = rna_leak_control,
    microarray = microarray,
    test_id = test_id
  )
)

expect_error(
  "LEAKAGE: tdm_double",
  "Test microarray included in training",
  tdm_double(
    rna = rna,
    microarray = microarray_leak_control,
    test_id = test_id
  )
)


expect_error(
  "LEAKAGE: npn_double",
  "Test RNA-seq included in training",
  npn_double(
    rna = rna_leak_control,
    microarray = microarray,
    test_id = test_id
  )
)

expect_error(
  "LEAKAGE: npn_double",
  "Test microarray included in training",
  npn_double(
    rna = rna,
    microarray = microarray_leak_control,
    test_id = test_id
  )
)


expect_error(
  "LEAKAGE: z_score_double",
  "Test RNA-seq included in training",
  z_score_double(
    rna = rna_leak_control,
    microarray = microarray,
    test_id = test_id
  )
)

expect_error(
  "LEAKAGE: z_score_double",
  "Test microarray included in training",
  z_score_double(
    rna = rna,
    microarray = microarray_leak_control,
    test_id = test_id
  )
)


#-------------------------------------------------------------------------------
# 14.4 POSITIVE CONTROLS: NO FALSE LEAKAGE DETECTION
#-------------------------------------------------------------------------------

# Every function should accept correctly separated training data.

expect_true(
  "LEAKAGE: single_qn",
  "Valid training dataset accepted",
  is.matrix(
    single_qn(
      rna = empty_rna,
      microarray = microarray_train_control,
      test_id = test_id
    )
  )
)


expect_true(
  "LEAKAGE: npn_single",
  "Valid training dataset accepted",
  is.matrix(
    npn_single(
      rna = empty_rna,
      microarray = microarray_train_control,
      test_id = test_id
    )
  )
)


expect_true(
  "LEAKAGE: leave_single",
  "Valid training dataset accepted",
  is.data.frame(
    leave_single(
      rna = empty_rna,
      microarray = microarray_train_control,
      test_id = test_id
    )
  )
)


expect_true(
  "LEAKAGE: z_score_single",
  "Valid training dataset accepted",
  is.matrix(
    z_score_single(
      rna = empty_rna,
      microarray = microarray_train_control,
      test_id = test_id
    )
  )
)


expect_true(
  "LEAKAGE: conc_sets",
  "Valid training datasets accepted",
  is.data.frame(
    conc_sets(
      rna = rna_train_control,
      microarray = microarray_train_control,
      test_id = test_id
    )
  )
)


expect_true(
  "LEAKAGE: double_qn",
  "Valid training datasets accepted",
  is.data.frame(
    double_qn(
      rna = rna_train_control,
      microarray = microarray_train_control,
      test_id = test_id
    )
  )
)


expect_true(
  "LEAKAGE: tdm_double",
  "Valid training datasets accepted",
  is.data.frame(
    tdm_double(
      rna = rna_train_control,
      microarray = microarray_train_control,
      test_id = test_id
    )
  )
)


expect_true(
  "LEAKAGE: npn_double",
  "Valid training datasets accepted",
  is.data.frame(
    npn_double(
      rna = rna_train_control,
      microarray = microarray_train_control,
      test_id = test_id
    )
  )
)


expect_true(
  "LEAKAGE: z_score_double",
  "Valid training datasets accepted",
  is.data.frame(
    z_score_double(
      rna = rna_train_control,
      microarray = microarray_train_control,
      test_id = test_id
    )
  )
)


#-------------------------------------------------------------------------------
# 14.5 REFERENCE LEAKAGE: QN
#-------------------------------------------------------------------------------

# Modify the test microarray values substantially.
# Training microarray reference remains identical.

microarray_test_modified <- microarray_test

microarray_test_modified[, -1] <-
  microarray_test_modified[, -1] * 100 + 500


qn_reference_original <- double_qn(
  rna = rna_test,
  microarray = microarray,
  test_id = test_id,
  test = microarray_test
)

qn_reference_modified <- double_qn(
  rna = rna_test,
  microarray = microarray,
  test_id = test_id,
  test = microarray_test_modified
)


expect_true(
  "REFERENCE LEAKAGE: QN",
  "Changing test microarray does not change normalized test RNA-seq",
  same_values(
    qn_reference_original[, rna_test_samples, drop = FALSE],
    qn_reference_modified[, rna_test_samples, drop = FALSE]
  )
)


#-------------------------------------------------------------------------------
# 14.6 REFERENCE LEAKAGE: TDM
#-------------------------------------------------------------------------------

tdm_reference_original <- tdm_double(
  rna = rna_test,
  microarray = microarray,
  test_id = test_id,
  test = microarray_test
)

tdm_reference_modified <- tdm_double(
  rna = rna_test,
  microarray = microarray,
  test_id = test_id,
  test = microarray_test_modified
)


expect_true(
  "REFERENCE LEAKAGE: TDM",
  "Changing test microarray does not change transformed test RNA-seq",
  same_values(
    tdm_reference_original[, rna_test_samples, drop = FALSE],
    tdm_reference_modified[, rna_test_samples, drop = FALSE]
  )
)




################################################################################
# 15. FINAL REPORT
################################################################################

cat("\n\n")
cat("============================================================\n")
cat("                NORMALIZATION TEST REPORT\n")
cat("============================================================\n\n")


print(
  test_results %>%
    group_by(function_name, status) %>%
    summarise(n = n(), .groups = "drop") %>%
    tidyr::pivot_wider(
      names_from = status,
      values_from = n,
      values_fill = 0
    )
)


cat("\n------------------------------------------------------------\n")

n_pass <- sum(test_results$status == "PASS")
n_fail <- sum(test_results$status == "FAIL")

cat("TOTAL TESTS: ", nrow(test_results), "\n", sep = "")
cat("PASSED:      ", n_pass, "\n", sep = "")
cat("FAILED:      ", n_fail, "\n", sep = "")


if (n_fail > 0) {

  cat("\nFAILED TESTS:\n")

  print(
    test_results %>%
      filter(status == "FAIL")
  )

} else {

  cat("\nALL TESTS PASSED!\n")

}


cat("\n============================================================\n")


# Save test results
write.csv(
  test_results,
  "./data/output_data/normalization_test_results.csv",
  row.names = FALSE
)

################################################################################
# END
################################################################################
