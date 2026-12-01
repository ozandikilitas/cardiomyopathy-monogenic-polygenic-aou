.synthetic_stop <- function() stop("SYNTHETIC_INPUT", call. = FALSE)

generate_synthetic_cohort <- function(seed = 104729L, n = 6000L, output_dir) {
  valid <- identical(typeof(seed), "integer") && length(seed) == 1L && !is.na(seed) && seed > 0L &&
    identical(typeof(n), "integer") && length(n) == 1L && !is.na(n) && n >= 1000L &&
    is.character(output_dir) && length(output_dir) == 1L && !is.na(output_dir) && nzchar(output_dir) &&
    !dir.exists(output_dir) && !file.exists(output_dir)
  if (!valid) .synthetic_stop()

  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  i <- seq_len(n)
  ancestry <- sample(c("eur", "afr", "amr"), n, replace = TRUE, prob = c(0.4, 0.3, 0.3))
  sex <- factor(sample(c("reference", "comparison"), n, replace = TRUE),
                levels = c("reference", "comparison"), ordered = TRUE)
  first <- runif(n, 24, 44)
  enroll <- first + runif(n, 2, 7)
  last <- enroll + runif(n, 22, 32)
  cdr <- enroll + runif(n, 18, 27)
  death <- ifelse(runif(n) < 0.06, enroll + runif(n, 12, 28), NA_real_)
  followup <- pmax(last, ifelse(is.na(death), last, death))

  genes <- c("actc1", "bag3", "des", "dsc2", "dsg2", "dsp", "flnc", "lmna",
    "mybpc3", "myh7", "myl2", "myl3", "pkp2", "prkag2", "rbm20", "scn5a",
    "tmem43", "tnnc1", "tnni3", "tnnt2", "tpm1", "ttn")
  carrier <- as.integer(runif(n) < 0.36)
  class_genes <- list(ttn = "ttn",
    sarcomeric = c("myh7", "mybpc3", "tnnt2", "tnni3", "tpm1", "myl2", "myl3", "actc1", "tnnc1"),
    desmosomal = c("pkp2", "dsp", "dsc2", "dsg2"),
    other_dcm = c("lmna", "flnc", "bag3", "des", "scn5a", "prkag2", "tmem43"))
  assigned_class <- sample(names(class_genes), n, replace = TRUE)
  assigned_gene <- vapply(seq_len(n), function(row) sample(class_genes[[assigned_class[row]]], 1L),
                          character(1))
  gene_data <- setNames(lapply(genes, function(gene) as.integer(carrier == 1L & assigned_gene == gene)),
                        paste0("carrier_", genes))
  carrier_dcm <- as.integer(carrier == 1L & runif(n) < 0.62)
  carrier_hcm <- as.integer(carrier == 1L & carrier_dcm == 0L & runif(n) < 0.65)
  carrier_acm <- as.integer(carrier == 1L & carrier_dcm == 0L & carrier_hcm == 0L)

  pgs_hf <- rnorm(n) + ifelse(ancestry == "afr", 0.15, ifelse(ancestry == "amr", -0.1, 0))
  pgs_dcm <- 0.35 * pgs_hf + rnorm(n, sd = 0.94)
  pgs_hcm <- -0.2 * pgs_hf + rnorm(n, sd = 0.98)
  percentile <- function(x) (rank(x, ties.method = "first") - 0.5) / length(x) * 100
  event <- function(exposure, score, base) as.integer(runif(n) < plogis(base + 0.75 * exposure + 0.25 * score))
  outcome_nihf <- event(carrier, pgs_hf, -1.95)
  outcome_dcm <- event(carrier_dcm, pgs_dcm, -2.0)
  outcome_hcm <- event(carrier_hcm, pgs_hcm, -2.1)
  outcome_achf <- pmax(event(carrier, pgs_hf, -1.75), outcome_nihf)
  outcome_nicm <- pmax(event(carrier, pgs_hf, -1.85), outcome_dcm, outcome_hcm)
  outcome_arrhythmia <- event(carrier, pgs_hf, -1.65)
  event_age <- function(flag) ifelse(flag == 1L, enroll + runif(n, 2, 17), NA_real_)
  age_achf <- event_age(outcome_achf)
  age_nihf <- event_age(outcome_nihf)
  age_nicm <- event_age(outcome_nicm)
  age_dcm <- event_age(outcome_dcm)
  age_hcm <- event_age(outcome_hcm)
  age_achf[outcome_nihf == 1L] <- pmin(age_achf[outcome_nihf == 1L], age_nihf[outcome_nihf == 1L])
  age_nicm[outcome_dcm == 1L] <- pmin(age_nicm[outcome_dcm == 1L], age_dcm[outcome_dcm == 1L])
  age_nicm[outcome_hcm == 1L] <- pmin(age_nicm[outcome_hcm == 1L], age_hcm[outcome_hcm == 1L])
  age_arrhythmia <- event_age(outcome_arrhythmia)
  outcome_dcm_i420 <- as.integer(outcome_dcm == 1L & runif(n) < 0.72)
  age_dcm_i420 <- ifelse(outcome_dcm_i420 == 1L, age_dcm + runif(n, 0.05, 0.8), NA_real_)
  code_count <- function(flag) ifelse(flag == 1L, sample(1:4, n, replace = TRUE,
                                                        prob = c(0.12, 0.18, 0.3, 0.4)), 0L)

  data <- data.frame(
    subject_id = sprintf("DEMO%09d", sample.int(999999999L, n)), sex_at_birth = sex,
    genetic_ancestry = ancestry, first_ehr_age = first, enroll_age = enroll,
    last_ehr_age = last, followup_age = followup, death_age = death, cdr_cutoff_age = cdr,
    eligible_primary = 1L, eligible_any_ehr = 1L, relatedness_flag = as.integer(runif(n) < 0.08),
    post_2015_ehr = as.integer(runif(n) < 0.84), carrier_any_cm = carrier,
    carrier_dcm = carrier_dcm, carrier_hcm = carrier_hcm, carrier_acm = carrier_acm,
    scn5a_only = as.integer(gene_data$carrier_scn5a == 1L),
    outcome_achf = outcome_achf, age_achf = age_achf,
    outcome_nihf = outcome_nihf, age_nihf_or_hf = age_nihf,
    outcome_nicm = outcome_nicm, age_nicm = age_nicm,
    outcome_dcm = outcome_dcm, age_dcm = age_dcm,
    outcome_hcm = outcome_hcm, age_hcm = age_hcm,
    outcome_arrhythmia = outcome_arrhythmia, age_arrhythmia = age_arrhythmia,
    outcome_dcm_i420 = outcome_dcm_i420, age_dcm_i420 = age_dcm_i420,
    pgs_hf_z = pgs_hf, pgs_hf_percentile = percentile(pgs_hf),
    pgs_dcm_z = pgs_dcm, pgs_dcm_percentile = percentile(pgs_dcm),
    pgs_hcm_z = pgs_hcm, pgs_hcm_percentile = percentile(pgs_hcm),
    prev_htn = as.integer(runif(n) < 0.35), prev_dm = as.integer(runif(n) < 0.18),
    prev_hld = as.integer(runif(n) < 0.32), prev_cad = as.integer(runif(n) < 0.12),
    prev_valve = as.integer(runif(n) < 0.1),
    n_achf_codes = as.integer(code_count(outcome_achf)),
    n_nihf_hf_codes = as.integer(code_count(outcome_nihf)),
    n_nicm_codes = as.integer(code_count(outcome_nicm)),
    n_dcm_codes = as.integer(code_count(outcome_dcm)),
    n_hcm_codes = as.integer(code_count(outcome_hcm)),
    n_arrhythmia_codes = as.integer(code_count(outcome_arrhythmia)), stringsAsFactors = FALSE)
  for (name in names(gene_data)) data[[name]] <- gene_data[[name]]
  class_maps <- setNames(class_genes, paste0("class_", names(class_genes)))
  for (name in names(class_maps)) data[[name]] <- as.integer(rowSums(data[paste0("carrier_", class_maps[[name]])]) > 0)
  ancestry_shift <- c(eur = 0, afr = 0.8, amr = -0.7)[ancestry]
  for (pc in 1:16) data[[paste0("PC", pc)]] <- rnorm(n) + ancestry_shift / pc
  row.names(data) <- NULL

  metadata <- list(snapshot_label = "independent synthetic demonstration v1", qc_flags_excluded = TRUE,
    pgs_catalog_ids = c(HF = "PGS005097", DCM = "PGS004862", HCM = "PGS004910"),
    pgs_scale = "chosen synthetic z scores and empirical synthetic percentiles",
    outcome_dictionary_version = "synthetic-phenotype-v1", minimum_cell = 20L,
    sex_at_birth_levels = c("reference", "comparison"), followup_rule = "fu_age_v1",
    followup_source_field = "FU_age", followup_derivation = "max_last_ehr_death",
    followup_missing_value_rule = "source_defined_pending_equivalence",
    diagnosis_clinical_stream = "synthetic-coded-records-v1",
    followup_clinical_stream = "synthetic-coded-records-v1", diagnosis_followup_same_stream = TRUE,
    entry_source_field = "first_ehr_age", entry_derivation = "synthetic first record age",
    eligibility_source_field = "eligible_primary", eligibility_derivation = "synthetic eligible cohort",
    created_by = "generate_synthetic_data.R@synthetic-v1", synthetic = TRUE,
    generator = list(seed = seed, n = n, parameterization = "fixed-pedagogical-v1"))

  created <- suppressWarnings(dir.create(output_dir, recursive = FALSE))
  if (!created) .synthetic_stop()
  complete <- FALSE
  on.exit(if (!complete) unlink(output_dir, recursive = TRUE), add = TRUE)
  data_tmp <- file.path(output_dir, ".synthetic_cohort.rds.tmp")
  metadata_tmp <- file.path(output_dir, ".synthetic_metadata.rds.tmp")
  written <- tryCatch({
    saveRDS(data, data_tmp, version = 2, compress = "xz")
    saveRDS(metadata, metadata_tmp, version = 2, compress = "xz")
    TRUE
  }, error = function(e) FALSE)
  if (!written) .synthetic_stop()
  if (!file.rename(data_tmp, file.path(output_dir, "synthetic_cohort.rds")) ||
      !file.rename(metadata_tmp, file.path(output_dir, "synthetic_metadata.rds"))) .synthetic_stop()
  complete <- TRUE
  invisible(c("synthetic_cohort.rds", "synthetic_metadata.rds"))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  output <- if (length(args) >= 1L) args[[1L]] else "synthetic-data/generated"
  seed <- if (length(args) >= 2L) as.integer(args[[2L]]) else 104729L
  n <- if (length(args) >= 3L) as.integer(args[[3L]]) else 6000L
  generate_synthetic_cohort(seed, n, output)
}
