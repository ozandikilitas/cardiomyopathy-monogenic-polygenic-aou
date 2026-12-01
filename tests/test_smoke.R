.smoke_root <- normalizePath(".", mustWork = TRUE)

test_smoke <- function() {
  script <- file.path(.smoke_root, "scripts", "smoke_test.R")
  assert_true(file.exists(script), "smoke script exists")
  assert_true(dir.exists(file.path(.smoke_root, "expected-outputs")),
              "frozen expected output directory exists")
  expected <- sort(c(.task11_outputs, "EXPECTED_SHA256SUMS.txt", "README.md"))
  assert_identical(sort(list.files(file.path(.smoke_root, "expected-outputs"))), expected,
                   "expected output inventory is complete")
  stdout <- tempfile("smoke-out-")
  stderr <- tempfile("smoke-err-")
  on.exit(unlink(c(stdout, stderr)), add = TRUE)
  status <- system2("Rscript", c("--vanilla", script), stdout = stdout, stderr = stderr)
  text <- c(readLines(stdout, warn = FALSE), readLines(stderr, warn = FALSE))
  assert_identical(as.integer(status), 0L, "fresh-process smoke succeeds")
  assert_true(length(text) == 1L && grepl("^SMOKE_PASS runtime_seconds=[0-9]+[.]?[0-9]*$", text),
              "smoke prints one estimate-free PASS line")
  forbidden <- "subject_id|DEMO[0-9]|carrier_n|event_n|coxph|survfit|warning|error|/tmp/|[A-Za-z]:\\\\"
  assert_true(!any(grepl(forbidden, text, ignore.case = TRUE)),
              "smoke channels contain no private material")
}

test_release_contract <- function() {
  contract <- release_contract_template("cmp-model-release-v2")
  assert_true(nrow(contract$rows) > 0L && nrow(contract$cells) > 0L,
              "final trusted release contract is registered")
  assert_true(grepl("^[0-9a-f]{64}$", contract$digest), "final contract digest is pinned")
  assert_true(all(c("exposed", "reference", "event", "at_risk") %in% contract$supports$role),
              "comparative support roles are registered")
  assert_true(!any(contract$overlaps$left == "*" | contract$overlaps$right == "*"),
              "final contract contains no wildcard overlap")
  assert_true(any(grepl("ancestry", contract$equations$equation)) &&
                any(grepl("sensitivity", contract$equations$equation)) &&
                any(grepl("fixed_age", contract$equations$equation)) &&
                any(grepl("subtype|class", contract$equations$equation)),
              "cross-frame equations cover ancestry sensitivity fixed-age and exposure relations")
  groups <- unique(contract$rows$support_group)
  assert_true(all(vapply(groups, function(group) {
    cells <- contract$cells$key[startsWith(contract$cells$key, paste0(group, "_"))]
    expected <- if (length(cells) < 2L) 0L else choose(length(cells), 2L)
    sum(contract$overlaps$left %in% cells & contract$overlaps$right %in% cells) == expected
  }, logical(1))), "every within-frame support relation is attested")
}

test_fixed_age_support <- function() {
  make_frame <- function(risk) {
    data.frame(entry = c(rep(40, risk), rep(60, 50)),
      stop = c(rep(80, risk), rep(65, 50)), status = 0L)
  }
  for (age in c(50, 60, 70)) {
    twenty <- make_frame(20L)
    twenty_one <- make_frame(21L)
    assert_identical(.fixed_age_at_risk(twenty, age), 20L,
                     paste("age", age, "risk set of 20 is exact"))
    assert_identical(.fixed_age_at_risk(twenty_one, age), 21L,
                     paste("age", age, "risk set of 21 is exact"))
  }
}

test_cross_frame_constraints <- function() {
  contract <- release_contract_template("cmp-model-release-v2")
  assert_true(!any(contract$overlaps$relation == "overlap"),
              "unknown cross-frame overlap is absent")
  relation_classes <- c("ancestry", "outcome", "exposure", "sensitivity", "fixed_age")
  assert_true(all(vapply(relation_classes, function(x) any(grepl(x, contract$equations$equation)),
                         logical(1))), "all cross-frame relation classes are explicit")
  for (relation in relation_classes) {
    changed <- contract
    hit <- grep(relation, changed$equations$equation)[1L]
    changed$equations <- changed$equations[-hit, , drop = FALSE]
    assert_error_code(.validate_contract(changed), "DISCLOSURE_CONTRACT",
                      paste(relation, "constraint omission fails closed"))
  }
}

test_cross_frame_protected_complement <- function() {
  cells <- data.frame(key = c("overall", "european", "residual"),
    lower = c(100L, 90L, 0L), upper = c(100L, 90L, 100L),
    parent = c(NA_character_, "overall", "overall"), partition = NA_character_,
    stringsAsFactors = FALSE)
  equations <- .equation("ancestry_partition", c("overall", "european", "residual"),
                         c(1L, -1L, -1L), 0L)
  solved <- .disclosure_solve(cells, equations, .path_overlaps("european", "overall", "subset"),
                              .path_partitions(), 1000L)
  contract <- list(relations = data.frame(name = "ancestry_partition", type = "partition",
    parent = "overall", child = "european", auxiliary = "residual", stringsAsFactors = FALSE))
  assert_identical(unname(solved$lower["residual"]), 10L,
                   "overall 100 and European 90 derive residual 10")
  assert_true("residual" %in% .protected_release_cells(solved, contract, 20L),
              "derived ancestry complement is protected")

  fixed <- list(lower = c(age_at_risk = 20L), upper = c(age_at_risk = 20L))
  empty_relations <- data.frame(name = character(), type = character(), parent = character(),
    child = character(), auxiliary = character(), stringsAsFactors = FALSE)
  assert_true("age_at_risk" %in% .protected_release_cells(fixed, list(relations = empty_relations), 20L),
              "fixed-age risk set at 20 is protected")
  fixed$lower[] <- fixed$upper[] <- 21L
  assert_true(!length(.protected_release_cells(fixed, list(relations = empty_relations), 20L)),
              "fixed-age risk set at 21 clears the floor")
}

test_shared_reference_equality <- function() {
  contract <- release_contract_template("cmp-model-release-v2")
  reference_role <- function(prefix, role) {
    rows <- contract$relations[grepl(paste0("^", prefix), contract$relations$name) &
      grepl(paste0("_", role, "$"), contract$relations$name), , drop = FALSE]
    rows[order(rows$name), , drop = FALSE]
  }
  # A class model keeps the exact any-CM noncarrier reference, so both reference roles are
  # identity relations with no residual cell. A subtype model shares the noncarrier at-risk
  # population but counts an outcome-nested event set, so reference_at_risk is an identity and
  # reference_event contracts as a subset with a residual.
  class_at_risk <- reference_role("class_exposure_", "reference_at_risk")
  class_event <- reference_role("class_exposure_", "reference_event")
  subtype_at_risk <- reference_role("outcome_subtype_", "reference_at_risk")
  subtype_event <- reference_role("outcome_subtype_", "reference_event")
  assert_identical(c(nrow(class_at_risk), nrow(class_event)), c(24L, 24L),
                   "each class model declares both reference roles")
  assert_true(all(c(class_at_risk$type, class_event$type) == "same") &&
              all(is.na(c(class_at_risk$auxiliary, class_event$auxiliary))),
              "class reference roles are identity relations without residual cells")
  assert_identical(nrow(subtype_at_risk), 4L, "each subtype model declares reference_at_risk")
  assert_true(all(subtype_at_risk$type == "same") && all(is.na(subtype_at_risk$auxiliary)),
              "subtype reference_at_risk is an identity relation without a residual cell")
  assert_identical(nrow(subtype_event), 4L, "each subtype model declares reference_event")
  assert_true(all(subtype_event$type == "subset") && all(!is.na(subtype_event$auxiliary)),
              "subtype reference_event is an outcome-nested subset with a residual cell")

  identity_classes <- c("^class_exposure_.*_reference_at_risk$",
                        "^class_exposure_.*_reference_event$",
                        "^outcome_subtype_.*_reference_at_risk$")
  for (pattern in identity_classes) {
    changed <- contract
    hit <- grep(pattern, changed$relations$name)[1L]
    equation <- changed$relations$name[hit]
    changed$relations <- changed$relations[-hit, , drop = FALSE]
    changed$equations <- changed$equations[changed$equations$equation != equation, , drop = FALSE]
    assert_error_code(.validate_contract(changed), "DISCLOSURE_CONTRACT",
                      paste(sub("\\^", "", pattern), "identity omission fails closed"))
  }

  cells <- data.frame(key = c("parent", "child", "residual"),
    lower = c(100L, 70L, 30L), upper = c(100L, 70L, 30L),
    parent = NA_character_, partition = NA_character_, stringsAsFactors = FALSE)
  equations <- rbind(.equation("shared_reference", c("parent", "child"), c(1L, -1L), 0L),
    .equation("impossible_split", c("parent", "child", "residual"), c(1L, -1L, -1L), 0L))
  message <- capture_error(.disclosure_solve(cells, equations, .path_overlaps("child", "parent", "same"),
    .path_partitions(), 1000L))
  assert_identical(message, "DISCLOSURE_INCONSISTENT",
                   "impossible shared-reference residual split fails without values")
}

test_release_contract_adversarial <- function() {
  td <- tempfile("contract-input-")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)
  source(file.path(.smoke_root, "scripts", "generate_synthetic_data.R"), local = TRUE)
  input <- file.path(td, "input")
  generate_synthetic_cohort(104729L, 6000L, input)
  data <- readRDS(file.path(input, "synthetic_cohort.rds"))
  metadata <- readRDS(file.path(input, "synthetic_metadata.rds"))
  expected <- file.path(.smoke_root, "expected-outputs")
  output_names <- c("primary_carrier_cox", "primary_joint_cox", "percentile_contrasts",
    "continuous_interactions", "spline_interactions", "km_fixed_age",
    "aalen_johansen_fixed_age", "sensitivity_entry", "sensitivity_relatedness",
    "sensitivity_scn5a", "sensitivity_dcm_definition", "sensitivity_cardiometabolic",
    "sensitivity_pc", "sensitivity_code_threshold")
  outputs <- setNames(lapply(output_names, function(name) utils::read.csv(file.path(expected,
    paste0(name, ".csv")), check.names = FALSE, stringsAsFactors = FALSE, na.strings = "NA")),
    output_names)
  outputs$sensitivity_pc$n_pcs_used <- as.integer(outputs$sensitivity_pc$n_pcs_used)
  outputs$sensitivity_code_threshold$minimum_codes <-
    as.integer(outputs$sensitivity_code_threshold$minimum_codes)
  schemas <- c(primary_carrier_cox = "coefficient", primary_joint_cox = "coefficient",
    percentile_contrasts = "percentile_contrasts", continuous_interactions = "continuous_interaction",
    spline_interactions = "spline_interaction", km_fixed_age = "km",
    aalen_johansen_fixed_age = "aalen_johansen", sensitivity_entry = "entry_sensitivity",
    sensitivity_relatedness = "sensitivity", sensitivity_scn5a = "sensitivity",
    sensitivity_dcm_definition = "sensitivity",
    sensitivity_cardiometabolic = "cardiometabolic_sensitivity",
    sensitivity_pc = "pc_sensitivity", sensitivity_code_threshold = "code_threshold_sensitivity")
  for (name in names(outputs)) {
    types <- .output_schemas[[schemas[[name]]]]$types
    for (field in names(types)) {
      outputs[[name]][[field]] <- switch(unname(types[[field]]),
        double = as.double(outputs[[name]][[field]]),
        integer = as.integer(outputs[[name]][[field]]),
        character = as.character(outputs[[name]][[field]]))
    }
  }
  metrics <- build_release_metrics(data, metadata, model_spec, outputs)
  approved <- check_release_outputs(outputs, metrics, 20L)
  assert_true(all(approved$release_status == "PASS"), "registered final graph passes")

  mutations <- list(
    cell = function(x) { x$cells <- x$cells[-1L, ]; x },
    equation = function(x) { x$equations <- x$equations[-1L, ]; x },
    row = function(x) { x$rows <- x$rows[-1L, ]; x },
    support = function(x) { x$supports <- x$supports[-1L, ]; x },
    partition = function(x) { x$partitions <- x$partitions[-1L, ]; x },
    overlap = function(x) { x$overlaps <- x$overlaps[-nrow(x$overlaps), ]; x },
    category = function(x) { x$categories <- x$categories[-1L, ]; x },
    swapped_cells = function(x) { x$cells <- x$cells[c(2L, 1L, 3:nrow(x$cells)), ]; x }
  )
  for (name in names(mutations)) {
    message <- capture_error(check_release_outputs(outputs, mutations[[name]](metrics), 20L))
    assert_true(identical(message, "DISCLOSURE_CONTRACT") && !grepl(name, message, fixed = TRUE),
                paste(name, "component mutation fails without location"))
  }

  changed <- outputs
  changed$primary_carrier_cox$outcome[1L] <- "NIHF"
  assert_error_code(check_release_outputs(changed, metrics, 20L), "DISCLOSURE_CONTRACT",
                    "mapped output mutation invalidates contract")

  protected <- metrics
  event <- grep("_exposed_event$", protected$cells$key)[1L]
  protected$cells$lower[event] <- protected$cells$upper[event] <- 20L
  message <- capture_error(check_release_outputs(outputs, protected, 20L))
  assert_true(message %in% c("DISCLOSURE_UNSAFE_MANIFEST", "DISCLOSURE_INCONSISTENT") &&
                !grepl(protected$cells$key[event], message, fixed = TRUE),
              "protected support fails without revealing location or value")
}

test_smoke_guards <- function() {
  environment <- new.env(parent = .GlobalEnv)
  sys.source(file.path(.smoke_root, "scripts", "smoke_test.R"), envir = environment)
  expected <- file.path(.smoke_root, "expected-outputs")
  td <- tempfile("smoke-guards-")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)
  actual <- file.path(td, "actual")
  dir.create(actual)
  file.copy(file.path(expected, .task11_outputs), actual)

  drift <- utils::read.csv(file.path(actual, "primary_carrier_cox.csv"), check.names = FALSE)
  drift$hazard_ratio[1L] <- drift$hazard_ratio[1L] + 0.01
  utils::write.csv(drift, file.path(actual, "primary_carrier_cox.csv"), row.names = FALSE,
                   na = "NA", quote = TRUE)
  assert_error_code(environment$smoke_compare_outputs(actual, expected), "SMOKE_FAILED",
                    "expected value drift fails closed")
  file.copy(file.path(expected, "primary_carrier_cox.csv"), actual, overwrite = TRUE)

  changed <- utils::read.csv(file.path(actual, "primary_carrier_cox.csv"), check.names = FALSE)
  changed <- changed[rev(names(changed))]
  utils::write.csv(changed, file.path(actual, "primary_carrier_cox.csv"), row.names = FALSE,
                   na = "NA", quote = TRUE)
  assert_error_code(environment$smoke_compare_outputs(actual, expected), "SMOKE_FAILED",
                    "changed schema order fails closed")

  canary <- file.path(td, "canary.txt")
  writeLines("subject_id=CANARY_PARTICIPANT_1", canary)
  assert_error_code(environment$.scan_public_artifacts(canary), "SMOKE_FAILED",
                    "canary leakage scan fails closed")

  left <- file.path(td, "left.sha")
  right <- file.path(td, "right.sha")
  writeLines("same", left)
  writeLines("different", right)
  assert_error_code(environment$smoke_compare_checksum_files(left, right), "SMOKE_FAILED",
                    "nondeterministic checksum comparison fails closed")
  writeLines("same", right)
  assert_identical(environment$smoke_compare_checksum_files(left, right), invisible(TRUE),
                   "identical checksum files pass")
}

test_release_zip_policy <- function() {
  zip_path <- Sys.getenv("CMP_REVIEW_ZIP", unset = "")
  forbidden <- "(^|/)([.]git|__pycache__|controlled-data|source-tarballs|provenance[.]db)(/|$)|[.]tmp$"
  if (!nzchar(zip_path)) {
    listing <- list.files(.smoke_root, recursive = TRUE, all.files = TRUE, include.dirs = TRUE)
    # A git checkout carries its own top-level .git folder; nested ones are still rejected.
    listing <- listing[!grepl("^[.]git(/|$)", listing)]
    assert_true(!any(grepl(forbidden, listing, ignore.case = TRUE)),
                "release tree excludes private and temporary content")
    return(invisible(NULL))
  }
  assert_true(grepl("^/", zip_path) && file.exists(zip_path), "release ZIP exists")
  listing <- utils::unzip(zip_path, list = TRUE)$Name
  assert_true("public-analysis/SHA256SUMS.txt" %in% listing,
              "release ZIP contains root checksum manifest")
  assert_true(!any(grepl(forbidden, listing, ignore.case = TRUE)),
              "release ZIP excludes private and temporary content")
}
