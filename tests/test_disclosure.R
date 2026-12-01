.disclosure_output <- function() {
  value <- make_coefficient_result()[c(1L, 1L), , drop = FALSE]
  value$outcome[2L] <- "NIHF"
  row.names(value) <- NULL
  value
}

.contract_metrics <- function(version = "synthetic-basic-v1", bounds = NULL,
                              state_limit = 100000L) {
  contract <- release_contract_template(version)
  if (is.null(bounds)) {
    if (version == "synthetic-basic-v1") {
      bounds <- setNames(rep(30L, nrow(contract$cells)), contract$cells$key)
      bounds[c("all_n", "reference_n")] <- c(100L, 70L)
    } else {
      bounds <- setNames(rep(0L, nrow(contract$cells)), contract$cells$key)
    }
  }
  cells <- contract$cells
  cells$lower <- as.integer(bounds[cells$key])
  cells$upper <- if (version == "synthetic-state-cap-v1") rep(500L, nrow(cells)) else
    if (version == "synthetic-basic-v1") as.integer(bounds[cells$key]) else rep(50L, nrow(cells))
  list(contract_version = version, contract_digest = contract$digest,
       cells = cells, equations = contract$equations, rows = contract$rows,
       supports = contract$supports, partitions = contract$partitions,
       overlaps = contract$overlaps, categories = contract$categories,
       state_limit = state_limit)
}

.contract_check <- function(metrics = .contract_metrics(), outputs = list(
                              coefficient = .disclosure_output())) {
  check_release_outputs(outputs, metrics)
}

.one_output <- function() {
  value <- .disclosure_output()[1L, , drop = FALSE]
  row.names(value) <- NULL
  value
}

test_disclosure <- function() {
  assert_identical(.sha256("abc"),
    "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad",
    "base R SHA-256 matches published vector")
  baseline <- .contract_check()
  assert_true(all(baseline$release_status == "PASS"),
              "complete registered graph passes")
  assert_identical(baseline$row_key,
    c("ACHF:Overall:carrier_any_cm", "NIHF:Overall:carrier_any_cm"),
    "row keys are derived from sanitized output")

  protected <- .contract_metrics()
  protected$cells$lower[protected$cells$key == "carrier_n"] <- 20L
  protected$cells$upper[protected$cells$key == "carrier_n"] <- 20L
  protected$cells$lower[protected$cells$key == "reference_n"] <- 80L
  protected$cells$upper[protected$cells$key == "reference_n"] <- 80L
  carrier_children <- protected$cells$parent == "carrier_n" & !is.na(protected$cells$parent)
  protected$cells$lower[carrier_children] <- 15L
  protected$cells$upper[carrier_children] <- 15L
  assert_true(all(.contract_check(protected)$release_status == "WITHHOLD"),
              "direct protected support withholds every connected row")
  protected_reference_event <- .contract_metrics()
  protected_reference_event$cells$lower[protected_reference_event$cells$key == "achf_reference_event"] <- 20L
  protected_reference_event$cells$upper[protected_reference_event$cells$key == "achf_reference_event"] <- 20L
  assert_error_code(.contract_check(protected_reference_event), "DISCLOSURE_UNSAFE_MANIFEST",
                    "protected reference-event support cannot obtain release manifest")

  mutations <- list(
    omitted_cell = function(x) { x$cells <- x$cells[x$cells$key != "reference_n", ]; x },
    omitted_equation = function(x) { x$equations <- x$equations[0, ]; x },
    empty_support = function(x) { x$supports <- x$supports[x$supports$key != "achf_exposed_event", ]; x },
    nonexistent_parent = function(x) { x$cells$parent[x$cells$key == "carrier_n"] <- "absent"; x },
    nonexistent_partition = function(x) { x$cells$partition[x$cells$key == "carrier_n"] <- "absent"; x },
    missing_role = function(x) { x$supports <- x$supports[!(x$supports$row_key == "ACHF:Overall:carrier_any_cm" & x$supports$role == "reference"), ]; x },
    extra_cell = function(x) { x$cells <- rbind(x$cells, transform(x$cells[1, ], key = "extra")); x },
    extra_equation = function(x) { x$equations <- rbind(x$equations, transform(x$equations[1, ], equation = "extra")); x },
    extra_overlap = function(x) { x$overlaps <- rbind(x$overlaps, data.frame(left = "all_n", right = "all_n", relation = "same")); x })
  for (name in names(mutations)) {
    assert_error_code(.contract_check(mutations[[name]](.contract_metrics())),
                      "DISCLOSURE_CONTRACT", paste(name, "cannot obtain PASS"))
  }

  wrong_version <- .contract_metrics()
  wrong_version$contract_version <- "unregistered-v1"
  assert_error_code(.contract_check(wrong_version), "DISCLOSURE_CONTRACT",
                    "unregistered contract version fails closed")
  wrong_digest <- .contract_metrics()
  wrong_digest$contract_digest <- paste(rep("0", 64L), collapse = "")
  assert_error_code(.contract_check(wrong_digest), "DISCLOSURE_CONTRACT",
                    "wrong contract digest fails closed")
  other <- .contract_metrics("synthetic-solver-valid-v1")
  other$contract_version <- "synthetic-basic-v1"
  other$contract_digest <- release_contract_template("synthetic-basic-v1")$digest
  assert_error_code(.contract_check(other), "DISCLOSURE_CONTRACT",
                    "values from another registered contract fail closed")

  row_mutations <- list(
    duplicate_numbers = function(x) { x$rows$row_number <- c(1L, 1L); x },
    omitted_number = function(x) { x$rows <- x$rows[-2L, ]; x },
    swapped_keys = function(x) { x$rows$row_key <- rev(x$rows$row_key); x },
    duplicate_keys = function(x) { x$rows$row_key[2L] <- x$rows$row_key[1L]; x })
  for (name in names(row_mutations)) {
    assert_error_code(.contract_check(row_mutations[[name]](.contract_metrics())),
                      "DISCLOSURE_CONTRACT", paste(name, "row map fails closed"))
  }
  changed <- .disclosure_output()
  changed$outcome[1L] <- "DCM"
  assert_error_code(.contract_check(outputs = list(coefficient = changed)),
                    "DISCLOSURE_CONTRACT", "changed sanitized output invalidates row map")

  contradictory <- .contract_metrics()
  contradictory$overlaps$relation[contradictory$overlaps$left == "carrier_n" &
    contradictory$overlaps$right == "reference_n"] <- "subset"
  assert_error_code(.contract_check(contradictory), "DISCLOSURE_CONTRACT",
                    "contradictory disjointness fails closed")
  duplicate_semantic <- .contract_metrics()
  duplicate_semantic$cells$filters[duplicate_semantic$cells$key == "reference_n"] <-
    duplicate_semantic$cells$filters[duplicate_semantic$cells$key == "carrier_n"]
  assert_error_code(.contract_check(duplicate_semantic), "DISCLOSURE_CONTRACT",
                    "duplicate semantic cells fail closed")
  impossible_subset <- .contract_metrics()
  impossible_subset$cells$lower[impossible_subset$cells$key == "carrier_n"] <- 50L
  impossible_subset$cells$upper[impossible_subset$cells$key == "carrier_n"] <- 50L
  impossible_subset$cells$lower[impossible_subset$cells$key == "reference_n"] <- 50L
  impossible_subset$cells$upper[impossible_subset$cells$key == "reference_n"] <- 50L
  impossible_subset$cells$lower[impossible_subset$cells$key == "achf_exposed_event"] <- 31L
  impossible_subset$cells$upper[impossible_subset$cells$key == "achf_exposed_event"] <- 31L
  impossible_subset$cells$lower[impossible_subset$cells$key == "achf_exposed_at_risk"] <- 30L
  impossible_subset$cells$upper[impossible_subset$cells$key == "achf_exposed_at_risk"] <- 30L
  assert_error_code(.contract_check(impossible_subset), "DISCLOSURE_INCONSISTENT",
                    "event subset cannot exceed at-risk parent")
  unknown <- .contract_metrics()
  unknown$overlaps$relation[1L] <- "unknown_fail_closed"
  assert_error_code(.contract_check(unknown), "DISCLOSURE_CONTRACT",
                    "unknown overlap relation fails closed")

  conflicting_rhs <- .contract_metrics()
  conflicting_rhs$equations$rhs[2L] <- conflicting_rhs$equations$rhs[2L] + 1L
  assert_error_code(.contract_check(conflicting_rhs), "DISCLOSURE_CONTRACT",
                    "conflicting repeated equation RHS fails closed")
  for (version in c("synthetic-solver-integral-inconsistent-v1",
                    "synthetic-solver-nonintegral-inconsistent-v1")) {
    assert_error_code(.contract_check(.contract_metrics(version),
      outputs = list(coefficient = .one_output())),
      "DISCLOSURE_INCONSISTENT", paste(version, "fails residual validation"))
  }
  valid_solver <- .contract_check(.contract_metrics("synthetic-solver-valid-v1"),
    outputs = list(coefficient = .one_output()))
  assert_identical(valid_solver$release_status, "WITHHOLD",
                   "exact integral solver solution is retained")

  wide <- .contract_metrics("synthetic-state-cap-v1", state_limit = .Machine$integer.max)
  assert_error_code(.contract_check(wide,
    outputs = list(coefficient = .one_output())),
    "DISCLOSURE_STATE_LIMIT", "caller cannot raise hard state cap")
  overflow <- wide
  overflow$cells$upper <- rep(.Machine$integer.max, nrow(overflow$cells))
  assert_error_code(.contract_check(overflow, outputs = list(coefficient = .one_output())),
                    "DISCLOSURE_STATE_LIMIT", "state multiplication overflow fails closed")

  fitted <- list(payload = structure(list(), class = "coxph"))
  assert_error_code(.contract_check(outputs = list(coefficient = fitted)),
                    "OUTPUT_OBJECT", "model object is rejected before graph review")
  canary <- .contract_metrics()
  canary$contract_version <- "CANARY_PRIVATE_METRIC"
  visible <- capture.output(message <- capture_error(.contract_check(canary)))
  assert_true(!any(grepl("CANARY_PRIVATE_METRIC", c(message, visible), fixed = TRUE)),
              "private graph canary is absent from conditions and channels")
}

.path_cells <- function(keys, lower = 0L, upper = 100L, parent = NA_character_,
                        partition = NA_character_) {
  data.frame(key = keys, lower = rep(as.integer(lower), length.out = length(keys)),
    upper = rep(as.integer(upper), length.out = length(keys)),
    parent = rep(parent, length.out = length(keys)),
    partition = rep(partition, length.out = length(keys)), stringsAsFactors = FALSE)
}

.path_partitions <- function() data.frame(partition = character(), parent = character(),
  child = character(), relation = character(), stringsAsFactors = FALSE)

.path_overlaps <- function(left = character(), right = character(), relation = character()) {
  data.frame(left = left, right = right, relation = relation, stringsAsFactors = FALSE)
}

test_disclosure_propagation <- function() {
  cells <- .path_cells(c("child", "parent"), parent = c("parent", NA_character_))
  unsafe <- rbind(.equation("fix_child", "child", 1L, 80L),
                  .equation("fix_parent", "parent", 1L, 50L))
  assert_error_code(.disclosure_solve(cells, unsafe, .path_overlaps(),
    .path_partitions(), 1000L), "DISCLOSURE_INCONSISTENT",
    "propagation rejects equation-derived child above parent")
  safe <- rbind(.equation("fix_child", "child", 1L, 40L),
                .equation("fix_parent", "parent", 1L, 50L))
  solved <- .disclosure_solve(cells, safe, .path_overlaps(), .path_partitions(), 1000L)
  assert_identical(unname(solved$lower[c("child", "parent")]), c(40L, 50L),
                   "propagation accepts semantic safe control")
}

test_disclosure_qr <- function() {
  cells <- .path_cells(c("child", "parent", "aux"),
    parent = c("parent", NA_character_, NA_character_))
  unsafe <- rbind(
    .equation("child_aux", c("child", "aux"), c(1L, 1L), 80L),
    .equation("parent_aux", c("parent", "aux"), c(1L, 1L), 50L),
    .equation("child_parent", c("child", "parent"), c(1L, 1L), 130L))
  assert_error_code(.disclosure_solve(cells, unsafe, .path_overlaps(),
    .path_partitions(), 1000L), "DISCLOSURE_INCONSISTENT",
    "QR rejects equation-derived child above parent")
  safe <- rbind(
    .equation("child_aux", c("child", "aux"), c(1L, 1L), 80L),
    .equation("parent_aux", c("parent", "aux"), c(1L, 1L), 90L),
    .equation("child_parent", c("child", "parent"), c(1L, 1L), 90L))
  solved <- .disclosure_solve(cells, safe, .path_overlaps(), .path_partitions(), 1000L)
  assert_identical(unname(solved$lower[c("child", "parent", "aux")]), c(40L, 50L, 40L),
                   "QR accepts semantic safe control")
}

test_disclosure_enumeration <- function() {
  cells <- .path_cells(c("child", "parent"), lower = 0L, upper = 5L,
    parent = c("parent", NA_character_))
  unsafe <- .equation("difference", c("child", "parent"), c(1L, -1L), 1L)
  assert_error_code(.disclosure_solve(cells, unsafe, .path_overlaps(),
    .path_partitions(), 1000L), "DISCLOSURE_INCONSISTENT",
    "enumeration rejects every child-above-parent candidate")
  safe <- .equation("difference", c("child", "parent"), c(1L, -1L), -1L)
  solved <- .disclosure_solve(cells, safe, .path_overlaps(), .path_partitions(), 1000L)
  assert_identical(unname(c(solved$lower, solved$upper)), c(0L, 1L, 4L, 5L),
                   "enumeration retains semantic safe candidates")
}

test_disclosure_final_bounds <- function() {
  cells <- .path_cells(c("parent", "left", "right"),
    lower = c(0L, 60L, 50L), upper = c(100L, 90L, 80L),
    parent = c(NA_character_, "parent", "parent"),
    partition = c(NA_character_, "parts", "parts"))
  partitions <- data.frame(partition = rep("parts", 2L), parent = rep("parent", 2L),
    child = c("left", "right"), relation = rep("disjoint", 2L), stringsAsFactors = FALSE)
  assert_error_code(.validate_semantic_state(setNames(cells$lower, cells$key),
    setNames(cells$upper, cells$key), cells, .path_overlaps(), partitions),
    "DISCLOSURE_INCONSISTENT", "final bounds reject impossible partition intersection")
  cells$lower <- c(100L, 40L, 50L)
  cells$upper <- c(100L, 50L, 60L)
  assert_identical(.validate_semantic_state(setNames(cells$lower, cells$key),
    setNames(cells$upper, cells$key), cells, .path_overlaps(), partitions), invisible(TRUE),
    "final bounds accept feasible partition intersection")
}

test_disclosure_partial_parent <- function() {
  cells <- .path_cells(c("child", "parent"), lower = c(0L, 50L), upper = c(100L, 50L),
    parent = c("parent", NA_character_))
  result <- .propagate_semantic_bounds(setNames(cells$lower, cells$key),
    setNames(cells$upper, cells$key), cells, .path_overlaps(), .path_partitions())
  assert_identical(unname(c(result$lower, result$upper)), c(0L, 50L, 50L, 50L),
                   "fixed parent tightens feasible child interval")
  cells$lower[1L] <- cells$upper[1L] <- 51L
  assert_error_code(.propagate_semantic_bounds(setNames(cells$lower, cells$key),
    setNames(cells$upper, cells$key), cells, .path_overlaps(), .path_partitions()),
    "DISCLOSURE_INCONSISTENT", "impossible child-parent interval fails closed")
}

test_disclosure_partial_subset <- function() {
  cells <- .path_cells(c("subset", "superset"), lower = c(0L, 50L), upper = c(100L, 50L))
  overlaps <- .path_overlaps("subset", "superset", "subset")
  result <- .propagate_semantic_bounds(setNames(cells$lower, cells$key),
    setNames(cells$upper, cells$key), cells, overlaps, .path_partitions())
  assert_identical(unname(c(result$lower, result$upper)), c(0L, 50L, 50L, 50L),
                   "fixed superset tightens feasible subset interval")
  cells$lower[1L] <- cells$upper[1L] <- 51L
  assert_error_code(.propagate_semantic_bounds(setNames(cells$lower, cells$key),
    setNames(cells$upper, cells$key), cells, overlaps, .path_partitions()),
    "DISCLOSURE_INCONSISTENT", "impossible subset interval fails closed")
}

test_disclosure_partial_same <- function() {
  cells <- .path_cells(c("left", "right"), lower = c(50L, 0L), upper = c(50L, 100L))
  overlaps <- .path_overlaps("left", "right", "same")
  result <- .propagate_semantic_bounds(setNames(cells$lower, cells$key),
    setNames(cells$upper, cells$key), cells, overlaps, .path_partitions())
  assert_identical(unname(c(result$lower, result$upper)), rep(50L, 4L),
                   "same relation assigns common feasible intersection")
  cells$lower <- cells$upper <- c(50L, 51L)
  assert_error_code(.propagate_semantic_bounds(setNames(cells$lower, cells$key),
    setNames(cells$upper, cells$key), cells, overlaps, .path_partitions()),
    "DISCLOSURE_INCONSISTENT", "disjoint same domains fail closed")
}

test_disclosure_partial_partition <- function() {
  cells <- .path_cells(c("parent", "left", "right"),
    lower = c(50L, 10L, 0L), upper = c(50L, 40L, 50L),
    parent = c(NA_character_, "parent", "parent"),
    partition = c(NA_character_, "parts", "parts"))
  partitions <- data.frame(partition = rep("parts", 2L), parent = rep("parent", 2L),
    child = c("left", "right"), relation = rep("disjoint", 2L), stringsAsFactors = FALSE)
  result <- .propagate_semantic_bounds(setNames(cells$lower, cells$key),
    setNames(cells$upper, cells$key), cells, .path_overlaps(), partitions)
  assert_identical(unname(c(result$lower, result$upper)), c(50L, 10L, 10L, 50L, 40L, 40L),
                   "fixed partition parent preserves feasible child domains")
  cells$lower <- c(50L, 30L, 30L)
  cells$upper <- c(50L, 40L, 40L)
  assert_error_code(.propagate_semantic_bounds(setNames(cells$lower, cells$key),
    setNames(cells$upper, cells$key), cells, .path_overlaps(), partitions),
    "DISCLOSURE_INCONSISTENT", "impossible partition domains fail closed")
}

test_disclosure_partial_chain <- function() {
  cells <- .path_cells(c("child", "parent", "superset"),
    lower = c(0L, 0L, 50L), upper = c(100L, 100L, 50L),
    parent = c("parent", NA_character_, NA_character_))
  overlaps <- .path_overlaps("parent", "superset", "subset")
  result <- .propagate_semantic_bounds(setNames(cells$lower, cells$key),
    setNames(cells$upper, cells$key), cells, overlaps, .path_partitions())
  assert_identical(unname(result$upper), c(50L, 50L, 50L),
                   "chained relations propagate to fixed point")
  cells$lower[1L] <- cells$upper[1L] <- 51L
  assert_error_code(.propagate_semantic_bounds(setNames(cells$lower, cells$key),
    setNames(cells$upper, cells$key), cells, overlaps, .path_partitions()),
    "DISCLOSURE_INCONSISTENT", "impossible chained relation fails closed")
}
