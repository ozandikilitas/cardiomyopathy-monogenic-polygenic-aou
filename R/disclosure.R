.disclosure_stop <- function(code) stop(code, call. = FALSE)

.disclosure_hard_state_cap <- 100000L

.sha_add <- function(...) {
  sum(unlist(list(...))) %% 2^32
}

.sha_bit <- function(a, b, operation) {
  low <- operation(as.integer(a %% 65536), as.integer(b %% 65536))
  high <- operation(as.integer(floor(a / 65536)), as.integer(floor(b / 65536)))
  as.double(high) * 65536 + as.double(low)
}

.sha_xor <- function(a, b) .sha_bit(a, b, bitwXor)

.sha_rotr <- function(x, n) {
  (floor(x / 2^n) + (x %% 2^n) * 2^(32L - n)) %% 2^32
}

.sha_shr <- function(x, n) floor(x / 2^n)

.sha_hex <- function(x) paste0(sprintf("%04x", as.integer(floor(x / 65536))),
                                sprintf("%04x", as.integer(x %% 65536)))

.sha256 <- function(text) {
  bytes <- as.integer(charToRaw(enc2utf8(text)))
  bit_length <- length(bytes) * 8
  bytes <- c(bytes, 128L)
  while (length(bytes) %% 64L != 56L) bytes <- c(bytes, 0L)
  high <- floor(bit_length / 2^32)
  low <- bit_length %% 2^32
  bytes <- c(bytes, vapply(7:0, function(shift) {
    source <- if (shift >= 4L) high else low
    as.integer(floor(source / 256^(shift %% 4L)) %% 256)
  }, integer(1)))
  h <- as.double(c(1779033703, -1150833019, 1013904242, -1521486534,
                    1359893119, -1694144372, 528734635, 1541459225))
  k <- as.double(c(
    1116352408, 1899447441, -1245643825, -373957723, 961987163, 1508970993,
    -1841331548, -1424204075, -670586216, 310598401, 607225278, 1426881987,
    1925078388, -2132889090, -1680079193, -1046744716, -459576895, -272742522,
    264347078, 604807628, 770255983, 1249150122, 1555081692, 1996064986,
    -1740746414, -1473132947, -1341970488, -1084653625, -958395405, -710438585,
    113926993, 338241895, 666307205, 773529912, 1294757372, 1396182291,
    1695183700, 1986661051, -2117940946, -1838011259, -1564481375, -1474664885,
    -1035236496, -949202525, -778901479, -694614492, -200395387, 275423344,
    430227734, 506948616, 659060556, 883997877, 958139571, 1322822218,
    1537002063, 1747873779, 1955562222, 2024104815, -2067236844, -1933114872,
    -1866530822, -1538233109, -1090935817, -965641998))
  h[h < 0] <- h[h < 0] + 2^32
  k[k < 0] <- k[k < 0] + 2^32
  for (offset in seq(1L, length(bytes), by = 64L)) {
    block <- bytes[offset:(offset + 63L)]
    w <- numeric(64L)
    for (i in 1:16) {
      b <- block[(4L * i - 3L):(4L * i)]
      value <- sum(b * 256^(3:0))
      w[i] <- value
    }
    for (i in 17:64) {
      s0 <- .sha_xor(.sha_xor(.sha_rotr(w[i - 15L], 7L), .sha_rotr(w[i - 15L], 18L)),
                     .sha_shr(w[i - 15L], 3L))
      s1 <- .sha_xor(.sha_xor(.sha_rotr(w[i - 2L], 17L), .sha_rotr(w[i - 2L], 19L)),
                     .sha_shr(w[i - 2L], 10L))
      w[i] <- .sha_add(w[i - 16L], s0, w[i - 7L], s1)
    }
    a <- h[1L]; b <- h[2L]; c <- h[3L]; d <- h[4L]
    e <- h[5L]; f <- h[6L]; g <- h[7L]; hh <- h[8L]
    for (i in 1:64) {
      s1 <- .sha_xor(.sha_xor(.sha_rotr(e, 6L), .sha_rotr(e, 11L)), .sha_rotr(e, 25L))
      choice <- .sha_xor(.sha_bit(e, f, bitwAnd), .sha_bit(2^32 - 1 - e, g, bitwAnd))
      temp1 <- .sha_add(hh, s1, choice, k[i], w[i])
      s0 <- .sha_xor(.sha_xor(.sha_rotr(a, 2L), .sha_rotr(a, 13L)), .sha_rotr(a, 22L))
      majority <- .sha_xor(.sha_xor(.sha_bit(a, b, bitwAnd), .sha_bit(a, c, bitwAnd)),
                           .sha_bit(b, c, bitwAnd))
      temp2 <- .sha_add(s0, majority)
      hh <- g; g <- f; f <- e; e <- .sha_add(d, temp1)
      d <- c; c <- b; b <- a; a <- .sha_add(temp1, temp2)
    }
    h <- mapply(.sha_add, h, c(a, b, c, d, e, f, g, hh))
  }
  paste(vapply(h, .sha_hex, character(1)), collapse = "")
}

.contract_digest <- function(contract) {
  parts <- unlist(lapply(names(contract), function(name) {
    value <- contract[[name]]
    c(paste0("[", name, "]"), apply(value, 1L, function(row) paste(row, collapse = "|")))
  }), use.names = FALSE)
  .sha256(paste(parts, collapse = "\n"))
}

.parse_filter <- function(value) {
  parts <- strsplit(value, ";", fixed = TRUE)[[1L]]
  fields <- strsplit(parts, "=", fixed = TRUE)
  if (!length(parts) || any(lengths(fields) != 2L)) .disclosure_stop("DISCLOSURE_CONTRACT")
  keys <- vapply(fields, `[[`, character(1), 1L)
  values <- vapply(fields, `[[`, character(1), 2L)
  if (any(!grepl("^[a-z][a-z0-9_]*$", c(keys, values))) || anyDuplicated(keys) ||
      !identical(keys, sort(keys))) .disclosure_stop("DISCLOSURE_CONTRACT")
  setNames(values, keys)
}

.category_ancestors <- function(dimension, category, categories) {
  result <- category
  repeat {
    row <- categories[categories$dimension == dimension & categories$category == category, ]
    if (nrow(row) != 1L) .disclosure_stop("DISCLOSURE_CONTRACT")
    parent <- row$parent
    if (is.na(parent)) return(result)
    if (parent %in% result) .disclosure_stop("DISCLOSURE_CONTRACT")
    result <- c(result, parent)
    category <- parent
  }
}

.semantic_relation <- function(left, right, categories) {
  left_map <- .parse_filter(left)
  right_map <- .parse_filter(right)
  if (!identical(names(left_map), names(right_map))) .disclosure_stop("DISCLOSURE_CONTRACT")
  left_subset <- right_subset <- TRUE
  disjoint <- FALSE
  for (dimension in names(left_map)) {
    left_ancestors <- .category_ancestors(dimension, left_map[[dimension]], categories)
    right_ancestors <- .category_ancestors(dimension, right_map[[dimension]], categories)
    left_in_right <- right_map[[dimension]] %in% left_ancestors
    right_in_left <- left_map[[dimension]] %in% right_ancestors
    left_subset <- left_subset && left_in_right
    right_subset <- right_subset && right_in_left
    disjoint <- disjoint || (!left_in_right && !right_in_left)
  }
  if (disjoint) "disjoint" else if (left_subset && right_subset) "same" else if (left_subset) {
    "subset:left"
  } else if (right_subset) "subset:right" else "unknown_fail_closed"
}

.make_overlaps <- function(cells, categories) {
  if (nrow(cells) < 2L) return(data.frame(left = character(), right = character(),
    relation = character(), stringsAsFactors = FALSE))
  pairs <- t(utils::combn(seq_len(nrow(cells)), 2L))
  result <- data.frame(left = cells$key[pairs[, 1L]], right = cells$key[pairs[, 2L]],
    relation = vapply(seq_len(nrow(pairs)), function(i) {
      .semantic_relation(cells$filters[pairs[i, 1L]], cells$filters[pairs[i, 2L]], categories)
    }, character(1)), stringsAsFactors = FALSE)
  swap <- result$relation == "subset:right"
  result[swap, c("left", "right")] <- result[swap, c("right", "left")]
  result$relation[grepl("^subset:", result$relation)] <- "subset"
  result
}

.fixture_contract <- function(rows = 2L, solver = NULL) {
  output_rows <- data.frame(output_name = rep("coefficient", rows),
    row_key = c("ACHF:Overall:carrier_any_cm", "NIHF:Overall:carrier_any_cm")[seq_len(rows)],
    row_number = seq_len(rows), stringsAsFactors = FALSE)
  category_list <- list(
    carrier = c("all", "reference", "exposed"), outcome = c("all", "achf", "nihf"),
    state = c("all", "at_risk", "event"))
  categories <- do.call(rbind, lapply(names(category_list), function(dimension) {
    values <- category_list[[dimension]]
    parent <- ifelse(values == "all", NA_character_,
      ifelse(dimension == "state" & values == "event", "at_risk", "all"))
    data.frame(dimension = dimension, category = values, parent = parent,
               stringsAsFactors = FALSE)
  }))
  if (!is.null(solver)) {
    cells <- data.frame(key = c("a", "b"), measure = "event",
      dimensions = "carrier;outcome;state",
      filters = c("carrier=exposed;outcome=achf;state=event",
                  "carrier=reference;outcome=achf;state=event"),
      parent = NA_character_, partition = NA_character_, stringsAsFactors = FALSE)
    supports <- data.frame(output_name = "coefficient", row_key = output_rows$row_key[1L],
      role = c("exposed", "reference", "event", "at_risk"),
      key = c("a", "b", "a", "b"), stringsAsFactors = FALSE)
    partitions <- data.frame(partition = character(), parent = character(), child = character(),
                             relation = character(), stringsAsFactors = FALSE)
    equations <- solver
  } else {
    keys <- c("all_n", "carrier_n", "reference_n",
      "achf_exposed_event", "achf_reference_event", "achf_exposed_at_risk",
      "achf_reference_at_risk", "nihf_exposed_event", "nihf_reference_event",
      "nihf_exposed_at_risk", "nihf_reference_at_risk")
    filters <- c("carrier=all;outcome=all;state=at_risk",
      "carrier=exposed;outcome=all;state=at_risk", "carrier=reference;outcome=all;state=at_risk",
      "carrier=exposed;outcome=achf;state=event", "carrier=reference;outcome=achf;state=event",
      "carrier=exposed;outcome=achf;state=at_risk", "carrier=reference;outcome=achf;state=at_risk",
      "carrier=exposed;outcome=nihf;state=event", "carrier=reference;outcome=nihf;state=event",
      "carrier=exposed;outcome=nihf;state=at_risk", "carrier=reference;outcome=nihf;state=at_risk")
    parent <- c(NA, "all_n", "all_n", "carrier_n", "reference_n", "carrier_n",
      "reference_n", "carrier_n", "reference_n", "carrier_n", "reference_n")
    partition <- c(NA, "carrier_partition", "carrier_partition", rep(NA_character_, 8L))
    cells <- data.frame(key = keys, measure = c(rep("count", 3L), rep(c("event", "event",
      "at_risk", "at_risk"), 2L)), dimensions = "carrier;outcome;state", filters = filters,
      parent = parent, partition = partition, stringsAsFactors = FALSE)
    supports <- do.call(rbind, lapply(seq_len(rows), function(i) {
      prefix <- tolower(c("ACHF", "NIHF")[i])
      data.frame(output_name = "coefficient", row_key = output_rows$row_key[i],
        role = c("exposed", "reference", "event", "event", "at_risk", "at_risk"),
        key = c("carrier_n", "reference_n", paste0(prefix, "_exposed_event"),
                paste0(prefix, "_reference_event"), paste0(prefix, "_exposed_at_risk"),
                paste0(prefix, "_reference_at_risk")), stringsAsFactors = FALSE)
    }))
    partitions <- data.frame(partition = rep("carrier_partition", 2L),
      parent = rep("all_n", 2L), child = c("carrier_n", "reference_n"),
      relation = rep("disjoint", 2L), stringsAsFactors = FALSE)
    equations <- data.frame(equation = rep("carrier_partition", 3L),
      key = c("all_n", "carrier_n", "reference_n"), coefficient = c(1L, -1L, -1L),
      rhs = 0L, stringsAsFactors = FALSE)
  }
  overlaps <- .make_overlaps(cells, categories)
  list(rows = output_rows, cells = cells, equations = equations, supports = supports,
       partitions = partitions, overlaps = overlaps, categories = categories)
}

.release_identity_fields <- function(output_name) {
  switch(output_name,
    primary_carrier_cox = c("outcome", "stratum", "model", "term"),
    primary_joint_cox = c("outcome", "stratum", "model", "term"),
    percentile_contrasts = c("outcome", "stratum", "model", "contrast",
                             "reference_percentile", "contrast_percentile"),
    continuous_interactions = c("outcome", "stratum", "exposure", "model", "interaction_scale", "df"),
    spline_interactions = c("outcome", "stratum", "exposure", "model", "interaction_scale", "df"),
    km_fixed_age = c("outcome", "stratum", "estimator", "age"),
    aalen_johansen_fixed_age = c("outcome", "stratum", "estimator", "age"),
    sensitivity_entry = c("arm", "population", "outcome", "stratum", "estimator", "age"),
    sensitivity_relatedness = c("analysis", "arm", "outcome", "stratum", "model", "term"),
    sensitivity_scn5a = c("analysis", "arm", "outcome", "stratum", "model", "term"),
    sensitivity_dcm_definition = c("analysis", "arm", "outcome", "stratum", "model", "term"),
    sensitivity_cardiometabolic = c("analysis", "arm", "outcome", "stratum", "model", "term"),
    sensitivity_pc = c("analysis", "arm", "outcome", "stratum", "model", "term", "model_family"),
    sensitivity_code_threshold = c("analysis", "arm", "outcome", "stratum", "model", "term",
                                   "minimum_codes"),
    .disclosure_stop("DISCLOSURE_CONTRACT"))
}

.release_row_key <- function(output_name, output) {
  fields <- .release_identity_fields(output_name)
  if (!all(fields %in% names(output))) .disclosure_stop("DISCLOSURE_CONTRACT")
  tokens <- c("ACHF", "NIHF", "NICM", "DCM", "HCM", "Arrhythmia", "Overall", "European",
              "African", "Admixed American", "carrier_any_cm", "carrier_dcm", "carrier_hcm",
              "carrier_acm", "pgs_hf_z", "pgs_dcm_z")
  vapply(seq_len(nrow(output)), function(i) {
    values <- vapply(output[i, fields, drop = FALSE], function(x) {
      if (is.numeric(x)) format(x, digits = 17, scientific = FALSE, trim = TRUE) else as.character(x)
    }, character(1))
    hex <- substring(.sha256(paste(c(output_name, paste(fields, values, sep = "=")), collapse = "|")),
                     1L, 16L)
    paste(tokens[strtoi(strsplit(hex, "", fixed = TRUE)[[1L]], 16L) + 1L], collapse = ":")
  }, character(1))
}

.release_inventory <- function() {
  records <- list()
  add <- function(output, labels, groups, policy = "comparative") {
    if (nrow(labels) != length(groups)) .disclosure_stop("DISCLOSURE_CONTRACT")
    prior <- sum(vapply(records, function(x) sum(x$output_name == output), integer(1)))
    records[[length(records) + 1L]] <<- data.frame(output_name = output,
      row_key = .release_row_key(output, labels), row_number = prior + seq_len(nrow(labels)),
      support_group = groups, support_policy = policy, stringsAsFactors = FALSE)
  }
  outcomes <- c("ACHF", "NIHF", "NICM")
  pgs <- setNames(rep("pgs_hf_z", 3L), outcomes)
  basic <- data.frame(outcome = outcomes, stratum = "Overall", model = "carrier_cox",
                      term = "carrier_any_cm", stringsAsFactors = FALSE)
  add("primary_carrier_cox", basic, paste("primary_carrier", outcomes, sep = ":"))
  joint <- do.call(rbind, lapply(outcomes, function(outcome) data.frame(outcome = outcome,
    stratum = "Overall", model = "joint_continuous_pgs_cox",
    term = c("carrier_any_cm", pgs[[outcome]]), stringsAsFactors = FALSE)))
  add("primary_joint_cox", joint, rep(paste("primary_joint", outcomes, sep = ":"), each = 2L))

  strata <- c("Overall", "European", "African", "Admixed American")
  percentile <- do.call(rbind, lapply(outcomes, function(outcome) do.call(rbind,
    lapply(strata, function(stratum) data.frame(outcome = outcome, stratum = stratum,
      model = "additive_no_interaction", contrast = c("carrier_at_50", "pgs_95", "both_at_95"),
      reference_percentile = 50, contrast_percentile = 95, stringsAsFactors = FALSE)))))
  percentile_groups <- unlist(lapply(outcomes, function(outcome) rep(
    paste("percentile", outcome, strata, sep = ":"), each = 3L)), use.names = FALSE)
  add("percentile_contrasts", percentile, percentile_groups)

  interaction_outcomes <- c("ACHF", "NIHF", "NICM", "DCM", "HCM")
  continuous <- data.frame(outcome = interaction_outcomes, stratum = "Overall",
    exposure = c("carrier_any_cm", "carrier_any_cm", "carrier_any_cm", "carrier_dcm", "carrier_hcm"),
    model = "carrier_by_pgs_interaction", interaction_scale = "continuous_z", df = 1,
    stringsAsFactors = FALSE)
  add("continuous_interactions", continuous, paste("continuous", interaction_outcomes, sep = ":"))
  spline <- transform(continuous, interaction_scale = "three_knot_percentile_spline", df = 2)
  add("spline_interactions", spline, paste("spline", interaction_outcomes, sep = ":"))
  classes <- c("class_ttn", "class_sarcomeric", "class_desmosomal", "class_other_dcm")
  class_continuous <- do.call(rbind, lapply(outcomes, function(outcome) data.frame(
    outcome = outcome, stratum = "Overall", exposure = classes,
    model = "carrier_by_pgs_interaction", interaction_scale = "continuous_z", df = 1,
    stringsAsFactors = FALSE)))
  class_groups <- unlist(lapply(outcomes, function(outcome) paste("continuous_class", outcome,
    classes, sep = ":")), use.names = FALSE)
  add("continuous_interactions", class_continuous, class_groups)
  class_spline <- transform(class_continuous,
    interaction_scale = "three_knot_percentile_spline", df = 2)
  add("spline_interactions", class_spline, sub("^continuous", "spline", class_groups))

  fixed <- do.call(rbind, lapply(outcomes, function(outcome) data.frame(outcome = outcome,
    stratum = "Overall", estimator = "delayed_entry_km_complement", age = c(50, 60, 70),
    stringsAsFactors = FALSE)))
  fixed_groups <- unlist(lapply(outcomes, function(outcome) paste("fixed", outcome, c(50, 60, 70),
    sep = ":")), use.names = FALSE)
  add("km_fixed_age", fixed, fixed_groups, "fixed")
  aj <- transform(fixed, estimator = "aalen_johansen_death_competing")
  add("aalen_johansen_fixed_age", aj, fixed_groups, "fixed")

  entry_arms <- c("primary_first_ehr", "incident_enrollment", "primary_cdr_censored",
                  "all_ehr_enrollment", "all_ehr_cdr_censored")
  entry <- do.call(rbind, lapply(outcomes, function(outcome) do.call(rbind, lapply(entry_arms,
    function(arm) data.frame(arm = arm, population = "carrier_any_cm=1", outcome = outcome,
      stratum = "Overall", estimator = "delayed_entry_km_complement", age = c(50, 60, 70),
      stringsAsFactors = FALSE)))))
  entry_groups <- unlist(lapply(outcomes, function(outcome) unlist(lapply(entry_arms,
    function(arm) paste("entry", outcome, arm, c(50, 60, 70), sep = ":")), use.names = FALSE)),
    use.names = FALSE)
  add("sensitivity_entry", entry, entry_groups, "fixed")

  add_sensitivity <- function(output, analysis, arms, terms, group_prefix, outcomes_used = outcomes) {
    labels <- do.call(rbind, lapply(outcomes_used, function(outcome) do.call(rbind, lapply(arms,
      function(arm) data.frame(analysis = analysis, arm = arm, outcome = outcome, stratum = "Overall",
        model = if (length(terms(outcome)) == 1L) "carrier_cox" else "joint_continuous_pgs_cox",
        term = terms(outcome), stringsAsFactors = FALSE)))))
    groups <- unlist(lapply(outcomes_used, function(outcome) unlist(lapply(arms, function(arm)
      rep(paste(group_prefix, outcome, arm, sep = ":"), length(terms(outcome)))), use.names = FALSE)),
      use.names = FALSE)
    add(output, labels, groups)
  }
  carrier_term <- function(outcome) "carrier_any_cm"
  add_sensitivity("sensitivity_relatedness", "relatedness", c("primary", "relatedness_excluded"),
                  carrier_term, "relatedness")
  add_sensitivity("sensitivity_scn5a", "scn5a", c("primary", "scn5a_only_excluded"),
                  carrier_term, "scn5a")
  dcm_terms <- function(outcome) c("carrier_any_cm", "pgs_dcm_z")
  add_sensitivity("sensitivity_dcm_definition", "dcm_definition",
    c("primary_full_window", "primary_post_2015", "i420_post_2015"), dcm_terms, "dcm", "DCM")
  cardio_terms <- function(outcome) c("carrier_any_cm", "pgs_hf_z")
  add_sensitivity("sensitivity_cardiometabolic", "cardiometabolic",
    c("unadjusted", "cardiometabolic_adjusted"), cardio_terms, "cardio")

  pc_rows <- list(); pc_groups <- character()
  pc_families <- list(carrier_only = c("ACHF", "NIHF", "NICM", "Arrhythmia"),
                      joint = outcomes)
  for (family in names(pc_families)) for (outcome in pc_families[[family]]) for (stratum in strata) {
    terms_here <- if (family == "joint") c("carrier_any_cm", "pgs_hf_z") else "carrier_any_cm"
    for (arm in c("without_pcs", "with_pcs")) {
      pc_rows[[length(pc_rows) + 1L]] <- data.frame(analysis = "pc_adjustment", arm = arm,
        outcome = outcome, stratum = stratum,
        model = if (family == "joint") "joint_continuous_pgs_cox" else "carrier_cox",
        term = terms_here, model_family = family, stringsAsFactors = FALSE)
      pc_groups <- c(pc_groups, rep(paste("pc", family, outcome, stratum, arm, sep = ":"),
                                    length(terms_here)))
    }
  }
  add("sensitivity_pc", do.call(rbind, pc_rows), pc_groups)

  threshold_outcomes <- c("ACHF", "NIHF", "NICM", "DCM", "HCM")
  threshold <- do.call(rbind, lapply(threshold_outcomes, function(outcome) data.frame(
    analysis = "diagnostic_code_threshold",
    arm = c("minimum_1_code", "minimum_2_codes", "minimum_3_codes"), outcome = outcome,
    stratum = "Overall", model = "carrier_cox", term = "carrier_any_cm",
    minimum_codes = 1:3, stringsAsFactors = FALSE)))
  add("sensitivity_code_threshold", threshold, unlist(lapply(threshold_outcomes,
    function(outcome) paste("threshold", outcome, 1:3, sep = ":")), use.names = FALSE))
  do.call(rbind, records)
}

.release_contract <- function() {
  rows <- .release_inventory()
  group_ids <- setNames(sprintf("g%03d", seq_along(unique(rows$support_group))),
                        unique(rows$support_group))
  rows$support_group <- unname(group_ids[rows$support_group])
  cells <- supports <- partitions <- equations <- list()
  for (group in names(group_ids)) {
    id <- group_ids[[group]]
    policy <- unique(rows$support_policy[rows$support_group == id])
    roles <- if (policy == "fixed") c("at_risk", "event") else
      c("total", "exposed_at_risk", "reference_at_risk", "exposed_event", "reference_event")
    keys <- paste(id, roles, sep = "_")
    parent <- if (policy == "fixed") rep(NA_character_, 2L) else
      c(NA_character_, keys[1L], keys[1L], keys[2L], keys[3L])
    partition <- if (policy == "fixed") rep(NA_character_, 2L) else
      c(NA_character_, rep(paste0(id, "_exposure"), 2L), NA_character_, NA_character_)
    cells[[id]] <- data.frame(key = keys, measure = ifelse(grepl("event$", roles), "event", "at_risk"),
      dimensions = "group;role", filters = paste0("group=", id, ";role=", roles),
      parent = parent, partition = partition, stringsAsFactors = FALSE)
    group_rows <- rows[rows$support_group == id, ]
    if (policy == "fixed") {
      supports[[id]] <- do.call(rbind, lapply(seq_len(nrow(group_rows)), function(i) data.frame(
        output_name = group_rows$output_name[i], row_key = group_rows$row_key[i],
        role = c("at_risk", "event"), key = keys, stringsAsFactors = FALSE)))
    } else {
      supports[[id]] <- do.call(rbind, lapply(seq_len(nrow(group_rows)), function(i) data.frame(
        output_name = group_rows$output_name[i], row_key = group_rows$row_key[i],
        role = c("exposed", "reference", "event", "event", "at_risk", "at_risk"),
        key = keys[c(2L, 3L, 4L, 5L, 2L, 3L)], stringsAsFactors = FALSE)))
      partitions[[id]] <- data.frame(partition = rep(paste0(id, "_exposure"), 2L),
        parent = rep(keys[1L], 2L), child = keys[2:3], relation = "disjoint",
        stringsAsFactors = FALSE)
      equations[[id]] <- .equation(paste0(id, "_exposure"), keys[1:3], c(1L, -1L, -1L), 0L)
    }
  }
  cells <- do.call(rbind, cells); row.names(cells) <- NULL
  supports <- do.call(rbind, supports); row.names(supports) <- NULL
  partitions <- if (length(partitions)) do.call(rbind, partitions) else data.frame(
    partition = character(), parent = character(), child = character(), relation = character())
  row.names(partitions) <- NULL
  relation_rows <- list()
  overlap_rows <- list()
  auxiliary <- 0L
  cell_key <- function(group, role) paste0(unname(group_ids[[group]]), "_", role)
  add_overlap <- function(left, right, relation) {
    overlap_rows[[length(overlap_rows) + 1L]] <<- data.frame(
      left = left, right = right, relation = relation, stringsAsFactors = FALSE)
  }
  add_same <- function(name, left_group, right_group, roles) {
    for (role in roles) {
      left <- cell_key(left_group, role); right <- cell_key(right_group, role)
      equations[[length(equations) + 1L]] <<- .equation(paste0(name, "_", role),
        c(left, right), c(1L, -1L), 0L)
      add_overlap(left, right, "same")
      relation_rows[[length(relation_rows) + 1L]] <<- data.frame(name = paste0(name, "_", role), type = "same",
        parent = left, child = right, auxiliary = NA_character_, stringsAsFactors = FALSE)
    }
  }
  add_subset <- function(name, parent_group, child_group, roles) {
    for (role in roles) {
      auxiliary <<- auxiliary + 1L
      parent <- cell_key(parent_group, role); child <- cell_key(child_group, role)
      residual <- sprintf("x%04d_%s", auxiliary, role)
      cells <<- rbind(cells, data.frame(key = residual,
        measure = ifelse(grepl("event$", role), "event", "at_risk"),
        dimensions = "group;role", filters = paste0("group=x", sprintf("%04d", auxiliary),
          ";role=", role), parent = parent, partition = NA_character_, stringsAsFactors = FALSE))
      equations[[length(equations) + 1L]] <<- .equation(paste0(name, "_", role),
        c(parent, child, residual), c(1L, -1L, -1L), 0L)
      add_overlap(child, parent, "subset"); add_overlap(child, residual, "disjoint")
      relation_rows[[length(relation_rows) + 1L]] <<- data.frame(name = paste0(name, "_", role), type = "subset",
        parent = parent, child = child, auxiliary = residual, stringsAsFactors = FALSE)
    }
  }
  add_partition <- function(name, parent_group, child_groups, roles) {
    for (role in roles) {
      auxiliary <<- auxiliary + 1L
      parent <- cell_key(parent_group, role)
      children <- vapply(child_groups, function(group) cell_key(group, role), character(1))
      residual <- sprintf("x%04d_%s", auxiliary, role)
      cells <<- rbind(cells, data.frame(key = residual,
        measure = ifelse(grepl("event$", role), "event", "at_risk"),
        dimensions = "group;role", filters = paste0("group=x", sprintf("%04d", auxiliary),
          ";role=", role), parent = parent, partition = NA_character_, stringsAsFactors = FALSE))
      equations[[length(equations) + 1L]] <<- .equation(paste0(name, "_", role),
        c(parent, children, residual), c(1L, rep(-1L, length(children) + 1L)), 0L)
      for (child in children) add_overlap(child, parent, "subset")
      if (length(children) > 1L) for (pair in utils::combn(children, 2L, simplify = FALSE)) {
        add_overlap(pair[1L], pair[2L], "disjoint")
      }
      relation_rows[[length(relation_rows) + 1L]] <<- data.frame(name = paste0(name, "_", role),
        type = "partition", parent = parent, child = paste(children, collapse = ","),
        auxiliary = residual, stringsAsFactors = FALSE)
    }
  }
  add_intersection <- function(name, left_group, right_group, role) {
    left <- cell_key(left_group, role); right <- cell_key(right_group, role)
    auxiliary <<- auxiliary + 1L
    intersection <- sprintf("x%04d_%s", auxiliary, role)
    auxiliary <<- auxiliary + 1L
    left_only <- sprintf("x%04d_%s", auxiliary, role)
    auxiliary <<- auxiliary + 1L
    right_only <- sprintf("x%04d_%s", auxiliary, role)
    for (entry in c(intersection, left_only, right_only)) {
      cells <<- rbind(cells, data.frame(key = entry,
        measure = ifelse(grepl("event$", role), "event", "at_risk"),
        dimensions = "group;role", filters = paste0("group=", sub("_.*$", "", entry),
          ";role=", role), parent = NA_character_, partition = NA_character_,
        stringsAsFactors = FALSE))
    }
    equations[[length(equations) + 1L]] <<- .equation(paste0(name, "_left"),
      c(left, intersection, left_only), c(1L, -1L, -1L), 0L)
    equations[[length(equations) + 1L]] <<- .equation(paste0(name, "_right"),
      c(right, intersection, right_only), c(1L, -1L, -1L), 0L)
    add_overlap(intersection, left, "subset"); add_overlap(intersection, right, "subset")
    relation_rows[[length(relation_rows) + 1L]] <<- data.frame(name = name,
      type = "intersection", parent = paste(left, right, sep = ","), child = intersection,
      auxiliary = paste(left_only, right_only, sep = ","), stringsAsFactors = FALSE)
  }
  comparative_roles <- c("total", "exposed_at_risk", "reference_at_risk",
                         "exposed_event", "reference_event")
  for (outcome in c("ACHF", "NIHF", "NICM")) {
    add_partition(paste0("ancestry_percentile_", tolower(outcome)),
      paste("percentile", outcome, "Overall", sep = ":"),
      paste("percentile", outcome, c("European", "African", "Admixed American"), sep = ":"),
      comparative_roles)
    add_same(paste0("sensitivity_relatedness_primary_", tolower(outcome)),
      paste("primary_carrier", outcome, sep = ":"), paste("relatedness", outcome, "primary", sep = ":"),
      comparative_roles)
    add_subset(paste0("sensitivity_relatedness_excluded_", tolower(outcome)),
      paste("relatedness", outcome, "primary", sep = ":"),
      paste("relatedness", outcome, "relatedness_excluded", sep = ":"), comparative_roles)
    add_same(paste0("sensitivity_scn5a_primary_", tolower(outcome)),
      paste("primary_carrier", outcome, sep = ":"), paste("scn5a", outcome, "primary", sep = ":"),
      comparative_roles)
    add_subset(paste0("sensitivity_scn5a_excluded_", tolower(outcome)),
      paste("scn5a", outcome, "primary", sep = ":"),
      paste("scn5a", outcome, "scn5a_only_excluded", sep = ":"), comparative_roles)
    add_same(paste0("sensitivity_pc_carrier_primary_", tolower(outcome)),
      paste("primary_carrier", outcome, sep = ":"),
      paste("pc", "carrier_only", outcome, "Overall", "without_pcs", sep = ":"), comparative_roles)
    add_same(paste0("sensitivity_pc_joint_primary_", tolower(outcome)),
      paste("primary_joint", outcome, sep = ":"),
      paste("pc", "joint", outcome, "Overall", "without_pcs", sep = ":"), comparative_roles)
    add_same(paste0("sensitivity_cardiometabolic_same_frame_", tolower(outcome)),
      paste("cardio", outcome, "unadjusted", sep = ":"),
      paste("cardio", outcome, "cardiometabolic_adjusted", sep = ":"), comparative_roles)
    for (role in comparative_roles) {
      add_intersection(paste0("sensitivity_cardiometabolic_primary_", tolower(outcome), "_", role),
        paste("primary_joint", outcome, sep = ":"),
        paste("cardio", outcome, "unadjusted", sep = ":"), role)
    }
    for (family in c("carrier_only", "joint")) {
      for (arm in c("without_pcs", "with_pcs")) {
        add_partition(paste0("ancestry_pc_", family, "_", tolower(outcome), "_", arm),
          paste("pc", family, outcome, "Overall", arm, sep = ":"),
          paste("pc", family, outcome, c("European", "African", "Admixed American"), arm, sep = ":"),
          comparative_roles)
      }
      for (stratum in c("Overall", "European", "African", "Admixed American")) {
        add_subset(paste0("sensitivity_pc_complete_case_", family, "_", tolower(outcome), "_",
                          gsub(" ", "_", tolower(stratum))),
          paste("pc", family, outcome, stratum, "without_pcs", sep = ":"),
          paste("pc", family, outcome, stratum, "with_pcs", sep = ":"), comparative_roles)
      }
    }
    for (scale in c("continuous", "spline")) {
      parent <- paste(scale, outcome, sep = ":")
      for (class in c("class_ttn", "class_sarcomeric", "class_desmosomal", "class_other_dcm")) {
        child <- paste0(scale, "_class:", outcome, ":", class)
        add_subset(paste0("class_exposure_", scale, "_", tolower(outcome), "_", class),
          parent, child, c("total", "exposed_at_risk", "exposed_event"))
        add_same(paste0("class_exposure_", scale, "_", tolower(outcome), "_", class),
          parent, child, c("reference_at_risk", "reference_event"))
      }
    }
    fixed_groups <- paste("fixed", outcome, c(50, 60, 70), sep = ":")
    add_subset(paste0("fixed_age_event_", tolower(outcome), "_50_60"), fixed_groups[2L],
      fixed_groups[1L], "event")
    add_subset(paste0("fixed_age_event_", tolower(outcome), "_60_70"), fixed_groups[3L],
      fixed_groups[2L], "event")
    add_intersection(paste0("fixed_age_risk_", tolower(outcome), "_50_60"), fixed_groups[1L],
      fixed_groups[2L], "at_risk")
    add_intersection(paste0("fixed_age_risk_", tolower(outcome), "_60_70"), fixed_groups[2L],
      fixed_groups[3L], "at_risk")
    for (age in c(50, 60, 70)) {
      primary_entry <- paste("entry", outcome, "primary_first_ehr", age, sep = ":")
      for (arm in c("incident_enrollment", "primary_cdr_censored", "all_ehr_enrollment",
                    "all_ehr_cdr_censored")) {
        alternate <- paste("entry", outcome, arm, age, sep = ":")
        for (role in c("at_risk", "event")) add_intersection(
          paste0("sensitivity_entry_", tolower(outcome), "_", age, "_", arm, "_", role),
          primary_entry, alternate, role)
      }
    }
  }
  for (prefix in c("primary_carrier", "primary_joint")) {
    add_same(paste0("outcome_achf_nihf_frame_", prefix), paste(prefix, "ACHF", sep = ":"),
      paste(prefix, "NIHF", sep = ":"), c("total", "exposed_at_risk", "reference_at_risk"))
    add_subset(paste0("outcome_nihf_event_", prefix), paste(prefix, "ACHF", sep = ":"),
      paste(prefix, "NIHF", sep = ":"), c("exposed_event", "reference_event"))
  }
  for (outcome in c("ACHF", "NIHF", "NICM", "DCM", "HCM")) {
    groups <- paste("threshold", outcome, 1:3, sep = ":")
    add_same(paste0("sensitivity_threshold_frame_", tolower(outcome), "_1_2"), groups[1L], groups[2L],
      c("total", "exposed_at_risk", "reference_at_risk"))
    add_same(paste0("sensitivity_threshold_frame_", tolower(outcome), "_2_3"), groups[2L], groups[3L],
      c("total", "exposed_at_risk", "reference_at_risk"))
    add_subset(paste0("sensitivity_threshold_event_", tolower(outcome), "_1_2"), groups[1L], groups[2L],
      c("exposed_event", "reference_event"))
    add_subset(paste0("sensitivity_threshold_event_", tolower(outcome), "_2_3"), groups[2L], groups[3L],
      c("exposed_event", "reference_event"))
  }
  for (entry in list(
    c("outcome_subtype_dcm_nicm", "continuous:NICM", "continuous:DCM"),
    c("outcome_subtype_hcm_nicm", "continuous:NICM", "continuous:HCM"),
    c("outcome_subtype_spline_dcm_nicm", "spline:NICM", "spline:DCM"),
    c("outcome_subtype_spline_hcm_nicm", "spline:NICM", "spline:HCM"))) {
    # A subtype frame shares the any-CM noncarrier population with its NICM parent, so the
    # reference at-risk set is identical. The reference events are outcome-nested rather than
    # identical: a DCM or HCM event is an NICM event, so noncarrier reference events contract
    # as a subset, matching the outcome_achf_nihf and threshold treatment above.
    add_subset(entry[1L], entry[2L], entry[3L],
      c("total", "exposed_at_risk", "exposed_event", "reference_event"))
    add_same(entry[1L], entry[2L], entry[3L], "reference_at_risk")
  }
  add_subset("sensitivity_dcm_post2015", "dcm:DCM:primary_full_window",
    "dcm:DCM:primary_post_2015", comparative_roles)
  add_subset("sensitivity_dcm_i420", "dcm:DCM:primary_post_2015",
    "dcm:DCM:i420_post_2015", comparative_roles)
  equations <- do.call(rbind, equations); row.names(equations) <- NULL
  relations <- do.call(rbind, relation_rows); row.names(relations) <- NULL
  groups <- unique(sub("_(total|exposed_at_risk|reference_at_risk|exposed_event|reference_event|at_risk|event)$",
                       "", cells$key))
  categories <- rbind(
    data.frame(dimension = "group", category = c("all", groups),
      parent = c(NA_character_, rep("all", length(groups))), stringsAsFactors = FALSE),
    data.frame(dimension = "role",
      category = c("total", "exposed_at_risk", "reference_at_risk", "exposed_event",
                   "reference_event", "at_risk", "event"),
      parent = c(NA, "total", "total", "exposed_at_risk", "reference_at_risk", NA, "at_risk"),
      stringsAsFactors = FALSE))
  role_pattern <- "_(total|exposed_at_risk|reference_at_risk|exposed_event|reference_event|at_risk|event)$"
  cell_group <- sub(role_pattern, "", cells$key)
  within_rows <- lapply(unique(cell_group[cell_group %in% unname(group_ids)]), function(group) {
    selected <- which(cell_group == group)
    if (length(selected) < 2L) return(NULL)
    pair <- t(utils::combn(selected, 2L))
    data.frame(left = cells$key[pair[, 1L]], right = cells$key[pair[, 2L]],
      left_role = sub(paste0("^", group, "_"), "", cells$key[pair[, 1L]]),
      right_role = sub(paste0("^", group, "_"), "", cells$key[pair[, 2L]]),
      stringsAsFactors = FALSE)
  })
  overlaps <- do.call(rbind, within_rows)
  subset_pair <- (overlaps$right_role == "exposed_event" & overlaps$left_role %in% c("exposed_at_risk", "total")) |
    (overlaps$right_role == "reference_event" & overlaps$left_role %in% c("reference_at_risk", "total")) |
    (overlaps$right_role %in% c("exposed_at_risk", "reference_at_risk") & overlaps$left_role == "total") |
    FALSE
  disjoint_pair <- grepl("exposed", overlaps$left_role) & grepl("reference", overlaps$right_role)
  overlaps$relation <- "disjoint"
  swap_subset <- subset_pair
  overlaps[swap_subset, c("left", "right")] <- overlaps[swap_subset, c("right", "left")]
  overlaps$relation[subset_pair] <- "subset"
  overlaps$relation[disjoint_pair] <- "disjoint"
  overlaps <- overlaps[c("left", "right", "relation")]
  if (length(overlap_rows)) overlaps <- rbind(overlaps, do.call(rbind, overlap_rows))
  overlaps <- unique(overlaps)
  list(rows = rows, cells = cells, equations = equations, supports = supports,
       partitions = partitions, overlaps = overlaps, categories = categories, relations = relations)
}

.equation <- function(name, keys, coefficients, rhs) data.frame(
  equation = rep(name, length(keys)), key = keys, coefficient = as.integer(coefficients),
  rhs = as.integer(rhs), stringsAsFactors = FALSE)

.contract_registry <- local({
  contracts <- list(
    `cmp-model-release-v2` = .release_contract(),
    `synthetic-basic-v1` = .fixture_contract(),
    `synthetic-solver-valid-v1` = .fixture_contract(1L, rbind(
      .equation("sum", c("a", "b"), c(1L, 1L), 40L),
      .equation("difference", c("a", "b"), c(1L, -1L), 0L))),
    `synthetic-solver-integral-inconsistent-v1` = .fixture_contract(1L, rbind(
      .equation("sum_one", c("a", "b"), c(1L, 1L), 40L),
      .equation("sum_two", c("a", "b"), c(1L, 1L), 44L),
      .equation("difference", c("a", "b"), c(1L, -1L), 0L))),
    `synthetic-solver-nonintegral-inconsistent-v1` = .fixture_contract(1L, rbind(
      .equation("sum", c("a", "b"), c(1L, 1L), 41L),
      .equation("difference", c("a", "b"), c(1L, -1L), 0L))),
    `synthetic-state-cap-v1` = .fixture_contract(1L,
      data.frame(equation = character(), key = character(), coefficient = integer(),
                 rhs = integer(), stringsAsFactors = FALSE))
  )
  stored <- c(
    `cmp-model-release-v2` = "5949dbe0a47e253a48452ec53a645897584e3f4a66ed63f55acc9e8c0eb35cbf",
    `synthetic-basic-v1` = "ef5104fb89b6d2072aaba853f93b3bc6e631d5df1439fa03bfb05361485cf2c2",
    `synthetic-solver-valid-v1` = "99f4e8eba297f4477bd68ee4fd8b0e47dfca4827235e1117b31acf90734e4285",
    `synthetic-solver-integral-inconsistent-v1` = "39a900a124301aa99e57f539548d9c748b4d3cbe023f49093e35d6fdfbc59de1",
    `synthetic-solver-nonintegral-inconsistent-v1` = "36be494902a493805d89884f52a81a5a7dd4e328237d85f9512f5c066ca63704",
    `synthetic-state-cap-v1` = "4b55da1143e8958061a7770b0ed8cc1550ab0bb6c633f6f39d75c35416e930ca")
  function(version) {
    if (!is.character(version) || length(version) != 1L || is.na(version) ||
        !version %in% names(contracts)) .disclosure_stop("DISCLOSURE_CONTRACT")
    contract <- contracts[[version]]
    digest <- .contract_digest(contract)
    if (!identical(digest, unname(stored[[version]]))) .disclosure_stop("DISCLOSURE_CONTRACT")
    c(contract, list(digest = digest))
  }
})

release_contract_template <- function(version) .contract_registry(version)

.same_frame <- function(actual, expected) {
  is.data.frame(actual) && identical(names(actual), names(expected)) && identical(actual, expected)
}

.derive_row_keys <- function(output, schema) {
  if (schema %in% names(.output_schemas)) {
    switch(schema,
      coefficient = paste(output$outcome, output$stratum, output$term, sep = ":"),
      .disclosure_stop("DISCLOSURE_CONTRACT"))
  } else .release_row_key(schema, output)
}

.validate_contract <- function(contract) {
  cells <- contract$cells
  if (anyDuplicated(cells$key) || anyDuplicated(paste(cells$measure, cells$filters)) ||
      any(!is.na(cells$parent) & !cells$parent %in% cells$key) ||
      any(!is.na(cells$partition) & !cells$partition %in% contract$partitions$partition)) {
    .disclosure_stop("DISCLOSURE_CONTRACT")
  }
  dimensions <- strsplit(cells$dimensions, ";", fixed = TRUE)
  filters <- lapply(cells$filters, .parse_filter)
  if (any(vapply(seq_along(filters), function(i) !identical(names(filters[[i]]), dimensions[[i]]),
                 logical(1)))) .disclosure_stop("DISCLOSURE_CONTRACT")
  for (partition in unique(contract$partitions$partition)) {
    rows <- contract$partitions[contract$partitions$partition == partition, ]
    if (length(unique(rows$parent)) != 1L || anyDuplicated(rows$child) ||
        any(!rows$parent %in% cells$key) || any(!rows$child %in% cells$key) ||
        any(rows$relation != "disjoint")) .disclosure_stop("DISCLOSURE_CONTRACT")
    declared <- cells$key[!is.na(cells$partition) & cells$partition == partition]
    if (!setequal(declared, rows$child) ||
        any(cells$parent[match(rows$child, cells$key)] != rows$parent[1L])) {
      .disclosure_stop("DISCLOSURE_CONTRACT")
    }
    expected_keys <- c(rows$parent[1L], rows$child)
    equation <- contract$equations[contract$equations$equation == partition, ]
    expected_coefficients <- c(1L, rep(-1L, nrow(rows)))
    if (!identical(equation$key, expected_keys) ||
        !identical(equation$coefficient, expected_coefficients) ||
        length(unique(equation$rhs)) != 1L || equation$rhs[1L] != 0L) {
      .disclosure_stop("DISCLOSURE_CONTRACT")
    }
  }
  if (any(!contract$equations$key %in% cells$key) ||
      anyDuplicated(paste(contract$equations$equation, contract$equations$key)) ||
      any(vapply(split(contract$equations$rhs, contract$equations$equation),
        function(rhs) length(unique(rhs)) != 1L, logical(1)))) .disclosure_stop("DISCLOSURE_CONTRACT")
  if (any(!contract$supports$key %in% cells$key) ||
      any(!contract$supports$row_key %in% contract$rows$row_key) ||
      any(!contract$supports$role %in% c("exposed", "reference", "event", "at_risk")) ||
      anyDuplicated(paste(contract$supports$output_name, contract$supports$row_key,
                          contract$supports$role, contract$supports$key))) {
    .disclosure_stop("DISCLOSURE_CONTRACT")
  }
  required_roles <- function(key) {
    row <- contract$rows[contract$rows$row_key == key, , drop = FALSE]
    if ("support_policy" %in% names(row) && row$support_policy == "fixed") c("at_risk", "event") else
      c("at_risk", "event", "exposed", "reference")
  }
  if (any(vapply(contract$rows$row_key, function(key) !setequal(
    contract$supports$role[contract$supports$row_key == key], required_roles(key)), logical(1)))) {
    .disclosure_stop("DISCLOSURE_CONTRACT")
  }
  final_release <- "support_policy" %in% names(contract$rows)
  if (final_release) {
    if (!identical(names(contract$relations), c("name", "type", "parent", "child", "auxiliary")) ||
        anyDuplicated(contract$relations$name) || any(contract$overlaps$relation == "overlap") ||
        any(!contract$overlaps$relation %in% c("same", "subset", "disjoint"))) {
      .disclosure_stop("DISCLOSURE_CONTRACT")
    }
    for (name in contract$relations$name) {
      if (!any(startsWith(contract$equations$equation, name))) .disclosure_stop("DISCLOSURE_CONTRACT")
    }
    for (group in unique(contract$rows$support_group)) {
      group_cells <- cells$key[startsWith(cells$key, paste0(group, "_"))]
      observed <- contract$overlaps$left %in% group_cells & contract$overlaps$right %in% group_cells
      if (sum(observed) != choose(length(group_cells), 2L)) .disclosure_stop("DISCLOSURE_CONTRACT")
    }
  } else if (nrow(contract$overlaps) != choose(nrow(cells), 2L)) {
    .disclosure_stop("DISCLOSURE_CONTRACT")
  }
  if (anyDuplicated(paste(contract$overlaps$left, contract$overlaps$right))) {
    .disclosure_stop("DISCLOSURE_CONTRACT")
  }
  for (i in seq_len(nrow(contract$overlaps))) {
    if (final_release) {
      left <- contract$overlaps$left[i]; right <- contract$overlaps$right[i]
      together <- vapply(split(contract$equations$key, contract$equations$equation),
        function(keys) all(c(left, right) %in% keys), logical(1))
      same_group <- sub("_(total|exposed_at_risk|reference_at_risk|exposed_event|reference_event|at_risk|event)$",
        "", left) == sub("_(total|exposed_at_risk|reference_at_risk|exposed_event|reference_event|at_risk|event)$",
        "", right)
      if (!same_group && !any(together)) .disclosure_stop("DISCLOSURE_CONTRACT")
      next
    }
    raw_relation <- .semantic_relation(cells$filters[match(contract$overlaps$left[i], cells$key)],
      cells$filters[match(contract$overlaps$right[i], cells$key)], contract$categories)
    relation <- if (raw_relation == "subset:left") "subset" else raw_relation
    if (relation == "unknown_fail_closed" || relation != contract$overlaps$relation[i]) {
      .disclosure_stop("DISCLOSURE_OVERLAP")
    }
  }
  invisible(TRUE)
}

.release_support_frame <- function(data, spec, output_name, row) {
  s <- spec[spec$outcome == row$outcome, , drop = FALSE]
  if (nrow(s) != 1L) .disclosure_stop("DISCLOSURE_CONTRACT")
  ancestry <- c(Overall = NA_character_, European = "eur", African = "afr",
                `Admixed American` = "amr")
  d <- data
  if ("stratum" %in% names(row) && row$stratum != "Overall") {
    d <- d[d$genetic_ancestry == ancestry[[row$stratum]], , drop = FALSE]
  }
  if (output_name == "primary_carrier_cox") return(.prepare_cox_frame(d, s$outcome_field,
    s$age_field, "carrier_any_cm", analysis = "carrier_cox", outcome_label = s$outcome,
    stratum_label = "Overall"))
  if (output_name == "primary_joint_cox") return(.prepare_cox_frame(d, s$outcome_field,
    s$age_field, "carrier_any_cm", s$pgs_z_field, analysis = "joint_continuous_pgs_cox",
    outcome_label = s$outcome, stratum_label = "Overall"))
  if (output_name == "percentile_contrasts") return(.prepare_percentile_frame(d, s$outcome_field,
    s$age_field, s$pgs_percentile_field, "carrier_any_cm", NULL, "additive_no_interaction",
    s$outcome, row$stratum))
  if (output_name %in% c("continuous_interactions", "spline_interactions")) {
    exposure <- row$exposure
    any_carrier <- if (exposure == "carrier_any_cm") NULL else "carrier_any_cm"
    if (output_name == "continuous_interactions") return(.prepare_cox_frame(d, s$outcome_field,
      s$age_field, exposure, s$pgs_z_field, any_carrier, "carrier_by_pgs_interaction", s$outcome,
      "Overall"))
    return(.prepare_percentile_frame(d, s$outcome_field, s$age_field, s$pgs_percentile_field,
      exposure, any_carrier, "carrier_by_pgs_interaction", s$outcome, "Overall"))
  }
  if (output_name %in% c("km_fixed_age", "aalen_johansen_fixed_age")) return(.fixed_age_frame(d,
    s$outcome_field, s$age_field, "carrier_any_cm", 1L,
    output_name == "aalen_johansen_fixed_age"))
  if (output_name == "sensitivity_entry") {
    d <- d[d$carrier_any_cm == 1L, , drop = FALSE]
    eligibility <- if (row$arm %in% c("all_ehr_enrollment", "all_ehr_cdr_censored"))
      "all_ehr" else "primary"
    return(make_penetrance_frame(d, s$outcome_field, s$age_field, row$arm, eligibility))
  }
  if (output_name == "sensitivity_relatedness") {
    if (row$arm == "relatedness_excluded") d <- d[d$relatedness_flag == 0L, , drop = FALSE]
    return(.prepare_cox_frame(d, s$outcome_field, s$age_field, "carrier_any_cm",
      analysis = "relatedness", outcome_label = s$outcome, stratum_label = "Overall"))
  }
  if (output_name == "sensitivity_scn5a") {
    if (row$arm == "scn5a_only_excluded") d <- d[d$scn5a_only == 0L, , drop = FALSE]
    return(.prepare_cox_frame(d, s$outcome_field, s$age_field, "carrier_any_cm",
      analysis = "scn5a", outcome_label = s$outcome, stratum_label = "Overall"))
  }
  if (output_name == "sensitivity_dcm_definition") {
    if (row$arm != "primary_full_window") d <- d[d$post_2015_ehr == 1L, , drop = FALSE]
    outcome <- if (row$arm == "i420_post_2015") "outcome_dcm_i420" else "outcome_dcm"
    age <- if (row$arm == "i420_post_2015") "age_dcm_i420" else "age_dcm"
    return(.prepare_cox_frame(d, outcome, age, "carrier_any_cm", "pgs_dcm_z",
      analysis = "dcm_definition", outcome_label = "DCM", stratum_label = "Overall"))
  }
  if (output_name == "sensitivity_cardiometabolic") {
    d <- make_penetrance_frame(d, s$outcome_field, s$age_field, "incident_enrollment", "primary")
    covariates <- c("prev_htn", "prev_dm", "prev_hld", if (s$outcome != "NIHF") "prev_cad",
                    "prev_valve")
    required <- c("carrier_any_cm", s$pgs_z_field, "sex_at_birth", covariates)
    d <- d[complete.cases(d[required]), , drop = FALSE]
    d$exposure <- as.double(d$carrier_any_cm)
    return(d)
  }
  if (output_name == "sensitivity_pc") {
    d <- .prepare_pc_frame(d, s$outcome_field, s$age_field, s$outcome, row$model_family,
                           s$pgs_z_field, row$stratum)
    if (row$arm == "with_pcs") {
      pc_names <- paste0("PC", 1:16)
      sd_value <- vapply(pc_names, function(pc) stats::sd(d[[pc]], na.rm = TRUE), numeric(1))
      pcs <- pc_names[is.finite(sd_value) & sd_value > 1e-8]
      d <- d[complete.cases(d[pcs]), , drop = FALSE]
    }
    return(d)
  }
  if (output_name == "sensitivity_code_threshold") {
    d$.qualified_outcome <- !is.na(d[[s$outcome_field]]) & d[[s$outcome_field]] == 1L &
      !is.na(d[[s$code_count_field]]) & d[[s$code_count_field]] >= row$minimum_codes
    return(.prepare_cox_frame(d, ".qualified_outcome", s$age_field, "carrier_any_cm",
      analysis = "diagnostic_code_threshold", outcome_label = s$outcome, stratum_label = "Overall"))
  }
  .disclosure_stop("DISCLOSURE_CONTRACT")
}

.fixed_age_at_risk <- function(frame, age) {
  if (!is.data.frame(frame) || !all(c("entry", "stop") %in% names(frame)) ||
      !is.numeric(age) || length(age) != 1L || is.na(age) || !is.finite(age)) {
    .disclosure_stop("DISCLOSURE_CONTRACT")
  }
  as.integer(sum(frame$entry < age & frame$stop >= age))
}

build_release_metrics <- function(data, metadata, spec, outputs) {
  contract <- .contract_registry("cmp-model-release-v2")
  values <- setNames(integer(nrow(contract$cells)), contract$cells$key)
  members <- setNames(vector("list", nrow(contract$cells)), contract$cells$key)
  complete <- setNames(rep(FALSE, length(unique(contract$rows$support_group))),
                       unique(contract$rows$support_group))
  for (output_name in names(outputs)) {
    expected <- contract$rows[contract$rows$output_name == output_name, , drop = FALSE]
    output <- outputs[[output_name]]
    for (i in seq_len(nrow(output))) {
      group <- expected$support_group[i]
      if (complete[[group]]) next
      row <- output[i, , drop = FALSE]
      frame <- .release_support_frame(data, spec, output_name, row)
      policy <- expected$support_policy[i]
      if (policy == "fixed") {
        event <- if ("status" %in% names(frame)) frame$status == 1L else frame$event == 1L
        age <- row$age
        at_risk <- frame$entry < age & frame$stop >= age
        event_by_age <- event & frame$stop <= age
        members[[paste0(group, "_at_risk")]] <- as.character(frame$subject_id[at_risk])
        members[[paste0(group, "_event")]] <- as.character(frame$subject_id[event_by_age])
        values[paste0(group, "_at_risk")] <- sum(at_risk)
        values[paste0(group, "_event")] <- sum(event_by_age)
      } else {
        event <- if ("status" %in% names(frame)) frame$status == 1L else frame$event == 1L
        exposure <- frame$exposure
        role_index <- list(total = rep(TRUE, nrow(frame)), exposed_at_risk = exposure == 1L,
          reference_at_risk = exposure == 0L, exposed_event = exposure == 1L & event,
          reference_event = exposure == 0L & event)
        for (role in names(role_index)) {
          key <- paste0(group, "_", role)
          members[[key]] <- as.character(frame$subject_id[role_index[[role]]])
          values[key] <- length(members[[key]])
        }
      }
      complete[[group]] <- TRUE
    }
  }
  for (i in seq_len(nrow(contract$relations))) {
    relation <- contract$relations[i, ]
    if (relation$type == "same") next
    if (relation$type == "subset") {
      members[[relation$auxiliary]] <- setdiff(members[[relation$parent]], members[[relation$child]])
      values[relation$auxiliary] <- length(members[[relation$auxiliary]])
    } else if (relation$type == "partition") {
      children <- strsplit(relation$child, ",", fixed = TRUE)[[1L]]
      members[[relation$auxiliary]] <- setdiff(members[[relation$parent]],
        unique(unlist(members[children], use.names = FALSE)))
      values[relation$auxiliary] <- length(members[[relation$auxiliary]])
    } else if (relation$type == "intersection") {
      parents <- strsplit(relation$parent, ",", fixed = TRUE)[[1L]]
      residuals <- strsplit(relation$auxiliary, ",", fixed = TRUE)[[1L]]
      common <- intersect(members[[parents[1L]]], members[[parents[2L]]])
      members[[relation$child]] <- common
      members[[residuals[1L]]] <- setdiff(members[[parents[1L]]], common)
      members[[residuals[2L]]] <- setdiff(members[[parents[2L]]], common)
      values[c(relation$child, residuals)] <- lengths(members[c(relation$child, residuals)])
    }
  }
  if (!all(complete) || any(values < 0L)) .disclosure_stop("DISCLOSURE_CONTRACT")
  cells <- contract$cells
  cells$lower <- as.integer(values[cells$key])
  cells$upper <- cells$lower
  list(contract_version = "cmp-model-release-v2", contract_digest = contract$digest,
       cells = cells, equations = contract$equations, rows = contract$rows,
       supports = contract$supports, partitions = contract$partitions,
       overlaps = contract$overlaps, categories = contract$categories,
       relations = contract$relations, state_limit = 100000L)
}

.protected_release_cells <- function(solved, contract, minimum_cell) {
  relations <- contract$relations
  if (is.null(relations)) {
    intersection_auxiliary <- character()
  } else {
    selected <- relations$type == "intersection"
    intersection_auxiliary <- unique(c(relations$child[selected],
      unlist(strsplit(relations$auxiliary[selected], ",", fixed = TRUE), use.names = FALSE)))
  }
  structural <- (startsWith(names(solved$lower), "x") & solved$lower == 0L & solved$upper == 0L) |
    names(solved$lower) %in% intersection_auxiliary
  names(solved$lower)[solved$lower <= minimum_cell & !structural]
}

.validate_semantic_candidate <- function(value, cells, overlaps, partitions) {
  if (!identical(names(value), cells$key) || any(!is.finite(value)) || any(value < 0L)) {
    .disclosure_stop("DISCLOSURE_INCONSISTENT")
  }
  for (i in which(!is.na(cells$parent))) {
    if (value[i] > value[match(cells$parent[i], cells$key)]) {
      .disclosure_stop("DISCLOSURE_INCONSISTENT")
    }
  }
  for (i in seq_len(nrow(overlaps))) {
    left <- match(overlaps$left[i], cells$key)
    right <- match(overlaps$right[i], cells$key)
    if ((overlaps$relation[i] == "subset" && value[left] > value[right]) ||
        (overlaps$relation[i] == "same" && value[left] != value[right])) {
      .disclosure_stop("DISCLOSURE_INCONSISTENT")
    }
  }
  for (partition in unique(partitions$partition)) {
    rows <- partitions[partitions$partition == partition, ]
    parent <- match(rows$parent[1L], cells$key)
    children <- match(rows$child, cells$key)
    if (sum(value[children]) != value[parent]) .disclosure_stop("DISCLOSURE_INCONSISTENT")
  }
  invisible(TRUE)
}

.propagate_semantic_bounds <- function(lower, upper, cells, overlaps, partitions) {
  if (!identical(names(lower), cells$key) || !identical(names(upper), cells$key) ||
      any(!is.finite(c(lower, upper))) || any(lower < 0L | lower > upper)) {
    .disclosure_stop("DISCLOSURE_INCONSISTENT")
  }
  repeat {
    before <- c(lower, upper)
    for (i in which(!is.na(cells$parent))) {
      parent <- match(cells$parent[i], cells$key)
      upper[i] <- min(upper[i], upper[parent])
      lower[parent] <- max(lower[parent], lower[i])
    }
    for (i in seq_len(nrow(overlaps))) {
      left <- match(overlaps$left[i], cells$key)
      right <- match(overlaps$right[i], cells$key)
      if (overlaps$relation[i] == "subset") {
        upper[left] <- min(upper[left], upper[right])
        lower[right] <- max(lower[right], lower[left])
      } else if (overlaps$relation[i] == "same") {
        shared_lower <- max(lower[left], lower[right])
        shared_upper <- min(upper[left], upper[right])
        lower[c(left, right)] <- shared_lower
        upper[c(left, right)] <- shared_upper
      }
    }
    for (partition in unique(partitions$partition)) {
      rows <- partitions[partitions$partition == partition, ]
      parent <- match(rows$parent[1L], cells$key)
      children <- match(rows$child, cells$key)
      lower[parent] <- max(lower[parent], sum(lower[children]))
      upper[parent] <- min(upper[parent], sum(upper[children]))
      for (child in children) {
        others <- setdiff(children, child)
        lower[child] <- max(lower[child], lower[parent] - sum(upper[others]))
        upper[child] <- min(upper[child], upper[parent] - sum(lower[others]))
      }
    }
    if (any(lower < 0L | lower > upper)) .disclosure_stop("DISCLOSURE_INCONSISTENT")
    if (identical(c(lower, upper), before)) break
  }
  list(lower = lower, upper = upper)
}

.validate_semantic_state <- function(lower, upper, cells, overlaps, partitions) {
  propagated <- .propagate_semantic_bounds(lower, upper, cells, overlaps, partitions)
  if (!identical(propagated$lower, lower) || !identical(propagated$upper, upper)) {
    .disclosure_stop("DISCLOSURE_INCONSISTENT")
  }
  if (all(lower == upper)) .validate_semantic_candidate(lower, cells, overlaps, partitions)
  invisible(TRUE)
}

.disclosure_solve <- function(cells, equations, overlaps, partitions, requested_limit) {
  lower <- setNames(cells$lower, cells$key)
  upper <- setNames(cells$upper, cells$key)
  semantic <- .propagate_semantic_bounds(lower, upper, cells, overlaps, partitions)
  lower <- semantic$lower
  upper <- semantic$upper
  equation_names <- unique(equations$equation)
  coefficient <- matrix(0L, nrow = length(equation_names), ncol = nrow(cells),
    dimnames = list(equation_names, cells$key))
  rhs <- setNames(integer(length(equation_names)), equation_names)
  for (name in equation_names) {
    rows <- equations[equations$equation == name, ]
    if (length(unique(rows$rhs)) != 1L) .disclosure_stop("DISCLOSURE_CONTRACT")
    coefficient[name, rows$key] <- rows$coefficient
    rhs[name] <- rows$rhs[1L]
  }
  repeat {
    changed <- FALSE
    for (i in seq_len(nrow(coefficient))) {
      known <- lower == upper
      residual <- rhs[i] - sum(coefficient[i, known] * lower[known])
      unknown <- which(coefficient[i, ] != 0L & !known)
      if (!length(unknown) && residual != 0L) .disclosure_stop("DISCLOSURE_INCONSISTENT")
      if (length(unknown) == 1L) {
        value <- residual / coefficient[i, unknown]
        if (!is.finite(value) || value != floor(value) || value < lower[unknown] ||
            value > upper[unknown]) .disclosure_stop("DISCLOSURE_INCONSISTENT")
        lower[unknown] <- upper[unknown] <- as.integer(value)
        changed <- TRUE
      }
    }
    semantic <- .propagate_semantic_bounds(lower, upper, cells, overlaps, partitions)
    semantic_changed <- !identical(semantic$lower, lower) || !identical(semantic$upper, upper)
    lower <- semantic$lower
    upper <- semantic$upper
    changed <- changed || semantic_changed
    if (!changed) break
  }
  unknown <- which(lower != upper)
  if (length(unknown) && nrow(coefficient)) {
    known <- setdiff(seq_along(lower), unknown)
    reduced_rhs <- as.double(rhs - if (length(known))
      coefficient[, known, drop = FALSE] %*% lower[known] else 0)
    reduced <- coefficient[, unknown, drop = FALSE]
    if (qr(reduced)$rank == length(unknown)) {
      value <- tryCatch(qr.solve(reduced, reduced_rhs), error = function(e) NULL)
      rounded <- round(value)
      valid <- !is.null(value) && all(is.finite(value)) && all(abs(value - rounded) <= 1e-9) &&
        all(rounded >= lower[unknown] & rounded <= upper[unknown]) &&
        all(abs(as.double(reduced %*% rounded) - reduced_rhs) <= 1e-9)
      if (!valid) .disclosure_stop("DISCLOSURE_INCONSISTENT")
      candidate_lower <- candidate_upper <- lower
      candidate_lower[unknown] <- candidate_upper[unknown] <- as.integer(rounded)
      .validate_semantic_candidate(candidate_lower, cells, overlaps, partitions)
      lower <- candidate_lower
      upper <- candidate_upper
      unknown <- integer()
    }
  }
  if (!length(unknown)) {
    .validate_semantic_candidate(lower, cells, overlaps, partitions)
    return(list(lower = lower, upper = upper))
  }
  limit <- min(requested_limit, .disclosure_hard_state_cap)
  states <- 1L
  for (i in unknown) {
    width <- as.double(upper[i]) - lower[i] + 1
    if (!is.finite(width) || width > floor(limit / states)) {
      .disclosure_stop("DISCLOSURE_STATE_LIMIT")
    }
    states <- states * width
  }
  minimums <- rep(Inf, length(lower))
  maximums <- rep(-Inf, length(lower))
  found <- FALSE
  visit <- function(position, candidate) {
    if (position > length(unknown)) {
      semantic <- tryCatch({
        .validate_semantic_candidate(candidate, cells, overlaps, partitions)
        TRUE
      }, error = function(e) FALSE)
      if (semantic && (!nrow(coefficient) || all(as.double(coefficient %*% candidate) == rhs))) {
        minimums <<- pmin(minimums, candidate)
        maximums <<- pmax(maximums, candidate)
        found <<- TRUE
      }
      return(invisible(NULL))
    }
    index <- unknown[position]
    for (value in seq.int(lower[index], upper[index])) {
      candidate[index] <- value
      visit(position + 1L, candidate)
    }
  }
  visit(1L, lower)
  if (!found) .disclosure_stop("DISCLOSURE_INCONSISTENT")
  lower <- setNames(as.integer(minimums), names(lower))
  upper <- setNames(as.integer(maximums), names(upper))
  semantic <- .propagate_semantic_bounds(lower, upper, cells, overlaps, partitions)
  if (!identical(semantic$lower, lower) || !identical(semantic$upper, upper)) {
    .disclosure_stop("DISCLOSURE_INCONSISTENT")
  }
  list(lower = lower, upper = upper)
}

check_release_outputs <- function(outputs, release_metrics, minimum_cell = 20L) {
  if (!is.list(outputs) || is.null(names(outputs)) || anyDuplicated(names(outputs))) {
    .disclosure_stop("DISCLOSURE_CONTRACT")
  }
  release_schemas <- c(
    primary_carrier_cox = "coefficient", primary_joint_cox = "coefficient",
    percentile_contrasts = "percentile_contrasts",
    continuous_interactions = "continuous_interaction",
    spline_interactions = "spline_interaction", km_fixed_age = "km",
    aalen_johansen_fixed_age = "aalen_johansen", sensitivity_entry = "entry_sensitivity",
    sensitivity_relatedness = "sensitivity", sensitivity_scn5a = "sensitivity",
    sensitivity_dcm_definition = "sensitivity",
    sensitivity_cardiometabolic = "cardiometabolic_sensitivity",
    sensitivity_pc = "pc_sensitivity", sensitivity_code_threshold = "code_threshold_sensitivity")
  schemas <- if (identical(release_metrics$contract_version, "cmp-model-release-v2"))
    release_schemas[names(outputs)] else setNames(names(outputs), names(outputs))
  if (anyNA(schemas)) .disclosure_stop("DISCLOSURE_CONTRACT")
  sanitized <- lapply(names(outputs), function(name) sanitize_result(outputs[[name]], schemas[[name]]))
  names(sanitized) <- names(outputs)
  required_names <- if (identical(release_metrics$contract_version, "cmp-model-release-v2")) {
    c("contract_version", "contract_digest", "cells", "equations", "rows", "supports",
      "partitions", "overlaps", "categories", "relations", "state_limit")
  } else c("contract_version", "contract_digest", "cells", "equations", "rows",
    "supports", "partitions", "overlaps", "categories", "state_limit")
  if (!is.list(release_metrics) || !identical(names(release_metrics), required_names) ||
      !identical(typeof(release_metrics$state_limit), "integer") ||
      length(release_metrics$state_limit) != 1L || is.na(release_metrics$state_limit) ||
      release_metrics$state_limit < 1L || !identical(typeof(minimum_cell), "integer") ||
      length(minimum_cell) != 1L || is.na(minimum_cell) || minimum_cell < 1L) {
    .disclosure_stop("DISCLOSURE_CONTRACT")
  }
  contract <- .contract_registry(release_metrics$contract_version)
  if (!identical(release_metrics$contract_digest, contract$digest)) {
    .disclosure_stop("DISCLOSURE_CONTRACT")
  }
  .validate_contract(contract)
  identity <- release_metrics$cells[, names(contract$cells), drop = FALSE]
  if (!identical(names(outputs), unique(contract$rows$output_name)) ||
      !.same_frame(identity, contract$cells) ||
      !.same_frame(release_metrics$equations, contract$equations) ||
      !.same_frame(release_metrics$rows, contract$rows) ||
      !.same_frame(release_metrics$supports, contract$supports) ||
      !.same_frame(release_metrics$partitions, contract$partitions) ||
      !.same_frame(release_metrics$overlaps, contract$overlaps) ||
      !.same_frame(release_metrics$categories, contract$categories) ||
      ("relations" %in% names(contract) && !.same_frame(release_metrics$relations, contract$relations)) ||
      !identical(names(release_metrics$cells), c(names(contract$cells), "lower", "upper")) ||
      anyNA(release_metrics$cells[, c("lower", "upper")]) ||
      any(release_metrics$cells$lower < 0L | release_metrics$cells$upper < release_metrics$cells$lower)) {
    .disclosure_stop("DISCLOSURE_CONTRACT")
  }
  for (name in names(sanitized)) {
    expected <- contract$rows[contract$rows$output_name == name, ]
    actual_keys <- if (identical(release_metrics$contract_version, "cmp-model-release-v2")) {
      .release_row_key(name, sanitized[[name]])
    } else .derive_row_keys(sanitized[[name]], name)
    if (!identical(expected$row_number, seq_len(nrow(sanitized[[name]]))) ||
        anyDuplicated(expected$row_number) || anyDuplicated(expected$row_key) ||
        !identical(actual_keys, expected$row_key)) {
      .disclosure_stop("DISCLOSURE_CONTRACT")
    }
  }
  solved <- .disclosure_solve(release_metrics$cells, contract$equations, contract$overlaps,
                              contract$partitions, release_metrics$state_limit)
  protected <- .protected_release_cells(solved, contract, minimum_cell)
  equation_groups <- split(contract$equations$key, contract$equations$equation)
  connected <- function(keys) {
    found <- keys
    repeat {
      expanded <- unique(c(found, unlist(equation_groups[vapply(equation_groups,
        function(group) any(group %in% found), logical(1))], use.names = FALSE)))
      if (setequal(found, expanded)) return(found)
      found <- expanded
    }
  }
  protected <- connected(protected)
  affected <- unique(contract$supports$row_key[contract$supports$key %in% protected])
  status <- ifelse(contract$rows$row_key %in% affected, "WITHHOLD", "PASS")
  for (name in names(sanitized)) {
    selected <- contract$rows$output_name == name
    if (any(status[selected] == "PASS") && any(status[selected] == "WITHHOLD")) {
      .disclosure_stop("DISCLOSURE_UNSAFE_MANIFEST")
    }
  }
  result <- data.frame(output_name = contract$rows$output_name, row_key = contract$rows$row_key,
    release_status = status, reason_code = ifelse(status == "PASS", NA_character_,
                                                   "DERIVABLE_COMPLEMENT"),
    stringsAsFactors = FALSE)
  sanitize_result(result, "release_manifest")
}
