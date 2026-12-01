# arrhythmia_code_groups.R
# Purpose: Arrhythmia code partition (tachyarrhythmia, bradyarrhythmia/conduction, other; ventricular,
#          supraventricular and cardiac-arrest subsets). Its code lists are reproduced in Table S2.
# Helper sourced from workbench-scripts/ in the All of Us Researcher Workbench by 06_arrhythmia_split.R,
# 16_supp_table_s2.R and 16b_supp_table_s2_dcm_i420.R.

TACHY <- c(
  "I47.0", "I47.2", "I47.20", "I47.21", "I47.29",
  "I49.0", "I49.01", "I49.02",
  "I48", "I48.0", "I48.1", "I48.11", "I48.19", "I48.2", "I48.20", "I48.21",
  "I48.3", "I48.4", "I48.9", "I48.91", "I48.92",
  "I45.6",
  "427.1", "427.31", "427.32", "427.41", "427.42", "426.7", "426.81",
  "93609", "93618", "93620", "93621", "93622", "93623", "93624",
  "93650", "93651", "93652", "93653", "93654", "93655", "93656", "93657",
  "93640", "93282", "93283", "93284", "93287", "93289", "93292"
)

BRADY <- c(
  "I44", "I44.0", "I44.1", "I44.2", "I44.30", "I44.39",
  "I44.4", "I44.5", "I44.60", "I44.69", "I44.7",
  "I45", "I45.0", "I45.10", "I45.19", "I45.2", "I45.3", "I45.4", "I45.5",
  "I45.89", "I45.9",
  "I49.5",
  "426", "426.0", "426.1", "426.10", "426.11", "426.12", "426.13",
  "426.2", "426.3", "426.4", "426.50", "426.51", "426.52", "426.53", "426.54",
  "426.6", "426.89", "426.9",
  "93279", "93280", "93281", "93286", "93288"
)

OTHER <- c(
  "I46.9", "427.5",
  "I45.81", "426.82",
  "I49", "I49.1", "I49.2", "I49.3", "I49.4",
  "I49.40", "I49.49", "I49.8", "I49.9",
  "93610", "93612", "93619",
  "93290", "93291", "93660", "93662"
)

OTHER_REASON <- c(
  "I46.9" = "cardiac arrest — an outcome, not a rhythm class",
  "427.5" = "cardiac arrest — an outcome, not a rhythm class",
  "I45.81" = "long QT — a repolarisation disorder, not a rhythm",
  "426.82" = "long QT — a repolarisation disorder, not a rhythm",
  "I49"    = "ectopy / unclassified arrhythmia — benign or non-specific",
  "I49.1"  = "ectopy / unclassified arrhythmia — benign or non-specific",
  "I49.2"  = "ectopy / unclassified arrhythmia — benign or non-specific",
  "I49.3"  = "ectopy / unclassified arrhythmia — benign or non-specific",
  "I49.4"  = "ectopy / unclassified arrhythmia — benign or non-specific",
  "I49.40" = "ectopy / unclassified arrhythmia — benign or non-specific",
  "I49.49" = "ectopy / unclassified arrhythmia — benign or non-specific",
  "I49.8"  = "ectopy / unclassified arrhythmia — benign or non-specific",
  "I49.9"  = "ectopy / unclassified arrhythmia — benign or non-specific",
  "93610"  = "diagnostic EP component — cannot be attributed to a rhythm class",
  "93612"  = "diagnostic EP component — cannot be attributed to a rhythm class",
  "93619"  = "diagnostic EP component — cannot be attributed to a rhythm class",
  "93290"  = "monitoring / tilt table / ICE — not a rhythm diagnosis",
  "93291"  = "monitoring / tilt table / ICE — not a rhythm diagnosis",
  "93660"  = "monitoring / tilt table / ICE — not a rhythm diagnosis",
  "93662"  = "monitoring / tilt table / ICE — not a rhythm diagnosis"
)

VENTRICULAR <- c(
  "I47.0", "I47.2", "I47.20", "I47.21", "I47.29",
  "I49.0", "I49.01", "I49.02",
  "427.1", "427.41", "427.42",
  "93652", "93654"
)

SUPRAVENTRICULAR <- c(
  "I48", "I48.0", "I48.1", "I48.11", "I48.19", "I48.2", "I48.20", "I48.21",
  "I48.3", "I48.4", "I48.9", "I48.91", "I48.92",
  "I45.6",
  "427.31", "427.32", "426.7", "426.81",
  "93650", "93651", "93653", "93656", "93657"
)

TACHY_UNATTRIBUTABLE <- setdiff(TACHY, c(VENTRICULAR, SUPRAVENTRICULAR))

CARDIAC_ARREST <- c("I46.9", "427.5")

stopifnot(
  !any(duplicated(c(TACHY, BRADY, OTHER))),
  setequal(names(OTHER_REASON), OTHER),
  all(VENTRICULAR %in% TACHY),
  all(SUPRAVENTRICULAR %in% TACHY),
  all(CARDIAC_ARREST %in% OTHER),
  !any(duplicated(c(VENTRICULAR, SUPRAVENTRICULAR))),
  !any(duplicated(CARDIAC_ARREST)),
  length(VENTRICULAR) + length(SUPRAVENTRICULAR) +
    length(TACHY_UNATTRIBUTABLE) == length(TACHY)
)
