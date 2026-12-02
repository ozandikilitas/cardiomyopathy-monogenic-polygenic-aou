# Monogenic and Polygenic Contributions to Cardiomyopathy and Heart Failure Across Diverse Populations: Analysis Code (Release 1.3.0)

This repository contains the analysis code for the article "Monogenic and Polygenic Contributions
to Cardiomyopathy and Heart Failure Across Diverse Populations" (Nature Communications). The study
uses whole-genome sequencing and electronic health record (EHR) data from the All of Us Research
Program to examine how carrier status for pathogenic or likely pathogenic (P/LP) variants in
cardiomyopathy genes and polygenic scores (PGS) relate to cardiomyopathy and heart failure across
genetic ancestry groups.

The repository has two parts:

1. A tested public runner (`analysis/`, `R/`, `config/`, `tests/`, `scripts/`) for the reported
   cardiomyopathy and heart-failure statistical models. It runs on a documented model-ready input
   and ships with a synthetic demonstration cohort generator, frozen expected outputs and a
   reference container.
2. The All of Us Researcher Workbench scripts (`workbench-scripts/`) behind the reported tables and
   figures: the cohort build, the analyses, the figure scripts, and the Table 1, Supplementary
   Table and Source Data builders. These run only inside the All of Us Researcher Workbench and
   are provided so that every reported result can be traced to the code that produced it.

No participant-level data are included.

## Repository Layout

```text
cardiomyopathy-monogenic-polygenic-aou/
├── analysis/               Public entry point (run_models.R)
├── R/                      Model, survival-frame, input-contract and disclosure functions
├── config/                 Model specification (model_spec.R)
├── controlled-input/       Specification of the model-ready input and metadata sidecar
├── synthetic-data/         Instructions for generating the synthetic demonstration cohort
├── expected-outputs/       Frozen aggregate outputs from the synthetic run, with checksums
├── scripts/                Synthetic data generator, smoke test and container wrapper
├── tests/                  Unit tests, test runner and runner fixtures
├── workbench-scripts/       All of Us Researcher Workbench code behind the reported tables and figures
├── Dockerfile              Reference container
├── environment.txt         Reference runtime summary
├── source-packages.tsv     Pinned R source-package closure (71 packages)
├── source-install-order.sha256  Installation order and SHA-256 values for that closure
├── MANIFEST.md             Map from public files to manuscript and supplementary loci
├── CITATION.cff            Citation metadata
├── LICENSE                 MIT License
└── SHA256SUMS.txt          SHA-256 values for every file in this release
```

To verify a checkout or archive, run `shasum -a 256 -c SHA256SUMS.txt` from the repository root.

## Scope of the Public Runner

The public runner is an executable script repository, not an R package. It does not itself
perform phenotype construction, variant curation, polygenic score calculation, participant
extraction, plotting or manuscript assembly. The Workbench code for those steps (except expert
variant curation, which is described in the Methods) is in `workbench-scripts/` and runs only
inside authorized All of Us environments.

The runner accepts a documented model-ready participant table and a non-participant metadata
sidecar.

## Requirements

The reference environment is Linux/amd64 with R 4.4.2, survival 3.8-6, rms 8.1-1, and Hmisc
5.2-6. The exact 71-package source closure and SHA-256 values are in `source-packages.tsv` and
`source-install-order.sha256`. The Dockerfile uses a fixed R platform digest and Debian snapshot.
No GPU or other nonstandard hardware is required. An ordinary four-core computer with 4 GB of
available memory is sufficient for the synthetic demonstration.

The measured dependency-layer build took 17 minutes 15 seconds on the release workstation. A
code-only rebuild normally takes under 10 seconds when that layer is cached. The complete
synthetic smoke run typically takes about 2 minutes in the reference container.

The Workbench scripts have their own requirements, listed in `workbench-scripts/README.md`.

## Quick Start

### Container

Docker must be installed and the image must be built once. From this directory:

```sh
docker build --platform=linux/amd64 -t cmp-public-analysis:review .
bash scripts/run_smoke_container.sh cmp-public-analysis:review
```

`cmp-public-analysis:review` is the default image tag of the wrapper script; any tag works if it
is passed as the argument. The wrapper resolves the local tag to an immutable image digest, checks
R and package versions, runs the full unit suite, and runs the smoke workflow twice in fresh
network-disabled containers. Success ends with one `CONTAINER_SMOKE_PASS` line. No network is used
after the image build.

### Native R

Native execution requires R 4.4.2 and the exact package versions listed above. Install the source
archives in `source-install-order.sha256` order into a dedicated library, set `R_LIBS_SITE` to
that library, then run:

```sh
Rscript --vanilla tests/run_tests.R
Rscript --vanilla scripts/smoke_test.R
```

The container is the reference environment because compiler and BLAS differences can alter the
last digits of fitted statistics on other systems.

To generate the synthetic demonstration cohort on its own, see `synthetic-data/README.md`.

## Inputs

`controlled-input/README.md` defines every input field, factor level, metadata attestation, and
controlled adapter boundary. The public command is:

```sh
Rscript --vanilla analysis/run_models.R \
  --data /absolute/path/model_ready_cohort.rds \
  --metadata /absolute/path/model_metadata.rds \
  --output /absolute/path/new_output_directory
```

Paths must be absolute, inputs must satisfy the complete selected-analysis contract, and the
output directory must not exist. The same entry point is used for synthetic and authorized
model-ready inputs. Failures use stable codes, remove staging content, and leave no partial
destination. Each run creates a unique staging directory with an ownership marker and never
deletes a pre-existing staging-like sibling.

## Outputs

The runner writes the following aggregate files in fixed order and format:

`primary_carrier_cox.csv`, `primary_joint_cox.csv`, `percentile_contrasts.csv`,
`continuous_interactions.csv`, `spline_interactions.csv`, `km_fixed_age.csv`,
`aalen_johansen_fixed_age.csv`, `sensitivity_entry.csv`, `sensitivity_relatedness.csv`,
`sensitivity_scn5a.csv`, `sensitivity_dcm_definition.csv`,
`sensitivity_cardiometabolic.csv`, `sensitivity_pc.csv`,
`sensitivity_code_threshold.csv`, `release_manifest.csv`, and `OUTPUT_SHA256SUMS.txt`.

The interaction tables include the overall carrier and DCM/HCM subtype assessments plus 24
gene-class assessments: continuous and three-knot spline interactions for TTN, sarcomeric,
desmosomal, and other DCM classes across ACHF, NIHF, and NICM. The `exposure` field identifies the
fitted carrier class.

`expected-outputs/` contains the frozen results from seed 104729 and 6,000 synthetic records.
The demonstration compares file names, schemas, row order, labels, parsed values, and canonical
checksums. It also scans exposed channels and artifacts for identifiers, private metrics, fitted
objects, paths, and diagnostic leakage.

The disclosure contract explicitly constrains ancestry partitions, outcome/subtype and
class frames, primary/sensitivity relations, carrier/reference partitions, and fixed-age support.
Fixed-age checks use the estimator-consistent delayed-entry risk set at each requested age.

Synthetic data demonstrate that the released model definitions execute and produce the stated
aggregate schemas. They neither reproduce manuscript estimates nor validate the clinical results.
Reproducing those estimates requires authorized access to the controlled model-ready input.

`MANIFEST.md` maps each public file and model to the manuscript and Supplementary Tables.

## Note on the DCM Definition Sensitivity

`run_dcm_definition_sensitivity()` in `R/sensitivity_models.R` fits the same three arms, with
the same model (carrier status, per-SD DCM PGS and sex at birth in a delayed-entry Cox model), as
the DCM definition sensitivity in the Workbench script
`workbench-scripts/analysis/48_sensitivity_batch.R`, which produced the first three rows of
Supplementary Table S5e. The correspondence holds when the model-ready input
fields carry the following meanings:

| Public arm | Workbench arm (48_sensitivity_batch.R) | Input fields |
|---|---|---|
| `primary_full_window` | `1_broad_full_cohort` | `outcome_dcm`, `age_dcm` = broader definition (ICD-9-CM 425.4 or ICD-10-CM I42.0); all participants |
| `primary_post_2015` | `2_broad_icd10_window` | as above; participants with `post_2015_ehr == 1` |
| `i420_post_2015` | `3_i420_only_icd10_window` | `outcome_dcm_i420`, `age_dcm_i420` = ICD-10-CM I42.0 alone; participants with `post_2015_ehr == 1` |

`post_2015_ehr` is 1 when the participant's last EHR date is on or after 1 October 2015 (the
ICD-10-CM transition), and 0 otherwise. In the public arm names, "primary" denotes the broader
definition; the primary DCM definition in the article is ICD-10-CM I42.0 alone. The fourth
Table S5e arm (I42.0, with DCM entry at the later of 1 October 2015 and the first coded record) is
not in the public function; it comes from
`workbench-scripts/analysis/73_s5_sensitivities.R` (`build_surv(dcm_icd10_entry =
TRUE)` in `workbench-scripts/tools/surv_helpers.R`).

## Workbench Scripts

`workbench-scripts/` holds the All of Us Researcher Workbench code behind the reported tables
and figures: the cohort-build notebooks (`workbench-scripts/cohort-build/`), the analytic cohort
build, the analysis scripts, the figure scripts, and the Table 1, Supplementary Table and Source Data
builders. Its README maps each script to the reported table or figure and gives the
configuration and the run order. These scripts are not part of the tested public runner and are not exercised by the unit suite or the synthetic smoke
workflow.

## Data Access

All of Us participant-level data are not included in this repository and cannot be distributed
with it because they are subject to program access, privacy, and data-use restrictions. The
analyses used the All of Us Controlled Tier dataset (CDR v8) in the All of Us Researcher
Workbench. Eligible researchers can request access through the All of Us Researcher Workbench
access process described in the article's Data availability statement.

This repository contains no All of Us data, aggregate or participant-level. Its only data files
are the synthetic expected outputs in `expected-outputs/` and package metadata
(`source-packages.tsv`). The Workbench scripts suppress counts below 20 before any file is written;
see `workbench-scripts/README.md`.

## License

This code is released under the MIT License (see `LICENSE`). Source:
https://github.com/ozandikilitas/cardiomyopathy-monogenic-polygenic-aou

## Citation

If you use this code, please cite the article and this software release. `CITATION.cff` gives
the citation metadata. The version used in the article (release 1.3.0) is archived on Zenodo:
https://doi.org/10.5281/zenodo.24737338.

## Contact

Corresponding author: Naveen L. Pereira, Mayo Clinic. Questions about the code can be raised
through the issue tracker of this repository.
