/* icd_any_wgs.sql
   -------------------------------------------------------------------------
   EHR and ICD-9-CM/ICD-10-CM coverage of the WGS participants. One row per WGS
   participant with three flags, so the script can intersect with the QC-clean
   genotype file and report counts only.

   has_ehr_data  : cb_search_person flag (any EHR record).
   has_icd       : >=1 condition_occurrence row whose SOURCE concept is in the
                   ICD9CM or ICD10CM vocabulary (any date, any age).
   has_icd_dated : same, with a non-null condition_start_date.

   Person-level; written nowhere, held in memory by
   analysis/64_icd_coverage.py, which reports aggregate counts only.
   ${WORKSPACE_CDR} is the Researcher Workbench CDR dataset (project.dataset); the script
   substitutes it before running.
   ------------------------------------------------------------------------- */
WITH wgs AS (
    SELECT person_id, MAX(has_ehr_data) AS has_ehr_data
    FROM `${WORKSPACE_CDR}.cb_search_person`
    WHERE has_whole_genome_variant = 1
    GROUP BY person_id
),
icd AS (
    SELECT co.person_id,
           1 AS has_icd,
           MAX(IF(co.condition_start_date IS NOT NULL, 1, 0)) AS has_icd_dated
    FROM `${WORKSPACE_CDR}.condition_occurrence` co
    JOIN `${WORKSPACE_CDR}.concept` c
      ON c.concept_id = co.condition_source_concept_id
    WHERE c.vocabulary_id IN ('ICD9CM', 'ICD10CM')
      AND co.person_id IN (SELECT person_id FROM wgs)
    GROUP BY co.person_id
)
SELECT w.person_id,
       w.has_ehr_data,
       IFNULL(i.has_icd, 0)       AS has_icd,
       IFNULL(i.has_icd_dated, 0) AS has_icd_dated
FROM wgs w
LEFT JOIN icd i USING (person_id)
