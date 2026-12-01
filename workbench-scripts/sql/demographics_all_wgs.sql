/* demographics_all_wgs.sql
   Date of birth and sex at birth for every short- or long-read WGS participant, with no
   self-reported race/ethnicity restriction, for the cohort build (the query in
   analysis/36_pull_demographics.py also returns the self-reported fields).
   ${WORKSPACE_CDR} is the Researcher Workbench CDR dataset (project.dataset); substitute it
   before running. */
SELECT
    p.person_id,
    p.date_of_birth,
    p.sex_at_birth
FROM
    `${WORKSPACE_CDR}.ds_person` p
WHERE
    p.person_id IN (
        SELECT person_id
        FROM `${WORKSPACE_CDR}.cb_search_person`
        WHERE has_whole_genome_variant = 1
        UNION DISTINCT
        SELECT person_id
        FROM `${WORKSPACE_CDR}.cb_search_person`
        WHERE has_lr_whole_genome_variant = 1
    )
