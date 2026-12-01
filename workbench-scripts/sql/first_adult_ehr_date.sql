/* first_adult_ehr_date.sql
   Per WGS participant, the date of the first coded condition or procedure record at age 18 or
   older and at age 20 or older. Read by analysis/50_pull_first_adult_ehr.py, which substitutes
   ${WORKSPACE_CDR} (the Researcher Workbench CDR dataset, project.dataset). The result is
   person-level and stays in the workspace. */
WITH eligible AS (
    SELECT DISTINCT person_id
    FROM `${WORKSPACE_CDR}.cb_search_person`
    WHERE has_whole_genome_variant = 1
),
dob AS (
    SELECT person_id, DATE(date_of_birth) AS dob
    FROM `${WORKSPACE_CDR}.ds_person`
    WHERE person_id IN (SELECT person_id FROM eligible)
),
events AS (
    SELECT person_id, DATE(condition_start_datetime) AS evt_dt
    FROM `${WORKSPACE_CDR}.condition_occurrence`
    WHERE person_id IN (SELECT person_id FROM eligible)
    UNION ALL
    SELECT person_id, DATE(procedure_datetime) AS evt_dt
    FROM `${WORKSPACE_CDR}.procedure_occurrence`
    WHERE person_id IN (SELECT person_id FROM eligible)
)
SELECT
    e.person_id,
    MIN(CASE WHEN e.evt_dt >= DATE_ADD(d.dob, INTERVAL 18 YEAR) THEN e.evt_dt END)
        AS first_ehr_date_ge_18,
    MIN(CASE WHEN e.evt_dt >= DATE_ADD(d.dob, INTERVAL 20 YEAR) THEN e.evt_dt END)
        AS first_ehr_date_ge_20
FROM events e
JOIN dob d USING (person_id)
WHERE e.evt_dt IS NOT NULL
GROUP BY e.person_id
