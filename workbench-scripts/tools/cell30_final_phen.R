# cell30_final_phen.R
# Purpose: Assembles final_phen_df (demographics, enrollment, death, EHR dates, phenotype flags and
#          first-code ages) from the objects of the phenotyping workspace.
# Run from workbench-scripts/ in the All of Us Researcher Workbench: source()d by analysis/00b_build_cohort_full.R

demog_phen_df <- dataset_66644339_person_df |>
    select(person_id, date_of_birth, race, ethnicity, sex_at_birth) |>
    mutate(date_of_birth=ymd_hms(date_of_birth))

final_phen_df <- demog_phen_df |>
    left_join(enroll_df |>
              rename(enroll_date=primary_consent_date) |>
              mutate(person_id=as.numeric(person_id), enroll_date=as.POSIXct(enroll_date)),
              by = "person_id") |>
    left_join(death_df |>
              drop_na(death_date) |>
              mutate(person_id=as.numeric(person_id), death_date=as.POSIXct(death_date)) |>
              select(person_id, death_date),
              by = "person_id") |>
    left_join(ehr_dates_df |>
              mutate(person_id=as.numeric(person_id),
                     first_ehr_date=ymd_hms(first_ehr_date),
                     last_ehr_date=ymd_hms(last_ehr_date)),
              by = "person_id") |>
    mutate(has_hf=(person_id %in% hf_phen_df$person_id),
           has_cmp=(person_id %in% cmp_phen_df$person_id),
           has_hcm = (person_id %in% hcm_phen_df$person_id),
           has_dcm = (person_id %in% dcm_phen_df$person_id),
           has_cad=(person_id %in% cad_phen_df$person_id),
           has_arm=(person_id %in% arm_phen_df$person_id),
           has_hld=(person_id %in% hld_phen_df$person_id),
           has_htn=(person_id %in% htn_phen_df$person_id),
           has_dm=(person_id %in% dm_phen_df$person_id),
           has_valve=(person_id %in% valve_phen_df$person_id),
           has_nonischemic_hf=(has_hf==TRUE & has_cad==FALSE),
           enroll_age=as.numeric(time_length(interval(date_of_birth, enroll_date), "years")),
           first_ehr_age=as.numeric(time_length(interval(date_of_birth, first_ehr_date), "years")),
           last_ehr_age=as.numeric(time_length(interval(date_of_birth, last_ehr_date), "years")),
           death_age = as.numeric(time_length(interval(date_of_birth, death_date), "years"))
          ) |>
    left_join(hf_phen_df |>
              rename(age_hf=condition_start_datetime) |>
              select(person_id, age_hf, matches("^n_\\w+_code$")),
              by = "person_id") |>
    left_join(cmp_phen_df |>
              rename(age_cmp=condition_start_datetime) |>
              select(person_id, age_cmp, matches("^n_\\w+_code$")),
              by = "person_id") |>
    left_join(hcm_phen_df |>
              rename(age_hcm=condition_start_datetime) |>
              select(person_id, age_hcm, matches("^n_\\w+_code$")),
              by = "person_id") |>
    left_join(dcm_phen_df |>
              rename(age_dcm=condition_start_datetime) |>
              select(person_id, age_dcm, matches("^n_\\w+_code$")),
              by = "person_id") |>
    left_join(cad_phen_df |>
              rename(age_cad=condition_start_datetime) |>
              select(person_id, age_cad, matches("^n_\\w+_code$")),
              by = "person_id") |>
    left_join(arm_phen_df |>
              rename(age_arm=condition_start_datetime) |>
              select(person_id, age_arm, matches("^n_\\w+_code$")),
              by = "person_id") |>
    left_join(hld_phen_df |>
              rename(age_hld=condition_start_datetime) |>
              select(person_id, age_hld),
              by = "person_id") |>
    left_join(htn_phen_df |>
              rename(age_htn=condition_start_datetime) |>
              select(person_id, age_htn),
              by = "person_id") |>
    left_join(dm_phen_df |>
              rename(age_dm=condition_start_datetime) |>
              select(person_id, age_dm),
              by = "person_id") |>
    left_join(valve_phen_df |>
              rename(age_valve=condition_start_datetime) |>
              select(person_id, age_valve),
              by = "person_id") |>
     mutate(across(starts_with("age_"), ~ as.numeric(difftime(.x, date_of_birth, units="days") / 365.25))) |>
     mutate(
        sex_at_birth = ifelse(sex_at_birth %in% c("Male","Female"),sex_at_birth, "Other"),
        has_nonischemic_hf=(has_hf==TRUE & (is.na(age_cad) | (age_cad>(age_hf+1)))),
        prev_hf=ifelse(age_hf<=enroll_age, TRUE, FALSE),
        prev_nonischemic_hf=ifelse(has_nonischemic_hf & age_hf<=enroll_age, TRUE, FALSE),
        prev_cmp=ifelse(age_cmp<=enroll_age, TRUE, FALSE),
        prev_hcm=ifelse(age_hcm<=enroll_age, TRUE, FALSE),
        prev_dcm=ifelse(age_dcm<=enroll_age, TRUE, FALSE),
        prev_cad=ifelse(age_cad<=enroll_age, TRUE, FALSE),
        prev_arm=ifelse(age_arm<=enroll_age, TRUE, FALSE),
        prev_hld=ifelse(age_hld<=enroll_age, TRUE, FALSE),
        prev_htn=ifelse(age_htn<=enroll_age, TRUE, FALSE),
        prev_dm=ifelse(age_dm<=enroll_age, TRUE, FALSE),
        prev_valve=ifelse(age_valve<=enroll_age, TRUE, FALSE),
        FU_age = pmax(last_ehr_age, death_age,na.rm = TRUE),
        FU_years = FU_age - enroll_age,
        include_incident = (FU_age > (enroll_age + 1))
    ) |> drop_na(FU_age) |>
    distinct(person_id, .keep_all = TRUE)
