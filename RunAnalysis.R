# Copyright 2026 European Medicines Agency
#
# This software is developed by the DARWIN EU Coordination Centre
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

# This study code contains unmodified open source dependencies. 

# create logger ----
log_file <- paste0(output_folder, "/log.txt")
logger <- create.logger()
logfile(logger) <- log_file
level(logger) <- "INFO"

# if SIDIAP filter drug_exposure ----
if (db_name == "SIDIAP") {
  info(logger, "FILTER DRUG EXPOSURE TABLE")
  cdm$drug_exposure <- cdm$drug_exposure %>%
    filter(drug_type_concept_id == 32839) %>%
    compute()
}

# Generate opioids cohort ----
info(logger, "Generate Opioids cohort")
# Generate Concept list from the csv
x <- list.files(here("ConceptSets", "Opioids"))

opioidConceptSets <- lapply(x, function(file) {
  read_csv(here("ConceptSets", "Opioids", file), show_col_types = FALSE) %>%
    pull("concept_id")
})

names(opioidConceptSets) <-
  gsub("concept_list_", "", gsub(".csv", "", x))

opioidsUsers <- paste0(stem_table, "opioids_users")
denominator <- paste0(stem_table, "denominator")
newUsers180 <- paste0(stem_table, "new_users_180")
newUsers365 <- paste0(stem_table, "new_users_365")
icdCohort <- paste0(stem_table, "icd")


# subset cdm -----
# drop people with a obs period finished before study start
cdm$person <- cdm$person %>% 
  inner_join(cdm$observation_period %>% 
  filter(observation_period_end_date >= as.Date("2012-01-01")) %>% 
  select(person_id) %>% 
  distinct(),
  by=c("person_id")) %>% 
  computeQuery()
# keep only the drug exposure of the people in the subsetted person table
cdm$drug_exposure <- cdm$drug_exposure %>% 
  inner_join(cdm$person,
             by=c("person_id")) %>% 
  computeQuery()

# population level incidence prevalence ----
if(isTRUE(runIncdidencePrevalence)){
info(logger, "population level Incidence Prevalent")
## instantiate users ----
info(logger, "CREATE OPIOIDS USERS COHORT")
cdm <- generateDrugUtilisationCohortSet(
  cdm = cdm,
  name = opioidsUsers,
  conceptSetList = opioidConceptSets,
  gapEra = 7,
)
## denominator population ----
cdm <- generateDenominatorCohortSet(
  cdm = cdm,
  name = denominator,
  cohortDateRange = as.Date(c("2012-01-01", "2022-12-31")),
  ageGroup = list(
    c(0, 150),
    c(0, 10),
    c(11, 20),
    c(21, 30),
    c(31, 40),
    c(41, 50),
    c(51, 60),
    c(61, 70),
    c(71, 80),
    c(81, 150)
  ),
  sex = c("Both", "Female", "Male"),
  requirementInteractions = FALSE,
  daysPriorHistory = 365
)
## incidence ----
inc <- estimateIncidence(
  cdm = cdm,
  denominatorTable = denominator,
  outcomeTable = opioidsUsers,
  interval = "years",
  completeDatabaseIntervals = TRUE,
  outcomeWashout = c(180, 365),
  repeatedEvents = TRUE,
  minCellCount = minimum_counts
)
## prevalence ----
prev <- estimatePeriodPrevalence(
  cdm = cdm,
  denominatorTable = denominator,
  outcomeTable = opioidsUsers,
  outcomeLookbackDays = 0,
  interval = "years",
  completeDatabaseIntervals = TRUE,
  fullContribution = FALSE,
  minCellCount = minimum_counts
)

info(logger, "Export IncPre")
##export

exportIncidencePrevalenceResults(
  resultList = list("Prevalence" = prev, "Incidence" = inc),
  zipName = paste0(db_name, "_IncidencePrevalenceResults"),
  outputFolder = output_folder
)
}
# patient level ----
info(logger, "Instantiate New users cohort")
## identify new users ----
##wash out 180 days
cdm <- generateDrugUtilisationCohortSet(
  cdm = cdm,
  name = newUsers180,
  conceptSetList = opioidConceptSets,
  summariseMode = "AllEras",
  daysPriorObservation = 365,
  gapEra = 7,
  priorUseWashout = 180,
  cohortDateRange = as.Date(c("2012-01-01", "2022-12-31"))
)

##wash out 365 days
cdm <- generateDrugUtilisationCohortSet(
  cdm = cdm,
  name = newUsers365,
  conceptSetList = opioidConceptSets,
  summariseMode = "AllEras",
  daysPriorObservation = 365,
  gapEra = 7,
  priorUseWashout = 365,
  cohortDateRange = as.Date(c("2012-01-01", "2022-12-31"))
)

info(logger, "characterization ICD10")
## characterisation ICD10 (indication) ----
if(isTRUE(runIcdCharacteristics)){
load(here("icd.RData"))
# restrict so only those concepts in the condition domain in the db are used
icd10_codes <- CodelistGenerator:::addDetails(conceptList = icd10_codes, 
                                              cdm = cdm)
icd10_codes <- bind_rows(icd10_codes, .id = "name") %>% 
  dplyr::filter(domain_id == "Condition")
icd10_codes <- split(
  x = icd10_codes,
  f = as.factor(icd10_codes$name),
  drop = TRUE
)
for(i in seq_along(icd10_codes)){
  icd10_codes[[i]] <- icd10_codes[[i]] %>% pull(concept_id)
}
# names 
icd_name_ref<-data.frame(original_name = names(icd10_codes))

names(icd10_codes) <- str_extract(names(icd10_codes),
                                  "\\[(.*?)\\]")
names(icd10_codes) <- str_replace_all(names(icd10_codes), 
                                      "\\[|\\]", "")
names(icd10_codes) <- tolower(str_replace_all(names(icd10_codes), 
                                              "-", "_to_"))

icd_name_ref$new_name <- names(icd10_codes)

# generate icd cohorts
# we'll get the icd cohort for only those people in the newUsers180 cohort
# (everyone in newUsers180 should also be in newUsers365)

# generate in a cdm subsetted to those in the cohort
info(logger, "building ICD10 cohorts in cohort subset")
cdm_subset <- CDMConnector::generateConceptCohortSet(cdm = cdm %>% 
                                                       cdm_select_tbl(all_of(c("person", 
                                                                               "observation_period",
                                                                               "condition_occurrence",
                                                                               "concept",
                                                                               newUsers180))) %>% 
                                                       cdm_subset_cohort(cohort_table = newUsers180), 
                                              name = icdCohort,
                                              limit = "all", 
                                              end = "event_end_date",
                                              conceptSet = icd10_codes, 
                                              overwrite = TRUE)
# add cohort to full cdm
cdm[[icdCohort]] <- cdm_subset[[icdCohort]]
icdCohorts <- cohortCount(cdm[[icdCohort]]) %>% 
  filter(number_records > 0) %>% 
  pull("cohort_definition_id")

info(logger, "summary of ICD10 newUsers365")
## new users 365 days
newUsers365Cohorts <- cohortCount(cdm[[newUsers365]]) %>% 
  filter(number_records > 0) %>% 
  pull("cohort_definition_id")

# add vars to table
info(logger, "Adding ICD to newUsers365")
cli::cli_inform(paste0("Adding ICD to newUsers365"))
newUsers365_flags <- cdm[[newUsers365]] %>% 
  mutate(calendarYear = !!datepart("cohort_start_date")) %>% 
  PatientProfiles::addCohortIntersectFlag(
    cdm = cdm,
    targetCohortTable = icdCohort,
    targetCohortId = icdCohorts,
    window = list(c(0, 0), c(-7, 0), c(-30, 0))
  ) 

info(logger, "Getting ICD10 summary for 365 day cohorts")
working_cohort_count <- cdm[[newUsers365]] %>% 
  group_by(cohort_definition_id) %>% 
  tally() %>% 
  mutate(n = as.integer(n)) %>% 
  collect()
working_cohort_count_by_year <- cdm[[newUsers365]] %>%
  mutate(calendarYear = !!datepart("cohort_start_date")) %>% 
  group_by(cohort_definition_id, calendarYear) %>% 
  tally() %>% 
  mutate(n = as.integer(n)) %>% 
  collect() %>% 
  rename("tot"="n")

var_names <- colnames(newUsers365_flags)
var_names <- var_names[6:length(var_names)]

cli::cli_inform(paste0("-- Getting overall counts"))
count <- newUsers365_flags  %>%
  group_by(cohort_definition_id) %>% 
  summarise(across(all_of(var_names), ~ sum(.x, na.rm = TRUE),
                   .names = "count;{.col}"))  %>% 
  collect() %>% 
  tidyr::pivot_longer(cols = setdiff(everything(), one_of("cohort_definition_id")),
                      values_to = "estimate") %>% 
  tidyr::separate_wider_delim(name, ";", names = c("estimate_type", 
                                                   "variable")) %>% 
  left_join(cohortSet(cdm[[newUsers365]]) %>% 
              select("cohort_definition_id", "cohort_name"),
            by = "cohort_definition_id")

prop <- count %>% 
  left_join(working_cohort_count, 
            by = "cohort_definition_id") %>% 
  mutate(estimate = estimate/n,
         estimate_type = "prop")

countYear <- newUsers365_flags  %>%
  group_by(cohort_definition_id, calendarYear) %>% 
  summarise(across(all_of(var_names), ~ sum(.x, na.rm = TRUE),
                   .names = "count;{.col}"), .groups = "drop")  %>% 
  collect() %>% 
  tidyr::pivot_longer(cols = setdiff(everything(), one_of("cohort_definition_id", "calendarYear")),
                      values_to = "estimate") %>% 
  tidyr::separate_wider_delim(name, ";", names = c("estimate_type", 
                                                   "variable")) %>% 
  left_join(cohortSet(cdm[[newUsers365]]) %>% 
              select("cohort_definition_id", "cohort_name"),
            by = "cohort_definition_id")

propYear <- countYear %>% 
  left_join(working_cohort_count_by_year, 
            by = c("cohort_definition_id", "calendarYear")) %>% 
  mutate(estimate = estimate/tot,
         estimate_type = "prop")

summaryICD10_365 <- bind_rows(
  count %>% 
    mutate(estimate = as.integer(estimate),
           group_name = "cohort",
           group_level = cohort_name,
           strata_name = "Overall",
           strata_level = "Overall",
           variable_level = NA,
           variable_type = "binary"),
  prop %>% 
    mutate(group_name = "cohort",
           group_level = cohort_name,
           strata_name = "Overall",
           strata_level = "Overall",
           variable_level = NA,
           variable_type = "%"),
  countYear %>% 
    mutate(estimate = as.integer(estimate),
           group_name = "cohort",
           group_level = cohort_name,
           strata_name = "calendarYear",
           strata_level = as.character(calendarYear),
           variable_level = NA,
           variable_type = "binary"),
  propYear %>% 
    mutate(group_name = "cohort",
           group_level = cohort_name,
           strata_name = "calendarYear",
           strata_level = as.character(calendarYear),
           variable_level = NA,
           variable_type = "%")) %>% 
  select("group_name","group_level","strata_name",
         "strata_level","variable", "variable_level",
         "variable_type", "estimate_type", "estimate") %>% 
  mutate(estimate = as.character(round(estimate,6)))
summaryICD10_365 <- PatientProfiles:::supressCounts(summaryICD10_365, 5)

## new users 180 days
newUsers180Cohorts <- cohortCount(cdm[[newUsers180]]) %>% 
  filter(number_records > 0) %>% 
  pull("cohort_definition_id")

# add vars to table
info(logger, "Adding ICD to newUsers180")
cli::cli_inform(paste0("Adding ICD to newUsers180"))
newUsers180_flags <- cdm[[newUsers180]] %>% 
  mutate(calendarYear = !!datepart("cohort_start_date")) %>% 
  PatientProfiles::addCohortIntersectFlag(
    cdm = cdm,
    targetCohortTable = icdCohort,
    targetCohortId = icdCohorts,
    window = list(c(0, 0), c(-7, 0), c(-30, 0))
  ) 

info(logger, "Getting ICD10 summary for 180 day cohorts")
working_cohort_count <- cdm[[newUsers180]] %>% 
  group_by(cohort_definition_id) %>% 
  tally() %>% 
  mutate(n = as.integer(n)) %>% 
  collect()
working_cohort_count_by_year <- cdm[[newUsers180]] %>%
  mutate(calendarYear = !!datepart("cohort_start_date")) %>% 
  group_by(cohort_definition_id, calendarYear) %>% 
  tally() %>% 
  mutate(n = as.integer(n)) %>% 
  collect() %>% 
  rename("tot"="n")

var_names <- colnames(newUsers180_flags)
var_names <- var_names[6:length(var_names)]

cli::cli_inform(paste0("-- Getting overall counts"))
count <- newUsers180_flags  %>%
  group_by(cohort_definition_id) %>% 
  summarise(across(all_of(var_names), ~ sum(.x, na.rm = TRUE),
                   .names = "count;{.col}"))  %>% 
  collect() %>% 
  tidyr::pivot_longer(cols = setdiff(everything(), one_of("cohort_definition_id")),
                      values_to = "estimate") %>% 
  tidyr::separate_wider_delim(name, ";", names = c("estimate_type", 
                                                   "variable")) %>% 
  left_join(cohortSet(cdm[[newUsers180]]) %>% 
              select("cohort_definition_id", "cohort_name"),
            by = "cohort_definition_id")

prop <- count %>% 
  left_join(working_cohort_count, 
            by = "cohort_definition_id") %>% 
  mutate(estimate = estimate/n,
         estimate_type = "prop")

countYear <- newUsers180_flags  %>%
  group_by(cohort_definition_id, calendarYear) %>% 
  summarise(across(all_of(var_names), ~ sum(.x, na.rm = TRUE),
                   .names = "count;{.col}"), .groups = "drop")  %>% 
  collect() %>% 
  tidyr::pivot_longer(cols = setdiff(everything(), one_of("cohort_definition_id", "calendarYear")),
                      values_to = "estimate") %>% 
  tidyr::separate_wider_delim(name, ";", names = c("estimate_type", 
                                                   "variable")) %>% 
  left_join(cohortSet(cdm[[newUsers180]]) %>% 
              select("cohort_definition_id", "cohort_name"),
            by = "cohort_definition_id")

propYear <- countYear %>% 
  left_join(working_cohort_count_by_year, 
            by = c("cohort_definition_id", "calendarYear")) %>% 
  mutate(estimate = estimate/tot,
         estimate_type = "prop")

summaryICD10_180 <- bind_rows(
  count %>% 
    mutate(estimate = as.integer(estimate),
           group_name = "cohort",
           group_level = cohort_name,
           strata_name = "Overall",
           strata_level = "Overall",
           variable_level = NA,
           variable_type = "binary"),
  prop %>% 
    mutate(group_name = "cohort",
           group_level = cohort_name,
           strata_name = "Overall",
           strata_level = "Overall",
           variable_level = NA,
           variable_type = "%"),
  countYear %>% 
    mutate(estimate = as.integer(estimate),
           group_name = "cohort",
           group_level = cohort_name,
           strata_name = "calendarYear",
           strata_level = as.character(calendarYear),
           variable_level = NA,
           variable_type = "binary"),
  propYear %>% 
    mutate(group_name = "cohort",
           group_level = cohort_name,
           strata_name = "calendarYear",
           strata_level = as.character(calendarYear),
           variable_level = NA,
           variable_type = "%")) %>% 
  select("group_name","group_level","strata_name",
         "strata_level","variable", "variable_level",
         "variable_type", "estimate_type", "estimate") %>% 
  mutate(estimate = as.character(round(estimate,6)))
summaryICD10_180 <- PatientProfiles:::supressCounts(summaryICD10_180, 5)

info(logger, "Export summary ICD10")
#export as csv
for(i in seq_along(icd_name_ref$new_name)){
  summaryICD10_180 <- summaryICD10_180 %>% 
    mutate(variable = if_else(variable == 
                                paste0(icd_name_ref$new_name[i], "_0_to_0"),
            paste0(icd_name_ref$original_name[i], " 0_to_0"),
            variable
            )) %>% 
    mutate(variable = if_else(variable == 
                                paste0(icd_name_ref$new_name[i], "_m7_to_0"),
                              paste0(icd_name_ref$original_name[i], " m7_to_0"),
                              variable
    )) %>% 
    mutate(variable = if_else(variable == 
                                paste0(icd_name_ref$new_name[i], "_m30_to_0"),
                              paste0(icd_name_ref$original_name[i], " m30_to_0"),
                              variable
    ))
}
write_csv(summaryICD10_180, here("Results", paste0(
  "summaryICD10_180_", cdmName(cdm), ".csv"
)))

for(i in seq_along(icd_name_ref$new_name)){
  summaryICD10_365 <- summaryICD10_365 %>% 
    mutate(variable = if_else(variable == 
                                paste0(icd_name_ref$new_name[i], "_0_to_0"),
                              paste0(icd_name_ref$original_name[i], " 0_to_0"),
                              variable
    )) %>% 
    mutate(variable = if_else(variable == 
                                paste0(icd_name_ref$new_name[i], "_m7_to_0"),
                              paste0(icd_name_ref$original_name[i], " m7_to_0"),
                              variable
    )) %>% 
    mutate(variable = if_else(variable == 
                                paste0(icd_name_ref$new_name[i], "_m30_to_0"),
                              paste0(icd_name_ref$original_name[i], " m30_to_0"),
                              variable
    ))
}

write_csv(summaryICD10_365, here("Results", paste0(
  "summaryICD10_365_", cdmName(cdm), ".csv"
)))
}

## characterise duration #######
info(logger, "characterize duration")
## new user 180 days
summaryDuration_180 <- cdm[[newUsers180]] %>%
  mutate(duration = !!datediff("cohort_start_date", "cohort_end_date") + 1) %>%
  addDemographics(cdm) %>%
  mutate(calendarYear = !!datepart("cohort_start_date")) %>%
  collect() %>%
  left_join(cohortSet(cdm[[newUsers180]]), by = "cohort_definition_id") %>%
  summariseResult(
    group = list("Cohort name" = "cohort_name"),
    includeOverallGroup = FALSE,
    strata = list("Calendar Year" = "calendarYear"),
    includeOverallStrata = TRUE,
    variables = list(
      numeric = c("duration", "prior_observation", "age"),
      binary = "sex"
    ),
    functions = list(
      numeric = c("min", "median", "q25", "q75", "max"),
      binary = c("count", "%")
    ),
    minCellCount = minimum_counts
  )

## new user 365 days
summaryDuration_365 <- cdm[[newUsers365]] %>%
  mutate(duration = !!datediff("cohort_start_date", "cohort_end_date") + 1) %>%
  addDemographics(cdm) %>%
  mutate(calendarYear = !!datepart("cohort_start_date")) %>%
  collect() %>%
  left_join(cohortSet(cdm[[newUsers365]]), by = "cohort_definition_id") %>%
  summariseResult(
    group = list("Cohort name" = "cohort_name"),
    includeOverallGroup = FALSE,
    strata = list("Calendar Year" = "calendarYear"),
    includeOverallStrata = TRUE,
    variables = list(
      numeric = c("duration", "prior_observation", "age"),
      binary = "sex"
    ),
    functions = list(
      numeric = c("min", "median", "q25", "q75", "max"),
      binary = c("count", "%")
    ),
    minCellCount = minimum_counts
  )
info(logger, "Export summary Duration")
#export as csv
write_csv(summaryDuration_180, here("Results", paste0(
  "summaryDuration_180_", cdmName(cdm), ".csv"
)))
write_csv(summaryDuration_365, here("Results", paste0(
  "summaryDuration_365_", cdmName(cdm), ".csv"
)))

## Large scale characteristics ----
info(logger, "Large scale characteristics")
if(isTRUE(runLargeScaleCharacteristics)){
## new user washout 180 conditions
summaryConditions_180 <- cdm[[newUsers180]] %>%
  mutate(calendarYear = !!datepart("cohort_start_date")) %>%
  summariseLargeScaleCharacteristics(
    cdm = cdm,
    window = list(c(-Inf,-366), c(-365,-181), c(-180,-1), c(0, 0), c(-7, 0), c(-30, 0)),
    strata = list("Calendar Year" = "calendarYear"),
    tablesToCharacterize = c("condition_occurrence"),
    overlap = FALSE,
    minCellCount = minimum_counts
  )
## new user washout 180 drug era
summaryDrugs_180 <- cdm[[newUsers180]] %>%
  mutate(calendarYear = !!datepart("cohort_start_date")) %>%
  summariseLargeScaleCharacteristics(
    cdm = cdm,
    window = list(c(-Inf,-366), c(-365,-181), c(-180,-1), c(0, 0), c(-7, 0), c(-30, 0)),
    strata = list("Calendar Year" = "calendarYear"),
    tablesToCharacterize = c("drug_era"),
    overlap = TRUE,
    minCellCount = minimum_counts
  )
info(logger, "Export Large scale characteristics 180days wash out")
#export as csv
write_csv(summaryDrugs_180, here("Results", paste0(
  "summaryDrugs_180_", cdmName(cdm), ".csv"
)))
write_csv(summaryConditions_180, here("Results", paste0(
  "summaryConditions_180_", cdmName(cdm), ".csv"
)))


## new user washout 365 conditions
summaryConditions_365 <- cdm[[newUsers365]] %>%
  mutate(calendarYear = !!datepart("cohort_start_date")) %>%
  summariseLargeScaleCharacteristics(
    cdm = cdm,
    window = list(c(-Inf,-366), c(-365,-181), c(-180,-1), c(0, 0), c(-7, 0), c(-30, 0)),
    strata = list("Calendar Year" = "calendarYear"),
    tablesToCharacterize = c("condition_occurrence"),
    overlap = FALSE,
    minCellCount = minimum_counts
  )
## new user washout 365 drug era
summaryDrugs_365 <- cdm[[newUsers365]] %>%
  mutate(calendarYear = !!datepart("cohort_start_date")) %>%
  summariseLargeScaleCharacteristics(
    cdm = cdm,
    window = list(c(-Inf,-366), c(-365,-181), c(-180,-1), c(0, 0), c(-7, 0), c(-30, 0)),
    strata = list("Calendar Year" = "calendarYear"),
    tablesToCharacterize = c("drug_era"),
    overlap = TRUE,
    minCellCount = minimum_counts
  )
info(logger, "Export Large scale characteristics 365days wash out")
#export as csv
write_csv(summaryDrugs_365, here("Results", paste0(
  "summaryDrugs_365_", cdmName(cdm), ".csv"
)))
write_csv(summaryConditions_365, here("Results", paste0(
  "summaryConditions_365_", cdmName(cdm), ".csv"
)))
}
# export results -----
#update snapshot
info(logger, "Create snapshot")
snapshotDb <- snapshot(cdm)
write_csv(snapshotDb, here(paste0("snapshotDb_", cdmName(cdm), ".csv")))


# zip all results
info(logger, "zip all results")

zip(zipfile = file.path(paste0(
  output_folder, "/Results_", db_name, ".zip"
)),
files = list.files(output_folder, full.names = TRUE))
