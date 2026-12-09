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

# Install dependencies -----
#install.packages("renv") # if not already installed, install renv from CRAN
renv::restore() # this should prompt you to install the various packages required for the study

library(CDMConnector)
library(DBI)
library(log4r)
library(dplyr)
library(here)
library(CodelistGenerator)
library(DrugUtilisation)
library(RPostgres)
library(SqlRender)
library(IncidencePrevalence)
library(testthat)
library(PatientProfiles)
library(readr)
library(remotes)
library(stringr)
library(snakecase)
library(cli)
library(tidyr)

# database metadata and connection details -----
# The name/ acronym for the database
db_name <- "..."

# Database connection details -----
# In this study we also use the DBI package to connect to the database
# set up the dbConnect details below (see https://dbi.r-dbi.org/articles/dbi for
# more details)
# you may need to install another package for this
# eg for postgres
db <- dbConnect(
  RPostgres::Postgres(),
  dbname = server_dbi,
  port = port,
  host = host,
  user = user,
  password = password
)
db <- dbConnect("....")

# The name of the schema that contains the OMOP CDM with patient-level data
cdm_database_schema <- "..."

# The name of the schema where results tables will be created
results_database_schema <- "..."

# Name of stem outcome table in the result schema where the outcome cohorts will
# be stored.
# Notes:
# - if there is an existing table in your results schema with the same names it
#   will be overwritten
# - more than one cohort will be created
# - name must be lower case
stem_table <- "..."

# minimum counts that can be displayed according to data governance
minimum_counts <- 5

# create cdm reference ----
cdm <- CDMConnector::cdm_from_con(
  con = db,
  cdm_schema = cdm_database_schema,
  write_schema = results_database_schema
)
# check database connection
# running the next line should give you a count of your person table
cdm$person %>%
  tally()

# Set output folder location -----
# the path to a folder where the results from this analysis will be saved
output_folder <- here("Results", db_name)
if (!dir.exists(output_folder)) {
  dir.create(output_folder, recursive = TRUE)
}

# Run the study ------
runIncdidencePrevalence <- FALSE
runIcdCharacteristics <- TRUE
runLargeScaleCharacteristics <- FALSE
source(here("RunAnalysis.R"))
# after the study is run you should have a zip folder in your output folder to share

print("Done!")
print("-- If all has worked, there should now be a zip folder with your results in the output folder to share")
print("-- Thank you for running the study!")
