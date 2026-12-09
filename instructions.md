## Running the analysis

1)  Download this entire repository

2)  Open the project *EUPAS105641.Rproj* in RStudio (when inside the project, you will see its name on the top-right of your RStudio session)

3)  Open the *CodeToRun.R* file which should be the only file that you need to interact with.

4)  Restore the environment `renv::restore()` to bring in the required packages to be used.

5)  Populate your local and database credentials:

`outputFolder <- "...."` *Folder to store results*

`db_name <- "...."` *The name/ acronym for the database*

`db <- dbConnect("....")` *Create a DBI connection to the database*

`cdm_database_schema <- "..."` *Name of the schema that contains the OMOP CDM*

`results_database_schema <- "..."` *Name of the schema where you have writing permissions*

`stem_table <- "..."` *All created tables in the database will start by this prefix*

`minimum_counts <- 5` *Minimum cell count used to supress*

6) Run the rest of the study code
