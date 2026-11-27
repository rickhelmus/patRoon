
library(patRoon)

# -------------------------
# initialization
# -------------------------

workPath <- "<WORK_PATH>/test-np/new-default"
setwd(workPath)

# NOTE: please set to a valid data.frame with analysis information. See ?`analysis-information` for more details.
anaInfo <- data.frame(path_centroid = character(), analysis = character(), replicate = character(), blank = character())

# -------------------------
# workflow
# -------------------------

wf <- workflow(anaInfo) %>%
    # Features
    # Find all features
    # NOTE: see the reference manual for many more options
    findFeaturesP("openms") %>%
    # Group and align features between analyses
    groupFeaturesP("openms") %>%
    # Basic rule based filtering
    filterP(FilterFeatGroupsParam()) %>%
    # Update group properties
    updateGroups(what = c("ret", "mz", "mobility"), intWeight = FALSE) %>%
    # Reporting
    # Advanced report settings can be edited in the report.yml file.
    report(settingsFile = "report.yml", openReport = TRUE)
