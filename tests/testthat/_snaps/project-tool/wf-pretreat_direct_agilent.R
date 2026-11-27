
library(patRoon)

# -------------------------
# initialization
# -------------------------

workPath <- "<WORK_PATH>/test-np/new-pretreat_direct_agilent"
setwd(workPath)

# Load analysis table
anaInfo <- read.csv("<WORK_PATH>/test-np/new-pretreat_direct_agilent/analyses.csv")

# Set to FALSE to skip data pre-treatment
doDataPretreatment <- TRUE
if (doDataPretreatment)
{
    convertMSFilesP(anaInfo)
    convertMSFilesP(anaInfo)
}

CCSParams <- getCCSParams(method = "agilent", calibrant = "calibrant.d")

# -------------------------
# workflow
# -------------------------

wf <- workflow(anaInfo) %>%
    # Features
    # Find all features
    # NOTE: see the reference manual for many more options
    findFeaturesP("piek") %>%
    # Group and align features between analyses
    groupFeaturesP("greedy") %>%
    # Basic rule based filtering
    filterP(FilterFeatGroupsParam()) %>%
    # Update group properties
    updateGroups(what = c("ret", "mz", "mobility"), intWeight = FALSE) %>%
    # Assign CCS values
    assignMobilitiesP(AssignMobilitiesFeatureGroupsParam(CCSParams = CCSParams)) %>%
    # Reporting
    # Advanced report settings can be edited in the report.yml file.
    report(settingsFile = "report.yml", openReport = TRUE)
