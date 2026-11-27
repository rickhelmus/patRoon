
library(patRoon)

# -------------------------
# initialization
# -------------------------

workPath <- "<WORK_PATH>/test-np/wf-pretreat_direct_agilent"
setwd(workPath)

# Load analysis table
anaInfo <- read.csv("<WORK_PATH>/test-np/wf-pretreat_direct_agilent/analyses.csv")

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

    # ---- Features ----
    findFeaturesP("piek") %>%
    groupFeaturesP("greedy") %>%
    filterP(FilterFeatGroupsParam()) %>%
    updateGroups(what = c("ret", "mz", "mobility"), intWeight = FALSE) %>%
    assignMobilitiesP(AssignMobilitiesFeatureGroupsParam(CCSParams = CCSParams)) %>%

    # ---- Reporting ----
    report(settingsFile = "report.yml", openReport = TRUE)
