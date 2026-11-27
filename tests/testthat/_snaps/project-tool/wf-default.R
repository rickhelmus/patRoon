
library(patRoon)

# -------------------------
# initialization
# -------------------------

workPath <- "<WORK_PATH>/test-np/wf-default"
setwd(workPath)

# NOTE: please set to a valid data.frame with analysis information. See ?`analysis-information` for more details.
anaInfo <- data.frame(path_centroid = character(), analysis = character(), replicate = character(), blank = character())

# -------------------------
# workflow
# -------------------------

wf <- workflow(anaInfo) %>%

    # ---- Features ----
    findFeaturesP("openms") %>%
    groupFeaturesP("openms") %>%
    filterP(FilterFeatGroupsParam()) %>%
    updateGroups(what = c("ret", "mz", "mobility"), intWeight = FALSE) %>%

    # ---- Reporting ----
    report(settingsFile = "report.yml", openReport = TRUE)
