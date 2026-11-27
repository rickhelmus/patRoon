
library(patRoon)

# -------------------------
# initialization
# -------------------------

workPath <- "<WORK_PATH>/test-np/new-sets_istd"
setwd(workPath)

# NOTE: please set to a valid data.frame with analysis information. See ?`analysis-information` for more details.
anaInfoPos <- data.frame(path_centroid = character(), analysis = character(), replicate = character(),
                         blank = character())
anaInfoNeg <- data.frame(path_centroid = character(), analysis = character(), replicate = character(),
                         blank = character())

# -------------------------
# setup suspect lists
# -------------------------

# Load suspect list
suspListPos <- read.csv("suspectsPos")
suspListNeg <- read.csv("suspectsNeg")

# Load ISTD list
ISTDListPos <- read.csv("istd-pos")
ISTDListNeg <- read.csv("istd-neg")

# -------------------------
# workflow
# -------------------------

wf <- workflowSet(positive = anaInfoPos, negative = anaInfoNeg) %>%
    # Features
    # Find all features
    # NOTE: see the reference manual for many more options
    findFeaturesP("openms") %>%
    makeSet(adducts = c("[M+H]+", "[M-H]-")) %>%
    # Group and align features between analyses
    groupFeaturesP("openms") %>%
    # Basic rule based filtering
    filterP(FilterFeatGroupsParam()) %>%
    # Update group properties
    updateGroups(what = c("ret", "mz", "mobility"), intWeight = FALSE) %>%
    # Normalization
    normIntsP(NormIntsParam(), standards = c(ISTDListPos, ISTDListNeg)) %>%
    # Suspect screening
    # Set onlyHits to FALSE to retain features without suspects (eg for full NTA)
    screenSuspectsP(suspects = list(suspListPos, suspListNeg), onlyHits = TRUE) %>%
    # Reporting
    # Advanced report settings can be edited in the report.yml file.
    report(settingsFile = "report.yml", openReport = TRUE)
