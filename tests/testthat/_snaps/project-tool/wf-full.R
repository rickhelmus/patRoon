
library(patRoon)

# -------------------------
# initialization
# -------------------------

workPath <- "<WORK_PATH>/test-np/wf-full"
setwd(workPath)

# NOTE: please set to a valid data.frame with analysis information. See ?`analysis-information` for more details.
anaInfo <- data.frame(path_centroid = character(), analysis = character(), replicate = character(), blank = character())

CCSParams <- getCCSParams(method = "bruker")

# -------------------------
# setup suspect lists
# -------------------------

# Get example suspect list
suspList <- patRoonDataIMS::suspectsPos

# Add mobility and CCS to suspect list(s)
suspList <- assignMobilities(suspList, from = "c3sdb", CCSParams = CCSParams, adducts = c("[M+H]+", NA),
                             overwrite = FALSE)

# -------------------------
# workflow
# -------------------------

wf <- workflow(anaInfo) %>%

    # ---- Features ----
    findFeaturesP("piek") %>%
    groupFeaturesP("greedy") %>%
    filterP(FilterFeatGroupsParam()) %>%
    updateGroups(what = c("ret", "mz", "mobility"), intWeight = FALSE) %>%

    # ---- retrieve MS peak lists ----
    generateMSPeakListsP(MSPeakListsParam()) %>%
    filterP(FilterMSPeakListsParam()) %>%

    # ---- Componentization ----
    generateComponentsP("net", ionization = "positive") %>%
    selectIonsP(SelectIonsParam(), prefAdduct = "[M+H]+") %>%

    # ---- Suspect screening ----
    # Set adduct to NULL if suspect list contains an adduct column
    screenSuspectsP(suspects = suspList, onlyHits = TRUE) %>%

    # ---- Transformation products ----
    generateTPsP("biotransformer", parents = "suspects") %>%
    screenSuspectsP(
        suspects = convertToSuspects(.$TPs) %>%
            assignMobilities(from = "c3sdb", CCSParams = CCSParams, adducts = c("[M+H]+", "[M-H]-", NA),
                             overwrite = FALSE),
        onlyHits = TRUE
    ) %>%

    # ---- Mobility assignment ----
    assignMobilitiesP(AssignMobilitiesFeatureGroupsParam(CCSParams = CCSParams)) %>%

    # ---- Annotation ----
    generateFormulasP("genform") %>%
    generateCompoundsP("metfrag", database = .$TPs) %>%
    addFormulaScoring(updateScore = TRUE) %>%
    assignMobilitiesP(AssignMobilitiesCompoundsParam(), CCSParams = CCSParams) %>%
    estimateIDConfidenceP(EstimateIDConfidenceParam(), IDFile = "idlevelrules.yml") %>%

    # ---- Parent and TP linkage ----
    # You probably want to prioritize the data before componentization. Please see the handbook for more info.
    generateComponentsP("tp") %>%
    # You may want to configure the filtering step below. By default it does nothing.
    filterP(FilterComponentsTPsParam()) %>%
    # Only keep linked feature groups
    .[, results = TRUE] %>%

    # ---- Reporting ----
    report(settingsFile = "report.yml", openReport = TRUE) %T>%

    # ---- Reporting (legacy interface) ----
    reportCSV(.$fGroups, path = "report", formulas = .$formulas, compounds = .$compounds, components = .$components) %T>%
    reportPDF(.$fGroups, path = "report", formulas = .$formulas, compounds = .$compounds, MSPeakLists = .$MSPeakLists,
          components = .$components)
