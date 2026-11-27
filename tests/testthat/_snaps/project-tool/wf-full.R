
library(patRoon)

# -------------------------
# initialization
# -------------------------

workPath <- "<WORK_PATH>/test-np/new-full"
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
    generateMSPeakListsP(MSPeakListsParam()) %>%
    # Rule based filtering of MS peak lists. You may want to tweak this. See the manual for more information.
    filterP(FilterMSPeakListsParam()) %>%
    # Componentization
    # Perform automatic generation of components
    generateComponentsP("net", ionization = "positive") %>%
    selectIonsP(SelectIonsParam(), prefAdduct = "[M+H]+") %>%
    # Suspect screening
    # Set onlyHits to FALSE to retain features without suspects (eg for full NTA)
    # Set adduct to NULL if suspect list contains an adduct column
    screenSuspectsP(suspects = suspList, onlyHits = TRUE) %>%
    # Transformation products
    # Obtain TPs
    generateTPsP("biotransformer", parents = "suspects") %>%
    # Screen TPs
    screenSuspectsP(
        suspects = convertToSuspects(.$TPs) %>%
            assignMobilities(from = "c3sdb", CCSParams = CCSParams, adducts = c("[M+H]+", "[M-H]-", NA),
                             overwrite = FALSE),
        onlyHits = TRUE
    ) %>%
    # Mobility assignment
    assignMobilitiesP(AssignMobilitiesFeatureGroupsParam(CCSParams = CCSParams)) %>%
    # Annotation
    # Calculate formula candidates
    generateFormulasP("genform") %>%
    # Calculate compound structure candidates
    generateCompoundsP("metfrag", database = .$TPs) %>%
    addFormulaScoring(updateScore = TRUE) %>%
    # Predict and convert mobility and CCS data
    assignMobilitiesP(AssignMobilitiesCompoundsParam(), CCSParams = CCSParams) %>%
    # Estimate ID confidence levels
    estimateIDConfidenceP(EstimateIDConfidenceParam(), IDFile = "idlevelrules.yml") %>%
    # Parent and TP linkage
    # You probably want to prioritize the data before componentization. Please see the handbook for more info.
    generateComponentsP("tp") %>%
    # You may want to configure the filtering step below. By default it does nothing.
    filterP(FilterComponentsTPsParam()) %>%
    # Only keep linked feature groups
    .[, results = TRUE] %>%
    # Reporting
    # Advanced report settings can be edited in the report.yml file.
    report(settingsFile = "report.yml", openReport = TRUE) %T>%
    # Reporting (legacy interface)
    # Generate reports with legacy interface.
    reportCSV(.$fGroups, path = "report", formulas = .$formulas, compounds = .$compounds, components = .$components) %T>%
    reportPDF(.$fGroups, path = "report", formulas = .$formulas, compounds = .$compounds, MSPeakLists = .$MSPeakLists,
          components = .$components)
