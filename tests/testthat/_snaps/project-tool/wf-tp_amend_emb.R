
library(patRoon)

# -------------------------
# initialization
# -------------------------

workPath <- "<WORK_PATH>/test-np/wf-tp_amend_emb"
setwd(workPath)

# Create analysis table
anaInfo <- read.table(header = TRUE, text = "
 analysis path_centroid path_raw path_profile path_ims replicate blank
 'solvent-pos-1' '<EXAMPLE_DATA_PATH_POS>'       '' 'converted/profile' 'converted/ims'  'solvent-pos' 'solvent-pos'
 'solvent-pos-2' '<EXAMPLE_DATA_PATH_POS>'       '' 'converted/profile' 'converted/ims'  'solvent-pos' 'solvent-pos'
 'solvent-pos-3' '<EXAMPLE_DATA_PATH_POS>'       '' 'converted/profile' 'converted/ims'  'solvent-pos' 'solvent-pos'
'standard-pos-1' '<EXAMPLE_DATA_PATH_POS>'       '' 'converted/profile' 'converted/ims' 'standard-pos' 'solvent-pos'
'standard-pos-2' '<EXAMPLE_DATA_PATH_POS>'       '' 'converted/profile' 'converted/ims' 'standard-pos' 'solvent-pos'
'standard-pos-3' '<EXAMPLE_DATA_PATH_POS>'       '' 'converted/profile' 'converted/ims' 'standard-pos' 'solvent-pos'
")


# -------------------------
# setup suspect lists
# -------------------------

# Get example suspect list
suspList <- patRoonData::suspectsPos

# -------------------------
# workflow
# -------------------------

wf <- workflow(anaInfo) %>%

    # ---- Features ----
    findFeaturesP("openms") %>%
    groupFeaturesP("openms") %>%
    filterP(FilterFeatGroupsParam()) %>%
    updateGroups(what = c("ret", "mz", "mobility"), intWeight = FALSE) %>%

    # ---- Suspect screening ----
    # Set adduct to NULL if suspect list contains an adduct column
    screenSuspectsP(suspects = suspList, adduct = "[M+H]+", onlyHits = FALSE) %>%

    # ---- Transformation products ----
    generateTPsP("cts") %>%
    screenSuspectsP(suspects = .$TPs, onlyHits = TRUE, amend = TRUE) %>%

    # ---- Parent and TP linkage ----
    # You probably want to prioritize the data before componentization. Please see the handbook for more info.
    generateComponentsP("tp") %>%
    # You may want to configure the filtering step below. By default it does nothing.
    filterP(FilterComponentsTPsParam()) %>%
    # Only keep linked feature groups
    .[, results = TRUE] %>%

    # ---- Reporting ----
    report(settingsFile = "report.yml", openReport = TRUE)
