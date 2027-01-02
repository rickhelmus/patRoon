# SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

susps <- as.data.table(patRoonData::suspectsPos)
# take subset of suspects to speed things up a bit
# 2-OH quinoline: isomers present, handy for tests below.
susps <- susps[name %in% fread(getMFTestDBPath())$Name | name == "2-Hydroxyquinoline"]
susps[, adduct := "[M+H]+"]
sn <- as.data.table(patRoonData::suspectsNeg)[1:10]
sn[, adduct := "[M-H]-"]
susps <- rbind(susps, sn)
susps[, InChI := babelConvert(SMILES, "smi", "inchi")]
susps[, neutralMass := getNeutralMassFromSMILES(SMILES)]
susps[, formula := babelConvert(SMILES, "smi", "formula")]

fGroups <- getTestFGroups(getTestAnaInfoAnn(), noiseThrInt = 1E4)
fGroupsScr <- doScreen(fGroups, susps, onlyHits = TRUE)
fGroupsScrNoRT <- doScreen(fGroups, susps, rtWindow = NULL, onlyHits = TRUE)
fGroupsScrNoRTPPM <- doScreen(fGroups, susps, rtWindow = NULL, mzWindow = NULL, mzWindowRel = 10, onlyHits = TRUE)
getScrInfo <- function(susps, ...) screenInfo(doScreen(fGroups, susps, onlyHits = TRUE, ...))

scr <- getScrInfo(susps)
scrSMI <- getScrInfo(susps[, c("name", "rt", "SMILES", "adduct")])

suspsMissing <- copy(susps)
suspsMissing[1, mz := NA]
suspsMissing[2, neutralMass := NA]
suspsMissing[3, formula := NA_character_]
suspsMissing[4, SMILES := ""]
suspsMissing[5, InChI := ""]
suspsMissingRow <- copy(susps)
suspsMissingRow[2, c("mz", "neutralMass", "formula", "SMILES", "InChI") := NA]

suspsFrag <- copy(susps)
suspsFrag[name == "1H-benzotriazole", fragments_mz := "92.0495"] # UNDONE: add qualifiers to patRoonData?
suspsFragForm <- copy(susps)
suspsFragForm[name == "1H-benzotriazole", fragments_formula := "C6H6N"] # UNDONE: add qualifiers to patRoonData?

# it's tricky to get suspect data with duplicate fGroups, just inject some fake for now
fakedSusp <- "DEET"; fakeDupGroup <- screenInfo(fGroupsScrNoRT)[name == fakedSusp]$group; fakeReplSusp <- "1H-benzotriazole"
makeFakeHit <- function(obj)
{
    ret <- obj
    ret@screenInfo <- copy(ret@screenInfo)
    ret@screenInfo[name == fakeReplSusp, group := fakeDupGroup]
    return(ret)
}
fGroupsScrNoRTDup <- makeFakeHit(fGroupsScrNoRT)

test_that("suspect screening is OK", {
    checkmate::expect_subset(scr$name, susps$name)
    expect_snapshot_val(scr, "screening")
    expect_setequal(names(fGroupsScr), screenInfo(fGroupsScr)$group)

    # check suspects without retention
    expect_gte(nrow(getScrInfo(susps)), nrow(scr))
    
    expect_range(screenInfo(fGroupsScrNoRT)$d_mz, defaultLim("mz", "medium") * c(-1, 1))
    expect_range(screenInfo(fGroupsScrNoRTPPM)$d_mz_rel, c(-10, 10))
    
    # valid suspect names
    withr::with_options(list(patRoon.cache.mode = "none"), {
        expect_warning(doScreen(fGroups, data.table(name = "test.", SMILES = "C1=CC=C(C=C1)C(=O)O", mz = 100)))
        expect_error(doScreen(fGroups, data.table(name = "", SMILES = "C1=CC=C(C=C1)C(=O)O", mz = 100)))
    })
    
    # alternative ion mass calculations
    expect_equal_scr(scr, scrSMI, tolerance = 1E-3) # higher tolerance due to inaccurate mz column in patRoonData
    expect_equal_scr(scrSMI, getScrInfo(susps[, c("name", "rt", "InChI", "adduct")]))
    expect_equal_scr(scrSMI, getScrInfo(susps[, c("name", "rt", "neutralMass", "adduct")]))
    expect_equal_scr(scrSMI, getScrInfo(susps[, c("name", "rt", "formula", "adduct")]))

    # same, with missing data (having 2 options for ion mass calculation should be sufficient)
    expect_equal_scr(scrSMI, getScrInfo(suspsMissing[, c("name", "rt", "neutralMass", "formula", "adduct")]))
    expect_equal_scr(scrSMI, getScrInfo(suspsMissing[, c("name", "rt", "formula", "SMILES", "adduct")]))
    expect_equal_scr(scrSMI, getScrInfo(suspsMissing[, c("name", "rt", "SMILES", "InChI", "adduct")]))
    
    expect_warning(doScreen(fGroups, suspsMissingRow, skipInvalid = TRUE))
    expect_error(doScreen(fGroups, suspsMissingRow, skipInvalid = FALSE))
    
    # subsetting
    expect_length(fGroupsScr[, suspects = susps$name], length(fGroupsScr))
    expect_length(fGroupsScr[, suspects = susps$name[1:2]], 2)
    expect_length(fGroupsScr[, suspects = "doesnotexist"], 0)
    
    expect_equal(nrow(as.data.table(fGroupsScr, collapseSuspects = ",")), length(fGroupsScr))
    expect_gt(nrow(as.data.table(fGroupsScrNoRT, collapseSuspects = ",")),
              nrow(as.data.table(fGroupsScr, collapseSuspects = ",")))
    expect_setequal(as.data.table(fGroupsScrNoRTDup, collapseSuspects = NULL)[group == fakeDupGroup]$susp_name,
                    c(fakedSusp, fakeReplSusp))
    expect_setequal(as.data.table(fGroupsScrNoRTDup, collapseSuspects = NULL, features = TRUE)[group == fakeDupGroup]$susp_name,
                    c(fakedSusp, fakeReplSusp))
    expect_setequal(as.data.table(fGroupsScrNoRTDup, collapseSuspects = NULL, features = TRUE)[group == fakeDupGroup]$analysis,
                    analyses(fGroupsScrNoRTDup)[1:2])
})

dupSusp <- "2-Hydroxyquinoline"; dupSuspGrps <- screenInfo(fGroupsScrNoRT)[name == dupSusp]$group
test_that("Screen delete", {
    expect_equal(nrow(screenInfo(delete(fGroupsScr, j = NULL, k = NA))), 0)
    expect_equal(nrow(screenInfo(delete(fGroupsScr, j = NULL, k = function(...) TRUE))), 0)
    expect_equal(nrow(screenInfo(delete(fGroupsScr, j = NULL, k = screenInfo(fGroupsScr)$name))), 0)
    expect_equal(nrow(screenInfo(delete(fGroupsScr, j = screenInfo(fGroupsScr)$group, k = NA))), 0)
    expect_equal(screenInfo(delete(fGroupsScr, j = NULL, k = screenInfo(fGroupsScr)$name[1])), screenInfo(fGroupsScr)[-1])
    expect_in(dupSusp, screenInfo(delete(fGroupsScrNoRT, j = dupSuspGrps[1], k = dupSusp))$name) # dup, so should still be present
    checkmate::expect_names(screenInfo(delete(fGroupsScrNoRTDup, j = dupSuspGrps, k = NA))$group,
                            disjunct.from = dupSuspGrps)
})

doEstIDC <- function(...) estimateIDConfidence(..., logPath = NULL) # disable logging as it slow downs testing

# NOTE: try keep this in sync with MF tests for caching purposes
hasMF <- TRUE # !is.null(getOption("patRoon.path.MetFragCL")) && nzchar(getOption("patRoon.path.MetFragCL"))
if (hasMF)
{
    plists <- generateMSPeakLists(fGroupsScrNoRT)
    compsMF <- callMF(fGroupsScr, plists, db = file.path(getTestDataPath(), "test-mf-db-isomers.csv"))
    compsMFMoNa <- callMF(fGroupsScrNoRT, plists, scoreTypes = c("fragScore", "individualMoNAScore"),
                          db = file.path(getTestDataPath(), "test-mf-db-isomers.csv"))
    forms <- doGenForms(fGroupsScrNoRT, plists, "genform", calculateFeatures = FALSE)
    
    compsMF <- estimateIDConfidence(compsMF, MSPeakLists = plists, formulas = forms)
    compsMFMoNa <- estimateIDConfidence(compsMFMoNa, MSPeakLists = plists, formulas = forms)
    
    fGroupsAnnNothing <- doEstIDC(fGroupsScr)
    fGroupsAnnMF <- doEstIDC(fGroupsScr, MSPeakLists = plists, formulas = forms, compounds = compsMF)

    fGroupsAnnMoNA <- doEstIDC(fGroupsScr, MSPeakLists = plists, formulas = forms, compounds = compsMFMoNa)
    fGroupsOnlyForms <- doEstIDC(fGroupsScr, MSPeakLists = plists, formulas = forms)
    fGroupsAnnNoRT <- doEstIDC(fGroupsScrNoRT, MSPeakLists = plists, formulas = forms, compounds = compsMFMoNa)
    
    # NOTE: fully omit RT info to force IDL estimation w/out RTs
    fGroupsAnnFragNoRT <- doScreen(fGroupsScr, suspsFrag[, -"rt"], onlyHits = TRUE)
    fGroupsAnnFragNoRT <- doEstIDC(fGroupsAnnFragNoRT, MSPeakLists = plists)
    fGroupsAnnFrag <- doScreen(fGroupsScr, suspsFrag, onlyHits = TRUE)
    fGroupsAnnFrag <- doEstIDC(fGroupsAnnFrag, MSPeakLists = plists)
    
    idlFrag <- getWorkPath("fragtest.yml")
    genIDLevelRulesFile(idlFrag, exLevels = "3a|c")
    fGroupsAnnFragFormNoRT <- doScreen(fGroups, suspsFragForm[, -"rt"], onlyHits = TRUE)
    fGroupsAnnFragForm <- doEstIDC(fGroupsAnnFragFormNoRT, MSPeakLists = plists, formulas = forms,
                                   compounds = compsMF, IDFile = idlFrag)
}

getAllSuspVals <- function(ann, col)
{
    unlist(screenInfo(ann)[, getAllSuspCols(col, names(screenInfo(ann)), mergedConsensusNames(ann)), with = FALSE])
}

minIDLevel <- function(ann) min(numericIDLevel(getAllSuspVals(ann, "estIDLevel")), na.rm = TRUE)
maxIDLevel <- function(ann) max(numericIDLevel(getAllSuspVals(ann, "estIDLevel")), na.rm = TRUE)
getMinScrCol <- function(ann, col) min(getAllSuspVals(ann, col), na.rm = TRUE)
getMaxScrCol <- function(ann, col) max(getAllSuspVals(ann, col), na.rm = TRUE)

test_that("Suspect annotation works", {
    skip_if_not(hasMF)
    
    expect_snapshot_val(screenInfo(fGroupsAnnMF), "screen-ann-MF")
    
    expect_equal(minIDLevel(fGroupsAnnNothing), 5)
    expect_equal(minIDLevel(fGroupsOnlyForms), 4)
    expect_equal(minIDLevel(fGroupsAnnMF), 3)
    expect_equal(minIDLevel(fGroupsAnnFragNoRT), 3)
    expect_equal(minIDLevel(fGroupsAnnFragForm), 3)
    expect_equal(minIDLevel(fGroupsAnnMoNA), 2)
    expect_equal(minIDLevel(fGroupsAnnFrag), 1)
    
    expect_equal(fGroupsAnnFrag, doEstIDC(fGroupsAnnFrag, MSPeakLists = plists, checkFragments = "mz"))
    expect_false(isTRUE(all.equal(fGroupsAnnFrag, doEstIDC(fGroupsAnnFrag, MSPeakLists = plists, checkFragments = "formula"))))
    expect_true(all(is.na(screenInfo(fGroupsAnnMF)$annSimBoth) |
                        screenInfo(fGroupsAnnMF)$annSimBoth >= pmax(screenInfo(fGroupsAnnMF)$annSimForm, screenInfo(fGroupsAnnMF)$annSimComp, na.rm = TRUE)))
})

if (hasMF)
{
    # take fGroupsAnnNoRT: doesn't have rt in susp list, so has double hits
    selectedHitsInt <- filter(fGroupsAnnNoRT, selectHitsBy = "intensity", onlyHits = TRUE)
    selectedHitsLev <- filter(fGroupsAnnNoRT, selectHitsBy = "level", onlyHits = TRUE)
    
    fGroupsAnnNoRTFake <- makeFakeHit(fGroupsAnnNoRT)
    selectedFGroupsLev <- filter(fGroupsAnnNoRTFake, selectBestFGroups = TRUE)
}

test_that("Screen filters", {
    skip_if_not(hasMF)
    
    expect_snapshot_val(as.data.table(selectedHitsInt, collapseSuspects = NULL), "screen-ann-sel-hits_int")
    expect_snapshot_val(as.data.table(selectedHitsLev, collapseSuspects = NULL), "screen-ann-sel-hits_lev")
    expect_snapshot_val(as.data.table(selectedFGroupsLev, collapseSuspects = NULL), "screen-ann-sel-groups")
    
    # mean intensities should be increased when selecting a group for this suspect
    expect_lt(mean(as.matrix(as.data.table(fGroupsAnnNoRT, collapseSuspects = NULL)[susp_name == "2-Hydroxyquinoline",
                                                                                    getADTIntCols(analyses(fGroupsAnnNoRT)),
                                                                                    with = FALSE])),
              mean(as.matrix(as.data.table(selectedHitsInt, collapseSuspects = NULL)[susp_name == "2-Hydroxyquinoline",
                                                                                     getADTIntCols(analyses(selectedHitsInt)),
                                                                                     with = FALSE])))
    expect_gt(maxIDLevel(fGroupsAnnNoRT[, suspects = "2-Hydroxyquinoline"]),
              maxIDLevel(selectedHitsLev[, suspects = "2-Hydroxyquinoline"]))
    expect_gt(maxIDLevel(fGroupsAnnNoRTFake[, fakeDupGroup]), maxIDLevel(selectedFGroupsLev[, fakeDupGroup]))
    
    expect_lt(length(selectedHitsInt), length(fGroupsAnnNoRT))
    expect_lt(length(selectedHitsLev), length(fGroupsAnnNoRT))
    expect_lt(nrow(screenInfo(selectedFGroupsLev)), nrow(screenInfo(fGroupsAnnNoRTFake)))
    expect_length(selectedFGroupsLev, length(fGroupsAnnNoRTFake))
    
    expect_lte(maxIDLevel(filter(fGroupsAnnNoRT, maxLevel = 3)), 3)
    expect_lte(getMaxScrCol(filter(fGroupsAnnNoRT, maxFormRank = 3), "formRank"), 3)
    expect_lte(getMaxScrCol(filter(fGroupsAnnNoRT, maxCompRank = 3), "compRank"), 3)
    expect_gte(getMinScrCol(filter(fGroupsAnnNoRT, minAnnSimForm = 0.9), "annSimForm"), 0.9)
    expect_gte(getMinScrCol(filter(fGroupsAnnNoRT, minAnnSimComp = 0.9), "annSimComp"), 0.9)
    expect_gte(getMinScrCol(filter(fGroupsAnnNoRT, minAnnSimBoth = 0.9), "annSimBoth"), 0.9)
    expect_equal(getMinScrCol(filter(fGroupsAnnFrag, absMinFragMatches = 1), "maxFragMatches"), 1)
    expect_equal(getMinScrCol(filter(fGroupsAnnFragForm, absMinFragMatches = 1), "maxFragMatches"), 1)
    expect_equal(getMinScrCol(filter(fGroupsAnnFrag, relMinFragMatches = 1), "maxFragMatches"), 1)
})

if (hasMF)
{
    selectedNegHitsInt <- filter(fGroupsAnnNoRT, selectHitsBy = "intensity", onlyHits = FALSE, negate = TRUE)
    selectedNegHitsLev <- filter(fGroupsAnnNoRT, selectHitsBy = "level", onlyHits = FALSE, negate = TRUE)
    selectedNegFGroupsLev <- filter(fGroupsAnnNoRTFake, selectBestFGroups = TRUE, negate = TRUE)
}

test_that("Negated screen filters", {
    skip_if_not(hasMF)
    
    expect_snapshot_val(as.data.table(selectedNegHitsInt, collapseSuspects = NULL), "screen-ann-sel-neg-hits_int")
    expect_snapshot_val(as.data.table(selectedNegHitsLev, collapseSuspects = NULL), "screen-ann-sel-neg-hits_lev")
    expect_snapshot_val(as.data.table(selectedNegFGroupsLev, collapseSuspects = NULL), "screen-ann-sel-neg-groups")
    
    # as above, but opposite
    expect_gt(mean(as.matrix(as.data.table(fGroupsAnnNoRT, collapseSuspects = NULL)[susp_name == "2-Hydroxyquinoline",
                                                                                    getADTIntCols(analyses(fGroupsAnnNoRT)),
                                                                                    with = FALSE])),
              mean(as.matrix(as.data.table(selectedNegHitsInt, collapseSuspects = NULL)[susp_name == "2-Hydroxyquinoline",
                                                                                        getADTIntCols(analyses(selectedNegHitsInt)),
                                                                                        with = FALSE])))
    expect_lt(minIDLevel(fGroupsAnnNoRT[, suspects = "2-Hydroxyquinoline"]),
              minIDLevel(selectedNegHitsLev[, suspects = "2-Hydroxyquinoline"]))
    expect_lt(minIDLevel(fGroupsAnnNoRTFake[, fakeDupGroup]), minIDLevel(selectedNegFGroupsLev[, fakeDupGroup]))
    
    expect_setequal(screenInfo(selectedNegHitsInt)$name, screenInfo(selectedHitsInt)$name)
    expect_setequal(screenInfo(selectedNegHitsLev)$name, screenInfo(selectedHitsLev)$name)
    expect_setequal(screenInfo(selectedNegFGroupsLev)$group, screenInfo(selectedFGroupsLev)$group)
    expect_length(selectedNegFGroupsLev, length(fGroupsAnnNoRTFake))
    
    expect_gt(maxIDLevel(filter(fGroupsAnnNoRT, maxLevel = 3, negate = TRUE)), 3)
    expect_gt(getMaxScrCol(filter(fGroupsAnnNoRT, maxFormRank = 1, negate = TRUE), "formRank"), 1)
    expect_gt(getMaxScrCol(filter(fGroupsAnnNoRT, maxCompRank = 1, negate = TRUE), "compRank"), 1)
    expect_lt(getMinScrCol(filter(fGroupsAnnNoRT, minAnnSimForm = 0.9, negate = TRUE), "annSimForm"), 0.9)
    expect_lt(getMinScrCol(filter(fGroupsAnnNoRT, minAnnSimComp = 0.9, negate = TRUE), "annSimComp"), 0.9)
    expect_lt(getMinScrCol(filter(fGroupsAnnNoRT, minAnnSimBoth = 0.9, negate = TRUE), "annSimBoth"), 0.9)
    expect_true(all(is.na(screenInfo(filter(fGroupsAnnFrag, absMinFragMatches = 1, negate = TRUE))$maxFragMatches)))
    expect_true(all(is.na(screenInfo(filter(fGroupsAnnFragForm, absMinFragMatches = 1, negate = TRUE))$maxFragMatches)))
    expect_true(all(is.na(screenInfo(filter(fGroupsAnnFrag, relMinFragMatches = 1, negate = TRUE))$maxFragMatches)))
})

fGroupsEmpty <- groupFeatures(findFeatures(getTestAnaInfo(), "openms", noiseThrInt = 1E9), "openms")
suspsEmpty <- data.table(name = "doesnotexist", SMILES = "C", mz = 12, adduct = "[M+H]+")
fGroupsScrEmpty <- doScreen(fGroups, suspsEmpty)

if (hasMF)
    fGroupsScrAnnEmpty <- doEstIDC(fGroupsScrEmpty, MSPeakLists = plists, formulas = forms, compounds = compsMF)

test_that("Empty objects", {
    expect_length(doScreen(fGroupsEmpty, suspsEmpty), 0)
    expect_length(fGroupsScrEmpty, length(fGroups))
    expect_equal(nrow(as.data.table(fGroupsScrEmpty, onlyHits = TRUE)), 0)
    
    expect_equal(nrow(screenInfo(delete(fGroupsScrEmpty, j = NULL, k = NA))), 0)
    expect_equal(nrow(screenInfo(delete(fGroupsScrEmpty, j = NULL, k = function(...) TRUE))), 0)
    
    expect_length(filter(fGroupsScrEmpty, onlyHits = TRUE), 0)
    expect_length(filter(fGroupsScrEmpty, onlyHits = TRUE, negate = TRUE), length(fGroups))

    skip_if_not(hasMF)
    expect_length(fGroupsScrAnnEmpty, length(fGroups))
    expect_equal(nrow(as.data.table(fGroupsScrAnnEmpty, onlyHits = TRUE)), 0)
    expect_length(filter(fGroupsScrAnnEmpty, selectHitsBy = "intensity", onlyHits = TRUE), 0)
    expect_length(filter(fGroupsScrAnnEmpty, selectHitsBy = "level", onlyHits = TRUE), 0)
    expect_length(filter(fGroupsScrAnnEmpty, selectBestFGroups = TRUE, onlyHits = TRUE), 0)
    expect_length(filter(fGroupsScrAnnEmpty, minAnnSimForm = 0.0, onlyHits = TRUE), 0)
})

test_that("Addition works", {
    # repeated screening shouldn't change object
    expect_equal(scr, screenInfo(doScreen(fGroupsScr, susps, onlyHits = TRUE, amend = TRUE)),
                 ignore_attr = TRUE)
    expect_equal(scr, screenInfo(doScreen(fGroupsScrEmpty, susps, onlyHits = TRUE, amend = TRUE)),
                 ignore_attr = TRUE)
    expect_equal(scr, screenInfo(doScreen(doScreen(fGroups, susps[1:3]), susps[-(1:3)], onlyHits = TRUE, amend = TRUE))[order(name)],
                 ignore_attr = TRUE)
})

if (hasMF)
{
    csvSuspCols <- c("susp_name", "susp_compRank", "susp_annSimBoth", "susp_estIDLevel")
    csvSuspCols <- getAllSuspCols(csvSuspCols, names(screenInfo(fGroupsAnnNoRT)), mergedConsensusNames(fGroupsAnnNoRT))
}

test_that("reporting works", {
    skip_if_not(hasMF)
    
    expect_file(reportCSV(fGroupsAnnNoRT, getWorkPath()),
                getWorkPath(paste0(class(fGroupsAnnNoRT), ".csv")))
    checkmate::expect_names(names(fread(getWorkPath(paste0(class(fGroupsAnnNoRT), ".csv")))),
                            must.include = csvSuspCols)
    expect_file(reportPDF(fGroupsAnnNoRT, getWorkPath()), getWorkPath(paste0(class(fGroupsAnnNoRT), ".pdf")))
    # add in other annotation data to get annotation tab
    expect_reportHTML(makeReportHTML(fGroupsAnnNoRT[, 1:5], MSPeakLists = plists, formulas = forms,
                                     compounds = compsMFMoNa))

    expect_error(reportCSV(fGroupsScrAnnEmpty[, 1:10], getWorkPath()), NA)
    expect_error(reportPDF(fGroupsScrAnnEmpty[, 1:10], getWorkPath()), NA)
    expect_error(makeReportHTML(fGroupsScrAnnEmpty[, 1:10]), NA)
})

test_that("IMS worfklow", {
    suspsPos <- as.data.table(patRoonDataIMS::suspectsPos); suspsNeg <- as.data.table(patRoonDataIMS::suspectsNeg)
    
    fGroupsIMS <- getTestFGroupsIMS()
    fGroupsIMSScr <- screenSuspects(fGroupsIMS, list(suspsPos, suspsNeg), onlyHits = FALSE)
    fGroupsAM <- doAssignMobs(fGroupsIMSScr, fromSuspects = TRUE)
    fGroupsAMOnlySus <- doAssignMobs(fGroupsIMSScr, fromSuspects = TRUE, mobPeakParams = NULL)
    fGroupsAMNoSus <- doAssignMobs(fGroupsIMS)
    fGroupsAMSusPost <- screenSuspects(fGroupsAMNoSus, list(suspsPos, suspsNeg), onlyHits = FALSE)
    
    expect_snapshot_val(as.data.table(fGroupsAM, collapseSuspects = NULL), "susp-ims-am")
    expect_snapshot_val(as.data.table(fGroupsAMOnlySus, collapseSuspects = NULL), "susp-ims-am_only")
    expect_snapshot_val(as.data.table(fGroupsAMSusPost, collapseSuspects = NULL), "susp-ims-post")
    
    expect_setequal(as.data.table(fGroupsAM, features = TRUE, collapseSuspects = NULL)$mob_assign_method, c(NA, "peak", "suspect"))
    expect_setequal(as.data.table(fGroupsAMOnlySus, features = TRUE, collapseSuspects = NULL)$mob_assign_method, c(NA, "suspect"))
    expect_setequal(as.data.table(fGroupsAMSusPost, features = TRUE, collapseSuspects = NULL)$mob_assign_method, c(NA, "peak"))
    
    # check that doubly assigned suspect is not used for mob assignment
    # NOTE: it is important that the test suspect is found
    suspsDouble <- data.table(name = c("suspect1", "suspect2"), mz = suspsPos$mz[1],
                              mobility = suspsPos[["mobility_[M+H]+"]][1])
    fGroupsIMSScrDouble <- screenSuspects(fGroupsIMS[, sets = "positive"], suspsDouble, onlyHits = TRUE)
    fGroupsAMDouble <- doAssignMobs(fGroupsIMSScrDouble, fromSuspects = TRUE)
    checkmate::expect_disjunct(as.data.table(fGroupsAMDouble, features = TRUE, collapseSuspects = NULL)$mob_assign_method, "suspect")
    
    expect_error(screenSuspects(fGroupsAMNoSus, data.table(name = "test", mz = patRoonDataIMS::suspectsPos$mz[1], mobility = 1, CCS = "100;101")), "differs")
    expect_error(screenSuspects(fGroupsAMNoSus, data.table(name = "test", mz = patRoonDataIMS::suspectsPos$mz[1], mobility = "0.5;0.6", CCS = 100)), "differs")
    expect_error(screenSuspects(fGroupsAMNoSus, data.table(name = "test", mz = patRoonDataIMS::suspectsPos$mz[1], mobility = list(c(0.5, 0.6)))), "must be numeric or character")
    
    suspsPosNoAdd <- copy(suspsPos); setnames(suspsPosNoAdd, sub("_[M+H]+", "", names(suspsPosNoAdd), fixed = TRUE))
    suspsNegNoAdd <- copy(suspsNeg); setnames(suspsNegNoAdd, sub("_[M-H]-", "", names(suspsNegNoAdd), fixed = TRUE))
    expect_equal(screenInfo(fGroupsAMSusPost),
                 screenInfo(screenSuspects(fGroupsAMNoSus, list(suspsPosNoAdd, suspsNegNoAdd))), tolerance = 1E-6)
    
    suspsExp <- expandSuspMobilities(setnames(copy(suspsPos), "mobility_[M+H]+", "mobility_input"))
    scrOS <- copy(screenInfo(fGroupsAMOnlySus[IMS = TRUE][, sets = "positive"]))
    scrOS[, fg_mob := groupInfo(fGroupsAMOnlySus)[match(scrOS$group, group)]$mobility]
    expect_equal(scrOS$mobility, scrOS$fg_mob, tolerance = 1E-6)
    
    suspsNA <- copy(suspsPos)
    suspsNA[1, "mobility_[M+H]+" := NA_character_]
    suspsNA[2, "CCS_[M+H]+" := NA_character_]
    scr <- screenInfo(screenSuspects(fGroupsAMNoSus[, sets = "positive", IMS = TRUE], suspsNA))
    expect_true(all(is.na(scr[name == suspsNA$name[1]]$d_mob)))
    expect_false(any(is.na(scr[name != suspsNA$name[1]]$d_mob)))
    expect_true(all(is.na(scr[name == suspsNA$name[2]]$d_CCS)))
    expect_false(any(is.na(scr[name != suspsNA$name[2]]$d_CCS)))
    
    getWrongSusps <- function(susps, wh = "all")
    {
        suspsWrong <- copy(susps)
        fact <- withr::with_seed(20, runif(nrow(suspsWrong), min = 0.5, max = 2))
        alter <- function(x)
        {
            mapply(strsplit(x, ";"), fact, FUN = function(y, fct)
            {
                if (wh == "all" || wh <= length(y))
                {
                    y <- as.numeric(y)
                    w <- if (wh == "all") seq_along(y) else wh
                    y[w] <- y[w] * fct
                }
                paste0(y, collapse = ";")
            })
        }
        cols <- c(grep("mobility", names(suspsWrong), value = TRUE),
                  grep("CCS", names(suspsWrong), value = TRUE))
        suspsWrong[, (cols) :=  lapply(mget(cols), alter)]
        return(suspsWrong)
    }
    suspsWrongPos <- getWrongSusps(suspsPos); suspsWrongNeg <- getWrongSusps(suspsNeg)
    fGroupsIMSScrWrong <- screenSuspects(fGroupsIMS, list(suspsWrongPos, suspsWrongNeg), onlyHits = FALSE)
    fGroupsAMWrong <- doAssignMobs(fGroupsIMSScrWrong, fromSuspects = FALSE)
    fGroupsAMPostWrong <- screenSuspects(fGroupsAMNoSus, list(suspsWrongPos, suspsWrongNeg))
    expect_setequal(screenInfo(fGroupsAMWrong)$name, screenInfo(fGroupsAM)$name)
    expect_setequal(screenInfo(fGroupsAMPostWrong)$name, screenInfo(fGroupsAMSusPost)$name)
    expect_range(screenInfo(fGroupsAMWrong)$d_mob_rel, c(-2, 2))
    expect_range(screenInfo(fGroupsAMPostWrong)$d_mob_rel, c(-2, 2))
    # rel differences should be similar'ish
    expect_equal(screenInfo(fGroupsAMWrong)$d_mob_rel, screenInfo(fGroupsAMWrong)$d_CCS_rel, tolerance = 1E-3)
    expect_equal(screenInfo(fGroupsAMPostWrong)$d_mob_rel, screenInfo(fGroupsAMPostWrong)$d_CCS_rel, tolerance = 1E-3)
    expect_true(any(abs(na.omit(screenInfo(fGroupsAMWrong)$d_CCS_rel)) > 0.2))
    expect_true(any(abs(na.omit(screenInfo(fGroupsAMPostWrong)$d_CCS_rel)) > 0.2))
    
    matchTest <- function(p, rel, thr)
    {
        IMP <- getIMSMatchParams(p, relative = rel, window = thr)
        fg <- doAssignMobs(fGroupsIMSScrWrong, IMSMatchParams = IMP, fromSuspects = FALSE)
        checkmate::expect_numeric(abs(screenInfo(fg)[[getIMSMatchCol(IMP)]]), upper = thr)
    }
    matchTest("mobility", rel = FALSE, thr = 0.2)
    matchTest("mobility", rel = TRUE, thr = 0.5)
    matchTest("CCS", rel = FALSE, thr = 5)
    matchTest("CCS", rel = TRUE, thr = 0.2)
    
    matchTestPost <- function(p, rel, thr)
    {
        IMP <- getIMSMatchParams(p, relative = rel, window = thr)
        fg <- screenSuspects(fGroupsAMNoSus, list(suspsWrongPos, suspsWrongNeg), IMSMatchParams = IMP)
        checkmate::expect_numeric(abs(screenInfo(fg)[[getIMSMatchCol(IMP)]]), upper = thr)
    }
    matchTestPost("mobility", rel = FALSE, thr = 0.2)
    matchTestPost("mobility", rel = TRUE, thr = 0.5)
    matchTestPost("CCS", rel = FALSE, thr = 5)
    matchTestPost("CCS", rel = TRUE, thr = 0.2)
    
    matchTestFilter <- function(p, rel, thr, negate = FALSE)
    {
        IMP <- getIMSMatchParams(p, relative = rel, window = thr)
        fg <- filter(fGroupsAMWrong, IMSMatchParams = IMP, negate = negate)
        if (negate)
            checkmate::expect_numeric(abs(screenInfo(fg)[[getIMSMatchCol(IMP)]]), lower = thr)
        else
            checkmate::expect_numeric(abs(screenInfo(fg)[[getIMSMatchCol(IMP)]]), upper = thr)
    }
    matchTestFilter("mobility", rel = FALSE, thr = 0.2)
    matchTestFilter("mobility", rel = TRUE, thr = 0.5)
    matchTestFilter("CCS", rel = FALSE, thr = 5)
    matchTestFilter("CCS", rel = TRUE, thr = 0.2)
    matchTestFilter("mobility", rel = FALSE, thr = 0.2, negate = TRUE)
    matchTestFilter("mobility", rel = TRUE, thr = 0.5, negate = TRUE)
    matchTestFilter("CCS", rel = FALSE, thr = 5, negate = TRUE)
    matchTestFilter("CCS", rel = TRUE, thr = 0.2, negate = TRUE)
    
    suspsWrongOnePos <- getWrongSusps(suspsPos, 2); suspsWrongOneNeg <- getWrongSusps(suspsNeg, 2)
    fGroupsIMSScrWrongOne <- screenSuspects(fGroupsIMS, list(suspsWrongOnePos, suspsWrongOneNeg), onlyHits = FALSE)
    fGroupsAMWrongOne <- doAssignMobs(fGroupsIMSScrWrongOne)
    IMP <- getIMSMatchParams("mobility", window = 0.02, relative = TRUE, minMatches = 2)
    expect_true(any(grepl(";", screenInfo(fGroupsAMWrongOne)$mobility_input)))
    expect_false(any(grepl(";", screenInfo(doAssignMobs(fGroupsIMSScrWrongOne, IMSMatchParams = IMP))[!is.na(d_mob)]$mobility_input)))
    expect_false(any(grepl(";", screenInfo(filter(fGroupsAMWrongOne, IMSMatchParams = IMP))[!is.na(d_mob)]$mobility_input)))
    # NOTE: if negate==T then the IMS matching is _not_negated. Since all suspects have only one mobility or otherwise
    # only one is incorrect, the filter shouldn't remove anything.
    expect_equal(screenInfo(filter(fGroupsAMWrongOne, IMSMatchParams = modifyList(IMP, list(minMatches = 0)))),
                 screenInfo(filter(fGroupsAMWrongOne, IMSMatchParams = IMP, negate = TRUE)))
    scr <- copy(screenInfo(filter(fGroupsAM, IMSMatchParams = IMP, negate = TRUE)))
    scr[, ims_precursor_group := groupInfo(fGroupsAM)$ims_precursor_group[match(group, groupInfo(fGroupsAM)$group)]]
    scr[, matchCount := uniqueN(mobility), by = c("ims_precursor_group", "name")]
    checkmate::expect_numeric(scr[!is.na(d_mob)]$matchCount, upper = 1)
    scrPre <- screenInfo(fGroupsAMWrongOne)
    scrPost <- screenInfo(screenSuspects(fGroupsAMNoSus, list(suspsWrongOnePos, suspsWrongOneNeg)))
    expect_equal(scrPre[order(group)], scrPost[order(group)][, names(scrPre), with = FALSE], ignore_attr = TRUE)
})

test_that("sets functionality", {
    # some tests from feature groups to ensure proper subsetting/unsetting
    expect_equal(analysisInfo(unset(fGroupsScr, "positive"), TRUE), getTestAnaInfoPos(getTestAnaInfoAnn()),
                 ignore_attr = TRUE)
    expect_equal(analysisInfo(fGroupsScr[, sets = "positive"], FALSE)[, -"set"], getTestAnaInfoPos(getTestAnaInfoAnn()),
                 ignore_attr = TRUE)
    expect_setequal(unique(annotations(fGroupsScr)$adduct), c("[M+H]+", "[M-H]-"))
    expect_equal(fGroupsScr, fGroupsScr[, sets = sets(fGroupsScr)])
    expect_length(fGroupsScr[, sets = character()], 0)
    expect_equal(sets(filter(fGroupsScr, sets = "positive", negate = TRUE)), "negative")
})

fGroupsNS <- getTestFGroupsNS(getTestAnaInfoAnnNS(), noiseThrInt = 1E4)
getScrInfoNS <- function(susps, ...) screenInfo(doScreen(fGroupsNS, susps, onlyHits = TRUE, ...))
suspsPos <- as.data.table(patRoonData::suspectsPos)
# Aldicarb: has different adduct.
suspsPos <- suspsPos[name %in% fread(getMFTestDBPath())$Name | name == "Aldicarb"]
suspsPos[, adduct := fifelse(name == "Aldicarb", "[M+Na]+", "[M+H]+")]
test_that("set unsupported functionality", {
    # adduct argument
    # UNDONE: do something with selectIons?
    expect_equal_scr(getScrInfoNS(suspsPos[name == "Aldicarb"]),
                     getScrInfoNS(suspsPos[name == "Aldicarb", -"adduct"], adduct = "[M+Na]+"))
})

getTQAnalytes <- function(path)
{
    ret <- fread(path)[["Analyte Name"]]
    return(ret[nzchar(ret)]) # omit first empty line
}

TQFile <- file.path(getTestDataPath(), "GlobalResults-TASQ-pos.csv")
fGroupsTQ <- importFeatureGroups(TQFile, "brukertasq", getTestAnaInfo(), clusterRTWindow = 14) # HACK: increase RT window a bit to avoid split groups
TQFileNoRT <- file.path(getTestDataPath(), "GlobalResults-TASQ_noRT-pos.csv")
fGroupsTQNoRT <- importFeatureGroups(TQFileNoRT, "brukertasq", getTestAnaInfo())
fGroupsTQNoRT <- filter(fGroupsTQNoRT, blankThreshold = 5, removeBlanks = TRUE)

test_that("TASQ import works", {
    expect_equal(unique(getTQAnalytes(TQFile)), names(fGroupsTQ))
    expect_snapshot_val(groupTable(fGroupsTQ), "susp-tasq")
    expect_snapshot_val(groupInfo(fGroupsTQ), "susp-tasq-gi")
    expect_snapshot_show(fGroupsTQ, "susp-tasq")
    
    expect_lt(length(unique(getTQAnalytes(TQFileNoRT))), length(fGroupsTQNoRT))
    expect_snapshot_val(groupTable(fGroupsTQNoRT), "susp-tasq-nort")
    expect_snapshot_val(groupInfo(fGroupsTQNoRT), "susp-tasq-nort-gi")
    expect_snapshot_show(fGroupsTQNoRT, "susp-tasq-nort")
})
