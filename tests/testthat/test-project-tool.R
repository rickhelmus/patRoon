# SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

testBaseDir <- getWorkPath("test-np")
defaultTestDir <- file.path(testBaseDir, "default")
suspectsPaths <- list(
    pos = getWorkPath("suspects_pos.csv"),
    neg = getWorkPath("suspects_neg.csv"),
    istd_pos = getWorkPath("istds_pos.csv"),
    istd_neg = getWorkPath("istds_neg.csv")
)

defaultSettings <- list(
    general = defaultGeneralSettings(defaultTestDir),
    analyses = defaultAnalysesSettings(),
    preTreatment = defaultPreTreatSettings(),
    features = defaultFeaturesSettings(),
    annotations = defaultAnnotationSettings(),
    TPs = defaultTPSettings(),
    report = defaultReportSettings()
)

# HACK: make sure these following Shiny update functions correctly set their data with testServer()
doShinyUpdate <- function(session, inputId, value)
{
    # printf("Updating %s to %s\n", inputId, value)
    if (!is.null(value)) # NULL if something else than the value was updated
        do.call(session$setInputs, setNames(list(value), inputId))
}
local_mocked_bindings(
    updateCheckboxGroupInput = function(session, inputId, label = NULL, choices = NULL, selected = NULL, ...)
    {
        doShinyUpdate(session, inputId, selected)
    },
    updateCheckboxInput = function(session, inputId, label = NULL, value = NULL)
    {
        doShinyUpdate(session, inputId, value)
    },
    updateSelectInput = function(session, inputId, label = NULL, choices = NULL, selected = NULL)
    {
        doShinyUpdate(session, inputId, selected)
    },
    updateRadioButtons = function(session, inputId, label = NULL, choices = NULL, selected = NULL, ...)
    {
        doShinyUpdate(session, inputId, selected)
    },
    updateTextInput = function(session, inputId, label = NULL, value = NULL, ...)
    {
        doShinyUpdate(session, inputId, value)
    }
)

settingsFile <- getWorkPath("project_settings.yml")
local_mocked_bindings(
    selectFile = function(...) settingsFile,
    initializeProject = function(...) NULL,
    openProject = function(...) NULL,
    .package = "rstudioapi"
)

makeNewProj <- function(settings, CCSCalib = "", aid = list())
{
    doCreateProject(CCSCalib, aid, settings, noDate = TRUE)
    return(file.path(settings$general$destination, settings$general$scriptFile))
}

defaultCode <- makeNewProj(defaultSettings)

modifyDefSettings <- function(general = NULL, analyses = NULL, preTreatment = NULL,
                              features = NULL, annotations = NULL, TPs = NULL, report = NULL)
{
    settings <- defaultSettings
    if (!is.null(general))
        settings$general <- modifyList(settings$general, general)
    if (!is.null(analyses))
        settings$analyses <- modifyList(settings$analyses, analyses)
    if (!is.null(preTreatment))
    {
        # HACK: don't try to change steps with modifyList(), gives errors
        ptNoSteps <- preTreatment[names(preTreatment) != "steps"]
        settings$preTreatment <- modifyList(settings$preTreatment, ptNoSteps)
        if (!is.null(preTreatment[["steps"]]))
            settings$preTreatment$steps <- copy(preTreatment$steps)
    }
    if (!is.null(features))
        settings$features <- modifyList(settings$features, features)
    if (!is.null(annotations))
        settings$annotations <- modifyList(settings$annotations, annotations)
    if (!is.null(TPs))
        settings$TPs <- modifyList(settings$TPs, TPs)
    if (!is.null(report))
        settings$report <- modifyList(settings$report, report)
    
    return(settings)
}

testNewProj <- function(..., name, CCSCalib = "", aid = list())
{
    settings <- modifyDefSettings(...)
    path <- file.path(testBaseDir, name)
    diffp <- file.path(path, "process.diff")
    
    announce_snapshot_file(path, name = name)
    
    # verify that the settings are correctly stored/loaded
    testServer(newProjectServer(path), {
        writeProjectSettings(settings, settingsFile)
        session$setInputs("general-loadParams" = 1)
        session$flushReact()
        
        unlink(settingsFile)
        session$setInputs("general-saveParams" = 1)
        session$flushReact()
        expect_equal(readProjectSettings(settingsFile, path), settings)
    })
    
    unlink(path, recursive = TRUE)
    settings$general$destination <- path
    scriptFile <- makeNewProj(settings, CCSCalib, aid)
    
    # generated script must be valid R code
    expect_silent(parse(scriptFile))
    
    # diffobj package is used to create diffs so we don't need snapshot whole scripts for each test
    # UNDONE: this seems to slow down things, at least on macOS --> disabled for now
    # cat(as.character(diffobj::diffFile(file.path(defaultTestDir, "process.R"), file.path(path, settings$general$scriptFile),
    #                                    pager = "off", format = "raw", mode = "unified", rds = FALSE, disp.width = 200)),
    #                  file = diffp, sep = "\n")
    # expect_snapshot_file(diffp, name = name, cran = TRUE)
    
    expect_snapshot_file(scriptFile, name = paste0(name, ".R"), cran = TRUE, transform = function(inp)
    {
        inp <- gsub(patRoonData::exampleDataPath("positive"), "<EXAMPLE_DATA_PATH_POS>", inp, fixed = TRUE)
        inp <- gsub(patRoonData::exampleDataPath("negative"), "<EXAMPLE_DATA_PATH_NEG>", inp, fixed = TRUE)
        inp <- gsub(patRoonDataIMS::exampleDataPath("positive"), "<EXAMPLE_DATA_PATH_IMS_POS>", inp, fixed = TRUE)
        inp <- gsub(patRoonDataIMS::exampleDataPath("negative"), "<EXAMPLE_DATA_PATH_IMS_NEG>", inp, fixed = TRUE)
        wh <- grepl("path_centroid", inp)
        inp[wh] <- gsub("\ +", " ", inp[wh]) # remove extra spaces in embedded anaInfo tab for better comparability
        inp <- gsub(getWorkPath(), "<WORK_PATH>", inp, fixed = TRUE)
        return(inp)
    })

    if (settings$general$interface == "workflow")
    {
        # UI settings should be transferred to param objects exported under ./config
        params <- settingsToParamsP(settings, CCSCalib)
        cfgDir <- file.path(path, "config")
        expFiles <- file.path(cfgDir, sapply(params, \(p) p@subDir), paste0(sapply(params, \(p) p@baseName), ".R"))
        expect_setequal(list.files(cfgDir, recursive = TRUE, full.names = TRUE), expFiles)
        sortL <- function(l) { n <- names(l); if (is.null(n)) l else l[order(n)] }
        for (p in params)
        {
            f <- file.path(cfgDir, p@subDir, paste0(p@baseName, ".R"))
            expect_silent(parse(f)) # file should be valid R code
            imp <- importParam("R", f) # round-trip: exported values should be picked up again
            expect_s4_class(imp, class(p)[[1]])
            # compare with defaults filled and order-insensitive: export stores unset defaults as .default()
            # markers and may reorder regular vs advanced params
            expect_equal(sortL(as.list(imp)), sortL(as.list(p)))
            
            # end-to-end: param constructors auto-import exported values from ./config
            imp2 <- new(class(p)[[1]], configDir = cfgDir)
            expect_equal(sortL(as.list(imp2)), sortL(as.list(p)))
        }
    }

    if (settings$analyses$generateAnaInfo == "table")
    {
        checkCols <- c("analysis", "replicate", "blank", "path_centroid")
        if (settings$analyses$analysisTableFileType == "CSV")
        {
            checkAnaF <- function(f, t)
            {
                expect_equal(fread(file.path(path, f), select = checkCols), t[, checkCols, with = FALSE])
            }
            if (settings$general$ionization == "positive")
                checkAnaF(settings$analyses$analysisTableFileCSV, aid$positive)
            else if (settings$general$ionization == "negative")
                checkAnaF(settings$analyses$analysisTableFileCSV, aid$negative)
            else if (settings$general$ionization == "both")
            {
                checkAnaF(settings$analyses$analysisTableFileCSVPos, aid$positive)
                checkAnaF(settings$analyses$analysisTableFileCSVNeg, aid$negative)
            }
        }
        else if (settings$analyses$analysisTableFileType == "R")
        {
            checkAnaF <- function(f, t)
            {
                expect_equal(eval(parse(file.path(path, f)))[, checkCols], as.data.frame(t)[, checkCols])
            }
            if (settings$general$ionization == "positive")
                checkAnaF(settings$analyses$analysisTableFileR, aid$positive)
            else if (settings$general$ionization == "negative")
                checkAnaF(settings$analyses$analysisTableFileR, aid$negative)
            else if (settings$general$ionization == "both")
            {
                checkAnaF(settings$analyses$analysisTableFileRPos, aid$positive)
                checkAnaF(settings$analyses$analysisTableFileRNeg, aid$negative)
            }
        }
    }
}

test_that("Default settings", {
    expect_snapshot_file(file.path(defaultTestDir, "process.R"), name = "default_process.R", cran = TRUE,
                         transform = \(inp) gsub(getWorkPath(), "<WORK_PATH>", inp, fixed = TRUE))
    expect_snapshot_file(file.path(defaultTestDir, "report.yml"), name = "default_report.yml", cran = TRUE)
    expect_snapshot_file(file.path(defaultTestDir, "limits.yml"), name = "default_limits.yml", cran = TRUE)
})

test_that("General settings", {
    # NOTE: ionization pos/neg will not change the default script --> test it in later cases where it does
    testNewProj(general = list(ionization = "both"), name = "general-sets")
    testNewProj(general = list(IMS = list(mode = "direct")), features = list(featAlgo = "piek", fGroupsAlgo = "Greedy"),
                name = "general-ims_direct")
    testNewProj(general = list(IMS = list(mode = "post")), name = "general-ims_post")
    
    testNewProj(general = list(IMS = list(mode = "post", CCSMethod = "agilent", limits = "agilent")),
                name = "general-ims_post_agilent")
    expect_equal(readYAML(file.path(testBaseDir, "general-ims_post_agilent", "limits.yml"))$general$IMS, "agilent")
})

test_that("Analysis settings", {
    aid <- list(positive = makeDT(patRoonData::exampleAnalysisInfo("positive")),
                negative = makeDT(patRoonData::exampleAnalysisInfo("negative")))
    aid$positive$type <- aid$negative$type <- "centroid"
    
    testNewProj(analyses = list(generateAnaInfo = "example"), name = "analysis-example")
    
    testNewProj(analyses = list(generateAnaInfo = "table", analysisTableFileType = "CSV"), aid = aid,
                name = "analysis-tab_csv_pos")
    testNewProj(general = list(ionization = "negative"),
                analyses = list(generateAnaInfo = "table", analysisTableFileType = "CSV"), aid = aid,
                name = "analysis-tab_csv_neg")
    testNewProj(general = list(ionization = "both"),
                analyses = list(generateAnaInfo = "table", analysisTableFileType = "CSV"), aid = aid,
                name = "analysis-tab_csv_both")
    
    testNewProj(analyses = list(generateAnaInfo = "table", analysisTableFileType = "R"), aid = aid,
                name = "analysis-tab_R_pos")
    testNewProj(general = list(ionization = "negative"),
                analyses = list(generateAnaInfo = "table", analysisTableFileType = "R"), aid = aid,
                name = "analysis-tab_R_neg")
    testNewProj(general = list(ionization = "both"),
                analyses = list(generateAnaInfo = "table", analysisTableFileType = "R"), aid = aid,
                name = "analysis-tab_R_both")
    
    testNewProj(analyses = list(generateAnaInfo = "table", analysisTableFileType = "embedded"), aid = aid,
                name = "analysis-tab_emb_pos")
    testNewProj(general = list(ionization = "negative"),
                analyses = list(generateAnaInfo = "table", analysisTableFileType = "embedded"), aid = aid,
                name = "analysis-tab_emb_neg")
    testNewProj(general = list(ionization = "both"),
                analyses = list(generateAnaInfo = "table", analysisTableFileType = "embedded"), aid = aid,
                name = "analysis-tab_emb_both")
    
    testNewProj(analyses = list(generateAnaInfo = "dynamic", genAnaInfoDynRaw = "raw"), name = "analysis-dyn_raw_only")
    testNewProj(analyses = list(generateAnaInfo = "dynamic", genAnaInfoDynRaw = "raw",
                                genAnaInfoDynCentroid = "centroid", genAnaInfoDynIMS = "ims",
                                genAnaInfoDynProfile = "profile"),
                name = "analysis-dyn")
    testNewProj(general = list(ionization = "both"),
                analyses = list(generateAnaInfo = "dynamic",
                                genAnaInfoDynRawPos = "rawpos",
                                genAnaInfoDynRawNeg = "rawneg",
                                genAnaInfoDynCentroidPos = "centroidpos",
                                genAnaInfoDynCentroidNeg = "centroidneg",
                                genAnaInfoDynIMSPos = "imspos",
                                genAnaInfoDynIMSNeg = "imsneg",
                                genAnaInfoDynProfilePos = "profilepos",
                                genAnaInfoDynProfileNeg = "profileneg"),
                name = "analysis-dyn_sets")
})

test_that("Pre-treatment settings", {
    testNewProj(preTreatment = list(
        steps = rbindlist(list(
            # just try to cover most algos with some formats
            data.table(algorithm = "pwiz", from = joinConvTypeFormat("raw", "thermo"),
                       to = joinConvTypeFormat("centroid", "mzML")),
            data.table(algorithm = "openms", from = joinConvTypeFormat("centroid", "mzML"),
                       to = joinConvTypeFormat("centroid", "mzXML")),
            data.table(algorithm = "bruker", from = joinConvTypeFormat("raw", "bruker"),
                       to = joinConvTypeFormat("profile", "mzML")),
            data.table(algorithm = "imscollapse", from = joinConvTypeFormat("ims", "mzML"),
                       to = joinConvTypeFormat("centroid", "mzML")),
            data.table(algorithm = "timsconvert", from = joinConvTypeFormat("raw", "bruker_ims"),
                       to = joinConvTypeFormat("profile", "mzML"))
        ))),
        name = "pretreatment-steps"
    )
    testNewProj(preTreatment = list(brukerCalib = list(enabled = TRUE, method = "method")),
                name = "pretreatment-bruker_calib")
    testNewProj(general = list(ionization = "both"),
                preTreatment = list(brukerCalib = list(enabled = TRUE, methodPos = "method-pos",
                                                       methodNeg = "method-neg")),
                name = "pretreatment-bruker_calib_sets")
})

test_that("Feature settings", {
    testNewProj(features = list(featAlgo = "XCMS"), name = "features-xcms")
    testNewProj(features = list(featAlgo = "enviPick"), name = "features-envipick")
    testNewProj(features = list(featAlgo = "KPIC2"), name = "features-kpic2")
    testNewProj(features = list(featAlgo = "SIRIUS"), name = "features-sirius")
    testNewProj(features = list(featAlgo = "Bruker"), name = "features-bruker")
    
    testNewProj(features = list(featAlgo = "piek"), name = "features-piek")
    testNewProj(features = list(featAlgo = "piek", piekParams = list(peaksAlgo = "openms")),
                name = "features-piek_openms")
    testNewProj(features = list(featAlgo = "piek", piekParams = list(filter = "suspects",
                                                                     suspects = list(single = "suspects"))),
                name = "features-piek_suspects")
    testNewProj(general = list(ionization = "both"),
                features = list(featAlgo = "piek",
                                piekParams = list(filter = "suspects",
                                                  suspects = list(sets = list(pos = "suspects-pos",
                                                                              neg = "suspects-neg")))),
                name = "features-piek_suspects_sets")
    testNewProj(features = list(featAlgo = "piek", piekParams = list(filter = "ms2")), name = "features-piek_ms2")
    testNewProj(general = list(IMS = list(mode = "direct")),
                features = list(featAlgo = "piek", fGroupsAlgo = "Greedy"), name = "features-piek_dma")
    testNewProj(general = list(IMS = list(mode = "direct", CCSMethod = "agilent", limits = "agilent")),
                features = list(featAlgo = "piek", fGroupsAlgo = "Greedy"), name = "features-piek_dma_agilent")
    testNewProj(general = list(IMS = list(mode = "direct")),
                features = list(featAlgo = "piek", piekParams = list(filter = "ms2"), fGroupsAlgo = "Greedy"),
                name = "features-piek_dma_ms2")
    testNewProj(general = list(IMS = list(mode = "direct")),
                features = list(featAlgo = "piek", piekParams = list(filter = "ms2", filterIMS = "ms2"),
                                fGroupsAlgo = "Greedy"), name = "features-piek_dma_ms2_ms2")
    
    testNewProj(features = list(fGroupsAlgo = "XCMS"), name = "features-fgroups-xcms")
    testNewProj(features = list(fGroupsAlgo = "KPIC2"), name = "features-fgroups-kpic2")
    testNewProj(features = list(fGroupsAlgo = "SIRIUS"), name = "features-fgroups-sirius")
    testNewProj(features = list(fGroupsAlgo = "Greedy"), name = "features-fgroups-greedy")
    
    testNewProj(general = list(IMS = list(mode = "post")),
                features = list(IMSPeaksMob = "xcms", IMSPeaksChrom = "envipick"), name = "features-ims_peak")
    
    testNewProj(features = list(suspects = list(single = "suspects")), name = "features-suspects")
    testNewProj(features = list(featAlgo = "piek", piekParams = list(filter = "suspects",
                                                                     suspects = list(single = "")),
                                suspects = list(single = "suspects")), name = "features-suspects_eic")
    testNewProj(features = list(featAlgo = "piek", piekParams = list(filter = "suspects",
                                                                     suspects = list(single = "suspectsEIC")),
                                suspects = list(single = "suspects")), name = "features-suspects_eic_suspects")
    testNewProj(general = list(ionization = "both"),
                features = list(suspects = list(sets = list(pos = "suspectsPos", neg = "suspectsNeg"))),
                name = "features-suspects_sets")
    testNewProj(general = list(ionization = "both"),
                features = list(featAlgo = "piek",
                                piekParams = list(filter = "suspects",
                                                  suspects = list(sets = list(pos = "suspectsEICPos", 
                                                                                 neg = "suspectsEICNeg"))),
                                suspects = list(sets = list(pos = "suspectsPos", neg = "suspectsNeg"))),
                name = "features-suspects_sets_eic_suspects")
    testNewProj(features = list(exSuspList = TRUE), name = "features-suspects_ex")
    testNewProj(general = list(ionization = "both"), features = list(exSuspList = TRUE),
                name = "features-suspects_sets_ex")
    
    testNewProj(general = list(IMS = list(mode = "direct")),
                features = list(featAlgo = "piek", fGroupsAlgo = "Greedy", exSuspList = TRUE, IMSSuspCCSPred = "c3sdb"),
                name = "features-ims_susp_pred")
    testNewProj(general = list(ionization = "both", IMS = list(mode = "direct")),
                features = list(featAlgo = "piek", fGroupsAlgo = "Greedy", exSuspList = TRUE, IMSSuspCCSPred = "c3sdb"),
                name = "features-ims_susp_pred_sets")
    
    testNewProj(features = list(fGroupsAdv = list(preIntThr = 3E5, intThr = 3E6, repAbundance = 0.5,
                                                  maxRepRSD = 0.25, blankThr = 10, removeBlanks = FALSE,
                                                  retention = c(60, 10000), mz = c(10, 1000))),
                name = "features-filters")
    
    testNewProj(features = list(fGroupsAdv = list(featNorm = "istd", ISTDLists = list(single = "istd"))),
                name = "features-norm_istd")
    testNewProj(general = list(ionization = "both"),
                features = list(fGroupsAdv = list(featNorm = "istd",
                                                  ISTDLists = list(sets = list(pos = "istd-pos", neg = "istd-neg")))),
                name = "features-norm_istd_sets")
    testNewProj(features = list(fGroupsAdv = list(featNorm = "istd")),
                name = "features-norm_istd_ex")
    testNewProj(features = list(fGroupsAdv = list(featNorm = "tic", groupNorm = TRUE)),
                name = "features-norm_tic_group")
})

test_that("annotation settings", {
    testNewProj(annotations = list(componAlgo = "RAMClustR"), name = "annotations-compon_rc")
    testNewProj(annotations = list(componAlgo = "CAMERA", selectIons = FALSE),
                name = "annotations-compon_camera_nosel")
    testNewProj(annotations = list(componAlgo = "net"), name = "annotations-compon_net")
    testNewProj(annotations = list(componAlgo = "net", annotateISF = TRUE), name = "annotations-compon_net-mspl")
    
    testNewProj(annotations = list(formulasAlgo = "GenForm"), name = "annotations-formulas_genform")
    testNewProj(annotations = list(formulasAlgo = "GenForm", deconvMSPL = TRUE), name = "annotations-deconv_mspl")
    testNewProj(annotations = list(formulasAlgo = "SIRIUS", estIDConf = character()),
                name = "annotations-formulas_sirius_noann")
    
    testNewProj(annotations = list(compoundsAlgo = "MetFrag"), name = "annotations-compounds_metfrag")
    testNewProj(annotations = list(compoundsAlgo = "SIRIUS", estIDConf = character()),
                name = "annotations-compounds_sirius_noann")
    testNewProj(annotations = list(compoundsAlgo = "Library", MSLibraryPath = "lib", MSLibraryFormat = "json"),
                name = "annotations-compounds_library")
    
    testNewProj(general = list(IMS = list(mode = "post", CCSMethod = "bruker")),
                annotations = list(compoundsAlgo = "MetFrag", compCCSPred = "c3sdb"),
                name = "annotations-compounds_ims_conv_pred")
    
    testNewProj(features = list(exSuspList = TRUE),
                annotations = list(formulasAlgo = "GenForm", compoundsAlgo = "MetFrag"),
                name = "annotations-susp_ann")
})

test_that("TP settings", {
    testNewProj(TPs = list(TPsAlgo = "logic"), name = "tp-logic")
    testNewProj(TPs = list(TPsAlgo = "biotransformer", TPGenInput = "suspects", TPSuspectList = "suspects"),
                name = "tp-biotransformer_suspects")
    testNewProj(annotations = list(compoundsAlgo = "MetFrag"),
                TPs = list(TPsAlgo = "biotransformer", TPGenInput = "suspects", TPSuspectList = "suspects",
                           TPDoMFDB = TRUE), name = "tp-biotransformer_mfdb")
    testNewProj(annotations = list(compoundsAlgo = "MetFrag"),
                TPs = list(TPsAlgo = "biotransformer", TPGenInput = "suspects", TPSuspectList = "suspects",
                           TPDoMFDB = FALSE), name = "tp-biotransformer_no_mfdb")
    testNewProj(general = list(IMS = list(mode = "direct")),
                features = list(featAlgo = "piek", fGroupsAlgo = "Greedy"),
                annotations = list(compoundsAlgo = "MetFrag"),
                TPs = list(TPsAlgo = "biotransformer", TPGenInput = "suspects", TPSuspectList = "suspects",
                           suspCCSPred = "c3sdb"),
                name = "tp-biotransformer_ims")
    testNewProj(features = list(exSuspList = TRUE),
                TPs = list(TPsAlgo = "cts", TPGenInput = "screening"), name = "tp-cts_scr")
    testNewProj(TPs = list(TPsAlgo = "library", TPGenInput = "all"), name = "tp-library")
    testNewProj(annotations = list(formulasAlgo = "GenForm"),
                TPs = list(TPsAlgo = "ann_form", TPGenInput = "suspects", TPSuspectList = "suspects"),
                name = "tp-ann_form")
    testNewProj(annotations = list(compoundsAlgo = "MetFrag"),
                TPs = list(TPsAlgo = "ann_comp", TPGenInput = "suspects", TPSuspectList = "suspects"),
                name = "tp-ann_comp")
})

test_that("Report settings", {
    testNewProj(report = list(reportGen = c("HTML", "legacy"), reportLegacy = c("CSV", "PDF")),
                name = "report-html_legacy_csv_pdf")
})

test_that("Workflow interface: UI settings exported as param config files", {
    # default settings + custom feature group filters, to check that UI values end up in the exported params
    testNewProj(general = list(interface = "workflow"),
                features = list(fGroupsAdv = list(preIntThr = 3E5, intThr = 3E6, repAbundance = 0.5,
                                                  maxRepRSD = 0.25, blankThr = 10, removeBlanks = FALSE,
                                                  retention = c(60, 10000), mz = c(10, 1000))),
                name = "wf-default")
    testNewProj(general = list(interface = "workflow", IMS = list(mode = "post", CCSMethod = "bruker")),
                features = list(featAlgo = "piek", fGroupsAlgo = "Greedy", exSuspList = TRUE, IMSSuspCCSPred = "c3sdb"),
                annotations = list(componAlgo = "net", annotateISF = TRUE, formulasAlgo = "GenForm",
                                   compoundsAlgo = "MetFrag", compCCSPred = "c3sdb"),
                TPs = list(TPsAlgo = "biotransformer", TPGenInput = "suspects", TPSuspectList = "suspects",
                           TPDoMFDB = TRUE, suspCCSPred = "c3sdb"),
                report = list(reportGen = c("HTML", "legacy"), reportLegacy = c("CSV", "PDF")),
                name = "wf-full")
    # sets workflow: workflowSet + dual polarity paths + ISTD normalization
    testNewProj(general = list(interface = "workflow", ionization = "both"),
                features = list(suspects = list(sets = list(pos = "suspectsPos", neg = "suspectsNeg")),
                                fGroupsAdv = list(featNorm = "istd",
                                                  ISTDLists = list(sets = list(pos = "istd-pos", neg = "istd-neg")))),
                name = "wf-sets_istd")
    aid <- as.data.table(patRoonData::exampleAnalysisInfo("positive"))
    aid[, type := "centroid"]
    aid <- list(positive = aid)
    # pre-treatment steps + CSV anaInfo table + direct IMS (piek/Greedy required) + agilent calibrant
    testNewProj(general = list(interface = "workflow", IMS = list(mode = "direct", CCSMethod = "agilent", limits = "agilent")),
                features = list(featAlgo = "piek", fGroupsAlgo = "Greedy"),
                analyses = list(generateAnaInfo = "table", analysisTableFileType = "CSV"),
                preTreatment = list(steps = data.table(
                    algorithm = c("pwiz", "timsconvert"),
                    from = c(joinConvTypeFormat("raw", "thermo"), joinConvTypeFormat("raw", "bruker_ims")),
                    to = c(joinConvTypeFormat("centroid", "mzML"), joinConvTypeFormat("profile", "mzML")))),
                aid = aid,
                CCSCalib = "calibrant.d",
                name = "wf-pretreat_direct_agilent")
    # TP screening from screening results (amendScrForTPs) + embedded anaInfo
    testNewProj(general = list(interface = "workflow"),
                features = list(exSuspList = TRUE),
                analyses = list(generateAnaInfo = "table", analysisTableFileType = "embedded"),
                TPs = list(TPsAlgo = "cts", TPGenInput = "screening"),
                aid = aid,
                name = "wf-tp_amend_emb")

    # snapshot one exported config file to guard the "R" export format (strip volatile timestamp)
    expect_snapshot_file(file.path(testBaseDir, "wf-full", "config", "featgroups", "filter_featgroups.R"),
                         name = "wf-full_filter_featgroups.R", cran = TRUE,
                         transform = \(inp) {
                             inp <- gsub(getWorkPath(), "<WORK_PATH>", inp, fixed = TRUE)
                             gsub("as\\.POSIXct\\(\"[^\"]+\"\\)", "as.POSIXct(\"<DATE>\")", inp)
                         })
})

test_that("Old setting conversion", {
    expect_snapshot(readProjectSettings(file.path(getTestDataPath(), "newProject-23.yml"), defaultTestDir),
                    cran = TRUE, transform = function(inp)
                    {
                        inp <- gsub(getWorkPath(), "<WORK_PATH>", inp, fixed = TRUE)
                        return(inp)
                    })
})
