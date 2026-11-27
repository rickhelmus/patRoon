# SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

#' @include param.R
NULL

settingsToParamsP <- function(settings, CCSCalibrant = NULL)
{
    ionization <- settings$general$ionization
    IMS <- settings$general$IMS
    settingsFeat <- settings$features
    settingsAnn <- settings$annotation
    settingsTP <- settings$TPs
    settingsPre <- settings$preTreatment

    # same conditionals as getScriptCodeP()
    doSusps <- settingsFeat$exSuspList || (ionization != "both" && nzchar(settingsFeat$suspects$single)) ||
        (ionization == "both" && nzchar(settingsFeat$suspects$sets$pos))
    doFGNorm <- settingsFeat$fGroupsAdv$featNorm != "none" || settingsFeat$fGroupsAdv$groupNorm
    doTPs <- nzchar(settingsTP$TPsAlgo)
    doTPsStructScr <- doTPs && settingsTP$TPsAlgo %in% c("biotransformer", "cts", "library")
    doTPsAnn <- doTPs && settingsTP$TPsAlgo %in% c("ann_form", "ann_comp")
    amendScrForTPs <- doSusps && doTPsStructScr && settingsTP$TPGenInput == "screening"
    doFormAnn <- nzchar(settingsAnn$formulasAlgo); doCompAnn <- nzchar(settingsAnn$compoundsAlgo)
    doIDConf <- (doSusps && "suspects" %in% settingsAnn$estIDConf && (doFormAnn || doCompAnn)) ||
        (doFormAnn && "formulas" %in% settingsAnn$estIDConf) ||
        (doCompAnn && "compounds" %in% settingsAnn$estIDConf)

    params <- list()
    addParam <- function(className, ...)
    {
        if (is.null(className))
            return(invisible(NULL))
        obj <- do.call(new, c(list(Class = className), list(configDir = NULL), list(...)))
        params[[class(obj)[[1]]]] <<- obj
        return(invisible(NULL))
    }
    
    # UI peak algorithm selections -> algorithm argument values of getDefPeakParams()
    mapPeakAlgoP <- function(a)
    {
        switch(a,
               OpenMS = "openms",
               XCMS = "xcms3",
               xcms = "xcms3",
               enviPick = "envipick",
               piek = "piek",
               tolower(a))
    }

    # features + grouping: UI algorithm selections mapped inline to their param class names (algorithms
    # without a P param class, eg Bruker DataAnalysis feature finding, yield NULL and keep hard-coded
    # defaults in the generated script)
    featClass <- switch(settingsFeat$featAlgo,
                        OpenMS = "FeaturesOpenMSParam",
                        XCMS = "FeaturesXCMS3Param",
                        enviPick = "FeaturesEnviPickParam",
                        SIRIUS = "FeaturesSIRIUSParam",
                        KPIC2 = "FeaturesKPIC2Param",
                        piek = "FeaturesPiekParam",
                        NULL)
    if (!is.null(featClass))
    {
        if (settingsFeat$featAlgo == "piek")
        {
            mmz <- settingsFeat$piekParams$filter; mims <- settingsFeat$piekParams$filterIMS
            eicArgs <- list(filter = mmz)
            if (IMS$mode == "direct")
                eicArgs$filterIMS <- mims
            addParam(featClass,
                     IMS = if (IMS$mode != "none") IMS$mode == "direct" else FALSE,
                     genEICParams = do.call(getPiekEICParams, c(eicArgs, list(IMS = IMS$limits))),
                     peakParams = getDefPeakParams("chrom", mapPeakAlgoP(settingsFeat$piekParams$peaksAlgo)))
        }
        else if (settingsFeat$featAlgo == "OpenMS")
            addParam(featClass, noiseThrInt = 1000, chromSNR = 3, chromFWHM = 5, minFWHM = 1, maxFWHM = 30)
        else if (settingsFeat$featAlgo == "KPIC2")
            addParam(featClass, kmeans = TRUE, level = 1000)
        else
            addParam(featClass)
    }

    groupClass <- switch(settingsFeat$fGroupsAlgo,
                         OpenMS = "FeatureGroupsOpenMSParam",
                         XCMS3 = "FeatureGroupsXCMS3Param",
                         KPIC2 = "FeatureGroupsKPIC2Param",
                         SIRIUS = "FeatureGroupsSIRIUSParam",
                         Greedy = "FeatureGroupsGreedyParam",
                         NULL)
    if (!is.null(groupClass))
    {
        if (settingsFeat$fGroupsAlgo == "Greedy")
            # NOTE: keep all four weights named, otherwise constructive drops the names on export
            addParam(groupClass, scoreWeights = c(retention = 1, mz = 1, mobility = 1, intensity = 1))
        else
            addParam(groupClass)
    }

    # feature group filtering: map fGroupsAdv (same mapping as the legacy generator)
    retRange <- settingsFeat$fGroupsAdv$retention
    if (all(retRange == 0)) retRange <- NULL else if (retRange[2] == 0) retRange[2] <- Inf
    mzRange <- settingsFeat$fGroupsAdv$mz
    if (all(mzRange == 0)) mzRange <- NULL else if (mzRange[2] == 0) mzRange[2] <- Inf
    addParam("FilterFeatGroupsParam",
             preAbsMinIntensity = zeroToNULL(settingsFeat$fGroupsAdv$preIntThr),
             absMinIntensity = zeroToNULL(settingsFeat$fGroupsAdv$intThr),
             relMinReplicateAbundance = zeroToNULL(settingsFeat$fGroupsAdv$repAbundance),
             maxReplicateIntRSD = zeroToNULL(settingsFeat$fGroupsAdv$maxRepRSD),
             blankThreshold = zeroToNULL(settingsFeat$fGroupsAdv$blankThr),
             removeBlanks = settingsFeat$fGroupsAdv$removeBlanks,
             retentionRange = retRange,
             mzRange = mzRange)

    # normalization
    if (doFGNorm)
        addParam("NormIntsParam", featNorm = settingsFeat$fGroupsAdv$featNorm,
                 groupNorm = settingsFeat$fGroupsAdv$groupNorm)

    # MS peak lists (needed for componentization with ISF annotation and for formula/compound annotation)
    doMSPL <- nzchar(settingsAnn$componAlgo) || doFormAnn || doCompAnn
    if (doMSPL)
    {
        addParam("MSPeakListsParam")
        addParam("FilterMSPeakListsParam", MSLevel = 2L, relMinIntensity = 0.05, topMostPeaks = 25L, maxMZOverPrec = 4)
    }

    # componentization
    componClass <- switch(settingsAnn$componAlgo,
                          net = "ComponentsNetParam",
                          RAMClustR = "ComponentsRAMClustRParam",
                          CAMERA = "ComponentsCAMERAParam",
                          OpenMS = "ComponentsOpenMSParam",
                          cliqueMS = "ComponentsCliqueMSParam",
                          nontarget = "ComponentsNontargetParam",
                          IntClust = "ComponentsIntClustParam",
                          SpecClust = "ComponentsSpecClustParam",
                          NULL)
    if (!is.null(componClass))
    {
        if (settingsAnn$componAlgo == "net")
            addParam(componClass, componMethod = "community", annotAlgo = "imss")
        else
            addParam(componClass)

        if (settingsAnn$selectIons && settingsAnn$componAlgo != "nontarget")
            addParam("SelectIonsParam", onlyMonoIso = TRUE)
    }

    # suspect screening (both the regular screening step and the TP screening step use this class)
    if (doSusps || (doTPs && !doTPsAnn))
        addParam("ScreenSuspectsParam", onlyHits = as.logical(!amendScrForTPs), amend = as.logical(amendScrForTPs))

    # transformation products
    if (doTPs)
    {
        tpClass <- switch(settingsTP$TPsAlgo,
                          biotransformer = "TPsBioTransformerParam",
                          cts = "TPsCTSParam",
                          library = "TPsLibraryParam",
                          logic = "TPsLogicParam",
                          ann_form = "TPsAnnFormParam",
                          ann_comp = "TPsAnnCompParam",
                          NULL)
        addParam(tpClass)
        addParam("ComponentsTPsParam")
        addParam("FilterComponentsTPsParam")
    }

    # formula annotation
    if (doFormAnn)
    {
        formClass <- switch(settingsAnn$formulasAlgo,
                            GenForm = "FormulasGenFormParam",
                            SIRIUS = "FormulasSIRIUSParam",
                            NULL)
        addParam(formClass)
    }

    # compound annotation
    if (doCompAnn)
    {
        addMFDB <- doTPsStructScr && settingsTP$TPDoMFDB && settingsAnn$compoundsAlgo == "MetFrag"
        compClass <- switch(settingsAnn$compoundsAlgo,
                            MetFrag = "CompoundsMetFragParam",
                            SIRIUS = "CompoundsSIRIUSParam",
                            Library = "CompoundsLibraryParam",
                            NULL)
        if (settingsAnn$compoundsAlgo == "MetFrag")
        {
            # UNDONE: should we still use the csv like this?
            addParam(compClass, database = if (addMFDB) "csv" else "pubchemlite",
                     extraOpts = if (addMFDB) list(LocalDatabasePath = "TP-database.csv") else NULL,
                     includeParents = as.logical(addMFDB))
        }
        else
            addParam(compClass)
    }

    # ID confidence estimation
    if (doIDConf)
        addParam("EstimateIDConfidenceParam")

    # mobility assignment for feature groups: direct IMS (CCS conversion) or post IMS (mobility assignment)
    if (IMS$mode != "none")
    {
        addParam("AssignMobilitiesFeatureGroupsParam",
                 mobPeakParams = getDefPeakParams(paste0(IMS$limits, "_ims"), mapPeakAlgoP(settingsFeat$IMSPeaksMob)),
                 chromPeakParams = if (nzchar(settingsFeat$IMSPeaksChrom))
                     getDefPeakParams("chrom", mapPeakAlgoP(settingsFeat$IMSPeaksChrom)) else .default(),
                 fromSuspects = as.logical(doSusps),
                 IMSMatchParams = if (doSusps) getIMSMatchParams("mobility") else .default())
    }

    # mobility/CCS assignment for compounds
    if (doCompAnn && IMS$mode != "none" && (IMS$CCSMethod != "none" || settingsAnn$compCCSPred != "none"))
    {
        addParam("AssignMobilitiesCompoundsParam",
                 from = if (settingsAnn$compCCSPred != "none") settingsAnn$compCCSPred else .default())
    }

    # MS file conversion (pre-treatment): one param per algorithm used in the steps
    if (nrow(settingsPre$steps) > 0)
    {
        for (algo in unique(settingsPre$steps$algorithm))
        {
            cl <- switch(algo,
                         pwiz = "ConvertMSFilesPWizParam",
                         openms = "ConvertMSFilesOpenMSParam",
                         bruker = "ConvertMSFilesBrukerParam",
                         imscollapse = "ConvertMSFilesIMSCollapseParam",
                         timsconvert = "ConvertMSFilesTIMSCONVERTParam")
            addParam(cl)
        }
    }

    return(params)
}
