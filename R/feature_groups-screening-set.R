# SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

#' @include main.R
#' @include feature_groups-set.R
#' @include feature_groups-screening.R
#' @include feature_groups-screening-param.R
NULL

# merges screening info from screenInfo slots
mergeScreeningSetInfos <- function(setObjects, sInfos = lapply(setObjects, screenInfo))
{
    unCols <- c("rt", "mobility", "CCS", "mobility_input", "CCS_input", "formula", "SMILES", "InChI", "InChIKey",
                "neutralMass", "d_rt", "d_mz", "d_mz_rel", "d_mob", "d_mob_rel", "d_CCS", "d_CCS_rel", "LC50_SMILES")
    
    renameDupCols <- function(si, suf, all)
    {
        except <- c("name", "group")
        if (!all)
            except <- c(except, unCols)
        cols <- setdiff(names(si), except)
        if (length(cols) > 0)
        {
            si <- copy(si)
            setnames(si, cols, paste0(cols, suf))
        }
        return(si)
    }
    
    if (length(setObjects) > 1)
    {
        sets <- names(setObjects)
        
        getAllCols <- function(cols)
        {
            cols <- unlist(lapply(cols, paste0, "-", sets))
            return(cols[sapply(cols, function(x) !is.null(scrInfo[[x]]))])
        }
        
        scrInfo <- ReduceWithArgs(x = sInfos, names(setObjects), f = function(l, r, sl, sr)
        {
            # suffix non-unique columns columns
            l <- copy(l); r <- copy(r)
            ssl <- paste0("-", sl); ssr <- paste0("-", sr)
            
            if (sr == names(setObjects)[2])
                l <- renameDupCols(l, ssl, TRUE) # rename left only once (ie when right is the second set)
            
            merge(l, renameDupCols(r, ssr, TRUE), suffixes = c(ssl, ssr), by = c("name", "group"), all = TRUE)
        })
        
        for (col in unCols)
        {
            allCols <- getAllCols(col)
            if (length(allCols) > 0)
            {
                # take first non NA value
                scrInfo[, (col) := {
                    ret <- .SD[[1]] # set to first by default: in case all are NA and to ensure correct type
                    if (nrow(scrInfo) > 0)
                    {    
                        for (v in .SD)
                        {
                            if (!is.na(v))
                            {
                                ret <- v
                                break
                            }
                        }
                    }
                    ret
                }, by = seq_len(nrow(scrInfo)), .SDcols = allCols]
                scrInfo[, (allCols) := NULL]
            }
        }
    }
    else if (length(sInfos) == 1)
    {
        scrInfo <- copy(sInfos[[1]])
        scrInfo <- renameDupCols(scrInfo, paste0("-", names(setObjects)[1]), FALSE)
    }
    else
        scrInfo <- data.table()
    
    if (nrow(scrInfo) > 0)
    {
        # add set presence
        scrInfo[, sets := mapply(name, group, FUN = function(n, g) {
            ret <- names(setObjects)
            return(paste0(ret[sapply(sInfos, function(si) si[name == n & group == g, .N] > 0)],
                          collapse = ","))
        })]
    }
    else
        scrInfo[, sets := character()]
    
    return(scrInfo[])
}

syncScreeningSetObjects <- function(obj, unsetFGroups)
{
    newsi <- mergeScreeningSetInfos(unsetFGroups)

    # retain sets form/comp ranks and estIDLevel    
    oldsi <- screenInfo(obj)
    for (col in c("formRank", "compRank", "estIDLevel"))
    {
        if (!is.null(oldsi[[col]]))
            newsi[oldsi, (col) := get(paste0("i.", col)), on = c("group", "name")]
    }

    obj@screenInfo <- newsi[]
    return(obj)
}

#' @param set \setsWF The name of the set.
#' @param sets \setsWF A \code{character} with name(s) of the sets to keep (or remove if \code{negate=TRUE}).
#'
#' @section Sets workflows: \setsWFClass{featureGroupsScreeningSet}{featureGroupsScreening}
#'
#'   \setsWFNewMethodsSO{featureGroupsScreeningUnset}{Only the screening results present in the specified set are kept.}
#'
#'   \setsWFChangedMethods{
#'
#'   \item \code{estimateIDConfidence} See the \verb{Sets workflows} section in the documentation for
#'   \code{\link{estimateIDConfidence}}.
#'
#'   \item \code{filter} All filters related to estimated identification levels and formula/compound rankings  are
#'   applied to the overall set data (see above). All others are applied to set specific data: in this case candidates
#'   are only removed if none of the set data confirms to the filter.
#'
#'   }
#'
#'   This class derives also from \code{\link{featureGroupsSet}}. Please see its documentation for more relevant details
#'   with sets workflows.
#'
#'   Note that the \code{formRank} and \code{compRank} columns are \emph{not} updated when the data is subset.
#'
#' @rdname featureGroupsScreening-class
#' @export
featureGroupsScreeningSet <- setClass("featureGroupsScreeningSet",
                                      slots = c(screenInfo = "data.table", MS2QuantMeta = "list"),
                                      contains = "featureGroupsSet")

setMethod("initialize", "featureGroupsScreeningSet",
          function(.Object, ...) callNextMethod(.Object, algorithm = "screening-set", ...))

# screenInfo of set objects may contain merged consensus columns suffixed with "-<set>" (see getAllMergedConsCols());
# the suffix must be a known set of the embedded features object
.serFGScreenInfoSetsValidator <- function(tab, fields, name)
{
    .serFGGroupKeyValidator(tab, fields, name)
    if (ncol(tab) == 0 || is.null(fields$features))
        return(invisible(NULL))
    ai <- fields$features@analysisInfo
    setNames <- if (!is.null(ai) && !is.null(ai[["set"]])) unique(ai$set) else character()
    for (cn in grep("-.+$", names(tab), value = TRUE))
    {
        if (!sub("^.+-", "", cn) %in% setNames)
            stop("Unknown set suffix in column '", cn, "' of ", name, call. = FALSE)
    }
    invisible(NULL)
}

.featureGroupsScreeningSetSchema <- list(
    class = "featureGroupsScreeningSet",
    version = 1L,
    description = "Feature groups with suspect screening results combined into sets.",
    include = "featureGroupsSet",
    fields = list(screenInfo = "table", MS2QuantMeta = "list"),
    optional = c("screenInfo", "MS2QuantMeta"),
    tables = list(screenInfo = list(columns = list(group = list(type = "character", optional = FALSE),
                                                   name = list(type = "character", optional = FALSE)),
                                    additional = TRUE, validate = .serFGScreenInfoSetsValidator))
)
.featureGroupsScreeningSetMapping <- list(
    screenInfo = list(get = function(x) x@screenInfo, set = function(x, v) { x@screenInfo <- v; x }),
    MS2QuantMeta = list(get = function(x) x@MS2QuantMeta, set = function(x, v) { x@MS2QuantMeta <- v; x })
)

setMethod("clearMobilities", "featureGroupsScreeningSet", doFGroupScreeningClearMobilities)

#' @rdname featureGroupsScreening-class
#' @export
setMethod("screenInfo", "featureGroupsScreeningSet", function(obj) obj@screenInfo)

setMethod("mergedConsensusNames", "featureGroupsScreeningSet", function(obj) sets(obj))

#' @rdname featureGroupsScreening-class
#' @export
setMethod("show", "featureGroupsScreeningSet", function(object)
{
    callNextMethod(object)
    doScreeningShow(object)
})

#' @rdname featureGroupsScreening-class
#' @export
setMethod("[", c("featureGroupsScreeningSet", "ANY", "ANY", "missing"), function(x, i, j, ..., suspects = NULL,
                                                                                 sets = NULL, reorder = FALSE,
                                                                                 drop = TRUE)
{
    checkmate::assertCharacter(suspects, null.ok = TRUE)
    assertSets(x, sets, TRUE)
    
    curSets <- sets(x)
    
    x <- callNextMethod(x, i, j, ..., sets = sets, reorder = reorder, drop = drop)
    
    if (!is.null(suspects))
        x <- x[, x@screenInfo[name %in% suspects]$group]

    if (!is.null(sets))
    {
        # get rid of set specific columns for removed sets
        rmSets <- setdiff(curSets, sets)
        rmCols <- getAllMergedConsCols(names(x@screenInfo), rmSets)
        if (length(rmCols) > 0)
            x@screenInfo[, (rmCols) := NULL]
        
        # update sets assignments and get rid of set specific rows
        newSets <- sets
        x@screenInfo[, sets := {
            sv <- unlist(strsplit(sets, ",", fixed = TRUE))
            paste0(intersect(newSets, sv), collapse = ",")
        }, by = seq_len(nrow(x@screenInfo))][]
        x@screenInfo <- x@screenInfo[nzchar(sets) == TRUE]
    }
    
    return(x)
})

#' @rdname featureGroupsScreening-class
#' @export
setMethod("delete", "featureGroupsScreeningSet", doSFGroupsScreeningDelete)

#' @rdname id-conf
#' @export
setMethod("estimateIDConfidence", "featureGroupsScreeningSet", function(obj, MSPeakLists = NULL, formulas = NULL,
                                                                        compounds = NULL,
                                                                        absMzDev = defaultLim("mz", "medium"),
                                                                        checkFragments = c("mz", "formula", "compound"),
                                                                        formulasNormalizeScores = "max",
                                                                        compoundsNormalizeScores = "max",
                                                                        IDFile = system.file("misc", "IDLevelRules.yml",
                                                                                             package = "patRoon"),
                                                                        logPath = file.path("log", "ident"))
{
    ac <- checkmate::makeAssertCollection()
    aapply(checkmate::assertClass, . ~ MSPeakLists + formulas + compounds,
           c("MSPeakListsSet", "formulasSet", "compoundsSet"), null.ok = TRUE, fixed = list(add = ac))
    checkmate::reportAssertions(ac)
    
    unsetFGroups <- sapply(sets(obj), unset, obj = obj, simplify = FALSE)
    unsetMSPeakLists <- checkAndUnSetOther(sets(obj), MSPeakLists, "MSPeakLists", TRUE)
    unsetFormulas <- checkAndUnSetOther(sets(obj), formulas, "formulas", TRUE)
    unsetCompounds <- checkAndUnSetOther(sets(obj), compounds, "compounds", TRUE)
    
    logPath <- if (is.null(logPath)) rep(list(NULL), length(sets(obj))) else file.path(logPath, sets(obj))
    
    unsetFGroups <- Map(unsetFGroups, unsetMSPeakLists, unsetFormulas, unsetCompounds, logPath = logPath,
                        f = estimateIDConfidence, MoreArgs = list(absMzDev = absMzDev,
                                                              checkFragments = checkFragments,
                                                              formulasNormalizeScores = formulasNormalizeScores,
                                                              compoundsNormalizeScores = compoundsNormalizeScores,
                                                              IDFile = IDFile))
    
    # re-generate so that annotation specific columns are added
    # NOTE: this will also clearout any previously added annotation columns
    obj@screenInfo <- mergeScreeningSetInfos(unsetFGroups)
    
    # add non set specific columns

    cols <- getAllSuspCols("formRank", names(screenInfo(obj)), mergedConsensusNames(obj))
    if (length(cols) > 0)
    {
        obj@screenInfo[, formRank := {
            if (is.na(formula) || !group %in% groupNames(formulas) || all(is.na(unlist(mget(cols)))))
                NA_integer_
            else
            {
                r <- which(formula == formulas[[group]]$neutral_formula)
                if (length(r) > 0)
                    r[1]
                else
                    NA_integer_
            }
        }, by = seq_len(nrow(obj@screenInfo))][]
    }

    cols <- getAllSuspCols("compRank", names(screenInfo(obj)), mergedConsensusNames(obj))
    if (length(cols) > 0)
    {
        obj@screenInfo[, compRank := {
            if (is.na(InChIKey) || !group %in% groupNames(compounds) || all(is.na(unlist(mget(cols)))))
                NA_integer_
            else
            {
                r <- which(getIKBlock1(InChIKey) == compounds[[group]]$InChIKey1)
                if (length(r) > 0)
                    r[1]
                else
                    NA_integer_
            }
        }, by = seq_len(nrow(obj@screenInfo))][]
    }

    # assign annSims: max of all sets
    for (col in c("annSimForm", "annSimComp", "annSimBoth"))
    {
        asnames <- getMergedConsCols(col, names(obj@screenInfo), mergedConsensusNames(obj))
        if (length(asnames) > 0)
            obj@screenInfo[, (col) := do.call(pmax, c(.SD, list(na.rm = TRUE))), .SDcols = asnames]
    }
    
    obj@screenInfo <- assignSetsIDLs(obj@screenInfo, mergedConsensusNames(obj))

    return(obj)
})

#' @rdname featureGroupsScreening-class
#' @export
setMethod("filter", "featureGroupsScreeningSet", function(obj, ..., onlyHits = NULL, IMSMatchParams = NULL,
                                                          selectHitsBy = NULL, selectBestFGroups = FALSE,
                                                          maxLevel = NULL, maxFormRank = NULL, maxCompRank = NULL,
                                                          minAnnSimForm = NULL, minAnnSimComp = NULL, minAnnSimBoth = NULL,
                                                          absMinFragMatches = NULL, relMinFragMatches = NULL,
                                                          minRF = NULL, maxLC50 = NULL, negate = FALSE, applyIMS = "both")
{
    ac <- checkmate::makeAssertCollection()
    aapply(checkmate::assertFlag, . ~ onlyHits + selectBestFGroups + negate, null.ok = c(TRUE, FALSE, FALSE), fixed = list(add = ac))
    assertIMSMatchParams(IMSMatchParams, null.ok = TRUE, add = ac)
    checkmate::assertChoice(selectHitsBy, choices = c("intensity", "level"), null.ok = TRUE, add = ac)
    aapply(checkmate::assertCount, . ~ maxLevel + maxFormRank + maxCompRank + absMinFragMatches + relMinFragMatches,
           null.ok = TRUE, fixed = list(add = ac))
    aapply(checkmate::assertNumber, . ~ minAnnSimForm + minAnnSimComp + minAnnSimBoth + minRF + maxLC50, null.ok = TRUE,
           fixed = list(add = ac))
    assertApplyIMSArg(applyIMS, add = ac)
    checkmate::reportAssertions(ac)
    
    obj <- doSuspectFilter(obj, onlyHits, IMSMatchParams, selectHitsBy, selectBestFGroups, maxLevel, maxFormRank,
                           maxCompRank, minAnnSimForm, minAnnSimComp, minAnnSimBoth, absMinFragMatches,
                           relMinFragMatches, minRF, maxLC50, negate, applyIMS)
    
    # filter functionality from fGroupsSet
    if (...length() > 0)
        obj <- callNextMethod(obj, ..., negate = negate, applyIMS = applyIMS)
    
    return(obj)
})

#' @rdname pred-quant
#' @export
setMethod("predictRespFactors", "featureGroupsScreeningSet", function(obj, calibrants, ...)
{
    if (length(obj) == 0)
        return(obj)
    
    checkmate::assertList(calibrants, types = "data.frame", any.missing = FALSE, len = length(sets(obj)))
    
    unsetFGroups <- sapply(sets(obj), unset, obj = obj, simplify = FALSE)
    unsetFGroups <- Map(unsetFGroups, calibrants, f = predictRespFactors, MoreArgs = list(...))
    obj <- syncScreeningSetObjects(obj, unsetFGroups)
    obj@MS2QuantMeta <- sapply(sets(obj), function(s) unsetFGroups[[s]]@MS2QuantMeta, simplify = FALSE)
    
    return(obj)
    
})

#' @rdname pred-quant
#' @export
setMethod("predictRespFactorsP", "featureGroupsScreeningSet", function(obj, param = NULL, ..., calibrants)
{
    p <- prepAndVerifyParamForCall(param, "PredictRespFactorsParam", ...)
    p <- p[setdiff(names(p), c("type", "updateScore", "scoreWeight", "parallel"))]
    do.call(predictRespFactors, c(list(obj, calibrants = calibrants), p))
})

#' @rdname pred-tox
#' @export
setMethod("predictTox", "featureGroupsScreeningSet", doPredictToxSuspects)

#' @rdname pred-tox
#' @export
setMethod("predictToxP", "featureGroupsScreeningSet", function(obj, param = NULL, ...)
{
    p <- prepAndVerifyParamForCall(param, "PredictToxParam", ...)
    p <- p[intersect(names(p), c("LC50Mode", "concUnit"))]
    do.call(predictTox, c(list(obj), p))
})

#' @rdname pred-quant
#' @export
setMethod("calculateConcs", "featureGroupsScreeningSet", function(fGroups, featureAnn = NULL, areas = FALSE)
{
    # dummy method so that featureAnn can default to NULL
    callNextMethod(fGroups, featureAnn, areas)
})

#' @rdname pred-tox
#' @export
setMethod("calculateTox", "featureGroupsScreeningSet", function(fGroups, featureAnn = NULL)
{
    # dummy method so that featureAnn can default to NULL
    callNextMethod(fGroups, featureAnn)
})

#' @rdname assignMobilities_feat
#' @aliases assignMobilities,featureGroupsScreeningSet-method
#' @export
setMethod("assignMobilities", "featureGroupsScreeningSet", function(obj, mobPeakParams = NULL, chromPeakParams = NULL,
                                                                    EIMParams = getDefEIMParams(),
                                                                    EICParams = getDefEICParams(),
                                                                    peakRTWindow = defaultLim("retention", "narrow"),
                                                                    fallbackEIC = TRUE, calcArea = "integrate",
                                                                    mobWindow = defaultLim("mobility", "medium"),
                                                                    scoreWeights = c(mobility = 1, intensity = 1),
                                                                    CCSParams = NULL, parallel = "maybe",
                                                                    fromSuspects = FALSE, IMSMatchParams = NULL)
{
    ac <- checkmate::makeAssertCollection()
    assertFindMobilitiesArgs(mobPeakParams, chromPeakParams, EIMParams, EICParams, peakRTWindow, fallbackEIC,
                             calcArea, mobWindow, CCSParams, parallel, ac)
    scoreWeights <- assertAndPRepGreedyScoringWeights(scoreWeights, add = ac)
    checkmate::assertFlag(fromSuspects, add = ac)
    assertIMSMatchParams(IMSMatchParams, null.ok = TRUE, add = ac)
    checkmate::reportAssertions(ac)
    
    if (is.null(chromPeakParams) && fromSuspects)
        stop("Please set chromPeakParams when fromSuspects=TRUE", call. = FALSE)
    
    if (!is.null(mobPeakParams) || fromSuspects)
    {
        obj <- checkAssignedIMSFGroups(obj)
        anaInfo <- analysisInfo(obj)
        for (s in sets(obj))
        {
            anasSet <- anaInfo[set == s]$analysis
            if (fromSuspects)
            {
                obj@features <- assignFeatureMobilitiesSuspects(obj@features, screenInfo(unset(obj, s)),
                                                                mobWindow,
                                                                \(ft, a) if (!a %chin% anasSet) ft[0] else ft)
            }
        }
        if (!is.null(mobPeakParams))
            obj@features <- assignFeatureMobilitiesPeaks(obj@features, mobPeakParams, EIMParams, parallel)
        obj@features <- reintegrateIMSFeatures(obj@features, chromPeakParams, EICParams, peakRTWindow, fallbackEIC,
                                               calcArea, parallel)
        obj <- updateFGroupsForMobilities(obj, mobWindow, scoreWeights, TRUE)
    }
    
    if (!is.null(CCSParams))
        obj <- assignFGroupsCCS(obj, CCSParams)
    
    gInfo <- groupInfo(obj)
    scr <- expandAndUpdateScreenInfoForIMS(screenInfo(obj), gInfo)
    
    mySets <- sets(obj)
    fgSetNames <- sapply(mySets, function(s) names(obj[, sets = s]), simplify = FALSE)

    # Prune hits that are not actually in set: the data for IMS feature groups is copied from their precursors, while
    # the actual IMS feature group may not be in the same sets.
    for (i in seq_len(nrow(scr)))
    {
        curSets <- unlist(strsplit(scr$sets[i], ",", fixed = TRUE))
        groupSets <- mySets[sapply(fgSetNames, function(n) scr$group[i] %chin% n)] # actual set presence of fGroup
        
        # update set assignment
        newSets <- intersect(curSets, groupSets)
        set(scr, i = i, j = "sets", paste0(newSets, collapse = ","))
        
        # set copied values from to NA from cleared out sets
        rmSets <- setdiff(curSets, newSets)
        NACols <- getAllMergedConsCols(names(scr), rmSets)
        set(scr, i = i, j = NACols, NA)
    }
    # remove rows no longer in any set, eg if an IMS feature was only detected in one set and the hit was not actually
    # present in the suspect list for that set
    scr <- scr[nzchar(sets) == TRUE]

    scr <- finalizeScreenInfoForIMS(scr, gInfo, IMSMatchParams)
    obj@screenInfo <- scr
    
    return(obj)
})

#' @export
setMethod("assignMobilitiesP", "featureGroupsScreeningSet", function(obj, param = NULL, ...)
{
    do.call(assignMobilities, c(list(obj), prepAndVerifyParamForCall(param, "AssignMobilitiesFeatureGroupsParam", ...)))
})

#' @section Sets workflows: In a \link[=sets-workflow]{sets workflow}, \code{screenSuspects} performs suspect screening
#'   for each set separately, and the screening results are combined afterwards. The \code{sets} column in the
#'   \code{screenInfo} data marks in which sets the suspect hit was found.
#' @rdname suspect-screening
#' @export
setMethod("screenSuspects", "featureGroupsSet", function(fGroups, suspects, rtWindow, mzWindow, mzWindowRel,
                                                         IMSMatchParams, adduct, skipInvalid, prefCalcChemProps,
                                                         neutralChemProps, onlyHits, includeParents)
{
    checkmate::assertFlag(includeParents)
    verifyNoAdductIonizationArg(adduct)

    suspects <- assertAndPrepareSuspectsSets(suspects, sets(fGroups), skipInvalid, convertTPs = TRUE,
                                             includeParents = includeParents)

    unsetFGroupsList <- sapply(sets(fGroups), unset, obj = fGroups, simplify = FALSE)
    setObjects <- Map(unsetFGroupsList, suspects,
                      f = function(fg, s) screenSuspects(fg, s, rtWindow = rtWindow, mzWindow = mzWindow,
                                                         mzWindowRel = mzWindowRel, IMSMatchParams = IMSMatchParams,
                                                         adduct = NULL, skipInvalid = skipInvalid,
                                                         prefCalcChemProps = prefCalcChemProps,
                                                         neutralChemProps = neutralChemProps, onlyHits = onlyHits,
                                                         includeParents = includeParents))
    
    scr <- mergeScreeningSetInfos(setObjects)
    if (onlyHits)
        fGroups <- fGroups[, scr$group]
    
    return(featureGroupsScreeningSet(screenInfo = scr, groupAlgo = fGroups@groupAlgo, groupArgs = fGroups@groupArgs,
                                     groupVerbose = fGroups@groupVerbose, groups = copy(groupTable(fGroups)),
                                     groupInfo = copy(groupInfo(fGroups)), features = getFeatures(fGroups),
                                     ftindex = copy(groupFeatIndex(fGroups)),
                                     groupQualities = copy(groupQualities(fGroups)),
                                     groupScores = copy(groupScores(fGroups)), ISTDs = copy(internalStandards(fGroups)),
                                     ISTDAssignments = internalStandardAssignments(fGroups),
                                     annotations = copy(annotations(fGroups)),
                                     concentrations = copy(concentrations(fGroups)),
                                     toxicities = copy(toxicities(fGroups))))
})

#' @rdname suspect-screening
#' @export
setMethod("screenSuspects", "featureGroupsScreeningSet", doScreenSuspectsAmend)

#' @rdname suspect-screening
#' @export
setMethod("screenSuspectsP", "featureGroupsSet", function(obj, param = NULL, ..., suspects, adduct = NULL)
{
    param <- prepAndVerifyParamForCall(param, "ScreenSuspectsParam", ...)
    param <- param[names(param) != "amend"]
    do.call(screenSuspects, c(list(obj, suspects = suspects, adduct = adduct), param))
})

#' @rdname suspect-screening
#' @export
setMethod("screenSuspectsP", "featureGroupsScreeningSet", function(obj, param = NULL, ..., suspects, adduct = NULL)
{
    do.call(screenSuspects, c(list(obj, suspects = suspects, adduct = adduct),
                              prepAndVerifyParamForCall(param, "ScreenSuspectsParam", ...)))
})


#' @rdname featureGroupsScreening-class
#' @export
featureGroupsSetScreeningUnset <- setClass("featureGroupsSetScreeningUnset",
                                           contains = "featureGroupsScreening")

.featureGroupsSetScreeningUnsetSchema <- list(
    class = "featureGroupsSetScreeningUnset",
    version = 1L,
    description = "Screened feature groups from a single set (unset).",
    include = "featureGroupsScreening",
    fields = list(),
    optional = character(),
    tables = list()
)
.featureGroupsSetScreeningUnsetMapping <- list()

#' @rdname featureGroupsScreening-class
#' @export
setMethod("unset", "featureGroupsScreeningSet", function(obj, set)
{
    assertSets(obj, set, FALSE)
    
    uobj <- callNextMethod()
    
    obj <- obj[, sets = set]
    sInfo <- copy(screenInfo(obj))
    if (length(sInfo) > 0)
    {
        sInfo <- removeDTColumnsIfPresent(sInfo, c("formRank", "compRank", "estIDLevel", "annSimForm", "annSimComp",
                                                   "annSimBoth", "sets"))
        # restore set specific columns
        setnames(sInfo, sub(paste0("\\-", set, "$"), "", names(sInfo)))
    }
    
    ret <- featureGroupsSetScreeningUnset(screenInfo = sInfo, groups = groupTable(uobj),
                                          groupInfo = groupInfo(uobj), features = getFeatures(uobj),
                                          ftindex = groupFeatIndex(uobj), annotations = annotations(uobj),
                                          groupQualities = groupQualities(uobj), groupScores = groupScores(uobj),
                                          ISTDs = internalStandards(uobj),
                                          ISTDAssignments = internalStandardAssignments(uobj),
                                          concentrations = concentrations(uobj), toxicities = toxicities(uobj))
    # override after constructing: parent constructor already sets algorithm,
    # which results in error about double assignment
    ret@algorithm <- paste0(algorithm(obj), "_unset")
    return(ret)
})
