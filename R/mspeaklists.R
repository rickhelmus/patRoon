# SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

#' @include main.R
#' @include mspeaklists-param.R
#' @include workflow-step.R
NULL

#' Class containing MS Peak Lists
#'
#' Contains all MS (and MS/MS where available) peak lists for a \code{\link{featureGroups}} object.
#'
#' Objects for this class are returned by \code{\link{generateMSPeakLists}}.
#'
#' @param reAverage Set to \code{TRUE} to regenerate group averaged MS peak lists. \strong{NOTE} it is very important
#'   that any annotation data relying on MS peak lists (formulae/compounds) are regenerated afterwards! Otherwise it is
#'   likely that \emph{e.g.} plotting methods will use wrong MS/MS data.
#' @param MSLevel The MS level for which data is plotted or filtered: \samp{1} for regular MS, \samp{2} for MSMS.
#'
#'   For \code{filter}: can also be \code{1:2} to specify both.
#' @param \dots For the \code{"["} operator: ignored.
#'
#'   For \code{delete}: passed to the function specified as \code{j}.
#'   
#'   For \code{plotSpectrum} and \code{plotChroms}: passed to \code{\link[graphics]{plot}}.
#'   
#'   For \code{spectrumSimilarityIMS}: passed to \code{spectrumSimilarity}
#'
#'   \setsPassedArgs1{MSPeakLists}
#'
#' @templateVar withSpecAna TRUE
#' @templateVar specAnaAdd \cr\cr\code{plotChroms}: if \code{analysis==NULL} then the peaks from the most intense feature are used (not necessarily the same).
#' @template plotSpec-args
#' 
#' @template plot-lim
#' @template specSimParams-arg
#'
#' @slot peakLists Contains a list of all MS (and MS/MS) peak lists. Use the \code{peakLists} method for access.
#' @slot metadata Metadata for all spectra used to generate peak lists. Follows the format of the \code{peakLists} slot.
#' @slot averagedPeakLists A \code{list} with averaged MS (and MS/MS) peak lists for each feature group.
#' @slot avgPeakListArgs A \code{list} with arguments used to generate feature group averaged MS(/MS) peak lists.
#' @slot origFGNames A \code{character} with the original input feature group names.
#'
#' @templateVar seli analyses
#' @templateVar selOrderi analyses()
#' @templateVar selj feature groups
#' @templateVar selOrderj groupNames()
#' @templateVar optionalji TRUE
#' @templateVar del TRUE
#' @templateVar deli feature groups
#' @templateVar delj MS peaks
#' @templateVar deljtype numeric indices (rows)
#' @templateVar delfwhat feature group
#' @templateVar delfa the peak list table (a \code{data.table}), feature group name, analysis (\code{NULL} if averaged peak list), type (\code{"MS"} or \code{"MSMS"})
#' @templateVar delfr the peak list indices (rows) to be removed (specified as an \code{integer} or \code{logical}
#'   vector)
#' @templateVar dollarOpName feature group
#' @template sub_sel_del-args
#' 
#' @template MS2EIC
#'
#' @section Isolating precursor data: Formula calculation typically relies on evaluating the measured isotopic pattern
#'   from the precursor to score candidates. Some algorithms (currently only \command{GenForm}) penalize candidates if
#'   mass peaks are present in MS1 spectra that do not contribute to the isotopic pattern. Since these spectra are
#'   typically very 'noisy' due to background and co-eluting ions, an additional filtering step may be recommended prior
#'   to formula calculation. During this precursor isolation step all mass peaks are removed that are (1) not the
#'   precursor and (2) not likely to be an isotopologue of the precursor. To determine potential isotopic peaks the
#'   following parameters are used:
#'
#'   \itemize{
#'
#'   \item \code{maxIsotopes} The maximum number of isotopes to consider. For instance, a value of \samp{5} means that
#'   \code{M+0} (\emph{i.e.} the monoisotopic peak) till \code{M+5} is considered. All mass peaks outside this range are
#'   removed.
#'
#'   \item \code{mzDefectRange} A two-sized \code{vector} specifying the minimum (can be negative) and maximum
#'   \emph{m/z} defect deviation compared to the precursor \emph{m/z} defect. When chlorinated, brominated or other
#'   compounds with strong \emph{m/z} defect in their isotopologues are to be considered a higher range may be desired.
#'   On the other hand, for natural compounds this range may be tightened. Note that the search range is propegated with
#'   increasing distance from the precursor, \emph{e.g.} the search range is doubled for \code{M+2}, tripled for
#'   \code{M+3} etc.
#'
#'   \item \code{intRange} A two-sized \code{vector} specifying the minimum and maximum relative intensity range
#'   compared to the precursor. For instance, \code{c(0.001, 2)} removes all peaks that have an intensity below 0.1\% or
#'   above 200\% of that of the precursor.
#'
#'   \item \code{z} The \code{z} value (\emph{i.e.} absolute charge) to be considerd. For instance, a value of \code{2}
#'   would look for \code{M+0.5}, \code{M+1} etc. Note that the \code{mzDefectRange} is adjusted accordingly
#'   (\emph{e.g.} halved if \code{z=2}).
#'
#'   \item \code{maxGap} The maximum number of missing adjacent isotopic peaks ('gaps'). If the (rounded) \emph{m/z}
#'   difference to the previous peak exceeds this value then this and all next peaks will be removed. Similar to
#'   \code{z}, the maximum gap is automatically adjusted for \code{charge}.
#'
#'   }
#'
#'   These parameters should be in a \code{list} that is passed to the \code{isolatePrec} argument to \code{filter}. The
#'   default values can be obtained with the \code{getDefIsolatePrecParams} function:
#'
#' @eval paste0("@@section Isolating precursor data:", getDefIsolatePrecParamsRD())
#'
#' @templateVar class MSPeakLists
#' @template class-hierarchy
#'
#' @param obj,x,object The \code{\link{MSPeakLists}} object to access.
#' @export
MSPeakLists <- setClass("MSPeakLists",
                        slots = c(peakLists = "list", metadata = "list", averagedPeakLists = "list",
                                  avgPeakListArgs = "list", origFGNames = "character"),
                        contains = "workflowStep")


# peakLists is nested as list(analysis -> list(group -> list(MS/MSMS -> data.table)));
# averagedPeakLists as list(group -> list(MS/MSMS -> data.table)). The validator is shape-aware:
# when an analysisInfo field is present (MSPeakListsSet), level-1 names are analyses, otherwise groups.
.serPLListValidator <- function(value, fields, name, isAveraged = name == "averagedPeakLists")
{
    # shape depends only on the field: peakLists is analysis-level, averagedPeakLists group-level.
    # The analysis-name cross-check additionally requires analysisInfo (only MSPeakListsSet has it).
    anaInfo <- fields$analysisInfo
    if (!isAveraged)
    {
        if (!is.null(anaInfo) && nrow(anaInfo) > 0)
        {
            badAna <- setdiff(names(value), anaInfo$analysis)
            if (length(badAna))
                stop("Unknown analysis name(s) in ", name, ": ", paste(badAna, collapse = ", "), call. = FALSE)
        }
        for (ana in names(value))
        {
            badGrp <- setdiff(names(value[[ana]]), fields$origFGNames)
            if (length(value[[ana]]) > 0 && length(fields$origFGNames) > 0 && length(badGrp))
                stop("Unknown feature group name(s) in ", name, " (analysis ", ana, "): ",
                     paste(badGrp, collapse = ", "), call. = FALSE)
            for (grp in names(value[[ana]]))
            {
                badLvl <- setdiff(names(value[[ana]][[grp]]), c("MS", "MSMS"))
                if (length(badLvl))
                    stop("Unknown peak list type(s) in ", name, " (analysis ", ana, ", group ", grp, "): ",
                         paste(badLvl, collapse = ", "), " (expected MS or MSMS)", call. = FALSE)
            }
        }
    }
    else # group-level shape: level-1 = groups, level-2 = MS/MSMS
    {
        badGrp <- setdiff(names(value), fields$origFGNames)
        if (length(value) > 0 && length(fields$origFGNames) > 0 && length(badGrp))
            stop("Unknown feature group name(s) in ", name, ": ", paste(badGrp, collapse = ", "), call. = FALSE)
        for (grp in names(value))
        {
            badLvl <- setdiff(names(value[[grp]]), c("MS", "MSMS"))
            if (length(badLvl))
                stop("Unknown peak list type(s) in ", name, " (group ", grp, "): ",
                     paste(badLvl, collapse = ", "), " (expected MS or MSMS)", call. = FALSE)
        }
    }
    invisible(NULL)
}

.MSPeakListsSchema <- list(
    class = "MSPeakLists",
    version = 1L,
    description = "MS(/MS) peak lists per analysis and feature group.",
    include = NULL,
    fields = list(peakLists = "table-list-list-list", metadata = "list", averagedPeakLists = "table-list-list",
                  avgPeakListArgs = "list", origFGNames = "character", algorithm = "string"),
    optional = c("metadata", "avgPeakListArgs"),
    tables = list(
        # innermost peak list tables as produced by generateMSPeakLists() (getMSPL): ID/mz/intensity/precursor
        peakLists = list(columns = list(ID = list(type = "integer", optional = FALSE),
                                        mz = list(type = "double", optional = FALSE),
                                        intensity = list(type = "double", optional = FALSE),
                                        precursor = list(type = "logical", optional = FALSE)),
                         additional = TRUE, listValidate = .serPLListValidator),
        # averaged lists are nested one level less: list(group -> list(MS/MSMS -> table))
        averagedPeakLists = list(columns = list(ID = list(type = "integer", optional = FALSE),
                                                mz = list(type = "double", optional = FALSE),
                                                intensity = list(type = "double", optional = FALSE),
                                                precursor = list(type = "logical", optional = FALSE)),
                                 additional = TRUE, listValidate = .serPLListValidator)
    )
)

setMethod("initialize", "MSPeakLists", function(.Object, doAverage = TRUE, ...)
{
    .Object <- callNextMethod(.Object, ...)

    # average if not already done (eg unset objects may do themselves)
    if (doAverage)
        .Object <- averageMSPeakLists(.Object)
    .Object@peakLists <- makeEmptyListNamed(.Object@peakLists)
    .Object@averagedPeakLists <- makeEmptyListNamed(.Object@averagedPeakLists)
    
    return(.Object)
})

setMethod("averageMSPeakLists", "MSPeakLists", function(obj)
{
    cat("Generating averaged peak lists for all feature groups... ")
    
    pLists <- peakLists(obj)
    hash <- makeHash(pLists, obj@avgPeakListArgs)
    cached <- loadCacheData("MSPeakListsAvg", hash)
    if (!is.null(cached))
        return(cached)
    
    # figure out feature groups from (non-averaged) peak lists
    gNames <- unique(unlist(sapply(pLists, names, simplify = FALSE), use.names = FALSE))
    gNames <- intersect(obj@origFGNames, gNames) # sort to original order
    gCount <- length(gNames)
    
    if (gCount == 0 || length(obj@avgPeakListArgs) == 0)
        obj@averagedPeakLists <- makeEmptyListNamed(list())
    else
    {
        doAvg <- function(mode, ...)
        {
            allPL <- sapply(gNames, function(grp)
            {
                pruneList(sapply(pLists, function(pl) pl[[grp]][[mode]], simplify = FALSE), checkZeroRows = TRUE)
            }, simplify = FALSE)
            avgPL <- setNames(averageSpectraList(allPL, ..., getClusts = TRUE), gNames)

            return(Map(gNames, avgPL, f = function(grp, pl)
            {
                pl <- copy(pl)
                pl[, ID := seq_len(nrow(pl))]
                setcolorder(pl, "ID")
                
                if (nrow(pl) == 0)
                    pl[, c("abundance_prev_rel", "abundance_prev_abs") := numeric()] # won't be set by averaging if zero rows
                setnames(pl, c("abundance_rel", "abundance_abs", "abundance_prev_rel", "abundance_prev_abs"),
                         c("fgroup_abundance_rel", "fgroup_abundance_abs", "feat_abundance_rel", "feat_abundance_abs"))
                
                grouping <- attr(pl, "grouping")
                attr(pl, "grouping") <- NULL
                names(grouping) <- names(allPL[[grp]])
                obj@peakLists <<- Map(obj@peakLists, names(obj@peakLists), f = function(plAna, ana)
                {
                    plm <- copy(plAna[[grp]][[mode]])
                    if (is.null(plm))
                        return(plAna)
                    
                    if (is.null(grouping[[ana]]))
                        plm[, groupID := NA_integer_]
                    else
                        plm[grouping[[ana]]$origRow, groupID := grouping[[ana]]$grpInd]
                    plAna[[grp]][[mode]] <- plm
                    return(plAna)
                })
                
                return(pl)
            }))
        }
        
        allMSPLMSAvg <- doAvg("MS", obj@avgPeakListArgs$clusterMzWindow, obj@avgPeakListArgs$topMost,
                              obj@avgPeakListArgs$minIntensityPre, obj@avgPeakListArgs$minIntensityPost,
                              obj@avgPeakListArgs$relMinAbundance, obj@avgPeakListArgs$absMinAbundance,
                              obj@avgPeakListArgs$maxRelCumIntensity, obj@avgPeakListArgs$method, TRUE,
                              obj@avgPeakListArgs$withPrecursorMS, obj@avgPeakListArgs$pruneMissingPrecursorMS, TRUE)
        
        allMSPLMSMSAvg <- doAvg("MSMS", obj@avgPeakListArgs$clusterMzWindow, obj@avgPeakListArgs$topMost,
                                obj@avgPeakListArgs$minIntensityPre, obj@avgPeakListArgs$minIntensityPost,
                                obj@avgPeakListArgs$relMinAbundance, obj@avgPeakListArgs$absMinAbundance,
                                obj@avgPeakListArgs$maxRelCumIntensity, obj@avgPeakListArgs$method, TRUE, FALSE, FALSE,
                                obj@avgPeakListArgs$retainPrecursorMSMS)

        avgPLists <- sapply(gNames, function(grp)
        {
            if (!any(allMSPLMSAvg[[grp]]$precursor) && nrow(allMSPLMSAvg[[grp]]) > 0)
                warning(sprintf("Couldn't find back any precursor m/z from (averaged) MS peak list of group %s!", grp))

            return(pruneList(list(MS = if (nrow(allMSPLMSAvg[[grp]]) > 0) allMSPLMSAvg[[grp]] else NULL,
                                  MSMS = if (nrow(allMSPLMSMSAvg[[grp]]) > 0) allMSPLMSMSAvg[[grp]] else NULL)))
        }, simplify = FALSE)
        
        avgPLists <- pruneList(avgPLists, checkEmptyElements = TRUE)

        obj@averagedPeakLists <- avgPLists
        saveCacheData("MSPeakListsAvg", obj, hash)
    }

    cat("Done!\n")
    
    return(obj)
})

#' @describeIn MSPeakLists Accessor method to obtain the MS peak lists.
#' @return \code{peakLists} returns a nested list containing MS (and MS/MS where
#'   available) peak lists per feature group and per analysis. The format is:
#'   \code{[[analysis]][[featureGroupName]][[MSType]][[PeakLists]]} where
#'   \code{MSType} is either \code{"MS"} or \code{"MSMS"} and \code{PeakLists} a
#'   \code{\link{data.table}} containing all \emph{m/z} values (\code{mz}
#'   column) and their intensities (\code{intensity} column). In addition, the
#'   peak list tables may contain a \code{cmp} column which contains an unique
#'   alphabetical identifier to which isotopic cluster (or "compound") a mass
#'   belongs (only supported by MS peak lists generated by Bruker tools at the
#'   moment).
#'
#' @aliases peakLists
#' @export
setMethod("peakLists", "MSPeakLists", function(obj) obj@peakLists)

#' @describeIn MSPeakLists Accessor method to obtain the feature group averaged
#'   MS peak lists.
#' @return \code{averagedPeakLists} returns a nested list of feature group
#'   averaged peak lists in a similar format as \code{peakLists}.
#' @aliases averagedPeakLists
#' @export
setMethod("averagedPeakLists", "MSPeakLists", function(obj) obj@averagedPeakLists)

#' @templateVar class MSPeakLists
#' @templateVar what analyses
#' @template strmethod
#' @param df If \code{TRUE} then a \code{data.frame} is returned, otherwise a \code{data.table} is returned.
#' @export
setMethod("analyses", "MSPeakLists", function(obj) names(obj@peakLists))

#' @templateVar class MSPeakLists
#' @templateVar what feature groups
#' @template strmethod
#' @export
setMethod("groupNames", "MSPeakLists", function(obj) names(obj@averagedPeakLists))

#' @describeIn MSPeakLists Obtain total number of \emph{m/z} values.
#' @export
setMethod("length", "MSPeakLists", function(x) sum(unlist(recursiveApplyDT(pruneList(x@peakLists), nrow))))

#' @describeIn MSPeakLists Shows summary information for this object.
#' @export
setMethod("show", "MSPeakLists", function(object)
{
    callNextMethod()

    if (length(object) == 0)
    {
        mspcount <- msmspcount <- totpcount <- totpcount <- mslcount <- msmslcount <- totlcount <- 0
        amspcount <- amsmspcount <- atotpcount <- atotpcount <- amslcount <- amsmslcount <- atotlcount <- 0
    }
    else
    {
        prunedPLists <- pruneList(object@peakLists, checkEmptyElements = TRUE)
        mspcount <- sum(sapply(prunedPLists, function(pa) sum(sapply(pa, function(pf) if (!is.null(pf[["MS"]])) nrow(pf[["MS"]]) else 0))))
        msmspcount <- sum(sapply(prunedPLists, function(pa) sum(sapply(pa, function(pf) if (!is.null(pf[["MSMS"]])) nrow(pf[["MSMS"]]) else 0))))
        totpcount <- sum(mspcount, msmspcount)
        mslcount <- sum(sapply(prunedPLists, function(pa) sum(sapply(pa, function(pf) !is.null(pf[["MS"]])))))
        msmslcount <- sum(sapply(prunedPLists, function(pa) sum(sapply(pa, function(pf) !is.null(pf[["MSMS"]])))))
        totlcount <- sum(mslcount, msmslcount)

        anacount <- length(prunedPLists)
        atotpcount <- totpcount / anacount
        amspcount <- mspcount / anacount
        amsmspcount <- msmspcount / anacount
        atotlcount <- totlcount / anacount
        amslcount <- mslcount / anacount
        amsmslcount <- msmslcount / anacount
    }

    printf("Total peak count: %d (MS: %d - MS/MS: %d)\n", totpcount, mspcount, msmspcount)
    printf("Average peak count/analysis: %.0f (MS: %.0f - MS/MS: %.0f)\n", atotpcount,
           amspcount, amsmspcount)
    printf("Total peak lists: %d (MS: %d - MS/MS: %d)\n", totlcount, mslcount, msmslcount)
    printf("Average peak lists/analysis: %.0f (MS: %.0f - MS/MS: %.0f)\n", atotlcount,
           amslcount, amsmslcount)
})

#' @describeIn MSPeakLists Subset on analyses/feature groups.
#' @export
setMethod("[", c("MSPeakLists", "ANY", "ANY", "missing"), function(x, i, j, ..., reAverage = FALSE, drop = TRUE)
{
    checkmate::assertFlag(reAverage)

    if (!missing(i))
    {
        i <- assertSubsetArgAndToChr(i, analyses(x))
        x <- delete(x, k = setdiff(analyses(x), i), reAverage = reAverage)
    }

    if (!missing(j))
    {
        j <- assertSubsetArgAndToChr(j, groupNames(x))
        x <- delete(x, i = setdiff(groupNames(x), j), reAverage = reAverage)
    }

    return(x)
})

setMethod("reorderAnalyses", "MSPeakLists", function(obj, anas)
{
    order <- match(anas, analyses(obj))
    obj@peakLists <- obj@peakLists[order]
    if (length(obj@metadata) > 0 && !is.null(names(obj@metadata)))
        obj@metadata <- obj@metadata[intersect(anas, names(obj@metadata))]
    return(obj)
})

#' @describeIn MSPeakLists Extract a list with MS and MS/MS (if available) peak
#'   lists. If the second argument (\code{j}) is not specified the averaged peak
#'   lists for the group specified by the first argument (\code{i}) will be
#'   returned.
#' @export
setMethod("[[", c("MSPeakLists", "ANY", "ANY"), function(x, i, j)
{
    assertExtractArg(i)
    if (!missing(j))
        assertExtractArg(j)

    if (!missing(j))
    {
        # both arguments specified, return regular peak lists

        if (!is.character(i))
            i <- analyses(x)[i]

        if (!is.character(j))
            j <- groupNames(x)[j]

        return(x@peakLists[[c(i, j)]])
    }

    # else return averaged peak lists for specified feature group

    if (!is.character(i))
        i <- groupNames(x)[i]

    return(x@averagedPeakLists[[i]])
})

#' @describeIn MSPeakLists Extract group averaged MS peaklists for a feature group.
#' @export
setMethod("$", "MSPeakLists", function(x, name)
{
    eval(substitute(x@averagedPeakLists[[NAME_ARG]], list(NAME_ARG = name)))
})

#' @describeIn MSPeakLists Returns all MS peak list data in a table.
#'
#' @param averaged If \code{TRUE} then feature group averaged peak list data is
#'   used.
#'
#' @template as_data_table-args
#'
#' @export
setMethod("as.data.table", "MSPeakLists", function(x, fGroups = NULL, averaged = TRUE)
{
    ac <- checkmate::makeAssertCollection()
    checkmate::assertClass(fGroups, "featureGroups", null.ok = TRUE, add = ac)
    checkmate::assertFlag(averaged, add = ac)
    checkmate::reportAssertions(ac)

    if (averaged)
        ret <- rbindlist(lapply(averagedPeakLists(x), rbindlist, idcol = "type"), idcol = "group")
    else
    {
        ret <- rbindlist(lapply(peakLists(x), function(pa)
        {
            rbindlist(lapply(pa, rbindlist, idcol = "type"), idcol = "group")
        }), idcol = "analysis")
    }

    if (!is.null(fGroups))
    {
        ret[, c("ret", "group_mz") := groupInfo(fGroups)[match(..ret$group, group), c("ret", "mz"), with = FALSE]][]
        setcolorder(ret, c("group", "ret", "group_mz"))
        if (!averaged)
            setcolorder(ret, "analysis")
    }

    return(ret)
})

#' @templateVar where MSPeakLists
#' @templateVar what peaks from MS peak lists
#' @template delete
#' @param k A vector with analyses (\code{character} with names or \code{integer} with indices) for which the data
#'   should be deleted. If \code{k!=NULL} then deletions will \emph{not} occur on group averaged peak lists. Otherwise,
#'   if \code{k=NULL} then deletion occurs on \emph{both} group averaged and analysis specific peak lists.
#' @export
setMethod("delete", "MSPeakLists", function(obj, i = NULL, j = NULL, k = NULL, reAverage = FALSE, ...)
{
    doAnaOnly <- !is.null(k)
    
    ac <- checkmate::makeAssertCollection()
    i <- assertDeleteArgAndToChr(i, groupNames(obj), add = ac)
    checkmate::assert(
        checkmate::checkFunction(j, null.ok = TRUE),
        checkmate::checkIntegerish(j, null.ok = TRUE),
        .var.name = "j"
    )
    k <- assertDeleteArgAndToChr(k, analyses(obj), add = ac)
    checkmate::assertFlag(reAverage, add = ac)
    checkmate::reportAssertions(ac)
    
    if ((length(i) == 0 && (!doAnaOnly || length(k) == 0)) || (!is.null(j) && length(j) == 0))
        return(obj) # nothing to remove...

    # i/j = NULL; k = vector: remove analyses (subset) (averagedPeakLists ignored)
    # i != NULL; j = NULL; k = vector: remove groups from specified analyses (averagedPeakLists ignored)
    # i = NULL; j != NULL; k = vector: remove from all groups from specified analyses (averagedPeakLists ignored)
    # i != NULL; j != NULL; k = vector: remove from specified groups from specified analyses (averagedPeakLists ignored)
    # i = vector; j = NULL; k = NULL: remove specified groups (peakLists and averagedPeakLists)
    # i = vector; j != NULL; k = NULL: remove from specified groups (peakLists and averagedPeakLists)
    # i = NULL; j != NULL; k = NULL: remove from all groups (peakLists and averagedPeakLists)

    if (!is.null(j) && !is.function(j))
    {
        origj <- j
        j <- function(pl, ...) origj
    }
    
    doDelPLs <- function(PL, grp, ana, ...)
    {
        for (t in c("MS", "MSMS"))
        {
            if (!is.null(PL[[t]]))
            {
                rm <- j(PL[[t]], grp, ana, t, ...)
                PL[[t]] <- if (is.logical(rm))
                    PL[[t]][!rm]
                else
                    PL[[t]][setdiff(seq_len(nrow(PL[[t]])), rm)]
            }
        }
        return(pruneList(PL, checkZeroRows = TRUE))
    }
    
    if (doAnaOnly && setequal(i, groupNames(obj)) && is.null(j))
    {
        # analyses subset
        obj@peakLists <- pruneList(obj@peakLists[setdiff(analyses(obj), k)])
    }
    else
    {
        if (is.null(j))
        {
            # remove results from groups completely
            keepFG <- setdiff(groupNames(obj), i)
            obj@peakLists <- lapply(obj@peakLists, function(x) return(pruneList(x[keepFG])))
            obj@peakLists <- pruneList(obj@peakLists, TRUE)
            
            if (!doAnaOnly)
                obj@averagedPeakLists <- pruneList(obj@averagedPeakLists[keepFG], TRUE)
        }
        else
        {
            obj@peakLists[k] <- Map(obj@peakLists[k], k, f = function(x, ana)
            {
                x[i] <- Map(x[i], i, f = doDelPLs, MoreArgs = list(ana, ...))
                return(pruneList(x, checkEmptyElements = TRUE))
            })

            if (!doAnaOnly)
            {
                obj@averagedPeakLists[i] <- Map(obj@averagedPeakLists[i], i, f = doDelPLs, MoreArgs = list(ana = NULL, ...))
                obj@averagedPeakLists <- pruneList(obj@averagedPeakLists, checkEmptyElements = TRUE)
            }
        }
    }

    if (reAverage)
        obj <- averageMSPeakLists(obj)
    
    return(obj)
})

#' @describeIn MSPeakLists provides post filtering of generated MS peak lists, which may further enhance quality of
#'   subsequent workflow steps (\emph{e.g.} formulae calculation and compounds identification) and/or speed up these
#'   processes. The filters are applied to peak lists for each feature and feature group. The feature group peak lists
#'   are \emph{not} re-averaged by default (see the \code{reAverage} argument). \emph{not} filtered afterwards.
#'
#' @param absMinIntensity,relMinIntensity Absolute/relative intensity threshold for peaks. Set to \code{NULL} for none.
#' @param topMostPeaks Only consider this number of most intense peaks. Set to \code{NULL} to consider all.
#' @param minPeaks If the number of peaks in an MS/MS peak list (\strong{excluding} the precursor peak) is lower than
#'   this it will be completely removed. Set to \code{NULL} to ignore.
#' @param maxMZOverPrec Any mass peaks with an m/z higher than this value (relative to the precursor) will be removed.
#'   Set to \code{NULL} to ignore.
#' @param absMinAbundanceFeat,relMinAbundanceFeat The minimum absolute/relative abundance for a mass peak across spectra
#'   that are averaged for a feature. Setting \code{reAverage} determines if feature group peak lists are also filtered: \itemize{
#'
#'   \item \code{reAverage=FALSE} then this filter is also applied to feature group data, using the the mean averaged peak
#'   abundance from the peak lists in the group.
#'
#'   \item \code{reAverage=TRUE} then this filter is \emph{not} applied to the (regenerated) feature group data.
#'
#'   }
#'   In most cases \code{reAverage=TRUE} makes more sense to avoid inconsistent filtering approaches between feature
#'   and feature group data.
#'
#'   Set to \code{NULL} to ignore.
#' @param absMinAbundanceFGroup,relMinAbundanceFGroup The minimum absolute/relative abundance of a mass peak across
#'   spectra that are averaged for a feature group. Set to \code{NULL} to ignore.
#' @param maxRelCumIntensity The maximum relative cumulative intensity of a peak, calculated in descending order (most
#'   intense peaks first). For instance, a value of \samp{0.95} means that only the most intense peaks that together
#'   account for <=95\% of the total intensity are retained. Set to \code{NULL} to ignore.
#' @param isolatePrec If not \code{NULL} then value should be a \code{list} with parameters used for isolating the
#'   precursor and its isotopes in MS peak lists (see \verb{Isolating precursor data}). Alternatively, \code{TRUE} to
#'   apply the filter with default settings (as given with \code{getDefIsolatePrecParams}).
#' @param deIsotope Remove any isotopic peaks in peak lists. This may improve data processing steps which do not assume
#'   the presence of isotopic peaks (e.g. MetFrag for MS/MS). Note that \code{generateMSPeakLists} does not (yet)
#'   support flagging of isotopes.
#' @param removeMZs A set of m/z values to be removed from the peak lists. This is typically used to remove background
#'   peaks. The m/z values should be specified by either be a \code{numeric} vector or a \code{data.frame} with an
#'   \code{mz} column. The latter is returned by the \code{\link{getBGMSMSPeaks}} function, which attempts to
#'   automatically detect background peaks.
#'
#'   \setsWF Should be a \code{list} that specifies the m/z values to be removed (in above mentioned format) for each
#'   set. The order should match that of the sets in the \code{MSPeakLists} object.
#' @param withMSMS If set to \code{TRUE} then only results will be retained for which MS/MS data is available. if
#'   \code{negate=TRUE} then only results \emph{without} MS/MS data will be retained.
#' @param annotatedBy Either a \code{\link{formulas}} or \code{\link{compounds}} object, or a \code{list} with both. Any
#'   MS/MS peaks that are \emph{not} annotated by any of the candidates in the specified objects are removed.
#'   
#'   \strong{NOTE}: the \code{annotatedBy} filter currently only supports filtering peak of feature groups (and not of
#'   features). Hence, this filter cannot be combined with \code{reAverage=TRUE}. Furthermore, if peak lists are
#'   re-averaged after application of this filter, any filtered results will be \emph{undone}.
#' @param retainPrecursor If \code{TRUE} then precursor peaks will never be filtered out from MS/MS peak lists (note
#'   that precursors are never removed from MS peak lists). The \code{negate} argument does not affect this setting.
#' @param mzWindow The m/z window used to find peaks to be removed from the \code{removeMZs} filter.
#' @param negate If \code{TRUE} then filters are applied in opposite manner.
#'
#' @export
setMethod("filter", "MSPeakLists", function(obj, MSLevel = 1:2, absMinIntensity = NULL, relMinIntensity = NULL,
                                            topMostPeaks = NULL, minPeaks = NULL, maxMZOverPrec = NULL,
                                            absMinAbundanceFeat = NULL, relMinAbundanceFeat = NULL,
                                            absMinAbundanceFGroup = NULL, relMinAbundanceFGroup = NULL,
                                            maxRelCumIntensity = NULL, isolatePrec = NULL, deIsotope = FALSE,
                                            removeMZs = NULL, withMSMS = FALSE, annotatedBy = NULL,
                                            retainPrecursor = TRUE, mzWindow = defaultLim("mz", "medium"),
                                            reAverage = FALSE, negate = FALSE)
{
    if (is.logical(isolatePrec) && isolatePrec == TRUE)
        isolatePrec <- getDefIsolatePrecParams()

    ac <- checkmate::makeAssertCollection()
    checkmate::assertSubset(MSLevel, 1:2, add = ac)
    aapply(checkmate::assertNumber, . ~ absMinIntensity + relMinIntensity + maxMZOverPrec +
               absMinAbundanceFeat + relMinAbundanceFeat +  absMinAbundanceFGroup + relMinAbundanceFGroup,
           lower = 0, finite = TRUE, null.ok = TRUE, fixed = list(add = ac))
    aapply(checkmate::assertCount, . ~ topMostPeaks + minPeaks, positive = TRUE, null.ok = TRUE, fixed = list(add = ac))
    checkmate::assertNumber(maxRelCumIntensity, lower = 0, upper = 1, finite = TRUE, null.ok = TRUE, add = ac)
    assertPListIsolatePrecParams(isolatePrec, add = ac)
    aapply(checkmate::assertFlag, . ~ deIsotope + withMSMS + retainPrecursor + reAverage + negate,
           fixed = list(add = ac))
    if (is.data.frame(removeMZs)) # output of getBGMSMSPeaks()
    {
        assertHasNames(removeMZs, "mz", add = ac)
        removeMZs <- removeMZs[["mz"]]
    }
    checkmate::assertNumeric(removeMZs, lower = 0, finite = TRUE, any.missing = FALSE, null.ok = TRUE, add = ac)
    checkmate::assert(
        checkmate::checkNull(annotatedBy),
        checkmate::checkClass(annotatedBy, "formulas"),
        checkmate::checkClass(annotatedBy, "compounds"),
        checkmate::checkList(annotatedBy, c("formulas", "compounds"), any.missing = FALSE, min.len = 1, unique = TRUE),
        .var.name = "annotatedBy"
    )
    checkmate::assertNumber(mzWindow, na.ok = FALSE, lower = 0, finite = TRUE, add = ac)
    checkmate::reportAssertions(ac)

    checkArgForLev <- function(lev, arg, isSet)
    {
        if (!lev %in% MSLevel && isSet)
            stop(sprintf("The %s argument can only be used if MSLevel includes %d", arg, lev), call. = FALSE)
    }
    
    checkArgForLev(1, "isolatePrec", !is.null(isolatePrec))
    checkArgForLev(2, "minPeaks", !is.null(minPeaks))
    checkArgForLev(2, "annotatedBy", !is.null(annotatedBy))
    checkArgForLev(2, "retainPrecursor", !retainPrecursor)
    
    if (!is.null(annotatedBy) && reAverage)
    {
        stop("The 'annotatedBy' filter only applies to peak lists of feature groups, and cannot work if reAverage=TRUE",
             call. = FALSE)
    }
    
    if (length(obj) == 0)
        return(obj)

    hash <- makeHash(obj, MSLevel, absMinIntensity, relMinIntensity, topMostPeaks, minPeaks, maxMZOverPrec,
                     absMinAbundanceFeat, relMinAbundanceFeat, absMinAbundanceFGroup, relMinAbundanceFGroup,
                     maxRelCumIntensity, isolatePrec, deIsotope, removeMZs, withMSMS, annotatedBy, retainPrecursor,
                     mzWindow, reAverage, negate)
    cache <- loadCacheData("filterMSPeakLists", hash)
    if (!is.null(cache))
        return(cache)
    
    if (!is.null(annotatedBy) && !is.list(annotatedBy))
        annotatedBy <- list(annotatedBy)
    
    oldn <- length(obj)
    
    obj <- delete(obj, j = function(pl, grp, ana, type)
    {
        plF <- copy(pl)
        
        isAna <- !is.null(ana)
        
        if (type == "MS")
        {
            if (!1 %in% MSLevel)
                return(FALSE)
            
            plF <- doMSPeakListFilter(plF, absMinIntensity, relMinIntensity, topMostPeaks, NULL, maxMZOverPrec,
                                      if (isAna || !reAverage) absMinAbundanceFeat,
                                      if (isAna || !reAverage) relMinAbundanceFeat,
                                      if (!isAna) absMinAbundanceFGroup else NULL,
                                      if (!isAna) relMinAbundanceFGroup else NULL,
                                      maxRelCumIntensity, deIsotope, removeMZs, TRUE, plF[precursor == TRUE]$mz,
                                      mzWindow, negate)
            if (!is.null(isolatePrec))
                plF <- isolatePrecInMSPeakList(plF, isolatePrec, negate)
        }
        else
        {
            if (!2 %in% MSLevel)
                return(FALSE)
            
            if (!isAna && !is.null(annotatedBy))
            {
                allAnnPLIDs <- unique(unlist(lapply(annotatedBy, function(ab)
                {
                    if (is.null(ab[[grp]]))
                        return(integer())
                    return(unlist(lapply(ab[[grp]]$fragInfo, "[[", "PLID")))
                })))
                
                if (length(allAnnPLIDs) == 0)
                {
                    if (!negate)
                        plF <- plF[retainPrecursor & precursor]
                }
                else
                {
                    if (negate)
                        plF[, keep := !ID %in% allAnnPLIDs]
                    else
                        plF[, keep := ID %in% allAnnPLIDs]
                    
                    if (retainPrecursor)
                        plF[precursor == TRUE, keep := TRUE]
                    plF <- plF[keep == TRUE][, keep := NULL]
                }
            }

            precMZ <- plF[precursor == TRUE]$mz
            if (length(precMZ) == 0)
            {
                # try to get precursor mz from MS peak list instead
                precMZ <- if (!is.null(ana))
                    obj[[ana, grp]]$MS[precursor == TRUE]$mz
                else
                    obj[[grp]]$MS[precursor == TRUE]$mz
            }
            plF <- doMSPeakListFilter(plF, absMinIntensity, relMinIntensity, topMostPeaks, minPeaks, maxMZOverPrec,
                                      absMinAbundanceFeat, relMinAbundanceFeat,
                                      if (is.null(ana)) absMinAbundanceFGroup else NULL,
                                      if (is.null(ana)) relMinAbundanceFGroup else NULL,
                                      maxRelCumIntensity, deIsotope, removeMZs, retainPrecursor, precMZ, mzWindow,
                                      negate)
        }
        
        return(!pl$ID %in% plF$ID)
    }, reAverage = reAverage)

    # apply after other filters as these may have removed all MSMS peaks
    if (withMSMS)
    {
        obj <- delete(obj, j = function(pl, grp, ana, type)
        {
            keep <- if (type == "MSMS")
                TRUE
            else if (!is.null(ana))
                !is.null(obj[[ana, grp]][["MSMS"]])
            else
                !is.null(obj[[grp]][["MSMS"]])
            
            if (negate)
                keep <- !keep
            
            return(if (keep) integer() else seq_len(nrow(pl)))
        }, reAverage = reAverage)
    }
    
    saveCacheData("filterMSPeakLists", obj, hash)

    newn <- length(obj)
    printf("Done! Filtered %d (%.2f%%) MS peaks. Remaining: %d\n", oldn - newn, if (oldn == 0) 0 else (1-(newn/oldn))*100, newn)

    return(obj)
})

#' @rdname filter
#' @export
setMethod("filterP", "MSPeakLists", function(obj, param = NULL, ..., annotatedBy = NULL)
{
    do.call(filter, c(list(obj, annotatedBy = annotatedBy),
                      prepAndVerifyParamForCall(param, "FilterMSPeakListsParam", ...)))
})

#' @describeIn MSPeakLists Deconvolutes MS peak lists by retaining only those mass peaks whose extracted ion
#'   chromatogram (EIC) correlates well with that of the precursor. This helps to remove mass peaks originating from
#'   co-eluting compounds and is highly recommended for data-independent acquisition (DIA, SWATH, etc.) data.
#'   Furthermore, it can also be useful for cleaning up MS1 data. The correlation coefficient between the EIC of each
#'   mass peak and that of the precursor is stored in the \code{corr} column of the peak lists (and can be visualised
#'   with \code{plotChroms}); mass peaks with a correlation below \code{threshold} are removed. For MS/MS peak lists
#'   (\code{MSLevel=2}) the correlation with the EIC of the MS1 peak of the feature is taken into account as well (the
#'   highest of both correlations is used).
#'
#'   \strong{NOTE}: \itemize{
#'
#'     \item Deconvolution is only applied for feature peak lists; afterwards the feature group peak lists are
#'     re-averaged (see the \code{reAverage} argument for more details).
#'     
#'     \item It is recommended to first apply basic filters (\emph{e.g.} to remove low intensity peaks) before
#'     deconvolution to avoid the need for excessive EIC generation.
#'
#'     \item \code{deconvolute} defaults to a small RT window \code{rtWindow=5} (see \link{MSPLEICParams}) when
#'     generating EICs. A value of \code{>0} is recommended to ensure the EIC covers the entire peak. However, values
#'     that are too large can include false data for correlation calculation (\emph{e.g.} from adjacent peaks).
#'     }
#'
#' @param threshold The minimum correlation coefficient (between \samp{0} and \samp{1}) between the EIC of a mass peak
#'   and that of the precursor (or, for MS/MS, the MS1 peak of the feature). Mass peaks with a lower correlation are
#'   removed.
#'
#' @aliases deconvolute
#' @export
setMethod("deconvolute", "MSPeakLists", function(obj, fGroups, MSLevel, threshold,
                                                 MSPLEICParams = getDefMSPLEICParams(rtWindow = 5))
{
    ac <- checkmate::makeAssertCollection()
    checkmate::assertClass(fGroups, "featureGroups", add = ac)
    checkmate::assertChoice(MSLevel, 1:2, add = ac)
    checkmate::assertNumber(threshold, lower = 0, upper = 1, finite = TRUE, add = ac)
    assertMSPLEICParams(MSPLEICParams, add = ac)
    checkmate::reportAssertions(ac)

    fTable <- featureTable(fGroups)
    
    hash <- makeHash(obj, fTable, MSLevel, threshold, MSPLEICParams)
    cached <- loadCacheData("deconvoluteMSPeakLists", hash)
    if (!is.null(cached))
        return(cached)
    
    EICs <- getMSPLEICs(obj, fGroups, names(fGroups), analyses(fGroups), maxGap = MSPLEICParams$maxGap,
                        minIntensityIMS = MSPLEICParams$minIntensityIMS, MSLevel = MSLevel,
                        fixedIsolationWidth = MSPLEICParams$fixedIsolationWindow, rtWindow = MSPLEICParams$rtWindow,
                        mzWindow = MSPLEICParams$mzWindow)
    
    fillEIC <- function(eic, at, retmin, retmax)
    {
        # first decompress EIC by filling intensities, but then trim again so that (1) we have gaps filled and (2) we
        # will only consider relevant EIC data.
        ret <- cbind(time = at, intensity = doFillEIXIntensities(at, eic[, "time"], eic[, "intensity"]))
        ret <- ret[numGTE(ret[, "time"], retmin - MSPLEICParams$rtWindow) &
                       numLTE(ret[, "time"], retmax + MSPLEICParams$rtWindow), , drop = FALSE]
        return(ret)
    }
    
    # UNDONE: specify EICParams as arg?
    EICsFeat <- NULL
    if (MSLevel == 2)
    {
        EICsFeat <- getFeatureEIXs(fGroups, "EIC", EIXParams = getDefEICParams(maxGap = MSPLEICParams$maxGap,
                                                                               minIntensityIMS = MSPLEICParams$minIntensityIMS,
                                                                               window = MSPLEICParams$rtWindow))
        EICsFeat <- Map(names(EICsFeat), EICsFeat, f = function(ana, anaEICs)
        {
            at <- attr(anaEICs, "allXValues")
            return(Map(names(anaEICs), anaEICs, f = function(grp, eic)
            {
                fillEIC(eic, at, fTable[[ana]][group == grp]$retmin, fTable[[ana]][group == grp]$retmax)
            }))
        })
    }
    
    MSMode <- if (MSLevel == 1) "MS" else "MSMS"
    MSModeOther <- if (MSLevel == 1) "MSMS" else "MS"
    
    obj@peakLists <- Map(names(obj@peakLists), obj@peakLists, f = function(ana, anaPLs)
    {
        at <- attr(EICs[[ana]], "allXValues")
        Map(names(anaPLs), anaPLs, f = function(grp, plsGrp)
        {
            # first, make sure other MS mode also will have a corr column
            plOther <- copy(plsGrp[[MSModeOther]])
            if (!is.null(plOther) && is.null(plOther[["corr"]]))
            {
                plOther[, corr := NA_real_]
                plsGrp[[MSModeOther]] <- plOther[]
            }
            
            if (is.null(plsGrp[[MSMode]]))
                return(plsGrp)
            
            grpEICs <- EICs[[ana]][[grp]]
            grpEICs <- Map(names(grpEICs), grpEICs, f = function(id, eic)
            {
                fillEIC(eic, at, fTable[[ana]][group == grp]$retmin, fTable[[ana]][group == grp]$retmax)
            })
            eicm <- do.call(cbind, lapply(grpEICs, \(eic) eic[, "intensity"]))
            colnames(eicm) <- names(grpEICs)
            
            pl <- copy(plsGrp[[MSMode]])
            precID <- as.character(pl[precursor == TRUE]$ID) # NOTE: IDs are stored as strings in EIC list
            corrSpecPrec <- numeric()
            if (length(precID) != 0L)
            {
                precInd <- which(names(grpEICs) == precID)
                if (length(precInd) != 0L)
                    corrSpecPrec <- cor(eicm[, precInd], eicm, use = "pairwise.complete.obs")
            }
                
            corrSpec1Prec <- numeric()
            if (MSLevel == 2)
            {
                eic <- EICsFeat[[ana]][[grp]]
                if (!is.null(eic))
                    corrSpec1Prec <- cor(eic[, "intensity"], eicm, use = "pairwise.complete.obs")
            }
            
            corrs <- if (length(corrSpecPrec) > 0 && length(corrSpec1Prec) > 0)
                pmax(corrSpecPrec, corrSpec1Prec)
            else if (length(corrSpecPrec) > 0)
                corrSpecPrec
            else
                corrSpec1Prec
            pl[, corr := corrs[, as.character(ID)]]
            
            plsGrp[[MSMode]] <- pl[]
            
            return(plsGrp)
        })
    })
    
    ret <- delete(obj, j = function(pl, grp, ana, type)
    {
        if ((type == "MS" && MSLevel == 2) || (type == "MSMS" && MSLevel == 1) || is.null(ana))
            return(FALSE)
        return(pl$corr < threshold)
    }, reAverage = TRUE)
    
    saveCacheData("deconvoluteMSPeakLists", ret, hash)
    
    return(ret)
})

#' @describeIn MSPeakLists Plots a spectrum using MS or MS/MS peak lists for a given feature group. Two spectra can be
#'   compared when two feature groups are specified.
#' @export
setMethod("plotSpectrum", "MSPeakLists", function(obj, groupName, analysis = NULL, MSLevel = 1, title = NULL,
                                                  normalized = "multiple", specSimParams = getDefSpecSimParams(),
                                                  xlim = NULL, ylim = NULL, showLegend = TRUE, ...)
{
    ac <- checkmate::makeAssertCollection()
    checkmate::assertCharacter(groupName, min.len = 1, max.len = 2, min.chars = 1, add = ac)
    checkmate::assertCharacter(analysis, min.len = 1, max.len = 2, min.chars = 1, null.ok = TRUE, add = ac)
    if (!is.null(analysis) && length(analysis) != length(groupName))
        stop("Lengths of analysis and groupName should be equal.")
    checkmate::assertChoice(MSLevel, 1:2, add = ac)
    checkmate::assertString(title, null.ok = TRUE, add = ac)
    assertPlotSpecNorm(normalized, add = ac)
    assertSpecSimParams(specSimParams, add = ac)
    assertXYLim(xlim, ylim, add = ac)
    checkmate::assertFlag(showLegend, add = ac)
    checkmate::reportAssertions(ac)

    if (length(obj) == 0)
        return(NULL)

    setTitle <- is.null(title)
    if (setTitle)
        title <- getMSPeakListPlotTitle(MSLevel, analysis, groupName)
    
    if (length(groupName) == 1)
    {
        spec <- getSpec(obj, groupName, MSLevel, analysis)
        if (is.null(spec))
            return(NULL)
        
        makeMSPlot(getMSPlotData(spec, 2, isTRUE(normalized)), 1, xlim, ylim, main = title, showLegend = showLegend, ...)
    }
    else
    {
        if (setTitle)
        {
            sim <- spectrumSimilarity(obj, groupName[1], groupName[2], analysis[1], analysis[2], MSLevel, specSimParams,
                                      NAToZero = TRUE, drop = TRUE)
            title <- c(title, sprintf("Similarity: %.2f", sim))
        }
        
        binnedPLs <- getBinnedPLPair(obj, groupName, analysis, MSLevel, specSimParams, "unique", mustExist = TRUE,
                                     normalizedIntensities = !isFALSE(normalized))
        plotData <- getMSPlotDataOverlay(binnedPLs, TRUE, FALSE, 2, "overlap")
        makeMSPlotOverlay(plotData, title, 1, xlim, ylim, !isFALSE(normalized), showLegend = showLegend, ...)
    }
})

setMethod("plotSpectrumHash", "MSPeakLists", function(obj, groupName, analysis = NULL, MSLevel = 1, title = NULL,
                                                      normalized = "multiple", specSimParams = getDefSpecSimParams(),
                                                      ...)
{
    if (length(groupName) == 1)
        sp <- getSpec(obj, groupName, MSLevel, analysis)
    else
        sp <- c(getSpec(obj, groupName[1], MSLevel, analysis[1]),
                getSpec(obj, groupName[2], MSLevel, analysis[2]))
    return(makeHash(sp, title, normalized, specSimParams, ...))
})

#' @describeIn MSPeakLists Plots extracted ion chromatograms (EICs) of the mass peaks in the peak list of a feature or
#'   feature group. If correlation values were calculated with \code{deconvolute}, then these are shown in the legend.
#'
#' @param fGroups The \code{\link{featureGroups}} object that was used to generate the peak lists.
#' @param retMin Plot retention time in minutes (instead of seconds).
#' @param EICs Internal parameter for now and should be kept at \code{NULL} (default).
#'
#' @template MSPLEICParams-arg
#'
#' @export
setMethod("plotChroms", "MSPeakLists", function(obj, fGroups, groupName, analysis = NULL, MSLevel = 1,
                                                MSPLEICParams = getDefMSPLEICParams(), retMin = FALSE, title = NULL,
                                                showLegend = TRUE, xlim = NULL, ylim = NULL, EICs = NULL, ...)
{
    ac <- checkmate::makeAssertCollection()
    checkmate::assertClass(fGroups, "featureGroups", add = ac)
    checkmate::assertChoice(groupName, intersect(groupNames(obj), names(fGroups)), add = ac)
    checkmate::assertChoice(analysis, intersect(analyses(obj), analyses(fGroups)), null.ok = TRUE, add = ac)
    checkmate::assertChoice(MSLevel, 1:2, add = ac)
    assertMSPLEICParams(MSPLEICParams, add = ac)
    checkmate::assertFlag(retMin, add = ac)
    checkmate::assertString(title, null.ok = TRUE, add = ac)
    checkmate::assertFlag(showLegend, add = ac)
    assertXYLim(xlim, ylim, add = ac)
    checkmate::reportAssertions(ac)
    
    if (is.null(title))
        title <- getMSPeakListPlotTitle(MSLevel, analysis, groupName)
    xlab <- if (retMin) "Retention Time (min)" else "Retention Time (s)"
    
    if (is.null(EICs))
        EICs <- getMSPLEICs(obj, fGroups, groupName, analysis, maxGap = MSPLEICParams$maxGap,
                            minIntensityIMS = MSPLEICParams$minIntensityIMS, MSLevel = MSLevel,
                            fixedIsolationWidth = MSPLEICParams$fixedIsolationWindow,
                            rtWindow = MSPLEICParams$rtWindow, mzWindow = MSPLEICParams$mzWindow,
                            pad = TRUE)
    else
    {
        # filter to relevant analyses and groups (analogous to filterEIXs for featureGroups)
        if (!is.null(analysis))
            EICs <- EICs[names(EICs) %chin% analysis]
        EICs <- lapply(EICs, function(anaEICs) anaEICs[names(anaEICs) %chin% groupName])
    }
    
    # So far only one unique groupName and one unique analysis is supported, however, these are distributed over the
    # list structure if analysis==NULL. Simplify the EICs here to a flat list
    EICsFlat <- unlist(EICs, recursive = FALSE) |> unlist(recursive = FALSE)
    
    if (length(EICsFlat) == 0)
    {
        noDataPlot()
        return(invisible(NULL))
    }
    
    # figure out relevant spectral data and make sure EICs are mz sorted
    EICMeta <- rbindlist(lapply(names(EICs), function(ana)
    {
        rbindlist(lapply(names(EICs[[ana]]), \(grp)
        {
            data.table(analysis = ana, group = grp, ID = as.integer(names(EICs[[ana]][[grp]])))
        }))
    }))
    MSMode <- if (MSLevel == 1) "MS" else "MSMS"
    tab <- as.data.table(obj, averaged = FALSE)[group %chin% groupName & type == MSMode]
    tab <- subsetDTColumnsIfPresent(tab, c("analysis", "group", "ID", "mz", "precursor", "corr"))
    EICSpec <- merge(EICMeta, tab, by = c("analysis", "group", "ID"), all.x = TRUE, sort = FALSE)
    EICSpec[, sortedOrder := seq_len(.N)]
    setorderv(EICSpec, "mz")
    EICFlat <- EICsFlat[EICSpec$sortedOrder]
    
    # prepare EICs for plotting
    if (retMin)
    {
        EICsFlat <- lapply(EICsFlat, function(eg)
        {
            eg[, "time"] <- eg[, "time"] / 60
            return(eg)
        })
    }
    
    cols <- colorRampPalette(RColorBrewer::brewer.pal(12, "Paired"))(length(EICsFlat))
    
    if (showLegend)
    {
        legTxts <- sprintf("%.4f", EICSpec$mz)
        if (!is.null(EICSpec[["corr"]]) && any(!is.na(EICSpec$corr)))
            legTxts <- paste(legTxts, sprintf("(r: %.2f)", EICSpec$corr))
        if (any(EICSpec$precursor))
            legTxts[EICSpec$precursor] <- paste(legTxts[EICSpec$precursor], "(precursor)")
        
        makeLegend <- function(x, y, ...)
        {
            return(legend(x, y, legTxts, col = cols, text.col = cols, lty = 1, xpd = NA, ncol = 1, cex = 0.75,
                          bty = "n", ...))
        }
        
        plot.new()
        leg <- makeLegend(0, 0, plot = FALSE)
        lw <- (grconvertX(leg$rect$w, to = "ndc") - grconvertX(0, to = "ndc"))
        lw <- min(lw, 0.5) # don't make it too wide
        withr::local_par(list(omd = c(0, 1 - lw, 0, 1), new = TRUE))
    }
    
    if (is.null(xlim))
        xlim <- range(unlist(lapply(EICsFlat, \(ea) range(ea[, "time"]))))
    if (is.null(ylim))
        ylim <- c(0, max(unlist(lapply(EICsFlat, \(ea) max(ea[, "intensity"])))))
    
    plot(0, type = "n", main = title, xlab = xlab, ylab = "Intensity", xlim = xlim, ylim = ylim, ...)
    
    for (i in seq_along(EICsFlat))
        lines(EICsFlat[[i]][, "time"], EICsFlat[[i]][, "intensity"], col = cols[i], lwd = if (EICSpec$precursor[i]) 2 else 1)
    
    if (showLegend)
        makeLegend(par("usr")[2], par("usr")[4])
    
    invisible(NULL)
})

setMethod("plotChromsHash", "MSPeakLists", function(obj, fGroups, groupName, analysis = NULL, MSLevel = 1,
                                                    MSPLEICParams = getDefMSPLEICParams(),
                                                    retMin = FALSE, title = NULL, showLegend = TRUE, IMS = "maybe",
                                                    xlim = NULL, ylim = NULL, EICs = NULL, ...)
{
    args <- allArgs(FALSE)
    if (!is.null(EICs))
    {
        # filter to relevant analyses/groups to speed up hashing
        if (!is.null(analysis))
            EICs <- EICs[names(EICs) %chin% analysis]
        EICs <- lapply(EICs, function(anaEICs) anaEICs[names(anaEICs) %chin% groupName])
    }
    makeHash(args[setdiff(names(args), c("obj", "fGroups", "EICs"))], EICs, obj@peakLists,
             groupInfo(fGroups)[group %chin% groupName], as.data.table(fGroups)[group %chin% groupName])
})

#' @describeIn MSPeakLists Calculates the spectral similarity between two or more spectra.
#'
#' @param groupName1,groupName2 The names of the feature groups for which the comparison should be made. If both
#'   arguments are specified then a comparison is made with the spectra specified by \code{groupName1} \emph{vs} those
#'   specified by \code{groupName2}. The length of either can be \samp{>1} to generate a comparison matrix.
#'   Alternatively, if \code{groupName2} is \code{NULL} then all the spectra specified in \code{groupName1} will be
#'   compared with eachother, \emph{i.e.} resulting in a square similarity matrix.
#' @param analysis1,analysis2 The name of the analysis (analyses) for the comparison. If \code{NULL} then data from the
#'   feature group averaged peak list is used. Otherwise, should be the same length as
#'   \code{groupName1}/\code{groupName2}.
#' @param NAToZero Set to \code{TRUE} to convert \code{NA} similarities (\emph{i.e.} when no similarity could be
#'   calculated) to zero values.
#' @param drop If set to \code{TRUE} and if the comparison is made between two spectra then \code{\link{drop}} is used
#'   to reduce the \code{matrix} return value to a \code{numeric} vector.
#'
#' @author For \code{spectrumSimilarity}: major contributions by Bas van de Velde for spectral binning and similarity
#'   calculation.
#'   
#' @section Source: \code{spectrumSimilarity}: The principles of spectral binning and cosine similarity calculations
#'   were loosely was based on the code from \code{SpectrumSimilarity()} function of \pkg{OrgMassSpecR}.
#'
#' @aliases spectrumSimilarity
#' @export
setMethod("spectrumSimilarity", "MSPeakLists", function(obj, groupName1, groupName2 = NULL, analysis1 = NULL,
                                                        analysis2 = NULL, MSLevel = 1,
                                                        specSimParams = getDefSpecSimParams(),
                                                        NAToZero = FALSE, drop = TRUE)
{
    # NOTE: keep args in sync with sets method

    if (length(obj) == 0)
        return(NULL)
    
    ac <- checkmate::makeAssertCollection()
    aapply(checkmate::assertSubset, . ~ groupName1 + groupName2, empty.ok = c(FALSE, TRUE),
           fixed = list(choices = groupNames(obj), add = ac))
    aapply(checkmate::assertSubset, . ~ analysis1 + analysis2, empty.ok = TRUE,
           fixed = list(choices = analyses(obj), add = ac))
    checkmate::assertChoice(MSLevel, 1:2, add = ac)
    assertSpecSimParams(specSimParams, add = ac)
    aapply(checkmate::assertFlag, . ~ NAToZero + drop, fixed = list(add = ac))
    checkmate::reportAssertions(ac)
    
    if (is.null(groupName2))
    {
        # calculate dist matrix
        PLP <- getSimPLAndPrec(obj, groupName1, analysis1, MSLevel, specSimParams, 1)
        if (is.null(PLP))
        {
            sims <- matrix(NA_real_, length(groupName1), length(groupName1))
            rownames(sims) <- colnames(sims) <- names(groupName1)
        }
        else
        {
            sims <- specDistMatrix(PLP$specs, specSimParams$method, specSimParams$shift, PLP$precs,
                                   specSimParams$mzWeight, specSimParams$intWeight, specSimParams$absMzDev)
            rownames(sims) <- colnames(sims) <- names(PLP$specs)
            sims <- expandFillSpecSimilarities(sims, groupName1, groupName1)
        }
    }
    else
    {
        PLP1 <- getSimPLAndPrec(obj, groupName1, analysis1, MSLevel, specSimParams, 1)
        PLP2 <- getSimPLAndPrec(obj, groupName2, analysis2, MSLevel, specSimParams, 2)
        if (is.null(PLP1) || is.null(PLP2))
        {
            sims <- matrix(NA_real_, length(groupName1), length(groupName2))
            rownames(sims) <- groupName1; colnames(sims) <- groupName2
        }
        else
        {
            sims <- specDistRect(PLP1$specs, PLP2$specs, specSimParams$method, specSimParams$shift, PLP1$precs,
                                 PLP2$precs, specSimParams$mzWeight, specSimParams$intWeight, specSimParams$absMzDev)
            rownames(sims) <- names(PLP1$specs); colnames(sims) <- names(PLP2$specs)
            sims <- expandFillSpecSimilarities(sims, groupName1, groupName2)
        }
    }
    
    if (NAToZero)
        sims[is.na(sims)] <- 0
    
    return(if (drop && length(sims) == 1) drop(sims) else sims)
})

#' @describeIn MSPeakLists Calculates the spectral similarity between spectra from IMS features (or feature groups)
#'   and their IMS precursors in post mobility workflows (see \code{\link[=assignMobilities_feat]{assignMobilities}}).
#'
#' @param doFGroups Set to \code{TRUE} to compare spectra of feature groups, \code{FALSE} to compare spectra of
#'   features.
#' @param warn Set to \code{TRUE} to show a warning when no relevant feature group data is found.
#'
#' @return \code{spectrumSimilarityIMS} returns a \code{data.table} with spectral similarities for each IMS
#'   precursor and feature pair.
#'
#' @aliases spectrumSimilarityIMS,MSPeakLists-method
#' @aliases spectrumSimilarityIMS
#' @export
setMethod("spectrumSimilarityIMS", "MSPeakLists", function(obj, fGroups, doFGroups = TRUE, warn = TRUE, ...)
{
    if (length(obj) == 0)
        return(NULL)
    
    checkmate::assertClass(fGroups, "featureGroups")
    aapply(checkmate::assertFlag, . ~ doFGroups + warn)
    
    if (!hasIMS(fGroups))
        stop("No mobility data available in feature groups.", call. = FALSE)
    
    gInfo <- groupInfo(fGroups)
    gInfo <- gInfo[group %chin% groupNames(obj) & (group %chin% ims_precursor_group | ims_precursor_group %chin% group)]
    anas <- analyses(obj)
    
    if (nrow(gInfo) == 0)
    {
        if (warn)
            warning("No relevant feature group data found.", call. = FALSE)
        return(NULL)
    }
    
    return(rbindlist(lapply(gInfo[is.na(ims_precursor_group)]$group, function(g)
    {
        mg <- gInfo[ims_precursor_group == g]$group
        
        if (doFGroups)
        {
            s <- spectrumSimilarity(obj, groupName1 = mg, groupName2 = g, ..., drop = FALSE)
            return(data.table(group = mg, ims_precursor_group = g, similarity = s[, 1]))
        }
        
        rbindlist(lapply(anas, function(a)
        {
            s <- spectrumSimilarity(obj, groupName1 = mg, groupName2 = g, analysis1 = rep(a, length(mg)),
                                    analysis2 = a, ..., drop = FALSE)
            return(data.table(group = mg, ims_precursor_group = g, analysis = a, similarity = s[, 1]))
        }))
    })))
})


#' Generation of MS Peak Lists
#'
#' Functionality to convert MS and MS/MS spectra into MS peak lists.
#'
#' Data processing steps that use mass spectral data (\emph{e.g.} \link[=generateFormulas]{formula generation} and
#' \link[=generateCompounds]{compound generation}) typically use 'MS peak lists', which are tables storing the
#' \emph{m/z}, intensity and other data from the raw mass spectra. The \code{generateMSPeakLists} function generates MS
#' and MS/MS peak lists first for all features (or a subset, if the \code{topMost} argument is set). During this step
#' multiple spectra over the feature elution profile are averaged. Subsequently, peak lists will be generated for each
#' feature group by averaging peak lists of the features within the group. The data processing steps that uses peak
#' lists will either use the data from individual features or from group averaged peak lists. For instance, the former
#' may be used by formulae calculation, while compound identification and plotting functionality typically uses group
#' averaged peak lists.
#'
#' @param fGroups The \code{\link{featureGroups}} object for which MS peak lists should be generated.
#' @param topMost Only extract MS peak lists from a maximum of \code{topMost} features with highest intensity. If
#'   \code{NULL} all features will be used.
#' @param avgFeatParams Parameters used for averaging MS peak lists of individual features. Analogous to
#'   \code{avgFGroupParams}.
#'
#' @template mspl_algo-args
#' @template fixedIso-arg
#'
#' @section Deprecated algorithms: Prior to \pkg{patRoon} 3.0 the \code{generateMSPeakLists} function was a wrapper to
#'   the now deprecated functions \code{\link{generateMSPeakListsMzR}}, \code{\link{generateMSPeakListsDA}} and
#'   \code{\link{generateMSPeakListsDAFMF}}. These functions are now unmaintained and may not (fully) work anymore. The
#'   current interface is much faster and provides most of the previous functionality (and additional). However, please
#'   provide feedback if you feel any functionality is missing.
#'
#' @templateVar what \code{generateMSPeakLists}
#' @templateVar noProfile TRUE
#' @template uses-msdata
#'
#' @section Sets workflows: With a \link[=sets-workflow]{sets workflow}, the feature group averaged peak lists are made
#'   per set. This is important, because for averaging peak lists cannot be mixed, for instance, when different
#'   ionization modes were used to generate the sets. The group averaged peaklists are then simply combined and labelled
#'   in the final peak lists. However, annotation and most other functionality typically uses only the (uncombined and)
#'   set specific peak lists, as most algorithms cannot work with mixed peak lists.
#'
#' @return An \code{\link{MSPeakLists}} object.
#'
#' @name generateMSPeakLists
#' @aliases generateMSPeakLists
#' @aliases generateMSPeakLists,featureGroups-method
#'
#' @export
setMethod("generateMSPeakLists", "featureGroups", function(fGroups, maxMSRTWindow = defaultLim("retention", "narrow"),
                                                           fixedIsolationWidth = FALSE, topMost = NULL,
                                                           avgFeatParams = getDefAvgPListParams(),
                                                           avgFGroupParams = getDefAvgPListParams())
{
    ac <- checkmate::makeAssertCollection()
    checkmate::assertNumber(maxMSRTWindow, lower = 0.01, finite = TRUE, null.ok = TRUE, add = ac)
    assertFixedIsoArg(fixedIsolationWidth, add = ac)
    checkmate::assertCount(topMost, positive = TRUE, null.ok = TRUE, add = ac)
    assertAvgPListParams(avgFeatParams, add = ac)
    assertAvgPListParams(avgFGroupParams, add = ac)
    checkmate::reportAssertions(ac)

    if (length(fGroups) == 0)
        return(MSPeakLists(algorithm = "patroon"))
    
    avgFeatParamsMS <- avgFeatParamsMSMS <-
        avgFeatParams[setdiff(names(avgFeatParams), c("withPrecursorMS", "pruneMissingPrecursorMS", "retainPrecursorMSMS"))]
    avgFeatParamsMS$withPrecursor <- avgFeatParams$withPrecursorMS
    avgFeatParamsMS$retainPrecursor <- TRUE
    avgFeatParamsMS$pruneMissingPrecursor <- avgFeatParams$pruneMissingPrecursorMS
    avgFeatParamsMSMS$withPrecursor <- FALSE
    avgFeatParamsMSMS$pruneMissingPrecursor <- FALSE
    avgFeatParamsMSMS$retainPrecursor <- avgFeatParams$retainPrecursorMSMS
    
    # if topMost is specified, make list (topAna) of topMost intense analyses
    topAna <- if (!is.null(topMost) && topMost < length(analyses(fGroups)))
    {
        anas <- analyses(fGroups)
        sapply(groupTable(fGroups), function(ints) anas[order(ints, decreasing = TRUE)[seq_len(topMost)]],
               simplify = FALSE)
    }
    
    getMSPL <- function(backend, ft, params, MSLevel)
    {
        fiw <- if (isFALSE(fixedIsolationWidth)) 0 else if (anyNA(fixedIsolationWidth)) -1 else fixedIsolationWidth
        ret <- getMSPeakLists(backend, ft$retmin, ft$retmax, ft$mz, fiw, withPrecursor = params$withPrecursor,
                              retainPrecursor = params$retainPrecursor, MSLevel = MSLevel, method = params$method,
                              mzWindow = params$clusterMzWindow, startMobs = ft$mobmin,
                              endMobs = ft$mobmax, relMinAbundance = params$relMinAbundance,
                              absMinAbundance = params$absMinAbundance, maxRelCumIntensity = params$maxRelCumIntensity,
                              smoothWindowIMS = params$smoothWindowIMS, halfWindowIMS = params$halfWindowIMS,
                              maxGapIMS = params$maxGapIMS, topMost = params$topMost,
                              minIntensityIMS = params$minIntensityIMS, minIntensityPre = params$minIntensityPre,
                              minIntensityPost = params$minIntensityPost, minBPIntensity = 0)
        names(ret) <- ft$group
        ret <- Map(ret, ft$mz[match(names(ret), ft$group)], f = function(pl, pmz)
        {
            if (length(pl$mz) == 0)
                return(NULL)
            setDT(pl)
            pl <- assignPrecursorToMSPeakList(pl, pmz)
            if (params$pruneMissingPrecursor && !any(pl$precursor))
                pl <- pl[0]
            pl[, ID := seq_len(nrow(pl))]
            setcolorder(pl, "ID")
            return(pl)
        })
        ret <- pruneList(ret)
        return(ret)
    }
    
    fTable <- featureTable(fGroups)
    gNames <- names(fGroups)
    cacheDB <- openCacheDBScope()
    needIMS <- hasIMS(fGroups)
    anaHashes <- getMSFileHashesFromAvailBackend(analysisInfo(fGroups), needTypes = if (needIMS) "ims" else c("ims", "centroid"))
    
    printf("Loading all MS peak lists for %d feature groups and %d analyses...\n", length(fGroups),
           length(analyses(fGroups)))
    featurePLs <- applyMSData(analysisInfo(fGroups), fTable, needTypes = if (needIMS) "ims" else c("ims", "centroid"), func = function(ana, path, backend, ft)
    {
        baseHash <- makeHash(anaHashes[[ana]], maxMSRTWindow, fixedIsolationWidth, topMost, avgFeatParams)
        
        ft <- copy(ft)
        ft <- subsetDTColumnsIfPresent(ft, c("mz", "ret", "retmin", "retmax", "mobmin", "mobmax", "group"))
        
        if (!is.null(topMost))
            ft <- ft[sapply(group, function(g) ana %in% topAna[[g]]) == TRUE]

        ft[, hash := makeHash(baseHash, .SD), by = seq_len(nrow(ft)), .SDcols = setdiff(names(ft), "group")]
        
        cachedData <- pruneList(loadCacheData("MSPeakLists", ft$hash, cacheDB, simplify = FALSE))
        if (length(cachedData) > 0)
            names(cachedData) <- ft$group[match(names(cachedData), ft$hash)]
        
        ft <- ft[!group %chin% names(cachedData)]
        
        if (nrow(ft) == 0)
        {
            # all cached
            cachedData <- cachedData[intersect(gNames, names(cachedData))] # sync fg order
            return(cachedData)
        }
        
        if (!is.null(maxMSRTWindow))
        {
            ft[, retmin := pmax(retmin, ret - maxMSRTWindow)]
            ft[, retmax := pmin(retmax, ret + maxMSRTWindow)]
        }
        for (col in c("mobmin", "mobmax"))
        {
            if (is.null(ft[[col]]))
                set(ft, j = col, value = 0)
            else
                setnafill(ft, fill = 0, cols = col)
        }
        
        openMSReadBackend(backend, path)
        
        MSMD2 <- getMSMetadata(backend, 2)
        # eg Agilent data does not always export isolation windows :-(
        if (isFALSE(fixedIsolationWidth) && all(MSMD2$isolationRangeMin == 0) && all(MSMD2$isolationRangeMax == 0))
        {
            stop(sprintf("No isolation window information found in MS/MS metadata for analysis '%s'. ", ana),
                         "Please set fixedIsolationWidth to a numeric value or NA.", call. = FALSE)
        }
        
        msplMS <- getMSPL(backend, ft, avgFeatParamsMS, 1)
        msplMSMS <- getMSPL(backend, ft, avgFeatParamsMSMS, 2)

        mspl <- sapply(union(names(msplMS), names(msplMSMS)), function(gn)
        {
            pruneList(list(MS = msplMS[[gn]], MSMS = msplMSMS[[gn]]))
        }, simplify = FALSE)

        if (length(cachedData) > 0)
            mspl <- c(mspl, cachedData)
        
        mspl <- mspl[intersect(gNames, names(mspl))] # sync fg order

        saveCacheDataList("MSPeakLists", mspl, ft$hash[match(names(mspl), ft$group)], cacheDB)
        
        return(mspl)        
    })
    
    return(MSPeakLists(peakLists = featurePLs, metadata = list(), avgPeakListArgs = avgFGroupParams,
                       origFGNames = gNames, algorithm = "patroon"))
})

#' @rdname generateMSPeakLists
#' @export
setMethod("generateMSPeakLists", "featureGroupsSet", function(fGroups, ...)
{
    generateMSPeakListsSet(fGroups, generateMSPeakLists, ...)
})

#' @rdname generateMSPeakLists
#' @export
setMethod("generateMSPeakListsP", "featureGroups", function(obj, param = NULL, ...)
{
    do.call(generateMSPeakLists, c(list(obj), prepAndVerifyParamForCall(param, "MSPeakListsParam", ...)))
})
