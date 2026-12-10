# SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

#' @include main.R
#' @include features.R
#' @include feature_groups.R
NULL

#' Feature groups comparison class
#'
#' This class is used for comparing different \code{\link{featureGroups}}
#' objects.
#'
#' Objects from this class are returned by \code{\link{comparison}}.
#'
#' @slot fGroupsList A \code{list} of \code{\link{featureGroups}} object that
#'   were compared
#' @slot comparedFGroups A \emph{pseudo} \code{featureGroups} object containing
#'   grouped feature groups.
#'
#' @param x A \code{featureGroupsComparison} object.
#'
#' @templateVar seli labels
#' @templateVar selOrderi names()
#' @templateVar dollarOpName label
#' @template sub_sel_del-args

#' @export
featureGroupsComparison <- setClass("featureGroupsComparison",
                                    slots = c(fGroupsList = "list", comparedFGroups = "featureGroups"))

#' @describeIn featureGroupsComparison Obtain the labels that were given to each compared feature group.
#' @export
setMethod("names", "featureGroupsComparison", function(x) names(x@fGroupsList))

#' @describeIn featureGroupsComparison Number of feature groups objects that were compared.
#' @export
setMethod("length", "featureGroupsComparison", function(x) length(x@fGroupsList))

#' @describeIn featureGroupsComparison Subset on labels that were assigned to compared feature groups.
#' @param \dots Ignored.
#' @export
setMethod("[", c("featureGroupsComparison", "ANY", "missing", "missing"), function(x, i, ...)
{
    if (!missing(i))
    {
        i <- assertSubsetArgAndToChr(i, names(x))
        x@fGroupsList <- x@fGroupsList[i]
        x@comparedFGroups <- x@comparedFGroups[i]
    }

    return(x)
})

#' @describeIn featureGroupsComparison Extract a \code{\link{featureGroups}} object by its label.
#' @export
setMethod("[[", c("featureGroupsComparison", "ANY", "missing"), function(x, i, j)
{
    assertExtractArg(i)
    return(x@fGroupsList[[i]])
})

#' @describeIn featureGroupsComparison Extract a compound table for a feature group.
#' @export
setMethod("$", "featureGroupsComparison", function(x, name)
{
    eval(substitute(x@fGroupsList$NAME_ARG, list(NAME_ARG = name)))
})

# dummy class to differentiate between (non-)sets objects
#' @rdname featureGroupsComparison-class
#' @export
featureGroupsComparisonSet <- setClass("featureGroupsComparisonSet", contains = "featureGroupsComparison")


#' Comparing feature groups
#'
#' Functionality to compare feature groups and make a consensus.
#'
#' Feature groups objects originating from differing feature finding and/or grouping algorithms (or their parameters)
#' may be compared to assess their output and generate a consensus.
#'
#' @param \dots For \code{comparison}: \code{featureGroups} objects that should
#'   be compared. If the arguments are named (\emph{e.g.} \code{myGroups =
#'   fGroups}) then these are used for labelling, otherwise objects are
#'   automatically labelled by their \code{\link{algorithm}}.
#'
#'   For \code{plot}, \code{plotVenn}, \code{plotChord}: further options passed to \code{plot}, \CRANpkg{VennDiagram}
#'   plotting functions (\emph{e.g.} \code{\link{draw.pairwise.venn}}) and \code{\link{chordDiagram}} respectively.
#'
#'   For \code{plotUpSet}: any further arguments passed to the \code{plotUpSet} method defined for
#'   \code{\link{featureGroups}}.
#' @param which A character vector specifying one or more labels of compared feature groups. For \code{plotVenn}: if
#'   \code{NULL} then all compared groups are used.
#'
#' @name featureGroups-compare
NULL

#' @rdname featureGroups-compare
featuresFromFeatGroups <- setClass("featuresFromFeatGroups", contains = "features")
setMethod("initialize", "featuresFromFeatGroups",
          function(.Object, ...) callNextMethod(.Object, algorithm = "collapsed_feature_groups", ...))

.featuresFromFeatGroupsSchema <- list(
    class = "featuresFromFeatGroups",
    version = 1L,
    description = "Pseudo features collapsed from compared feature groups.",
    include = "features",
    fields = list(),
    optional = character(),
    tables = list()
)
.featuresFromFeatGroupsMapping <- list()

#' @rdname featureGroups-compare
#' @export
featuresConsensus <- setClass("featuresConsensus", contains = "features")

.featuresConsensusSchema <- list(
    class = "featuresConsensus",
    version = 1L,
    description = "Consensus features from compared feature groups.",
    include = "features",
    fields = list(),
    optional = character(),
    tables = list()
)
.featuresConsensusMapping <- list()

#' @rdname featureGroups-compare
#' @export
featureGroupsConsensus <- setClass("featureGroupsConsensus", contains = "featureGroups")

.featureGroupsConsensusSchema <- list(
    class = "featureGroupsConsensus",
    version = 1L,
    description = "Consensus feature groups from a comparison.",
    include = "featureGroups",
    fields = list(),
    optional = character(),
    tables = list()
)
.featureGroupsConsensusMapping <- list()


# pseudo features: feature groups are converted to features by averaging their
# intensities. Given feature group objects are then considered as an 'analysis'.
convertFGroupsToPseudoFeatures <- function(fGroupsList)
{
    fGNames <- names(fGroupsList)

    flist <- list()
    hasM <- FALSE
    for (fgi in seq_along(fGroupsList))
    {
        if (length(fGroupsList[[fgi]]) == 0)
        {
            flist[[fGNames[fgi]]] <- data.table(ID = character(), ret = numeric(), mz = numeric(), intensity = numeric(),
                                                area = numeric(), retmin = numeric(), retmax = numeric(), mzmin = numeric(),
                                                mzmax = numeric())
            next
        }

        gt <- groupTable(fGroupsList[[fgi]])
        gi <- groupInfo(fGroupsList[[fgi]])

        # use group info as basis
        ft <- gi[, c("ret", "mz"), with = FALSE]
        ft[, ID := colnames(gt)]

        if (nrow(ft) == 0)
            ft[, intensity := 0]
        else
        {
            avgit <- transpose(gt[, lapply(.SD, mean)])
            setnames(avgit, 1, "intensity")
            ft <- cbind(ft, avgit)
        }

        # dummy ranges
        ft[, retmin := ret - 3]
        ft[, retmax := ret + 3]
        ft[, mzmin := mz - 0.0025]
        ft[, mzmax := mz + 0.0025]

        # dummy area
        ft[, area := intensity * 2.5]
        
        if (hasIMS(fGroupsList[[fgi]]))
        {
            ft[, mobility := gi$mobility]
            ft[, mobmin := mobility - 0.05]
            ft[, mobmax := mobility + 0.05]
            if (!is.null(gi$CCS))
                ft[, CCS := gi$CCS]
            hasM <- TRUE
        }

        flist[[fGNames[fgi]]] <- ft
    }

    anaInfo <- data.table(analysis = fGNames, replicate = fGNames, blank = "", path = ".")

    return(featuresFromFeatGroups(features = flist, analysisInfo = anaInfo, hasIMS = hasM))
}

groupPseudoFeatures <- function(pf, groupAlgo, groupArgs)
{
    if (groupAlgo == "xcms" || groupAlgo == "xcms3" || groupAlgo == "kpic2")
        groupArgs <- c(list(loadRawData = FALSE), groupArgs)
    return(do.call(groupFeatures, c(list(pf, groupAlgo), groupArgs)))
}

#' @details The \code{comparison} method generates a
#'   \code{\link{featureGroupsComparison}} object from given feature groups
#'   objects, which in turn may be used for (visually) comparing presence of
#'   feature groups and generating a consensus. Internally, this function will
#'   collapse each feature groups object to \emph{pseudo} features objects by
#'   averaging their retention times, \emph{m/z} values and intensities, where
#'   each original feature groups object becomes an 'analysis'. All
#'   \emph{pseudo} features are then grouped using
#'   \link[=groupFeatures]{regular feature grouping algorithms} so that a
#'   comparison can be made.
#'
#' @param groupAlgo The \code{\link[=groupFeatures]{feature grouping algorithm}} that should be used for grouping
#'   \emph{pseudo} features (see details). Valid values are: \code{"xcms"}, \code{xcms3}, \code{kpic2}, \code{"openms"}
#'   or \code{"greedy"}.
#'
#'   \IMSWF For IMS workflows the algorithm selection is equally limited to as what is used by
#'   \code{\link[=groupFeatures]{feature grouping}}, \emph{i.e.} only \code{greedy} is currently supported.
#' @param groupArgs A \code{list} containing further parameters for
#'   \code{\link[=groupFeatures]{feature grouping}}.
#' @param x,obj The \code{featureGroupsComparison} object.
#'
#' @return \code{comparison} returns a \code{\link{featureGroupsComparison}}
#'   object.
#'
#' @rdname featureGroups-compare
#' @aliases comparison
#' @export
setMethod("comparison", "featureGroups", function(..., groupAlgo, groupArgs = list(rtalign = FALSE))
{
    fGroupsList <- list(...)

    ac <- checkmate::makeAssertCollection()
    assertGroupFeatAlgo(groupAlgo, add = ac)
    checkmate::assertList(groupArgs, any.missing = FALSE, names = "unique", add = ac)
    # HACK: only check uniqueness if not all are zero length
    checkmate::assertList(fGroupsList, types = "featureGroups", min.len = 2, any.missing = FALSE,
                          unique = any(lengths(fGroupsList) > 0), .var.name = "...", add = ac)
    checkmate::reportAssertions(ac)

    n <- getArgNames(..., def = sapply(fGroupsList, algorithm))
    names(fGroupsList) <- make.unique(n)

    # convert feature groups to features
    featsFromGroups <- convertFGroupsToPseudoFeatures(fGroupsList)
    compGroups <- groupPseudoFeatures(featsFromGroups, groupAlgo, groupArgs)

    return(featureGroupsComparison(fGroupsList = fGroupsList, comparedFGroups = compGroups))
})

#' @details \code{hasIMS} returns \code{TRUE} if the object has ion mobility information.
#' @rdname featureGroups-compare
#' @export
setMethod("hasIMS", "featureGroupsComparison", function(obj) return(hasIMS(obj@comparedFGroups)))

#' @details \code{plot} generates an \emph{m/z} \emph{vs} retention time plot.
#' @param retMin If \code{TRUE} retention times are plotted as minutes (seconds otherwise).
#' @rdname featureGroups-compare
#' @export
setMethod("plot", c(x = "featureGroupsComparison", y = "missing"), function(x, retMin = FALSE, ...) plot(x@comparedFGroups, retMin = retMin, ...))

#' @details \code{plotVenn} plots a Venn diagram outlining unique and shared
#'   feature groups between up to five compared feature groups.
#' @template plotvenn-ret
#' @rdname featureGroups-compare
#' @export
setMethod("plotVenn", "featureGroupsComparison", function(obj, which = NULL, ...) plotVenn(obj@comparedFGroups, which, ...))

#' @details \code{plotUpSet} plots an UpSet diagram outlining unique and shared
#'   feature groups.
#' @rdname featureGroups-compare
#' @export
setMethod("plotUpSet", "featureGroupsComparison", function(obj, which = NULL, ...) plotUpSet(obj@comparedFGroups, which, ...))

#' @details \code{plotChord} plots a chord diagram to visualize the distribution
#'   of feature groups.
#'
#' @template plotChord-args
#'
#' @rdname featureGroups-compare
#' @export
setMethod("plotChord", "featureGroupsComparison",
          function(obj, addSelfLinks, addRetMzPlots, ...) plotChord(obj@comparedFGroups, addSelfLinks, addRetMzPlots, aggregate = TRUE, ...))

#' @details \code{consensus} combines all compared feature groups and averages their retention, \emph{m/z} and intensity
#'   data. Not yet supported for \link[=sets-workflow]{sets workflows}.
#'
#' @templateVar what feature groups
#' @template consensus-common-args
#'
#' @param verifyAnaInfo If \code{FALSE} then the analysis information is not verified to be equal for all compared
#'   objects. This is mainly only useful when the data is the same but stored in different formats (\emph{e.g.}
#'   \code{mzXML}/\code{mzML}).
#'
#' @return \code{consensus} returns a \code{\link{featureGroups}} object with a consensus from the compared feature
#'   groups.
#'
#' @rdname featureGroups-compare
#' @export
setMethod("consensus", "featureGroupsComparison", function(obj, absMinAbundance = NULL, relMinAbundance = NULL,
                                                           uniqueFrom = NULL, uniqueOuter = FALSE, verifyAnaInfo = TRUE)
{
    # available info:
    # - grouped feature groups --> these are the new consensus feature groups
    # - original feature groups --> from pseudo features
    # - original features --> from original feature groups

    ac <- checkmate::makeAssertCollection()
    assertConsCommonArgs(absMinAbundance, relMinAbundance, uniqueFrom, uniqueOuter, names(obj), add = ac)
    checkmate::assertFlag(verifyAnaInfo, add = ac)
    checkmate::reportAssertions(ac)

    allAnaInfos <- lapply(obj@fGroupsList, analysisInfo)

    # UNDONE: is this a limitation?
    if (!all(sapply(allAnaInfos[-1], \(ai) isTRUE(all.equal(ai$analysis, allAnaInfos[[1]]$analysis)))))
    {
        msg <- "This function only works with feature groups with equal analyses"
        if (verifyAnaInfo)
            stop(msg, call. = FALSE)
        warning(msg, call. = FALSE)
    }

    anaInfo <- copy(allAnaInfos[[1]])

    # synchronize analyses
    # allAnalyses <- lapply(obj@fGroupsList, function(fg) analysisInfo(fg)$analysis)
    # allAnalyses <- Reduce(intersect, allAnalyses)
    # fGroupsList <- sapply(obj@fGroupsList, function(fg) fg[allAnalyses], simplify = FALSE)
    fGroupsList <- obj@fGroupsList
    comparedFGroups <- obj@comparedFGroups
    
    if (any(sapply(lapply(fGroupsList, slot, "annotations"), nrow) > 0))
        warning("Any adduct annotations from the input feature group objects will not persists in the final consensus object!",
                call. = FALSE)
    if (any(sapply(fGroupsList, hasFGroupScores)))
        warning("Any peak quality scores from the input feature group objects will not persists in the final consensus object!",
                call. = FALSE)
    
    if (!is.null(absMinAbundance) || !is.null(relMinAbundance))
        comparedFGroups <- minAnalysesFilter(comparedFGroups, absMinAbundance, relMinAbundance, verbose = FALSE)

    if (!is.null(uniqueFrom))
    {
        if (!is.character(uniqueFrom))
            uniqueFrom <- names(obj)[uniqueFrom]
        comparedFGroups <- unique(comparedFGroups, which = uniqueFrom,
                                  outer = uniqueOuter)
        fGroupsList <- fGroupsList[replicates(comparedFGroups)]
    }

    compFeats <- featureTable(comparedFGroups)
    compFeatInds <- groupFeatIndex(comparedFGroups)
    candidates <- names(fGroupsList)
    
    # Add consensus feature groups to original features
    adjFeatures <- sapply(candidates, function(ca)
    {
        adjF <- featureTable(fGroupsList[[ca]])
        adjF <- sapply(names(adjF),
                       function(ana) { ret <- copy(adjF[[ana]]); ret[, consFGroup := NA_character_] }, simplify = FALSE)

        ftind <- groupFeatIndex(fGroupsList[[ca]])
        cai <- match(ca, candidates)

        for (compfgi in seq_along(compFeatInds))
        {
            cfind <- compFeatInds[[compfgi]][cai]
            if (cfind == 0)
                next

            oldFGName <- as.character(compFeats[[ca]][["ID"]][cfind])

            ftinds <- ftind[[oldFGName]]
            for (anai in seq_along(ftinds))
            {
                if (ftinds[anai] != 0)
                    set(adjF[[anaInfo$analysis[anai]]], as.integer(ftinds[anai]), "consFGroup", colnames(compFeatInds)[compfgi])
            }
        }

        # clearout unassigned features
        adjF <- sapply(names(adjF), function(ana) adjF[[ana]][!is.na(consFGroup)], simplify = FALSE)

        return(adjF)
    }, simplify = FALSE)

    # Generate consensus features by merging and averaging all feature data one by one
    cat("Generating consensus features...")
    consFeatures <- sapply(anaInfo$analysis, function(ana)
    {
        # collect all features from all candidates of this analysis
        fts <- lapply(adjFeatures, function(af) af[[ana]])

        fts <- Reduce(function(f1, f2)
        {
            ret <- merge(f1, f2, by = "consFGroup", all = TRUE)

            # make new IDs
            ret[, c("ID.x", "ID.y") := NULL]
            ret[, ID := as.character(seq_len(nrow(ret)))]

            colsToAvg <- c("ret", "mz", "area", "retmin", "retmax", "mzmin", "mzmax", "intensity")
            if (hasIMS(obj) && all(c("mobility.x", "mobility.y") %in% colnames(ret)))
                colsToAvg <- c(colsToAvg, "mobility", "mobmin", "mobmax", if (!is.null(ret[["CCS"]])) "CCS")

            for (col in colsToAvg)
                set(ret, j = col, value = rowMeans(ret[, c(paste0(col, ".x"), paste0(col, ".y")), with = FALSE], na.rm = TRUE))

            return(ret[, c("ID", "consFGroup", colsToAvg), with = FALSE]) # only keep relevant columns
        }, fts)

        return(fts)
    }, simplify = FALSE)
    cat("Done!\n")

    allAlgos <- paste0(sapply(fGroupsList, algorithm), collapse = ",")

    retFeatures <- featuresConsensus(features = consFeatures, analysisInfo = anaInfo,
                                     algorithm = allAlgos, hasIMS = hasIMS(comparedFGroups))

    if (nrow(compFeatInds) == 0) # all input were empty feature groups
        return(featureGroupsConsensus(groups = data.table(), groupInfo = data.table(), features = retFeatures,
                                      ftindex = data.table(), algorithm = allAlgos))

    # initialize new feature group tables

    consFeatInds <- data.table(matrix(0, nrow = nrow(anaInfo), ncol = ncol(compFeatInds)))
    consFGNames <- colnames(compFeatInds)
    setnames(consFeatInds, consFGNames)
    consGroups <- copy(consFeatInds)

    # Generate consensus feature group tables from consensus features from the consFGroup assignment
    cat("Generating consensus feature groups...\n")
    prog <- openProgBar(0, nrow(anaInfo))
    for (anai in seq_len(nrow(anaInfo)))
    {
        cfts <- consFeatures[[anaInfo$analysis[anai]]]
        for (ftrow in seq_len(nrow(cfts)))
        {
            ft <- cfts[ftrow]
            set(consFeatInds, anai, ft$consFGroup, ftrow)
            set(consGroups, anai, ft$consFGroup, ft$intensity)
        }
        setTxtProgressBar(prog, anai)
    }

    setTxtProgressBar(prog, nrow(anaInfo))
    close(prog)

    return(featureGroupsConsensus(groups = consGroups, groupInfo = copy(groupInfo(comparedFGroups)),
                                  features = retFeatures, ftindex = consFeatInds, algorithm = allAlgos))
})

#' @rdname featureGroups-compare
#' @export
setMethod("comparison", "featureGroupsSet", function(..., groupAlgo, groupArgs = list(rtalign = FALSE))
{
    retns <- callNextMethod()
    return(featureGroupsComparisonSet(fGroupsList = retns@fGroupsList, comparedFGroups = retns@comparedFGroups))
})

#' @rdname featureGroups-compare
#' @export
setMethod("consensus", "featureGroupsComparisonSet", function(obj, ...)
{
    stop("This is not yet supported for sets. Please make a consensus first with regular non-set objects ",
         "(eg per polarity) and combine these in a set with makeSet().")
})
