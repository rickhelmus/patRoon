# SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

#' @include main.R
#' @include features.R
#' @include workflow-step.R
NULL

#' Base class for grouped features.
#'
#' This class holds all the information for grouped features.
#'
#' The \code{featureGroup} class is the workhorse of \pkg{patRoon}: almost all functionality operate on its instantiated
#' objects. The class holds all information from grouped features (obtained from \code{\link{features}}). This class
#' itself is \code{virtual}, hence, objects are not created directly from it. Instead, 'feature groupers' such as
#' \code{\link{groupFeaturesXCMS}} return a \code{featureGroups} derived object after performing the actual grouping of
#' features across analyses.
#'
#' @param fGroups,obj,x,object \code{featureGroups} object to be accessed.
#' @param \dots For the \code{"["} operator: ignored.
#'
#'   For \code{delete}: passed to the function specified as \code{j}.
#'
#'   For \code{normInts}: passed to \code{\link{screenSuspects}} if \code{featNorm="istd"}.
#'
#'   \setsPassedArgs1{featureGroups}
#' @param value For \code{analysisInfo<-}: A \code{data.frame} or \code{data.table} with updated analysis information.
#'
#'   For \code{adducts<-}: A \code{character} with adduct annotations assigned to each feature group. The length should
#'   equal the number of feature groups. Can be named with feature group names to customize the assignment order.
#' @param areas If set to \code{TRUE} then areas are considered instead of peak intensities.
#' @param normalized If \code{TRUE} then normalized intensity data is used (see the \verb{Feature intensity
#'   normalization} section.
#' @param which A character vector with the selection to compare (\emph{e.g.} replicates, as set by the \code{aggregate}
#'   argument).
#'
#'   For \code{overlap}: can also be a \code{NULL} to compare all elements.
#' @param aggregate Specifies how data should be aggregated prior to comparison. Set to \code{FALSE} to compare
#'   analyses, \code{TRUE} to compare replicates or to the name of a column in the \link[=analysis-information]{analysis
#'   information} to compare by a custom grouping of analyses.
#' @param MSLevel Integer vector with the ms levels (i.e., 1 for MS1 and 2 for MS2) to obtain TIC traces.
#' @param retentionRange Range of retention time (in seconds) to collect TIC traces. Should be a numeric vector with
#'   length of two containing the min/max values. Set to NULL to ignore.
#'
#' @templateVar seli analyses
#' @templateVar selOrderi analyses()
#' @templateVar selj feature groups
#' @templateVar selOrderj names()
#' @templateVar optionalji TRUE
#' @templateVar del TRUE
#' @templateVar deli analyses
#' @templateVar delj feature groups
#' @templateVar deljtype numeric index, logical or character
#' @templateVar delfwhat feature group
#' @templateVar delfa a vector of the group intensities, the group name
#' @templateVar delfr the analyses of the features in the group to be removed (same format as \code{i})
#' @templateVar dollarOpName feature group
#' @template sub_sel_del-args
#'
#' @templateVar consider to be kept (\code{"["}) or exported (\code{export})
#' @templateVar append For \code{"["}: Leave unassigned to perform no IMS selection.
#' @templateVar append2 For \code{export}: keep \code{FALSE} as the export formats currently do not support IMS data.
#' @template IMS-arg
#'
#' @slot groups Matrix (\code{\link{data.table}}) with intensities for each feature group (columns) per analysis (rows).
#'   Access with \code{groups} method.
#' @slot features \code{\link{features}} class associated with this object. Access with\code{featureTable} methods.
#' @slot groupInfo \code{data.table} with retention time (\code{ret} column, in seconds) and \emph{m/z} (\code{mz}
#'   column) for each feature group. Access with \code{groupInfo} method.
#' @slot ftindex Matrix (\code{\link{data.table}}) with feature indices for each feature group (columns) per analysis
#'   (rows). Each index corresponds to the row within the feature table of the analysis (see
#'   \code{\link{featureTable}}).
#' @slot groupQualities,groupScores A \code{\link{data.table}} with qualities/scores for each feature group (see the
#'   \code{calculatePeakQualities} method).
#' @slot annotations A \code{\link{data.table}} with adduct annotations for each group (see the \code{selectIons}
#'   method).
#' @slot ISTDs A \code{data.table} with screening results for internal standards (filled in by the \code{normInts}
#'   method).
#' @slot ISTDAssignments A \code{list}, where each item is named by a feature group and consists of a vector with
#'   feature group names of the internal standards assigned to it (filled in by the \code{normInts} method).
#' @slot concentrations,toxicities A \code{data.table} with predicted concentrations/toxicities for each feature group.
#'   Assigned by the \code{\link{calculateConcs}}/\code{\link{calculateTox}} methods. Use the
#'   \code{concentratrions}/\code{toxicities} methods for access.
#'
#' @templateVar what \code{calculatePeakQualities}
#' @template uses-msdata
#'
#' @author Rick Helmus <\email{r.helmus@@uva.nl}> and Ricardo Cunha <\email{cunha@@iuta.de}> (\code{getTICs} and
#'   \code{getBPCs} functions)
#'
#' @templateVar class featureGroups
#' @template class-hierarchy
#'
#' @seealso \code{\link{groupFeatures}} for generating feature groups, \link{feature-filtering}, \link{feature-table}
#'   and \link{feature-plotting} for more advanced \code{featureGroups} methods.
#'
#' @export
featureGroups <- setClass("featureGroups",
                          slots = c(groups = "data.table", groupInfo = "data.table", features = "features",
                                    ftindex = "data.table", groupQualities = "data.table",
                                    groupScores = "data.table", annotations = "data.table",
                                    ISTDs = "data.table", ISTDAssignments = "list", concentrations = "data.table",
                                    toxicities = "data.table"),
                          contains = c("VIRTUAL", "workflowStep"))

# Runtime validators for dynamic tables (see validateTableSchema() in serialization.R): they receive the whole
# decoded field set, so columns named after feature groups/analyses/sets can be cross-checked with other fields.

# groups/ftindex: columns are the (dynamic) feature group names, rows are the analyses
.serFGGroupColsValidator <- function(tab, fields, name)
{
    gi <- fields$groupInfo
    if (is.null(gi))
        return(invisible(NULL))
    if (nrow(gi) == 0)
    {
        if (ncol(tab) > 0)
            stop("Unexpected columns in ", name, ": no feature groups present in groupInfo", call. = FALSE)
        return(invisible(NULL))
    }
    if (ncol(tab) != nrow(gi) || !setequal(names(tab), gi$group))
        stop("Columns of ", name, " do not match the feature groups in groupInfo", call. = FALSE)
    if (!is.null(fields$features))
    {
        anas <- fields$features@analysisInfo$analysis
        if (!is.null(anas) && nrow(tab) != length(anas))
            stop("Row count of ", name, " (", nrow(tab), ") does not match the number of analyses (",
                 length(anas), ")", call. = FALSE)
    }
    invisible(NULL)
}

# group-keyed tables (groupQualities, groupScores, annotations, ISTDs, screenInfo, ...): a 'group' column must be
# present when the table is non-empty and may only contain known feature groups
.serFGGroupKeyValidator <- function(tab, fields, name)
{
    if (ncol(tab) == 0)
        return(invisible(NULL))
    if (!"group" %in% names(tab))
        stop("Missing required column 'group' in ", name, call. = FALSE)
    gi <- fields$groupInfo
    if (!is.null(gi) && nrow(gi) > 0 && nrow(tab) > 0)
    {
        bad <- setdiff(tab$group, gi$group)
        if (length(bad))
            stop("Unknown feature group(s) in column 'group' of ", name, ": ",
                 paste(bad, collapse = ", "), call. = FALSE)
    }
    invisible(NULL)
}

# prediction tables (concentrations/toxicities): besides metadata columns, extra columns are analysis names
.serFGPredColsValidator <- function(tab, fields, name)
{
    .serFGGroupKeyValidator(tab, fields, name)
    if (ncol(tab) == 0 || is.null(fields$features))
        return(invisible(NULL))
    meta <- c("group", "type", "candidate", "candidate_name", "sets")
    anas <- fields$features@analysisInfo$analysis
    if (is.null(anas))
        return(invisible(NULL))
    bad <- setdiff(setdiff(names(tab), meta), anas)
    if (length(bad))
        stop("Unknown column(s) ", paste(bad, collapse = ", "), " in ", name,
             ": not an analysis or metadata column", call. = FALSE)
    invisible(NULL)
}

.featureGroupsJSONSchema <- list(
   class = "featureGroups",
   version = 1L,
   description = "Grouped features with per-analysis intensities and an embedded features object.",
   include = NULL,
   fields = list(groups = "table", groupInfo = "table", features = "workflow", ftindex = "table",
                 groupQualities = "table", groupScores = "table", annotations = "table", ISTDs = "table",
                 ISTDAssignments = "list", concentrations = "table", toxicities = "table",
                 algorithm = "string"),
   optional = c("groupQualities", "groupScores", "annotations", "ISTDs", "ISTDAssignments",
                "concentrations", "toxicities"),
   tables = list(
       # columns are dynamic group names, values are (numeric) intensities
       groups = list(columns = list(), additional = TRUE, additionalType = c("integer", "double"),
                     validate = .serFGGroupColsValidator),
       groupInfo = list(columns = list(group = list(type = "character", optional = FALSE),
                                       ret = list(type = "double", optional = FALSE),
                                       mz = list(type = "double", optional = FALSE)), additional = TRUE,
                        validate = function(tab, fields, name)
                        {
                            if (nrow(tab) > 0)
                            {
                                if (!"group" %in% names(tab))
                                    stop("Missing required column 'group' in ", name, call. = FALSE)
                                if (anyDuplicated(tab$group))
                                    stop("Duplicated feature group names in column 'group' of ", name,
                                         call. = FALSE)
                            }
                            invisible(NULL)
                        }),
       # columns are dynamic group names, values are (integer) feature indices
       ftindex = list(columns = list(), additional = TRUE, additionalType = c("integer", "double"),
                      validate = .serFGGroupColsValidator),
       groupQualities = list(columns = list(group = list(type = "character", optional = FALSE)),
                             additional = TRUE, validate = .serFGGroupKeyValidator),
       groupScores = list(columns = list(group = list(type = "character", optional = FALSE)),
                          additional = TRUE, validate = .serFGGroupKeyValidator),
       annotations = list(columns = list(group = list(type = "character", optional = FALSE)),
                          additional = TRUE, validate = .serFGGroupKeyValidator),
       ISTDs = list(columns = list(group = list(type = "character", optional = FALSE)),
                    additional = TRUE, validate = .serFGGroupKeyValidator),
       concentrations = list(columns = list(group = list(type = "character", optional = FALSE)),
                             additional = TRUE, validate = .serFGPredColsValidator),
       toxicities = list(columns = list(group = list(type = "character", optional = FALSE)),
                         additional = TRUE, validate = .serFGPredColsValidator)
   )
)
.featureGroupsJSONMapping <- list(
   groups = list(get = function(x) x@groups, set = function(x, v) { x@groups <- v; x }),
   groupInfo = list(get = function(x) x@groupInfo, set = function(x, v) { x@groupInfo <- v; x }),
   features = list(get = function(x) x@features, set = function(x, v) { x@features <- v; x }),
   ftindex = list(get = function(x) x@ftindex, set = function(x, v) { x@ftindex <- v; x }),
   groupQualities = list(get = function(x) x@groupQualities, set = function(x, v) { x@groupQualities <- v; x }),
   groupScores = list(get = function(x) x@groupScores, set = function(x, v) { x@groupScores <- v; x }),
   annotations = list(get = function(x) x@annotations, set = function(x, v) { x@annotations <- v; x }),
   ISTDs = list(get = function(x) x@ISTDs, set = function(x, v) { x@ISTDs <- v; x }),
   ISTDAssignments = list(get = function(x) x@ISTDAssignments, set = function(x, v) { x@ISTDAssignments <- v; x }),
   concentrations = list(get = function(x) x@concentrations, set = function(x, v) { x@concentrations <- v; x }),
   toxicities = list(get = function(x) x@toxicities, set = function(x, v) { x@toxicities <- v; x }),
   algorithm = list(get = function(x) x@algorithm, set = function(x, v) { x@algorithm <- v; x })
)

setMethod("initialize", "featureGroups", function(.Object, ...)
{
    args <- list(...)

    # data.table's don't seem to initialize well (gives error that slot is init as list)
    for (s in c("groups", "groupInfo", "ftindex", "groupQualities", "groupScores", "annotations", "ISTDs",
                "concentrations", "toxicities"))
    {
        if (is.null(args[[s]]))
            args[[s]] <- data.table()
    }
    
    .Object@ISTDAssignments <- makeEmptyListNamed(.Object@ISTDAssignments)

    .Object <- do.call(callNextMethod, c(list(.Object), args))
    
    if (nrow(.Object@ftindex) > 0)
    {
        ftitr <- transpose(.Object@ftindex)
        gNames <- names(.Object)
        .Object@features@features <- Map(.Object@features@features, ftitr, f = function(feat, inds)
        {
            wh <- which(inds != 0)
            feat <- copy(feat)
            feat[inds[wh], group := gNames[wh]][]
            return(feat)
        })

        # remove unassigned features (eg in case the grouping algorithm already did some cleanup)
        oldfn <- length(.Object@features)
        .Object@features <- delete(getFeatures(.Object), j = function(ft, ...) is.na(ft$group))
        if (oldfn != length(.Object@features))
            .Object <- reGenerateFTIndex(.Object)
    }
    else
    {
        .Object@features@features <- lapply(.Object@features@features, function(feat)
        {
            feat <- copy(feat)
            feat[, group := character()]
        })
    }
    
    return(.Object)
})

setMethod("clearMobilities", "featureGroups", function(obj)
{
    if (!hasIMS(obj))
        return(obj)
    
    obj@groupInfo <- removeDTColumnsIfPresent(groupInfo(obj), c("mobility", "CCS", "ims_precursor_group"))
    obj@features <- clearMobilities(getFeatures(obj))
    return(obj)
})

#' @describeIn featureGroups Obtain feature group names.
#' @export
setMethod("names", "featureGroups", function(x) names(x@groups))

#' @templateVar class featureGroups
#' @templateVar what analyses
#' @template strmethod
#' @export
setMethod("analyses", "featureGroups", function(obj) analysisInfo(obj)$analysis)

#' @templateVar class featureGroups
#' @templateVar what replicates
#' @template strmethod
#' @export
setMethod("replicates", "featureGroups", function(obj) unique(analysisInfo(obj)$replicate))

#' @describeIn featureGroups Same as \code{names}. Provided for consistency to other classes.
#' @export
setMethod("groupNames", "featureGroups", function(obj) names(obj))

#' @describeIn featureGroups Obtain number of feature groups.
#' @export
setMethod("length", "featureGroups", function(x) ncol(x@groups))

#' @describeIn featureGroups Returns \code{TRUE} if the feature groups object has ion mobility information.
#' @export
setMethod("hasIMS", "featureGroups", function(obj) hasIMS(getFeatures(obj)))

#' @describeIn featureGroups Returns \code{TRUE} if the features were directly generated from IMS data.
#' @export
setMethod("fromIMS", "featureGroups", function(obj) fromIMS(getFeatures(obj)))

#' @describeIn featureGroups Shows summary information for this object.
#' @export
setMethod("show", "featureGroups", function(object)
{
    callNextMethod(object)
    fCount <- length(getFeatures(object)); gCount <- length(object)
    printf("Feature groups: %s (%d total)\n", getStrListWithMax(names(object), 6, ", "), gCount)
    printf("Features: %d (%.1f per group)\n", fCount, if (gCount > 0) fCount / gCount)
    printf("Has IMS data: %s\n", if (hasIMS(object)) "yes" else "no")
    if (length(object) > 0)
    {
        printf("Has normalized intensities: %s\n", as.character(!is.null(featureTable(object)[[1]][["intensity_rel"]])))
        printf("Internal standards used for normalization: ")
        if (nrow(internalStandards(object)) == 0)
            printf("no\n")
        else
            printf("%s (%d assigned total)\n", getStrListWithMax(unique(internalStandards(object)$name), 6, ", "),
                   nrow(internalStandards(object)))
        printf("Predicted concentrations: ")
        concs <- concentrations(object)
        if (nrow(concs) == 0)
            printf("none\n")
        else
            printf("%d feature groups (%.2f%%)\n", uniqueN(concs$group), uniqueN(concs$group) / gCount * 100)
        printf("Predicted toxicities: ")
        tox <- toxicities(object)
        if (nrow(tox) == 0)
            printf("none\n")
        else
            printf("%d feature groups (%.2f%%)\n", uniqueN(tox$group), uniqueN(tox$group) / gCount * 100)
            
    }
    showAnaInfo(analysisInfo(object))
})

#' @describeIn featureGroups Accessor for \code{groups} slot.
#' @aliases groupTable
#' @export
setMethod("groupTable", "featureGroups", function(obj, areas = FALSE, normalized = FALSE)
{
    checkmate::assertFlag(areas)
    checkmate::assertFlag(normalized)

    if (length(obj) == 0 || (!areas && !normalized))
        return(obj@groups)

    anaInfo <- analysisInfo(obj)
    ret <- copy(obj@groups)
    ftindex <- obj@ftindex
    fTable <- featureTable(obj)
    
    if (normalized && is.null(fTable[[1]][["intensity_rel"]]))
        stop("There is no normalized data, did you run normInts()?")
    
    colName <- if (areas && normalized)
        "area_rel"
    else if (areas)
        "area"
    else # if ("normalized")
        "intensity_rel"
    
    for (cl in seq_along(ret))
    {
        ftinds <- ftindex[[cl]]
        anainds <- seq_len(nrow(ret))[ftinds != 0]
        ftinds <- ftinds[ftinds != 0]
        as <- mapply(anainds, ftinds, SIMPLIFY = TRUE, FUN = function(a, i)
        {
            fTable[[anaInfo$analysis[a]]][[colName]][i]
        })
        set(ret, anainds, cl, as)
    }
    
    return(ret)
})

#' @describeIn featureGroups Obtain analysisInfo (see analysisInfo slot in \code{\link{features}}).
#' @inheritParams analysisInfo,features-method
#' @export
setMethod("analysisInfo", "featureGroups", function(obj, df) analysisInfo(getFeatures(obj), df))

#' @templateVar class featureGroups
#' @template analysisInfo-set
#' @export
setReplaceMethod("analysisInfo", "featureGroups", function(obj, value)
{
    # to verify the new anaInfo it is easiest to rely on the checks to be done by the features method of
    # analysisInfo()<-. However, the re-ordering of fGroup data needs to be done before the features are changed, as
    # otherwise reorderAnalysis() doesn't know what has changed. So first do the anaInfo change on a copy of the
    # features, then reorder the fGroup data and finally update the object features.
    
    feat <- getFeatures(obj)
    analysisInfo(feat) <- value
    
    if (!checkmate::testNames(analysisInfo(feat)$analysis, identical.to = analysisInfo(obj)$analysis)) # re-ordered?
        obj <- reorderAnalyses(obj, analysisInfo(feat)$analysis)
    
    obj@features <- feat
    return(obj)
})

#' @describeIn featureGroups Accessor for \code{groupInfo} slot.
#' @aliases groupInfo
#' @export
setMethod("groupInfo", "featureGroups", function(obj) obj@groupInfo)

#' @describeIn featureGroups Obtain feature information (see \code{\link{features}}).
#' @export
setMethod("featureTable", "featureGroups", function(obj) featureTable(obj@features))

setReplaceMethod("featureTable", "featureGroups", function(obj, value)
{
    featureTable(obj@features) <- value
    return(obj)
})

setMethod("reorderAnalyses", "featureGroups", function(obj, anas)
{
    if (length(obj) > 0)
    {
        order <- match(anas, analyses(obj))
        obj@groups <- groupTable(obj)[order]
        obj@ftindex <- groupFeatIndex(obj)[order]
        if (nrow(concentrations(obj)) > 0)
        {
            concs <- copy(concentrations(obj))
            otherCols <- setdiff(names(concs), anas)
            setcolorder(concs, c(otherCols, anas))
            obj@concentrations <- concs
        }
    }
    
    obj@features <- reorderAnalyses(getFeatures(obj), anas)
    
    return(obj)
})

#' @describeIn featureGroups Accessor for \code{features} slot.
#' @export
setMethod("getFeatures", "featureGroups", function(obj) obj@features)

#' @describeIn featureGroups Accessor for \code{ftindex} slot.
#' @aliases groupFeatIndex
#' @export
setMethod("groupFeatIndex", "featureGroups", function(obj) obj@ftindex)

#' @describeIn featureGroups Accessor for \code{groupQualities} slot.
#' @aliases groupQualities
#' @export
setMethod("groupQualities", "featureGroups", function(obj) obj@groupQualities)

#' @describeIn featureGroups Accessor for \code{groupScores} slot.
#' @aliases groupScores
#' @export
setMethod("groupScores", "featureGroups", function(obj) obj@groupScores)

#' @describeIn featureGroups Returns feature quality names that were calculated for this object.
#' @param feat,group If \code{TRUE} then names specific to features and feature groups are returned, respectively.
#' @inheritParams getFeatureQualityNames,features-method
#' @export
setMethod("getFeatureQualityNames", "featureGroups", function(obj, feat = TRUE, group = TRUE, scores = FALSE,
                                                              totScore = TRUE)
{
    aapply(checkmate::assertFlag, . ~ feat + group + scores + totScore)
    featn <- getFeatureQualityNames(getFeatures(obj), scores = scores)
    ret <- character()
    if (group)
    {
        # contains both feat and fg names
        ret <- names(if (scores) groupScores(obj) else groupQualities(obj))
        ret <- setdiff(ret, "group")
        if (!feat)
            ret <- setdiff(ret, featn)
    }
    else if (feat)
        ret <- featn
    if (scores && totScore)
        ret <- c(ret, "totalScore")
    return(ret)
})

#' @describeIn featureGroups Accessor for \code{annotations} slot.
#' @export
setMethod("annotations", "featureGroups", function(obj) obj@annotations)

#' @describeIn featureGroups Accessor for \code{ISTDs} slot.
#' @aliases internalStandards
#' @export
setMethod("internalStandards", "featureGroups", function(obj) obj@ISTDs)

#' @describeIn featureGroups Accessor for \code{ISTDAssignments} slot.
#' @aliases internalStandardAssignments
#' @export
setMethod("internalStandardAssignments", "featureGroups", function(obj) obj@ISTDAssignments)

#' @describeIn featureGroups Returns a named \code{character} with adduct annotations assigned to each feature group (if
#'   available).
#' @export
setMethod("adducts", "featureGroups", function(obj)
{
    if (nrow(annotations(obj)) == 0)
        return(character())
    return(setNames(annotations(obj)$adduct, annotations(obj)$group))
})

#' @describeIn featureGroups Sets adduct annotations for feature groups.
#' @export
setReplaceMethod("adducts", "featureGroups", function(obj, value)
{
    checkmate::assertCharacter(value, min.chars = 1, any.missing = FALSE, len = length(obj))
    
    if (checkmate::testNamed(value))
    {
        checkmate::assertNames(names(value), permutation.of = names(obj), .var.name = "value")
        value <- value[names(obj)] # ensure correct order
    }
    else
        names(value) <- names(obj)
    
    obj@annotations <- updateAnnAdducts(annotations(obj), groupInfo(obj), value)
    
    return(obj)
})

#' @describeIn featureGroups Accessor for \code{concentrations} slot.
#' @aliases concentrations
#' @export
setMethod("concentrations", "featureGroups", function(fGroups) fGroups@concentrations)

#' @describeIn featureGroups Accessor for \code{toxicities} slot.
#' @aliases toxicities
#' @export
setMethod("toxicities", "featureGroups", function(fGroups) fGroups@toxicities)

#' @describeIn featureGroups Subset on analyses/feature groups.
#' @param replicates An optional \code{character} vector: if specified only keep results for the given replicates
#'   (equivalent to the \code{replicates} argument to \code{\link[=filter,featureGroups-method]{filter}}).
#' @param results Optional argument. If specified only feature groups with results in the specified object are kept. The
#'   class of \code{results} should be \code{\link{featureAnnotations}} or \code{\link{components}}. Multiple objects
#'   can be specified in a \code{list}: in this case a feature group is kept if it has a result in \emph{any} of the
#'   objects (equivalent to the \code{results} argument to \code{\link[=filter,featureGroups-method]{filter}}).
#' @templateVar ex fGroups
#' @template feat-subset
#' @export
setMethod("[", c("featureGroups", "ANY", "ANY", "missing"), function(x, i, j, ..., ni, replicates, IMS, results,
                                                                     reorder = FALSE, drop = TRUE)
{
    checkmate::assertFlag(reorder)
    
    if (!missing(replicates))
        x <- filter(x, replicates = replicates)
    if (!missing(IMS))
        x <- filter(x, IMS = IMS)
    if (!missing(results))
        x <- filter(x, results = results)
    
    # NOTE: we need to capture the parent frame here and pass it along for correct ni evaluation below
    # NOTE: all derived methods of "[" should NOT specify ni in their argument list, otherwise NSE will fail!
    env <- parent.frame()
    x <- doSubsetFeaturesByAna(x, i, ni, reorder = reorder, env = env)
    
    if (!missing(j))
    {
        j <- assertSubsetArgAndToChr(j, names(x))
        x <- delete(x, j = setdiff(names(x), j))
    }

    return(x)
})

#' @describeIn featureGroups Extract intensity values.
#' @export
setMethod("[[", c("featureGroups", "ANY", "ANY"), function(x, i, j)
{
    assertExtractArg(i)

    if (missing(j))
        return(x@groups[[i]])

    assertExtractArg(j)
    if (is.character(i))
        i <- match(i, analyses(x))
    return(x@groups[[i, j]])
})

#' @describeIn featureGroups Extract intensity values for a feature group.
#' @export
setMethod("$", "featureGroups", function(x, name)
{
    eval(substitute(x@groups$NAME_ARG, list(NAME_ARG = name)))
})

#' @templateVar where featureGroups
#' @templateVar what feature groups
#' @template delete
#' @export
setMethod("delete", "featureGroups", function(obj, i = NULL, j = NULL, ...)
{
    anas <- analyses(obj)
    gNames <- names(obj)
    iNULL <- is.null(i); jNULL <- is.null(j)
    
    ac <- checkmate::makeAssertCollection()
    i <- assertDeleteArgAndToChr(i, anas, add = ac)
    if (is.data.table(j))
    {
        # checkmate::assertDataTable(j, types = c("logical", "numeric"), col.names = "unique", add = ac)
        checkmate::assertNames(names(j), identical.to = gNames, what = "colnames", add = ac)
    }
    else if (!is.function(j))
        j <- assertDeleteArgAndToChr(j, gNames, add = ac)
    checkmate::reportAssertions(ac)
    
    # cases:
    # i = vector; j = NULL: subset analyses
    # i = NULL; j = vector: subset groups
    # i = vector; j = vector: remove the same features from analyses i in groups j
    # i = NULL/vector; j = function/data.table: remove specific features from each group (all analyses if i=NULL)

    if ((!iNULL && length(i) == 0) || (!jNULL && length(j) == 0))
        return(obj) # nothing to remove...
    
    ftind <- groupFeatIndex(obj)
    gTable <- groupTable(obj)
    jByIndex <- !is.function(j) && !is.data.table(j)
    isAnaSubSet <- jNULL
    isGrpSubSet <- jByIndex && iNULL
    
    # remove features first
    if (isAnaSubSet)
        obj@features <- delete(getFeatures(obj), i = i)
    else if (jByIndex)
        obj@features <- delete(getFeatures(obj), i = i, j = function(ft, ...) which(ft$group %chin% j))
    else
    {
        if (is.data.table(j))
        {
            featsToRemove <- setnames(transpose(j), i)
            set(featsToRemove, j = "group", value = names(j))
        }
        else
        {
            gt <- gTable[chmatch(i, anas)]
            
            featsToRemove <- Map(j, gt, gNames, MoreArgs = list(...))
            # equalize lengths
            ol <- length(i)
            featsToRemove <- lapply(featsToRemove, function(x)
            {
                # use as.vector(.., "list") as it's a bit faster than as.list
                if (is.logical(x))
                    return(as.vector(rep(x, length.out = ol), "list"))
                if (is.numeric(x))
                    return(as.vector(seq_along(anas) %in% x, "list"))
                return(as.vector(anas %chin% x, "list"))
            })
            featsToRemove <- setnames(rbindlist(featsToRemove), i)
            set(featsToRemove, j = "group", value = gNames)
        }
        
        obj@features <- delete(getFeatures(obj), i = i, j = function(ft, ana)
        {
            return(featsToRemove[chmatch(ft$group, group), ana, with = FALSE][[1]] == TRUE)
        })
    }
    
    # remove analyses
    removedAnas <- setdiff(anas, analyses(getFeatures(obj)))
    if (length(removedAnas) > 0)
    {
        ainds <- chmatch(removedAnas, anas)
        if (length(obj) > 0)
        {
            obj@groups <- obj@groups[-ainds]
            obj@ftindex <- obj@ftindex[-ainds]
        }
        if (length(obj@concentrations) > 0)
            obj@concentrations <- obj@concentrations[, setdiff(names(obj@concentrations), removedAnas), with = FALSE]
    }
    
    # remove deleted and empty groups
    removedGroups <- character()
    if (isGrpSubSet)
        removedGroups <- j
    else
        removedGroups <- setdiff(gNames, unique(unlist(lapply(featureTable(obj), "[[", "group"))))
    if (length(removedGroups) > 0)
    {
        ginds <- chmatch(removedGroups, gNames)
        if (length(obj) > 0)
        {
            obj@groups <- obj@groups[, -ginds, with = FALSE]
            obj@ftindex <- obj@ftindex[, -ginds, with = FALSE]
        }
        obj@groupInfo <- obj@groupInfo[-ginds]
        if (hasFGroupScores(obj))
        {
            obj@groupQualities <- obj@groupQualities[group %in% names(obj@groups)]
            obj@groupScores <- obj@groupScores[group %in% names(obj@groups)]
        }
        if (nrow(obj@annotations) > 0)
            obj@annotations <- obj@annotations[group %in% names(obj@groups)]
        if (nrow(obj@ISTDs) > 0)
        {
            obj@ISTDs <- obj@ISTDs[group %in% names(obj@groups)]
            obj@ISTDAssignments <- internalStandardAssignments(obj)[names(obj@ISTDAssignments) %chin% names(obj@groups)]
        }
        if (nrow(obj@concentrations) > 0)
            obj@concentrations <- obj@concentrations[group %in% names(obj@groups)]
        if (nrow(obj@toxicities) > 0)
            obj@toxicities <- obj@toxicities[group %in% names(obj@groups)]
    }
    
    if (!isAnaSubSet)
    {
        # UNDONE: can we skip updating things based on i/j?
        
        # re-generate feat index table by matching group names
        obj <- reGenerateFTIndex(obj)
        
        # update group intensities: zero missing features
        ftind <- groupFeatIndex(obj) # update var
        gNames <- names(obj) # update var
        # NOTE: if j is a function it's assumed that all groups are affected
        affectedGrps <- if (jByIndex) intersect(j, gNames) else gNames
        obj@groups <- copy(obj@groups)
        # NOTE: assignment with by seems to be the fastest, as it allows some DT optimizations apparently...
        obj@groups[, (affectedGrps) := Map(.SD, affectedGrps, f = function(x, g) fifelse(ftind[[g]] == 0, 0, x)),
                   by = rep(1, nrow(obj@groups)), .SDcols = affectedGrps]
        if (nrow(concentrations(obj)) > 0)
        {
            obj@concentrations <- copy(obj@concentrations)
            anas <- analyses(obj) # update var
            obj@concentrations[group %chin% affectedGrps, (anas) := {
                vals <- mget(anas)
                vals[ftind[[group]] == 0] <- NA_real_
                vals
            }, by = seq_len(sum(obj@concentrations$group %chin% affectedGrps))]
        }
    }
    
    return(obj)
})

# UNDONE: make this public?
setMethod("removeEmptyAnalyses", "featureGroups", function(fGroups)
{
    if (length(fGroups) > 0)
    {
        trGT <- transpose(groupTable(fGroups))

        empty <- trGT[, sapply(.SD, sum) == 0]
        if (any(empty))
            fGroups <- delete(fGroups, empty)
    }
    return(fGroups)
})

setMethod("averageGroups", "featureGroups", function(fGroups, areas, normalized, by, func)
{
    gTable <- copy(groupTable(fGroups, areas, normalized))
    if (nrow(gTable) == 0)
        return()

    doAvg <- function(v) { if (any(v > 0)) func(v[v > 0]) else 0 }
    
    gNames <- names(fGroups)
    
    if (by == "fGroups")
        gTable <- gTable[, lapply(.SD, doAvg)]
    else
    {
        gTable[, sgroup := analysisInfo(fGroups)[[by]]]
        gTable[, (gNames) := lapply(.SD, doAvg), by = sgroup, .SDcols = gNames]
        gTable <- unique(gTable, by = "sgroup")
        gTable[, sgroup := NULL]
    }

    return(gTable[])
})

#' @describeIn featureGroups Exports feature groups to a \file{.csv} file that is readable to Bruker ProfileAnalysis (a
#'   'bucket table'), Bruker TASQ (an analyte database) or that is suitable as input for the \verb{Targeted peak
#'   detection} functionality of \href{http://mzmine.github.io/}{MZmine}.
#' @param type The export type: \code{"brukerpa"} (Bruker ProfileAnalysis), \code{"brukertasq"} (Bruker TASQ) or
#'   \code{"mzmine"} (MZmine).
#' @param out The destination file for the exported data.
#' @export
setMethod("export", "featureGroups", function(obj, type, out, IMS = FALSE)
{
    ac <- checkmate::makeAssertCollection()
    checkmate::assertChoice(type, c("brukerpa", "brukertasq", "mzmine"), add = ac)
    checkmate::assertPathForOutput(out, overwrite = TRUE, add = ac) # NOTE: assert doesn't work on Windows...
    assertIMSArg(IMS, add = ac)
    checkmate::reportAssertions(ac)

    if (IMS != "both" && hasIMS(obj))
    {
        if (!isFALSE(IMS))
            warning("Exporting IMS features is not supported; mobility data will not be exported.", call. = FALSE)
        obj <- selectIMSFilter(obj, IMS, verbose = FALSE)
    }
    
    if (length(obj) == 0)
        stop("Cannot export empty feature groups object")

    if (type == "brukerpa")
    {
        # UNDONE: do we need this?
        #files <- sapply(bucketInfo$fInfo$analysis, function(f) file.path(bucketInfo$dataPath, paste0(f, ".d")), USE.NAMES = F)
        files <- analysisInfo(obj)$analysis

        # col.names: if NA an empty initial column is added
        write.table(obj@groups, out, na = "", sep = "\t", quote = FALSE, row.names = files, col.names = NA)
    }
    else if (type == "brukertasq")
    {
        hdr <- c("name", "formula", "m/z", "rt", "rn", "CAS", "Qual1", "Qual2", "Qual3", "Qual4",
                 "Qual5", "Qual6", "quantifier ion 1 low", "quantifier ion 1 up",
                 "quantifier ion 1 formula", "quantifier ion 2 low", "quantifier ion 2 up",
                 "quantifier ion 2 formula", "quantifier ion 3 low", "quantifier ion 3 up",
                 "quantifier ion 3 formula", "precursor ion MS2", "precursor ion MS2 formula",
                 "precursor ion MS3", "precursor ion MS3 formula", "precursor ion MS4",
                 "precursor ion MS4 formula")

        df <- data.frame(matrix(ncol=length(hdr), nrow=ncol(obj@groups)))
        colnames(df) <- hdr

        df["name"] <- colnames(obj@groups)
        df["m/z"] <- obj@groupInfo$mz
        df["rt"] <- obj@groupInfo$ret / 60

        write.csv(df, out, row.names = FALSE, na = "")
    }
    else if (type == "mzmine")
    {
        df <- copy(obj@groupInfo)
        setnames(df, "group", "name")
        setcolorder(df, c("mz", "ret", "name"))
        df[, rt := df$rt / 60]
        fwrite(df, out, row.names = FALSE, col.names = FALSE, sep = ",", quote = FALSE)
    }
})

#' @describeIn featureGroups Obtain a subset with unique feature groups present in one or more analyses, replicates etc.
#' @param incomparables Not used. Included for compatibility with the generic.
#' @param relativeTo A character vector of groupings that should be used for unique comparison. The groupings
#'   (\emph{e.g.} replicates) are configured by the \code{aggregate} argument. If \code{NULL} then all groupings are
#'   used for comparison. Data specified in \code{which} are ignored.
#' @param outer If \code{TRUE} then only feature groups are kept which do not overlap among those present in the
#'   groupings specified by the \code{which} parameter.
#' @aliases unique
#' @export
setMethod("unique", "featureGroups", function(x, incomparables = FALSE, which, aggregate = TRUE, relativeTo = NULL, outer = FALSE)
{
    anaInfo <- analysisInfo(x)
    aggregate <- assertAndPrepareAnaInfoBy(aggregate, anaInfo, FALSE)
    groups <- unique(anaInfo[[aggregate]])
    
    ac <- checkmate::makeAssertCollection()
    checkmate::assertSubset(which, groups, empty.ok = FALSE, add = ac)
    checkmate::assertSubset(relativeTo, groups, empty.ok = TRUE, add = ac)
    checkmate::assertFlag(outer, add = ac)
    checkmate::reportAssertions(ac)

    if (length(relativeTo) == 0)
        relativeTo <- groups
    else
    {
        relativeTo <- union(which, relativeTo)
        x <- x[anaInfo[[aggregate]] %in% relativeTo]
    }

    if (setequal(groups, which) && !outer)
        return(x) # nothing to do...

    # Split by selected and others
    selFGroups <- x[anaInfo[[aggregate]] %in% which]
    otherGroups <- setdiff(relativeTo, which)
    
    # NOTE: check length here to avoid ending up with an empty 'otherFGroups' below, which yields warnings with XCMS.
    if (length(otherGroups) > 0)
    {
        # pick out all feature groups NOT present in others
        otherFGroups <- x[anaInfo[[aggregate]] %in% otherGroups]
        ret <- selFGroups[, setdiff(names(selFGroups), names(otherFGroups))]
    }
    else
        ret <- selFGroups
    
    # remove all that is in >1 groups
    if (outer && length(which) > 1)
        ret <- delete(ret, j = function(ints, ...) uniqueN(anaInfo[[aggregate]][ints != 0]) > 1)

    return(ret)
})

#' @describeIn featureGroups Obtain a subset with feature groups that overlap between a set of specified replicate(s).
#' @param exclusive If \code{TRUE} then all feature groups are removed that are not unique to the given replicates.
#' @aliases overlap
#' @export
setMethod("overlap", "featureGroups", function(fGroups, which, aggregate, exclusive)
{
    anaInfo <- analysisInfo(fGroups)
    aggregate <- assertAndPrepareAnaInfoBy(aggregate, anaInfo, FALSE)
    groups <- unique(anaInfo[[aggregate]])
    
    ac <- checkmate::makeAssertCollection()
    checkmate::assert(checkmate::checkSubset(which, groups, empty.ok = FALSE),
                      checkmate::checkNull(which),
                      .var.name = "which", add = ac)
    checkmate::assertFlag(exclusive, add = ac)
    checkmate::reportAssertions(ac)

    if (is.null(which))
        which <- groups
    
    if (length(which) < 2 || length(fGroups) == 0)
        return(fGroups) # nothing to do...

    fGroupsList <- lapply(which, function(w) fGroups[anaInfo[get(aggregate) == w]$analysis])
    ov <- Reduce(intersect, lapply(fGroupsList, names))
    ret <- fGroups[, ov]

    if (exclusive)
        ret <- unique(ret, which = which, aggregate = aggregate)
    
    return(ret)
})

#' @describeIn featureGroups Calculates peak and group qualities for all features and feature groups. The peak qualities
#'   (and scores) are calculated with the \link[=calculatePeakQualities,features-method]{features method of this
#'   function}, and subsequently averaged per feature group. Group metrics are then calculated and scored and
#'   scaled by normalizing qualities among all groups and scaling them from \samp{0} (worst) to \samp{1} (best). The
#'   \verb{totalScore} for each group is then calculated as the weighted sum from all feature (group) scores. The
#'   \code{\link{getMCTrainData}} and \code{\link{predictCheckFeaturesSession}} functions can be used to train and apply
#'   Pass/Fail ML models from \pkg{MetaClean}.
#'
#' @inheritParams calculatePeakQualities,features-method
#' @param featureGroupQualities Analogous to \code{featureQualities} for feature groups metrics. See the
#'   \code{\link[=feature-quality]{featureGroupQualities}} function for more details.
#' @param avgFunc The function used to average the peak qualities and scores for each feature group.
#'
#' @template EICParams-arg
#' @template parallel-arg
#'
#' @references \insertRef{Chetnik2020}{patRoon}
#'
#' @return \code{calculatePeakQualities} returns a modified object amended with peak qualities and scores.
#'
#' @export
setMethod("calculatePeakQualities", "featureGroups", function(obj, weights, flatnessFactor, featureQualities = NULL,
                                                              featureGroupQualities = NULL, avgFunc = mean,
                                                              EICParams = getDefEICParams(window = 0), parallel = TRUE)
{
    checkPackage("MetaClean")
    
    ac <- checkmate::makeAssertCollection()
    assertFeatureQualities(featureQualities, null.ok = TRUE, add = ac)
    assertFeatureQualities(featureGroupQualities, null.ok = TRUE, add = ac)
    checkmate::assertNumber(flatnessFactor, add = ac)
    assertEICParams(EICParams, add = ac)
    checkmate::assertFlag(parallel, add = ac)
    checkmate::reportAssertions(ac)
    
    avgFunc <- match.fun(avgFunc)

    featQualities <- if (!is.list(featureQualities)) featureQualities(featureQualities) else featureQualities
    fgQualities <- if (!is.list(featureGroupQualities)) featureGroupQualities(featureGroupQualities) else featureGroupQualities
    featQualityNames <- names(featQualities)
    featScoreNames <- paste0(featQualityNames, "Score")
    fgQualityNames <- names(fgQualities)
    fgScoreNames <- paste0(fgQualityNames, "Score")
    allScores <- c(featScoreNames, fgScoreNames)
    
    checkmate::assertNumeric(weights, finite = TRUE, any.missing = FALSE, min.len = 1, names = "unique", null.ok = TRUE)
    if (!is.null(weights))
        checkmate::assertNames(names(weights), subset.of = allScores)
    
    hash <- makeHash(obj, weights, flatnessFactor, featQualities, fgQualities, avgFunc)
    cd <- loadCacheData("calculatePeakQualities", hash)
    if (!is.null(cd))
        return(cd)
    
    if (length(obj) == 0)
        return(obj)
    
    if (!is.null(weights))
    {
        weights[setdiff(allScores, names(weights))] <- 1
        weights <- weights[allScores]
    }
    
    fs <- featScoreNames
    w <- if (!is.null(weights) && any(names(weights) %in% fs)) weights[names(weights) %in% fs] else NULL
    obj@features <- calculatePeakQualities(getFeatures(obj), weights = w, flatnessFactor = flatnessFactor,
                                           featureQualities = featureQualities, EICParams = EICParams,
                                           parallel = parallel)
    
    ftind <- groupFeatIndex(obj)
    anas <- analyses(obj)
    gNames <- names(obj)
    gCount <- length(obj)
    EICs <- getFeatureEIXs(obj, type = "EIC", EIXParams = getDefEICParams(window = 0))
    
    printf("Calculating group peak qualities and scores...\n")
    prog <- openProgBar(0, gCount)
    
    groupQualitiesScores <- rbindlist(sapply(gNames, function(grp)
    {
        featInds <- ftind[[grp]]
        doAna <- anas[featInds != 0]
        featInds <- featInds[featInds != 0]
        fList <- rbindlist(Map(doAna, featInds, f = function(ana, row) obj@features[[ana]][row]))
        featAvgs <- sapply(c(featQualityNames, featScoreNames), function(q)
        {
            if (all(is.na(fList[[q]])))
                return(NA_real_)
            return(avgFunc(fList[[q]], na.rm = TRUE))
        }, simplify = FALSE)
        
        pdata <- lapply(seq_len(nrow(fList)), function(fti) list(rtmin = fList$retmin[fti],
                                                                 rtmax = fList$retmax[fti]))
        eic <- lapply(doAna, function(a)
        {
            at <- attr(EICs[[a]], "allXValues")
            ints <- doFillEIXIntensities(at, EICs[[a]][[grp]][, "time"], EICs[[a]][[grp]][, "intensity"])
            # NOTE: MetaClean expects EIC matrices
            cbind(time = at, intensity = ints)
        })
        gq <- sapply(lapply(fgQualities, "[[", "func"), do.call, list(pdata, eic), simplify = FALSE)
        
        setTxtProgressBar(prog, match(grp, gNames))
        
        return(c(featAvgs, gq))
    }, simplify = FALSE), idcol = "group")
    
    groupQualitiesScores[, (fgScoreNames) :=
                             Map(scoreFeatQuality, fgQualities, .SD),
                         .SDcols = fgQualityNames]
    
    # Create names for group and feature qualities combined
    allQualityNames <- c(featQualityNames, fgQualityNames)
    
    obj@groupQualities <- groupQualitiesScores[, c("group", allQualityNames), with = FALSE]
    obj@groupScores <- groupQualitiesScores[, c("group", allScores), with = FALSE]
    
    # Store the feature quality names in the features object
    obj@features@featureQualityNames <- featQualityNames
    
    if (is.null(weights))
        obj@groupScores[, totalScore := rowSums(.SD, na.rm = TRUE), .SDcols = allScores][]
    else
    {
        wsc <- obj@groupScores[, allScores, with = FALSE]
        wsc[, (names(wsc)) := Map("*", .SD, weights)]
        set(obj@groupScores, j = "totalScore", value = rowSums(wsc, na.rm = TRUE))
    }
    
    setTxtProgressBar(prog, gCount)
    
    saveCacheData("calculatePeakQualities", obj, hash)
    
    return(obj)
})

#' @export
#' @rdname featureGroups-class
setMethod("calculatePeakQualitiesP", "featureGroups", function(obj, param = NULL, ...)
{
    param <- prepAndVerifyParamForCall(param, "CalculatePeakQualitiesParam", ...)
    do.call(calculatePeakQualities, c(list(obj), param))
})

#' @describeIn featureGroups uses \link[=generateComponents]{componentization} results to select feature groups with
#'   preferred adduct ion and/or isotope annotation. Typically, this means that only feature groups are kept if they are
#'   (de-)protonated adducts and are monoisotopic. The adduct annotation assignments for the selected feature groups are
#'   copied from the components to the \code{annotations} slot. If the adduct for a feature group is unknown, its
#'   annotation is defaulted to the 'preferred' adduct, and hence, the feature group will never be removed. Furthermore,
#'   if a component does not contain an annotation with the preferred adduct, the most intense feature group is selected
#'   instead. Similarly, if no isotope annotation is available, the feature group is assumed to be monoisotopic and thus
#'   not removed. An important advantage of \code{selectIons} is that it may considerably simplify your dataset.
#'   Furthermore, the adduct assignments allow formula/compound annotation steps later in the workflow to improve their
#'   annotation accuracy. On the other hand, it is important the componentization results are reliable. Hence, it is
#'   highly recommended that, prior to calling \code{selectIons}, the settings to \code{\link{generateComponents}} are
#'   optimized and its results are reviewed with \code{\link{checkComponents}}. Finally, the \code{adducts<-} method can
#'   be used to manually correct adduct assignments afterwards if necessary.
#'
#' @param components The \code{components} object that was generated for the given \code{featureGroups} object.
#'   Obviously, the components must be created with algorithms that support adduct/isotope annotations, such as those
#'   from \pkg{RAMClustR} and \pkg{cliqueMS}.
#' @param prefAdduct The 'preferred adduct' (see method description). This is often \code{"[M+H]+"} or \code{"[M-H]-"}.
#' @param onlyMonoIso Set to \code{TRUE} to only keep feature groups that were annotated as monoisotopic. If multiple
#'   annotations are available, any monoisotopic annotation is sufficient for the feature group to be kept. Feature
#'   groups are never removed by this setting if no isotope annotations are available.
#' @param chargeMismatch Specifies how to deal with a mismatch in charge between adduct and isotope annotations. Valid
#'   values are: \code{"adduct"} (ignore isotope annotation), \code{"isotope"} (ignore adduct annotation), \code{"none"}
#'   (ignore both annotations) and \code{"ignore"} (don't check for charge mismatches). \emph{Important}: when
#'   \command{OpenMS} is used to find features, it already removes any detected non-monoisotopic features by default.
#'   Hence, in such case setting \code{chargeMismatch="adduct"} is more appropriate.
#'
#' @return \code{selectIons} returns a \code{featureGroups} object with only the selected feature groups and amended
#'   with adduct annotations.
#'
#' @aliases selectIons
#' @export
setMethod("selectIons", "featureGroups", function(fGroups, components, prefAdduct, onlyMonoIso = TRUE,
                                                  chargeMismatch = "adduct")
{
    # UNDONE is intensity a proper measure? ie does it allow comparison if
    # isotopes/adducts are taken from different analyses?
    # UNDONE: add logging to see what happens
    
    ac <- checkmate::makeAssertCollection()
    checkmate::assertClass(components, "components", add = ac)
    checkmate::assertFlag(onlyMonoIso, add = ac)
    checkmate::assertChoice(chargeMismatch, c("isotope", "adduct", "none", "ignore"))
    checkmate::reportAssertions(ac)
    
    prefAdduct <- as.character(checkAndToAdduct(prefAdduct))
    
    if (is.null(componentInfo(components)[["neutral_mass"]]))
    {
        cat("No adduct/isotope information available in given components!\n")
        return(fGroups)
    }
    if (length(components) == 0)
    {
        cat("Components are empty, skipping...\n")
        return(fGroups)
    }
    
    cTab <- as.data.table(components)
    cTab <- cTab[group %in% names(fGroups)]
    
    cTab[, isIsoMono := NA]
    if (!is.null(cTab[["isonr"]]) & !all(is.na(cTab$isonr)))
        cTab[!is.na(isonr), isIsoMono := isonr == 0]
    else if (!is.null(cTab[["isotope"]]) & !all(is.na(cTab$isotope)))
        cTab[!is.na(isotope), isIsoMono := grepl("mono", isotope)]
    cTab <- cTab[!is.na(isIsoMono) | !is.na(adduct_ion)]
    
    cTab[, remove := FALSE]
    
    if (any(!is.na(cTab$charge) & !is.na(cTab$adduct_ion)) && chargeMismatch != "ignore")
    {
        cTab[!is.na(charge) & !is.na(adduct_ion),
             chMismatch := charge != sapply(lapply(adduct_ion, as.adduct), slot, "charge")]
        if (chargeMismatch == "isotope")
            cTab[chMismatch == TRUE, adduct_ion := NA_character_]
        else if (chargeMismatch == "adduct")
            cTab[chMismatch == TRUE, isIsoMono := NA]
        else # "none"
            cTab[chMismatch == TRUE, remove := TRUE]
    }
    
    if (onlyMonoIso)
    {
        if (all(is.na(cTab$isIsoMono)))
            cat("No isotope annotations available!\n")
        else
            cTab[remove == FALSE & !is.na(isIsoMono), remove := isIsoMono == FALSE]
    }

    cTab[!is.na(adduct_ion) & remove == FALSE, remove := {
        if (.N == 1)
            FALSE
        # UNDONE: allow >1 pref adducts?
        else if (prefAdduct %in% adduct_ion)
            adduct_ion != prefAdduct
        else # fall back to most intense
            !numEQ(intensity, max(intensity))
    }, by = "name"]
    
    # remove unwanted isotopes/adducts
    fGroups <- fGroups[, setdiff(names(fGroups), cTab[remove == TRUE]$group)]
    
    # annotate remaining
    
    cTabAdd <- cTab[!is.na(adduct_ion) & !remove]

    if (nrow(cTabAdd) == 0)
    {
        fGroups@annotations <- data.table()
        cat("No adduct annotations found!\n")
    }
    else
    {
        fGroups@annotations <- data.table(group = names(fGroups))
        
        if (nrow(cTabAdd) > 0)
        {
            setnames(cTabAdd, "adduct_ion", "adduct")
            fGroups@annotations <- merge(fGroups@annotations, cTabAdd[, c("group", "adduct"), with = FALSE],
                                         by = "group", all.x = TRUE)
            fGroups@annotations[is.na(adduct), adduct := prefAdduct]
        }
        else
            fGroups@annotations[, adduct := prefAdduct]

        fGroups@annotations[, neutralMass := calculateMasses(groupInfo(fGroups)[match(fGroups@annotations$group, group)]$mz,
                                                             lapply(adduct, as.adduct),
                                                             type = "neutral")]
                
        # retain correct order
        fGroups@annotations <- fGroups@annotations[match(names(fGroups), group)]
        
        printf("Removed %d feature groups detected as unwanted adducts/isotopes\n", sum(cTab$remove))
        printf("Annotated %d feature groups with adducts\n", nrow(cTabAdd))
        printf("\tRemaining %d feature groups set as default adduct %s\n", length(fGroups) - nrow(cTabAdd), prefAdduct)
    }
    
    return(fGroups)
})

#' @export
#' @rdname featureGroups-class
setMethod("selectIonsP", "featureGroups", function(obj, param = NULL, ..., components, prefAdduct)
{
    param <- prepAndVerifyParamForCall(param, "SelectIonsParam", ...)
    do.call(selectIons, c(list(obj, components = components, prefAdduct = prefAdduct), param))
})

#' @describeIn featureGroups Provides various methods to normalizes feature intensities for each sample analysis or of
#'   all features within a feature group. See the \verb{Feature intensity normalization} section below.
#'
#' @param featNorm The method applied for feature normalization: \code{"istd"}, \code{"tic"}, \code{"conc"} or
#'   \code{"none"}. See the \verb{Feature intensity normalization} section for details.
#' @param groupNorm If \code{TRUE} then group normalization is performed. See the \verb{Feature intensity normalization}
#'   section for details.
#' @param normFunc A \code{function} to combine data for normalization. See the \verb{Feature intensity normalization}
#'   section for details.
#' @param standards A \code{data.table} (or \code{data.frame}) with all internal standards, or a file path to a
#'   delimited text file readable by \code{data.table::fread()}. Should follow the format of a
#'   \link[=suspect-screening]{suspect list}. Only used if \code{featNorm="istd"}. See the \verb{Feature intensity
#'   normalization} section for details.
#'
#'   \setsWF Can also be a \code{list} with internal standard lists.
#'
#'   See the \code{suspects} argument to \code{\link{screenSuspects}} for more details.
#' @param ISTDRTWindow,ISTDMZWindow The retention time and \emph{m/z} windows for IS selection. Only used if
#'   \code{featNorm="istd"}. See the \verb{Feature intensity normalization} section for details.
#' @param minISTDs The minimum number of IS that should be assigned to each feature (if possible). Only used if
#'   \code{featNorm="istd"}. See the \verb{Feature intensity normalization} section for details.
#'
#' @section Feature intensity normalization: The \code{normInts} method performs normalization of feature intensities
#'   (and areas). These values are amended in the \code{features} slot, while the original intensities/areas are kept.
#'   To use the normalized intensities set \code{normalized=TRUE} to methods such as \code{\link{plotInt}},
#'   \code{\link{generateComponentsIntClust}} and \code{\link[=feature-table]{as.data.table}}. Please see the
#'   \code{normalized} argument documentation for these methods for more details.
#'
#'   The \code{normInts} method supports several methods to normalize intensities/areas of features within the same
#'   analysis. Most methods are influenced by the \emph{normalization concentration} (\code{norm_conc} in the
#'   \link[=analysis-information]{analysis information}) set for each sample analysis. For \code{NA} or zero values the
#'   output will be zero. If \code{norm_conc} is completely absent from the analysis information or all values are
#'   \code{NA}, the normalization concentration is defaulted to one.
#'
#'   The different normalization methods are:
#'
#'   \enumerate{
#'
#'   \item \code{featNorm="istd"} Uses \emph{internal standards} (IS) for normalization. The IS are screened internally
#'   by the \code{\link{screenSuspects}} function. Hence, the IS specified by the \code{standards} argument should
#'   follow the format of a \link[=suspect-screening]{suspect list}. Note that labelled elements in IS formulae should
#'   be specified with the \CRANpkg{rcdk} format, \emph{e.g.} \code{"[13]C"} for 13C, \code{"[2]H"} for a deuterium etc.
#'   Example IS lists are provided with the \pkg{patRoonData} and \pkg{patRoonDataIMS} packages.
#'
#'   The assignment of IS to features is automatically performed, using the following criteria: \enumerate{
#'
#'   \item Only analyses are considered with a defined normalization concentration.
#'
#'   \item The IS must be detected in all of the analyses in which the feature was detected.
#'
#'   \item The retention time and \emph{m/z} are reasonably close (\code{ISTDRTWindow}/\code{ISTDMZWindow} arguments).
#'   However, additional IS candidates outside these windows will be chosen if the number of candidates is less than the
#'   \code{minISTDs} argument. In this case the next close(st) candidate(s) will be chosen.
#'
#'   }
#'
#'   Normalization of features within the same feature group always occur with the same IS. If multiple IS are assigned
#'   to a feature then normalization occurs with the combined intensity (area), which is calculated with the function
#'   defined by the \code{normFunc} argument. The (combined) IS intensity is then normalized by the normalization
#'   concentration, and finally used for feature normalization.
#'
#'   \item \code{featNorm="tic"} Uses the Total Ion Current (TIC) to normalize intensities. The TIC is calculated by
#'   combining all intensities with the function defined by the \code{normFunc} argument. For this reason, you may need
#'   to take care to perform normalization before \emph{e.g.} suspect screening or other prioritization techniques. The
#'   TIC normalized intensities are finally divided by the normalization concentration.
#'
#'   \item \code{featNorm="conc"} Simply divides all intensities (areas) with the normalization concentration defined
#'   for the sample.
#'
#'   \item \code{featNorm="none"} Performs no normalization. The raw intensity values are simply copied. This is mainly
#'   useful if you only want to do group normalization (described below).
#'
#'   }
#'
#'   The meaning of the normalization concentration differs for each method: for \code{"istd"} it resembles the IS
#'   concentration of a sample analysis, whereas for \code{"tic"} and \code{"conc"} it is used to normalize different
#'   sample amounts (\emph{e.g.} injection volume).
#'
#'   If \code{groupNorm=TRUE} then feature intensities (areas) will be normalized by the combined values for its feature
#'   group (again, combination occurs with \code{normFunc}). This \emph{group normalization} always occurs \emph{after}
#'   aforementioned normalization methods. Group normalization was the only method with \pkg{patRoon} \samp{<2.1}, and
#'   still occurs automatically if \code{normInts} was not called when a method is executed that requests normalized
#'   data.
#'
#'   In IMS workflows with post mobility assignment (see \link[=assignMobilities_feat]{assignMobilities}), any IMS
#'   features are excluded for the assignment of internal standards (\code{featNorm="istd"}) or calculation of TICs
#'   (\code{featNorm="tic"}). Furthermore, the normalized intensities and areas for IMS features are copied from
#'   their IMS precursors.
#'
#' @return \code{normInts} returns a \code{featureGroups} object, amended with data in the \code{ISTDs} and
#'   \code{ISTDAssignments} slots if \code{featNorm="istd"}.
#'
#' @aliases normInts
#' @export
setMethod("normInts", "featureGroups", function(fGroups, featNorm, groupNorm, normFunc, standards, ISTDRTWindow,
                                                ISTDMZWindow, minISTDs, ...)
{
    # NOTE: keep args in sync with sets method
    
    # UNDONE: default for minISTDs OK? (or no default for minISTDs and ISTDRTWindow?)
    # UNDONE: ISTD: doc that sorting occurs on both RT and m/z deviation
    # UNDONE: add adduct argument here, to make it more clear that it needs to be specified if featNorm=="istd"?
    
    ac <- checkmate::makeAssertCollection()
    checkmate::assertSubset(featNorm, c("tic", "istd", "conc", "none"))
    checkmate::assertFlag(groupNorm, add = ac)
    standards <- assertAndPrepareSuspectList(standards, needsAdduct = FALSE, skipInvalid = TRUE,
                                             null.ok = featNorm != "istd", add = ac)
    aapply(checkmate::assertNumber, . ~ ISTDRTWindow + ISTDMZWindow, lower = 0, finite = TRUE, fixed = list(add = ac))
    checkmate::assertCount(minISTDs, positive = TRUE, add = ac)
    checkmate::reportAssertions(ac)
    
    normFunc <- match.fun(normFunc)
    
    if (length(fGroups) == 0)
        return(fGroups)
    
    anaInfo <- analysisInfo(fGroups)
    
    normConcs <- anaInfo[["norm_conc"]]
    if (is.null(normConcs) || all(is.na(normConcs)))
    {
        printf("NOTE: No normalization concentrations defined (norm_conc column is absent in analysis information or all values are NA). Defaulting to 1.\n")
        normConcs <- rep(1, nrow(anaInfo))
    }
    
    # reset
    fGroups@ISTDs <- data.table()
    fGroups@ISTDAssignments <- list()
    
    updatedFeatures <- featureTable(fGroups)

    if (featNorm == "istd")
    {
        # HACK: what we should do here for screening is exactly the same as screenSuspects(). So simply call that and use
        # its output...
        fGroupsScr <- screenSuspects(fGroups, suspects = standards, ...)
        fGroups@ISTDs <- screenInfo(fGroupsScr)
        
        # only keep hits that are present in the analyses with non-NA conc
        fGroupsWithISTD <- fGroups[, fGroups@ISTDs$group]
        fGroupsWithISTD <- fGroupsWithISTD[!is.na(normConcs) & normConcs != 0]
        fGroupsWithISTD <- minAnalysesFilter(fGroupsWithISTD, relThreshold = 1, verbose = FALSE)
        printf("Removed %d non-ubiquitous internal standards\n", sum(!fGroups@ISTDs$group %in% names(fGroupsWithISTD)))
        
        # don't include IMS features
        if (hasIMS(fGroups))
            fGroupsWithISTD <- selectIMSFilter(fGroupsWithISTD, "maybe", verbose = FALSE)

        fGroups@ISTDs <- fGroups@ISTDs[group %in% names(fGroupsWithISTD)]
        
        gInfo <- groupInfo(fGroups)
        gInfoISTDs <- gInfo[group %chin% fGroups@ISTDs$group]
        fGroups@ISTDAssignments <- setNames(Map(gInfo$ret, gInfo$mz, f = function(rt, mz)
        {
            # UNDONE: with configurable N, handle duplicate IS assignments differently? (ie select on suspect RT instead of group RT)
            
            # sort by closest eluting ISTDs with closest m/z
            gi <- gInfoISTDs[order(abs(ret - rt), abs(gInfoISTDs$mz - mz))]
            giInRange <- gi[numLTE(abs(ret - rt), ISTDRTWindow) & numLTE(abs(mz - mz), ISTDMZWindow)]
            if (nrow(giInRange) >= minISTDs)
                return(giInRange$group) # only take those in range
            if (nrow(gi) > minISTDs)
                gi <- gi[seq_len(minISTDs)] # just take minimum of ISTDs, even if some are out of range
            return(gi$group)
        }), names(fGroups))
        fGroups@ISTDAssignments <- fGroups@ISTDAssignments[lengths(fGroups@ISTDAssignments) > 0]
        fGroups@ISTDAssignments <- fGroups@ISTDAssignments[!names(fGroups@ISTDAssignments) %in% fGroups@ISTDs$group]
        
        updatedFeatures <- Map(updatedFeatures, normConcs, f = function(ft, nconc)
        {
            ft <- copy(ft)
            
            if (is.na(nconc) || nconc == 0 || length(fGroups@ISTDAssignments) == 0)
                ft[, c("intensity_rel", "area_rel") := 0]
            else
            {
                ft[group %in% names(fGroups@ISTDAssignments), intensity_rel := mapply(intensity, group, FUN = function(int, grp)
                {
                    iint <- normFunc(ft[group %in% fGroups@ISTDAssignments[[grp]]]$intensity)
                    return(int / (iint / nconc))
                })]
                ft[group %in% names(fGroups@ISTDAssignments), area_rel := mapply(area, group, FUN = function(ar, grp)
                {
                    iar <- normFunc(ft[group %in% fGroups@ISTDAssignments[[grp]]]$area)
                    return(ar / (iar / nconc))
                })]
                # HACK: don't want NA values
                ft[is.na(intensity_rel), c("intensity_rel", "area_rel") := 0]
            }
            return(ft)
        })
    }
    else if (featNorm == "tic")
    {
        fGroupsInt <- if (hasIMS(fGroups))
            selectIMSFilter(fGroups, "maybe", verbose = FALSE) # exclude IMS features
        else
            fGroups
        updatedFeatures <- Map(updatedFeatures, featureTable(fGroupsInt), normConcs, f = function(ft, ftInt, nconc)
        {
            ft <- copy(ft)
            nint <- normFunc(ftInt$intensity) * nconc
            narea <- normFunc(ftInt$area) * nconc
            if (is.na(nconc) || nconc == 0 || nint == 0)
                ft[, c("intensity_rel", "area_rel") := 0]
            else
                ft[, c("intensity_rel", "area_rel") := .(intensity / nint, area / narea)]
            return(ft)
        })
    }
    else if (featNorm == "conc")
    {
        updatedFeatures <- Map(updatedFeatures, normConcs, f = function(ft, nconc)
        {
            ft <- copy(ft)
            if (is.na(nconc) || nconc == 0)
                ft[, c("intensity_rel", "area_rel") := 0]
            else
                ft[, c("intensity_rel", "area_rel") := .(intensity / nconc, area / nconc)]
            return(ft)
        })
    }
    else # "none"
    {
        updatedFeatures <- lapply(updatedFeatures, function(ft)
        {
            ft <- copy(ft)
            ft[, c("intensity_rel", "area_rel") := .(intensity, area)]
            return(ft)
        })
    }
    
    if (groupNorm)
    {
        gNames <- names(fGroups)
        
        featsPerGroup <- split(rbindlist(updatedFeatures), by = "group")
        nInts <- sapply(lapply(featsPerGroup, "[[", "intensity_rel"), normFunc)
        nAreas <- sapply(lapply(featsPerGroup, "[[", "area_rel"), normFunc)
        
        updatedFeatures <- lapply(updatedFeatures, function(ft)
        {
            ft <- copy(ft)
            ft[nInts[group] > 0, intensity_rel := intensity_rel / nInts[group]]
            ft[nAreas[group] > 0, area_rel := area_rel / nAreas[group]]
            return(ft)
        })
    }
    
    # HACK: for IMS features we keep normalization equal to their precursors
    if (hasIMS(fGroups))
    {
        updatedFeatures <- lapply(updatedFeatures, function(ft)
        {
            ft <- copy(ft)
            ft[!is.na(mobility) & !is.na(ims_precursor_ID) & ims_precursor_ID %chin% ID, c("intensity_rel", "area_rel") := {
                pid <- ims_precursor_ID
                ft[match(pid, ID, nomatch = 0), c("intensity_rel", "area_rel")]
            }]
        })
    }
    
    featureTable(fGroups) <- updatedFeatures
    
    return(fGroups)
})

#' @export
#' @rdname featureGroups-class
setMethod("normIntsP", "featureGroups", function(obj, param = NULL, ..., standards = NULL, adduct = NULL)
{
    paramList <- prepAndVerifyParamForCall(param, "NormIntsParam", ..., exOptsToDots = TRUE)
    if (!is.null(adduct)) # HACK: this makes it easier to specify the adduct
        paramList$adduct <- adduct
    do.call(normInts, c(list(obj, standards = standards), paramList))
})

#' @aliases calculateConcs
#' @rdname pred-quant
#' @export
setMethod("calculateConcs", "featureGroups", function(fGroups, featureAnn, areas = FALSE)
{
    ac <- checkmate::makeAssertCollection()
    checkmate::assertClass(featureAnn, "featureAnnotations", add = ac)
    checkmate::assertFlag(areas, add = ac)
    checkmate::reportAssertions(ac)
    
    if (length(fGroups) == 0)
    {
        cat("No feature groups, nothing to do...\n")
        return(fGroups)
    }
    
    featureAnn <- featureAnn[names(fGroups)]
    
    if (length(featureAnn) == 0)
    {
        cat("No (relevant) feature annotations, nothing to do...\n")
        fGroups@concentrations <- data.table()
        return(fGroups)
    }
    
    annTab <- as.data.table(featureAnn)
    if (is.null(annTab[["RF_SMILES"]]) && is.null(annTab[["RF_SIRFP"]]))
        stop("Feature annotations lack predicted response factors. Please call predictRespFactors() first!",
             call. = FALSE)
    
    concs <- data.table()
    
    if (!is.null(annTab[["RF_SMILES"]]) && any(!is.na(annTab$RF_SMILES)))
    {
        resp <- annTab[!is.na(RF_SMILES), c("group", "SMILES", "RF_SMILES"), with = FALSE]
        resp[, type := "compound"]
        setnames(resp, c("SMILES", "RF_SMILES"), c("candidate", "RF"))
        if (!is.null(annTab[["compoundName"]]))
            resp[, candidate_name := annTab$compoundName]
        concs <- calcFeatureConcs(fGroups, resp, areas)
    }
    
    if (!is.null(annTab[["RF_SIRFP"]]) && any(!is.na(annTab$RF_SIRFP)))
    {
        resp <- annTab[!is.na(RF_SIRFP), c("group", "neutral_formula", "RF_SIRFP"), with = FALSE]
        resp[, type := "SIRIUS_FP"]
        setnames(resp, c("neutral_formula", "RF_SIRFP"), c("candidate", "RF"))
        # UNDONE: collapse compoundName? Results mostly in very long columns.
        # if (!is.null(annTab[["compoundName"]]))
        #     resp[, candidate_name := annTab$compoundName]
        resp <- unique(resp, by = c("group", "candidate"))
        concs <- rbind(concs, calcFeatureConcs(fGroups, resp, areas), fill = TRUE)
    }

    if (nrow(concs) > 0)
        concs <- finalizeFeaturePredTab(concs)
    
    fGroups@concentrations <- concs
    
    return(fGroups)
})

#' @aliases calculateTox
#' @rdname pred-tox
#' @export
setMethod("calculateTox", "featureGroups", function(fGroups, featureAnn)
{
    ac <- checkmate::makeAssertCollection()
    checkmate::assertClass(featureAnn, "featureAnnotations", add = ac)
    checkmate::reportAssertions(ac)
    
    if (length(fGroups) == 0)
    {
        cat("No feature groups, nothing to do...\n")
        return(fGroups)
    }
    
    featureAnn <- featureAnn[names(fGroups)]
    
    if (length(featureAnn) == 0)
    {
        cat("No (relevant) feature annotations, nothing to do...\n")
        fGroups@toxicities <- data.table()
        return(fGroups)
    }
    
    annTab <- as.data.table(featureAnn)
    if (is.null(annTab[["LC50_SMILES"]]) && is.null(annTab[["LC50_SIRFP"]]))
        stop("Feature annotations lack predicted LC50 values. Please call predictTox() first!", call. = FALSE)
    
    toxicities <- data.table()
    
    if (!is.null(annTab[["LC50_SMILES"]]) && any(!is.na(annTab$LC50_SMILES)))
    {
        LC50Tab <- annTab[!is.na(LC50_SMILES), c("group", "SMILES", "LC50_SMILES"), with = FALSE]
        LC50Tab[, type := "compound"]
        setnames(LC50Tab, c("SMILES", "LC50_SMILES"), c("candidate", "LC50"))
        if (!is.null(annTab[["compoundName"]]))
            LC50Tab[, candidate_name := annTab$compoundName]
        toxicities <- LC50Tab
    }
    
    if (!is.null(annTab[["LC50_SIRFP"]]) && any(!is.na(annTab$LC50_SIRFP)))
    {
        LC50Tab <- annTab[!is.na(LC50_SIRFP), c("group", "neutral_formula", "LC50_SIRFP"), with = FALSE]
        LC50Tab[, type := "SIRIUS_FP"]
        setnames(LC50Tab, c("neutral_formula", "LC50_SIRFP"), c("candidate", "LC50"))
        # UNDONE: collapse compoundName? Results mostly in very long columns.
        # if (!is.null(annTab[["compoundName"]]))
        #     LC50Tab[, candidate_name := annTab$compoundName]
        LC50Tab <- unique(LC50Tab, by = c("group", "candidate"))
        toxicities <- rbind(toxicities, LC50Tab, fill = TRUE)
    }
    
    if (nrow(toxicities) > 0)
        toxicities <- finalizeFeaturePredTab(toxicities)
    
    fGroups@toxicities <- toxicities
    
    return(fGroups)
})

#' Assign Ion Mobility and \acronym{CCS} values to features
#'
#' Various approaches to assign mobilities to features and perform \acronym{CCS} conversions.
#'
#' The \code{assignMobilities} method function for features is used (1) to assign Ion Mobility values and (2) calculate
#' \acronym{CCS} values from these mobilities.
#'
#' In \pkg{patRoon}, two approaches are supported to assign mobilities to features: \emph{direct} and \emph{post}
#' assignment (\acronym{DMA} and \acronym{PMA}). With the \acronym{DMA} the mobility values are directly assigned during
#' feature detection. This is currently only supported by the \link[=findFeaturesPiek]{piek} and
#' \link[=groupFeaturesGreedy]{greedy} algorithms or by \link[=importFeaturesTable]{importing feature data}. With
#' \acronym{PMA}, the mobility values are assigned after feature detection and grouping (and possibly other steps such
#' as filtering). Thus, the \acronym{PMA} approach is supported by all available feature detection algorithms in
#' \pkg{patRoon}. The \acronym{PMA} approach is further described below. Only the \acronym{CCS} conversion functionality
#' of \code{assignMobilities} should be used in \acronym{PMA} mobility assignment workflows.
#'
#' The assignment of \acronym{CCS} values is controlled by the \code{CCSParams} argument (see above).
#'
#' @param obj A \code{\link{featureGroups}} (derived) object to which IMS data should be assigned.
#' @param mobPeakParams A \code{list} with peak detection parameters for mobility peaks, generated with
#'   \code{\link{getDefPeakParams}}. Set to \code{NULL} to skip detection of mobility peaks.
#' @param chromPeakParams A \code{list} with peak detection parameters for the re-integration of IMS features,
#'   generated with \code{\link{getDefPeakParams}}. Set to \code{NULL} to skip re-integration by peak detection.
#' @param EIMParams,EICParams Parameters to be used for the generation of EIMs (for mobility peak detection) and EICs
#'   (for IMS feature re-integration), generated by \code{\link{getDefEIMParams}} and
#'   \code{\link{getDefEICParams}}.
#' @param peakRTWindow The retention time tolerance (in seconds) for detected peaks to be used for re-integration (Step
#'   3, see \verb{Mobility assignment}). This should be kept low to ensure no closely eluting features from other
#'   compounds are used. Note that peaks with retention times outside the RT window of the IMS precursor are always
#'   ignored.
#' @param fallbackEIC Set to \code{TRUE} to allow updating intensities and areas from raw EICs in Step 3 (see
#'   \verb{Mobility assignment}).
#' @param calcArea controls how the area is calculated when updating from raw EIC data (see \code{fallbackEIC}):
#'   \code{"integrate"} (performs area integration) or \code{"sum"} (sums up all intensity data points). Note: these
#'   methods may be different than what is used by the feature detection of the IMS precursor or the peak detection
#'   algorithm used for re-integration, hence, comparing areas should be done with care.
#' @param mobWindow The mobility tolerance window.
#' @param scoreWeights A \code{numeric} with the weights used by \link[=groupFeaturesGreedy]{greedy grouping}.
#'   \strong{NOTE}: only the \code{mobility} and \code{intensity} weights are used. See the documentation of
#'   \code{\link{groupFeaturesGreedy}} for more details on the scoring and grouping.
#'
#' @template CCSParams-arg
#'
#' @templateVar append Alternatively, set \code{parallel="maybe"} to disable parallelization if this normally will not
#'   benefit the algorithm (\emph{i.e.} \code{piek}).
#' @template parallel-arg
#'
#' @section Post mobility assignment: The \emph{post} assignment of mobilities occurs in the following steps:
#'   \enumerate{
#'
#'   \item Extracted ion mobilograms (EIMs) are generated for all features and subjected to automatic peak detection to
#'   obtain \emph{mobility peaks}.
#'
#'   \item The detected mobility peaks in an EIM are then used to form \emph{IMS features}. These features inherit
#'   their LC-MS properties (RT, \emph{m/z}, etc) from the corresponding \emph{IMS precursor}, \emph{i.e.} the feature for
#'   which the EIM was created. The mobility peak centroids and ranges are used to assign IMS data to the IMS
#'   features. Multiple mobility peaks within the same EIM result in multiple IMS features, and each are linked to
#'   the same IMS precursor. The linkage is especially useful to keep a relation between \emph{e.g.} protomers.
#'
#'   \item LC-MS properties such as the area, intensity and RTs are (optionally) updated by re-integration of detected
#'   peaks from mobility filtered extracted ion chromatograms. If peak detection is disabled or fails, then the
#'   intensity and areas can be estimated directly from raw EIC data (\code{fallbackEIC} argument).
#'
#'   \item Any IMS features that could not be re-integrated (either by peak detection or EIC fallback) are removed.
#'
#'   \item The feature grouping is updated: the IMS features with close mobilities (defined by \code{mobWindow})
#'   within a feature group are split-off into new feature groups and linked to the original \emph{IMS precursor}
#'   feature group. This is performed by the \link[=groupFeaturesGreedy]{greedy grouping algorithm}. LC-MS properties
#'   and most other data such as feature group qualities and scores (\code{\link{calculatePeakQualities}}), adduct
#'   annotations (\emph{e.g.} \code{\link{selectIons}}), predicted concentrations and toxicities
#'   (\code{\link{calculateConcs}} and \code{\link{calculateTox}}) and internal standards for intensity normalization
#'   (\code{\link{normInts}}) are copied from the IMS precursors to the IMS feature groups.
#'
#'   }
#'
#'   Note that re-running \code{assignMobilities} will first remove any existing IMS features.
#'
#' @section IMS features: The features (and feature groups) with IMS properties are referred to \emph{IMS features} (and
#'   \emph{IMS feature groups}). These are referred to \emph{orphans} if their link to the original IMS precursor is
#'   removed (in \emph{post} workflows, see previous section) or non-existent (\emph{direct} workflows). The formation
#'   of orphans in \emph{post} workflows typically occurs by removal of IMS precursors by subsetting or filtering
#'   operations.
#'
#'   Most data-processing functionality, such as subsetting, plotting, filtering, etc., allows to selectively operate
#'   either on the IMS features, their IMS precursors, both or either the precursor or orphans (controlled by the
#'   \code{IMS} argument to the corresponding functions).
#'
#' @templateVar what \code{assignMobilities}
#' @template uses-msdata
#'
#' @name assignMobilities_feat
#' @aliases assignMobilities,featureGroups-method
#' @export
setMethod("assignMobilities", "featureGroups", function(obj, mobPeakParams = NULL, chromPeakParams = NULL,
                                                        EIMParams = getDefEIMParams(), EICParams = getDefEICParams(),
                                                        peakRTWindow = defaultLim("retention", "narrow"),
                                                        fallbackEIC = TRUE, calcArea = "integrate",
                                                        mobWindow = defaultLim("mobility", "medium"),
                                                        scoreWeights = c(mobility = 1, intensity = 1),
                                                        CCSParams = NULL, parallel = "maybe")
{
    # NOTE: keep args in sync with other methods
    
    assertFindMobilitiesArgs(mobPeakParams, chromPeakParams, EIMParams, EICParams, peakRTWindow, fallbackEIC, calcArea,
                             mobWindow, CCSParams, parallel)
    scoreWeights <- assertAndPRepGreedyScoringWeights(scoreWeights)
    
    if (!is.null(mobPeakParams))
    {
        obj <- checkAssignedIMSFGroups(obj)
        obj@features <- assignFeatureMobilitiesPeaks(obj@features, mobPeakParams, EIMParams, parallel)
        obj@features <- reintegrateIMSFeatures(obj@features, chromPeakParams, EICParams, peakRTWindow, fallbackEIC,
                                                    calcArea, parallel)
        obj <- updateFGroupsForMobilities(obj, mobWindow, scoreWeights, FALSE)
    }
    
    if (!is.null(CCSParams))
        obj <- assignFGroupsCCS(obj, CCSParams)
    
    return(obj)
})

#' @export
setMethod("assignMobilitiesP", "featureGroups", function(obj, param = NULL, ...)
{
    p <- prepAndVerifyParamForCall(param, "AssignMobilitiesFeatureGroupsParam", ...)
    p[c("fromSuspects", "IMSMatchParams")] <- NULL
    do.call(assignMobilities, c(list(obj), p))
})

#' @describeIn featureGroups Obtain the total ion chromatogram/s (TICs) of the analyses.
#' @export
setMethod("getTICs", "featureGroups", function(obj, retentionRange = NULL, MSLevel = 1)
{
    getTICs(obj@features, retentionRange, MSLevel)
})

#' @describeIn featureGroups Obtain the base peak chromatogram/s (BPCs) of the analyses.
#' @export
setMethod("getBPCs", "featureGroups", function(obj, retentionRange = NULL, MSLevel = 1)
{
    getBPCs(obj@features, retentionRange, MSLevel)
})

#' @describeIn getEICs-methods Generates EICs for all (or selected) feature groups (method for
#'   \code{featureGroups}).
#' @export
setMethod("getEICs", "featureGroups", function(obj, analysis = analyses(obj), groupName = names(obj),
                                               EICParams = getDefEICParams(), output = "fill")
{
    ac <- checkmate::makeAssertCollection()
    aapply(checkmate::assertSubset, . ~ analysis + groupName, list(analyses(obj), names(obj)), fixed = list(add = ac))
    assertEICParams(EICParams, add = ac)
    checkmate::assertChoice(output, c("fill", "pad", "raw"), add = ac)
    checkmate::reportAssertions(ac)
    
    ret <- getFeatureEIXs(obj, "EIC", analysis = analysis, groupName = groupName, EIXParams = EICParams,
                          MSLevel = 1, mode = if (output == "raw") "full" else "simple", pad = output == "pad")
    if (output == "fill")
        ret <- doFillEICOutput(ret)
    
    return(ret)
})

#' @describeIn featureGroups Recalculate group information from feature data.
#' @param what A \code{character} vector specifying which group-wise values to update. Valid values are \code{"ret"}
#'   (retention time, in seconds), \code{"mz"} and \code{"mobility"}. At least one must be specified. If
#'   \code{"mobility"} is specified an no IMS information is present, it will be ignored.
#' @param intWeight If \code{TRUE}, calculate intensity-weighted means per group; otherwise use simple arithmetic means.
#'
#' @aliases updateGroups
#' @export
setMethod("updateGroups", "featureGroups", function(obj, what = c("ret", "mz", "mobility", "CCS"), intWeight = FALSE)
{
    ac <- checkmate::makeAssertCollection()
    checkmate::assertSubset(what, empty.ok = FALSE, choices = c("ret", "mz", "mobility", "CCS"), add = ac)
    checkmate::assertFlag(intWeight, add = ac)
    checkmate::reportAssertions(ac)
    
    if (length(obj) == 0)
        return(obj)
    
    gInfo <- copy(groupInfo(obj))
    
    tab <- as.data.table(obj, features = TRUE)
    for (col in what)
    {
        if (is.null(tab[[col]]))
            next
        gVal <- if (intWeight)
            tab[, weighted.mean(get(col), intensity), by = group]
        else
            tab[, mean(get(col)), by = group]
        gInfo[match(gVal$group, group), (col) := gVal[["V1"]]]
    }

    obj@groupInfo <- gInfo
    
    return(obj)
})

#' Grouping of features
#'
#' Group equal features across analyses.
#'
#' After \link[=findFeatures]{features have been found}, the next step is to align and group them across analyses. This
#' process is necessary to allow comparison of features between multiple analyses, which otherwise would be difficult
#' due to small deviations in retention and mass data. Thus, algorithms of 'feature groupers' are used to collect
#' features with similar retention and mass data. In addition, advanced retention time alignment algorithms exist to
#' enhance grouping of features even with relative large retention time deviations (\emph{e.g.} possibly observed from
#' analyses collected over a long period). Like \link{findFeatures}, various algorithms are supported which may have
#' many parameters that can be fine-tuned. This fine-tuning is likely to be necessary, since optimal settings often
#' depend on applied methodology and instrumentation.
#'
#' @templateVar func groupFeatures
#' @templateVar what group features
#' @templateVar ex1 groupFeaturesOpenMS
#' @templateVar ex2 groupFeaturesXCMS3
#' @templateVar algosSuffix OpenMS,XCMS,XCMS3,KPIC2,Greedy,SIRIUS
#' @templateVar noParam TRUE
#' @templateVar ret featureGroups
#' @template generic-algo
#'
#' @param algorithm A \code{character} that specifies the algorithm to be used: either \code{"openms"}, \code{"xcms"},
#'   \code{"xcms3"}, \code{"kpic2"} or \code{"greedy"} (\code{features} method), or \code{"sirius"} (\code{data.frame}
#'   method).
#' @param obj Either a \code{\link{features}} object to be grouped, or a \code{data.frame} with
#'   \link[=analysis-information]{analysis info} to be passed to \code{groupFeaturesSIRIUS}
#' @param \dots Further parameters passed to the selected grouping algorithm.
#' @param verbose if \code{FALSE} then no text output will be shown.
#'
#' @return An object of a class which is derived from \code{\link{featureGroups}}.
#'
#' @templateVar what groupFeatures
#' @templateVar cl features
#' @template main-rd-method
#' @export
setMethod("groupFeatures", "features", function(obj, algorithm, ..., verbose = TRUE)
{
    ac <- checkmate::makeAssertCollection()
    assertGroupFeatAlgo(algorithm, add = ac)
    assertGroupFeatVerbose(verbose, add = ac)
    checkmate::reportAssertions(ac)
    
    f <- switch(algorithm,
                openms = groupFeaturesOpenMS,
                xcms = groupFeaturesXCMS,
                xcms3 = groupFeaturesXCMS3,
                kpic2 = groupFeaturesKPIC2,
                greedy = groupFeaturesGreedy)

    f(obj, ..., verbose = verbose)
})

# NOTE: obj is not dispatched, we only want to pass through here so it works with both features and workflow input
setMethod("groupFeaturesP", c("ANY", "character"), function(obj, param, ...)
{
    checkmate::assertChoice(param, c("openms", "xcms3", "kpic2", "greedy", "sirius"))
    
    f <- switch(param,
                openms = groupFeaturesPOpenMS,
                xcms3 = groupFeaturesPXCMS3,
                kpic2 = groupFeaturesPKPIC2,
                greedy = groupFeaturesPGreedy,
                sirius = groupFeaturesPSIRIUS)
    
    f(obj, ...)
})

#' @details The \code{data.frame} method for \code{groupFeatures} is a special case that currently only supports the
#'   \code{"sirius"} algorithm.
#' @rdname groupFeatures
#' @export
setMethod("groupFeatures", "data.frame", function(obj, algorithm, ..., verbose = TRUE)
{
    ac <- checkmate::makeAssertCollection()
    checkmate::assertChoice(algorithm, c("sirius"), add = ac)
    assertGroupFeatVerbose(verbose, add = ac)
    checkmate::reportAssertions(ac)
    
    f <- switch(algorithm,
                sirius = groupFeaturesSIRIUS)
    
    f(obj, ..., verbose = verbose)
})

#' Import feature groups from files
#'
#' Generic function to import feature groups produced by other software from files.
#'
#' @templateVar func importFeatureGroups
#' @templateVar what import feature groups from files
#' @templateVar ex1 importFeatureGroupsXCMS3
#' @templateVar ex2 importFeatureGroupsTable
#' @templateVar algosSuffix XCMS,XCMS3,KPIC2,SIRIUS,Table,BrukerPA,BrukerTASQ,EnviMass
#' @templateVar ret featureGroups
#' @templateVar noParam TRUE
#' @template generic-algo
#'
#' @param input The input object or path that should be imported. See the algorithm specific functions for more details.
#' @param type What type of data should be imported: \code{"xcms"}, \code{"xcms3"}, \code{"kpic2"}, \code{"sirius"},
#'   \code{"table"}, \code{"brukerpa"} (Bruker ProfileAnalysis), \code{"brukertasq"} (Bruker TASQ) or \code{"envimass"}.
#' @param \dots Further arguments passed to the selected import algorithm function.
#'
#' @inherit groupFeatures return
#'
#' @seealso \code{\link{groupFeatures}} to group features.
#'
#' @export
importFeatureGroups <- function(input, type, ...)
{
    f <- switch(type,
                xcms = importFeatureGroupsXCMS,
                xcms3 = importFeatureGroupsXCMS3,
                kpic2 = importFeatureGroupsKPIC2,
                sirius = importFeatureGroupsSIRIUS,
                table = importFeatureGroupsTable,
                brukerpa = importFeatureGroupsBrukerPA,
                brukertasq = importFeatureGroupsBrukerTASQ,
                envimass = importFeatureGroupsEnviMass,
                stop("Invalid algorithm! Should be: xcms, xcms3, kpic2, sirius, table, brukerpa, brukertasq or envimass"))

    f(input, ...)
}
