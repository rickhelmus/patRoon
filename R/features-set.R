# SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

#' @include main.R
#' @include workflow-step-set.R
#' @include features.R
NULL

neutralizeFeatures <- function(feat, adduct)
{
    if (!is.null(adduct))
        adductChar <- as.character(adduct)
    else
    {
        allAdductsChar <- unique(unlist(lapply(feat@features, "[[", "adduct")))
        allAdducts <- sapply(allAdductsChar, as.adduct)
    }
    
    feat@features <- lapply(feat@features, function(fTab)
    {
        fTab <- copy(fTab)
        
        if (nrow(fTab) == 0)
            fTab[, c("adduct", "ion_mz") := .(character(), numeric())]
        else
        {
            if (!is.null(adduct))
                fTab[, adduct := adductChar]
            
            nm <- calculateMasses(fTab$mz, if (!is.null(adduct)) adduct else allAdducts[fTab$adduct], type = "neutral")
            nmd <- fTab$mz - nm
            
            fTab[, ion_mz := mz]
            fTab[, mz := nm]
            fTab[, mzmin := mzmin - nmd]
            fTab[, mzmax := mzmax - nmd]
            fTab <- moveDTColumn(fTab, "ion_mz", "mz")
        }
        
        return(fTab)
    })
    return(feat)
}

doMakeFeaturesSet <- function(featuresList, adducts)
{
    if (!is.null(adducts))
        neutralizedFeatures <- mapply(featuresList, adducts, FUN = neutralizeFeatures,
                                      SIMPLIFY = FALSE, USE.NAMES = TRUE)
    else
        neutralizedFeatures <- sapply(featuresList, neutralizeFeatures, adduct = NULL,
                                      simplify = FALSE)
    
    combAnaInfo <- getSetsAnaInfo(sapply(featuresList, analysisInfo, simplify = FALSE))
    
    # combine (neutralized) features
    combFeatures <- Reduce(modifyList, lapply(neutralizedFeatures, featureTable))
    
    hasMob <- if (length(featuresList) > 0) any(sapply(featuresList, hasIMS)) else FALSE
    
    return(featuresSet(features = combFeatures, analysisInfo = combAnaInfo, hasIMS = hasMob,
                       algorithm = makeSetAlgorithm(featuresList)))
}

#' @param set \setsWF The name of the set.
#' @param sets \setsWF For \code{[} and \code{filter}: a \code{character} with name(s) of the sets to keep (or remove if
#'   \code{negate=TRUE}).
#'
#' @section Sets workflows: \setsWFClass{featuresSet}{features}
#'
#'   \setsWFNewMethodsFeat{featuresUnset}{The adduct annotations for the selected set (\emph{e.g.} as passed to
#'   \code{makeSet}) are used to convert all feature masses to ionic \emph{m/z} values. }
#'
#'   \setsWFChangedMethods{
#'
#'   \item \code{filter} and the subset operator (\code{[}) have specific arguments to choose/filter by (feature
#'   presence in) sets. See the \code{sets} argument description.
#'   
#'   \item \strong{Important}: the \code{mzRange}, \code{mzDefectRange} and \code{IMSRangeParams} filters use neutral
#'   feature masses, whereas non-sets workflows use \emph{m/z} values. Hence, adjust accordingly to avoid (slightly)
#'   different results!
#'
#'   }
#'
#' @rdname features-class
#' @export
featuresSet <- setClass("featuresSet", contains = "features")

.featuresSetSchema <- list(
    class = "featuresSet",
    version = 1L,
    description = "Features combined into a set workflow.",
    include = "features",
    fields = list(),
    optional = character(),
    tables = list()
)
.featuresSetMapping <- list()

#' @rdname features-class
#' @export
setMethod("sets", "featuresSet", function(obj) unique(analysisInfo(obj)$set))

#' @rdname features-class
#' @export
setMethod("show", "featuresSet", function(object)
{
    callNextMethod()
    printf("Sets: %s\n", paste0(sets(object), collapse = ", "))
})

#' @rdname features-class
#' @export
setMethod("as.data.table", "featuresSet", function(x)
{
    ret <- callNextMethod(x)
    if (length(ret) == 0) # null table if no features
        return(ret)
    anaInfo <- analysisInfo(x)
    ret[, set := anaInfo$set[match(analysis, anaInfo$analysis)]]
    setcolorder(ret, "set")
    return(ret[])
})

#' @rdname features-class
#' @export
setMethod("[", c("featuresSet", "ANY", "missing", "missing"), function(x, i, ..., sets = NULL, reorder = FALSE,
                                                                       drop = TRUE)
{
    assertSets(x, sets, TRUE)
    
    if (!is.null(sets))
        i <- mergeAnaSubsetArgWithSets(i, sets, analysisInfo(x), reorder)
        
    x <- callNextMethod(x, i, ..., reorder = reorder)
    
    return(x)
})

#' @rdname features-class
#' @export
setMethod("filter", "featuresSet", function(obj, ..., negate = FALSE, sets = NULL)
{
    ac <- checkmate::makeAssertCollection()
    checkmate::assertFlag(negate, add = ac)
    assertSets(obj, sets, TRUE, add = ac)
    checkmate::reportAssertions(ac)
    
    if (!is.null(sets) && length(sets) > 0)
    {
        if (negate)
            sets <- setdiff(sets(obj), sets)
        obj <- obj[, sets = sets]
    }
    
    if (...length() > 0)
        obj <- callNextMethod(obj, ..., negate = negate)
    
    return(obj)
})

#' @rdname feature-filtering
#' @export
setMethod("filterP", "featuresSet", function(obj, param = NULL, ...)
{
    do.call(filter, c(list(obj), prepAndVerifyParamForCall(param, "FilterFeaturesParam", ...)))
})

#' @rdname makeSet
#' @export
setMethod("makeSet", "features", function(obj, ..., adducts, labels = NULL)
{
    # UNDONE: cache
    
    featuresList <- list(obj, ...)
    ac <- checkmate::makeAssertCollection()
    assertMakeSetArgs(featuresList, "features", adducts, FALSE, labels, ac)
    checkmate::reportAssertions(ac)

    allAnas <- unlist(lapply(featuresList, analyses))
    if (anyDuplicated(allAnas))
        stop("Some objects have non-unique analyses: ", paste0(unique(allAnas[duplicated(allAnas)]), collapse = ","))
    
    adducts <- prepareMakeSetAdducts(featuresList, adducts, labels)
    names(featuresList) <- names(adducts)

    return(doMakeFeaturesSet(featuresList, adducts))
})

#' @rdname makeSet
#' @export
setMethod("makeSet", "featuresSet", function(obj, ...)
{
    stop("Making a set from set objects is not supported", call. = FALSE)
})

#' @rdname features-class
#' @export
featuresUnset <- setClass("featuresUnset", contains = "features")

.featuresUnsetSchema <- list(
    class = "featuresUnset",
    version = 1L,
    description = "Features from a set workflow converted back to per-set (ionized) features.",
    include = "features",
    fields = list(),
    optional = character(),
    tables = list()
)
.featuresUnsetMapping <- list()

#' @rdname features-class
#' @export
setMethod("unset", "featuresSet", function(obj, set)
{
    assertSets(obj, set, FALSE)
    obj <- obj[, sets = set]
    
    ionizedFTable <- lapply(featureTable(obj), function(ft)
    {
        ft <- copy(ft)
        
        if (nrow(ft) > 0)
        {
            mzs <- ft$ion_mz
            nmd <- mzs - ft$mz
            set(ft, j = c("mz", "mzmin", "mzmax"),
                value = list(mzs, ft$mzmin + nmd, ft$mzmax + nmd))
        }
        
        ft[, c("adduct", "ion_mz") := NULL]
        
        return(ft[])
    })
    
    anaInfo <- copy(analysisInfo(obj))
    anaInfo[, set := NULL]
    return(featuresUnset(features = ionizedFTable, analysisInfo = anaInfo, algorithm = paste0(algorithm(obj), "_unset"),
                         hasIMS = hasIMS(obj)))
})
