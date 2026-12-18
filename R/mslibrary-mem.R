# SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

#' @include mslibrary.R
NULL

#' Class to store MS library data fully in memory
#'
#' Concrete \code{\link{MSLibrary}} subclass that keeps both the records metadata and all
#' spectra in memory. This is the class returned by \code{\link{loadMSLibraryMSP}} and
#' \code{\link{loadMSLibraryMoNAJSON}}.
#'
#' @param x,obj,object \code{MSLibraryMem} object to be accessed.
#'
#' @seealso \code{\link{MSLibrary}}, \code{\link{MSLibrarySQLite}}
#'
#' @slot spectra A \code{list} with all (annotated) spectra. Each spectrum is stored in a \code{\link{data.table}}. Use
#'   the \code{spectra} method for access.
#'
#' @templateVar class MSLibraryMem
#' @template class-hierarchy
#'
#' @export
MSLibraryMem <- setClass("MSLibraryMem", slots = c(spectra = "list"), contains = "MSLibrary")

setMethod("show", "MSLibraryMem", function(object)
{
    callNextMethod()
    
    totPeaks <- if (length(object) > 0) sum(sapply(spectra(object), nrow)) else 0
    totPeaksAnn <- if (length(object) > 0) sum(sapply(spectra(object), function(sp)
    {
        if (is.null(sp[["annotation"]]))
            return(0)
        return(sp[!is.na(annotation) & nzchar(annotation), .N])
    }))
    else
        0
    
    printf("Total peaks: %d\n", totPeaks)
    printf("Total annotated peaks: %d (%.2f%%)\n", totPeaksAnn, if (totPeaks > 0) totPeaksAnn * 100 / totPeaks else 0)
})

setMethod("spectra", "MSLibraryMem", function(obj, which = NULL)
{
    if (is.null(which))
        return(obj@spectra)
    # drop records that are not present (consistent with the SQLite backend)
    return(pruneList(obj@spectra[which]))
})

setMethod("delete", "MSLibraryMem", function(obj, i = NULL, j = NULL, ...)
{
    if (!is.function(i))
        i <- assertDeleteArgAndToChr(i, names(obj))
    checkmate::assert(
        checkmate::checkFunction(j, null.ok = TRUE),
        checkmate::checkIntegerish(j, any.missing = FALSE, null.ok = TRUE),
        .var.name = "j"
    )

    if (length(i) == 0 || (!is.null(j) && length(j) == 0))
        return(obj) # nothing to remove...
    
    # i = vector/function && j==NULL: remove specified records
    # j = vector/function: index of peaks to remove from spectra of i (all if i=NULL)
    
    targetIds <- i
    if (is.function(i))
    {
        rm <- i(obj@records, ...)
        if (is.logical(rm))
            targetIds <- obj@records$DB_ID[rm]
        else if (is.character(rm))
            targetIds <- rm
        else
            targetIds <- obj@records$DB_ID[rm]
    }
    
    if (is.null(j))
    {
        obj@records <- obj@records[!DB_ID %chin% targetIds]
        obj@spectra <- obj@spectra[obj@records$DB_ID]
    }
    else
    {
        obj@spectra[targetIds] <- Map(obj@spectra[targetIds], targetIds, f = function(sp, ind)
        {
            if (is.function(j))
            {
                rm <- j(ind, sp, ...)
                if (is.logical(rm))
                    return(sp[!rm])
                return(sp[setdiff(seq_len(nrow(sp)), rm)])
            }
            
            # j = vector
            inds <- j[j <= nrow(sp)]
            return(if (length(inds) > 0) sp[-inds] else sp)
        })
        obj@spectra <- pruneList(obj@spectra, checkZeroRows = TRUE)
        obj@records <- obj@records[DB_ID %chin% names(obj@spectra)]
    }
    
    return(obj)
})

#' @describeIn MSLibrary Merges two \code{MSLibraryMem} objects. See the \code{\link{MSLibrary}}
#'   \code{merge} method for details.
setMethod("merge", c("MSLibraryMem", "MSLibraryMem"), function(x, y, ...)
{
    if (length(x) == 0)
        return(y)
    else if (length(y) == 0)
        return(x)
    
    recordsAll <- mslibMergePrepareRecords(x, y)
    
    specsAll <- c(spectra(x, which = recordsAll$DB_ID), spectra(y, which = recordsAll$DB_ID))
    names(specsAll) <- recordsAll$DB_ID
    
    return(MSLibraryMem(records = recordsAll[], spectra = specsAll, algorithm = "merged"))
})
