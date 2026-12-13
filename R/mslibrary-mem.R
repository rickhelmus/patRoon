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

setMethod("spectra", "MSLibraryMem", function(obj) obj@spectra)

setMethod("[[", c("MSLibraryMem", "ANY", "missing"), function(x, i, j)
{
    assertExtractArg(i)
    return(x@spectra[[i]])
})

setMethod("$", "MSLibraryMem", function(x, name)
{
    eval(substitute(x@spectra$NAME_ARG, list(NAME_ARG = name)))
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
    if (is.function(i) && is.function(j))
        stop("i and j cannot both be functions")

    if (length(i) == 0 || (!is.null(j) && length(j) == 0))
        return(obj) # nothing to remove...
    
    # i = vector remove specified records
    # i = function: remove returned records
    # j = vector/function: index of peaks to remove from spectra of i (all if i=NULL)
    
    if (is.null(j))
    {
        if (!is.function(i))
            obj@records <- obj@records[!DB_ID %chin% i]
        else
        {
            rm <- i(obj@records, ...)
            if (is.logical(rm))
                obj@records <- obj@records[!rm]
            else if (is.character(rm))
                obj@records <- obj@records[!rm %chin% DB_ID]
            else
                obj@records <- obj@records[setdiff(seq_len(nrow(obj@records)), rm)]
        }
        
        obj@spectra <- obj@spectra[obj@records$DB_ID]
    }
    else
    {
        obj@spectra[i] <- Map(obj@spectra[i], i, f = function(sp, ind)
        {
            if (is.function(j))
            {
                rm <- j(ind, sp)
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
    
    y <- mslibMergeSubsetY(x, y)
    
    recordsAll <- rbind(records(x), records(y), fill = TRUE)
    specsAll <- c(spectra(x), spectra(y))
    
    recordsAll <- makeDBIDsUnique(recordsAll)
    names(specsAll) <- recordsAll$DB_ID
    
    return(MSLibraryMem(records = recordsAll[], spectra = specsAll, algorithm = "merged"))
})
