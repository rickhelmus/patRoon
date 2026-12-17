# SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

#' @include mslibrary-mem.R
NULL

#' Load MS library data from MassBank of North America (\acronym{MoNA})
#'
#' This function loads, verifies and curates MS library data from \href{https://mona.fiehnlab.ucdavis.edu/}{MoNA}
#' \file{.json} files.
#'
#' @templateVar algo an efficient \code{C++} JSON loader
#' @templateVar do load MS library data
#' @templateVar generic loadMSLibrary
#' @templateVar algoParam json
#' @template algo_generator
#'
#' @templateVar format JSON
#' @template loadMSLibrary
#'
#' @templateVar whatCP MS library
#' @template chemPropCalc
#'
#' @details This function uses \code{C++} with \CRANpkg{Rcpp} and \CRANpkg{rapidjsonr} to efficiently load and parse
#'   JSON files from \href{https://mona.fiehnlab.ucdavis.edu/}{MoNA}. An advantage compared to
#'   \code{\link{loadMSLibraryMSP}} is that this function supports loading spectral annotations.
#'   
#'   The record field names are converted to those used in \file{.msp} files.
#'
#' @export
loadMSLibraryMoNAJSON <- function(file, prefCalcChemProps = TRUE, neutralChemProps = FALSE, potAdducts = TRUE,
                                  potAdductsLib = TRUE, absMzDev = defaultLim("mz", "narrow"), calcSPLASH = TRUE,
                                  chunkSize = 25000L)
{
    ac <- checkmate::makeAssertCollection()
    assertLoadMSLibraryArgs(file, prefCalcChemProps, neutralChemProps, potAdducts, potAdductsLib, absMzDev,
                            calcSPLASH, chunkSize, add = ac)
    checkmate::reportAssertions(ac)
    
    hash <- makeHash(makeFileHash(file), prefCalcChemProps, neutralChemProps, potAdducts, potAdductsLib, absMzDev,
                     calcSPLASH)
    cd <- loadCacheData("MSLibraryJSON", hash)
    if (!is.null(cd))
        return(cd)
    
    chunks <- list()
    numRead <- 0L
    callback <- function(chunk)
    {
        chunk$records <- as.data.table(chunk$records)
        chunk$spectra <- spectraListFromRaw(chunk$spectraMZs, chunk$spectraInts, chunk$annotations,
                                            chunk$records$DB_ID)
        
        chunk$records <- mslibCurateChunk(chunk$records, chunk$spectra,
                                          prefCalcChemProps, neutralChemProps,
                                          potAdducts, potAdductsLib, absMzDev, calcSPLASH)
        names(chunk$spectra) <- chunk$records$DB_ID
        
        chunks[[length(chunks) + 1L]] <<- chunk
        numRead <<- numRead + nrow(chunk$records)
        printf("Read %d records\n", numRead)
    }
    totalRead <- readMoNAJSON(normalizePath(file), chunkSize, callback)
    
    ret <- if (totalRead == 0)
        MSLibraryMem(records = data.table(DB_ID = character()), spectra = list(), algorithm = "json")
    else
    {
        # Combine all chunks into a single library
        records <- rbindlist(lapply(chunks, `[[`, "records"), fill = TRUE)
        spectra <- unlist(lapply(chunks, `[[`, "spectra"), recursive = FALSE, use.names = FALSE)
        names(spectra) <- records$DB_ID
        
        MSLibraryMem(records = records, spectra = spectra, algorithm = "json")
    }
    
    saveCacheData("MSLibraryJSON", ret, hash)
    
    return(ret)
}
