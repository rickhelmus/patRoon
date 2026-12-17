# SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

#' @include mslibrary-mem.R
NULL

#' Load MS library data from MSP files
#'
#' This function loads, verifies and curates MS library data from MSP files.
#'
#' @templateVar algo an efficient \code{C++} MSP loader
#' @templateVar do load MS library data
#' @templateVar generic loadMSLibrary
#' @templateVar algoParam msp
#' @template algo_generator
#'
#' @templateVar format MSP
#' @template loadMSLibrary
#'
#' @templateVar whatCP MS library
#' @template chemPropCalc
#'
#' @details This function uses \code{C++} with \CRANpkg{Rcpp} to efficiently load and parse MSP files, and is mainly
#'   optimized for loading the \file{.msp} files from \href{https://massbank.eu/MassBank/}{MassBank EU} and
#'   \href{https://mona.fiehnlab.ucdavis.edu/}{MoNA}. Files from other sources may also work, any feedback on this is
#'   welcome!
#'
#' @param parseComments If \code{TRUE} then comments in the file are parsed to obtain additional fields, such as
#'   \acronym{SMILES}, \code{PubChemCID} and \code{Resolution}. Note that some records specify this data either in the
#'   comments or as a regular field, hence, to ensure that loaded data is most complete it is recommend to set
#'   \code{parseComments=TRUE}.
#'
#' @note The mass spectrum parser currently only supports space separated entries (MSP formerly also allows other
#'   formats).
#'
#' @export
loadMSLibraryMSP <- function(file, parseComments = TRUE, prefCalcChemProps = TRUE, neutralChemProps = FALSE,
                             potAdducts = TRUE, potAdductsLib = TRUE, absMzDev = defaultLim("mz", "narrow"),
                             calcSPLASH = TRUE, chunkSize = 25000L)
{
    ac <- checkmate::makeAssertCollection()
    assertLoadMSLibraryArgs(file, prefCalcChemProps, neutralChemProps, potAdducts, potAdductsLib, absMzDev,
                            calcSPLASH, chunkSize, parseComments = parseComments, add = ac)
    checkmate::reportAssertions(ac)
    
    hash <- makeHash(makeFileHash(file), parseComments, prefCalcChemProps, neutralChemProps, potAdducts, potAdductsLib,
                     absMzDev, calcSPLASH)
    cd <- loadCacheData("MSLibraryMSP", hash)
    if (!is.null(cd))
        return(cd)
    
    chunks <- list()
    numRead <- 0L
    callback <- function(chunk)
    {
        chunk$records <- as.data.table(chunk$records)
        chunk$spectra <- spectraListFromRaw(chunk$spectraMZs, chunk$spectraInts, chunk$annotations,
                                            chunk$records$DB_ID)
        
        # Curate this chunk
        chunk$records <- mslibCurateChunk(chunk$records, chunk$spectra,
                                          prefCalcChemProps, neutralChemProps,
                                          potAdducts, potAdductsLib, absMzDev, calcSPLASH)
        names(chunk$spectra) <- chunk$records$DB_ID
        
        chunks[[length(chunks) + 1L]] <<- chunk
        numRead <<- numRead + nrow(chunk$records)
        printf("Read %d records\n", numRead)
    }
    totalRead <- readMSP(normalizePath(file), parseComments, chunkSize, callback)
    
    ret <- if (totalRead == 0)
        MSLibraryMem(records = data.table(DB_ID = character()), spectra = list(), algorithm = "msp")
    else
    {
        # Combine all chunks into a single library
        records <- rbindlist(lapply(chunks, `[[`, "records"), fill = TRUE)
        spectra <- unlist(lapply(chunks, `[[`, "spectra"), recursive = FALSE, use.names = FALSE)
        names(spectra) <- records$DB_ID
        
        MSLibraryMem(records = records, spectra = spectra, algorithm = "msp")
    }
    
    saveCacheData("MSLibraryMSP", ret, hash)
    
    return(ret)
}
