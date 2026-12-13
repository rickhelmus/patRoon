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
    checkmate::assertFileExists(file, "r", add = ac)
    aapply(checkmate::assertFlag, . ~ prefCalcChemProps + neutralChemProps + potAdductsLib + calcSPLASH,
           fixed = list(add = ac))
    checkmate::assert(checkmate::checkFlag(potAdducts),
                      checkmate::checkCharacter(potAdducts, any.missing = FALSE, min.chars = 1),
                      checkmate::checkList(potAdducts, types = c("adduct", "character"), any.missing = FALSE),
                      .var.name = "potAdducts")
    checkmate::assertNumber(absMzDev, lower = 0, finite = TRUE, add = ac)
    checkmate::assertCount(chunkSize, positive = TRUE, add = ac)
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
        chunks[[length(chunks) + 1L]] <<- chunk
        numRead <<- numRead + nrow(chunk$records)
        printf("Read %d records\n", numRead)
    }
    totalRead <- readMoNAJSON(normalizePath(file), chunkSize, callback)
    lib <- combineMSLibraryChunks(chunks)
    ret <- mslibMemFromChunks(lib, "json")
    ret <- curateMSLibRecords(ret, names(ret@spectra), prefCalcChemProps, neutralChemProps, potAdducts,
                              potAdductsLib, absMzDev, calcSPLASH)
    ret@spectra <- ret@spectra[records(ret)$DB_ID]
    
    saveCacheData("MSLibraryJSON", ret, hash)
    
    return(ret)
}
