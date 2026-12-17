# SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

makeDBIDsUnique <- function(records)
{
    if (anyDuplicated(records$DB_ID))
    {
        records[, DB_ID_orig := DB_ID]
        records[, DB_ID := make.unique(DB_ID, sep = "-")]
    }
    return(records)
}

spectraListFromRaw <- function(spectraMZs, spectraInts, annotations, ids)
{
    spectra <- Map(spectraMZs, spectraInts, annotations, f = function(mz, int, ann)
    {
        # NOTE: use setDT(list(...)) here since it seems to be quite a bit faster than data.table(...)
        if (length(ann) == 0)
            setDT(list(mz = mz, intensity = int))
        else
            setDT(list(mz = mz, intensity = int, annotation = ann))
    })
    if (!is.null(ids))
        names(spectra) <- ids
    return(pruneList(spectra, checkZeroRows = TRUE))
}

mslibPrepareChunk <- function(chunk, prefCalcChemProps, neutralChemProps, potAdducts, potAdductsLib, absMzDev,
                              calcSPLASH)
{
    chunk$records <- as.data.table(chunk$records)
    chunk$spectra <- spectraListFromRaw(chunk$spectraMZs, chunk$spectraInts, chunk$annotations,
                                        chunk$records$DB_ID)
    chunk$records <- mslibCurateChunk(chunk$records, chunk$spectra,
                                      prefCalcChemProps, neutralChemProps,
                                      potAdducts, potAdductsLib, absMzDev, calcSPLASH)
    names(chunk$spectra) <- chunk$records$DB_ID
    return(chunk)
}

mslibCombineMemoryChunks <- function(chunks, algorithm)
{
    if (length(chunks) == 0)
        return(MSLibraryMem(records = data.table(DB_ID = character()), spectra = list(), algorithm = algorithm))

    records <- rbindlist(lapply(chunks, `[[`, "records"), fill = TRUE)
    spectra <- unlist(lapply(chunks, `[[`, "spectra"), recursive = FALSE, use.names = FALSE)
    names(spectra) <- records$DB_ID
    return(MSLibraryMem(records = records, spectra = spectra, algorithm = algorithm))
}

mslibLoadAndCurate <- function(readFun, readArgs, chunkSize, cacheName, cacheHash, algorithm,
                               prefCalcChemProps, neutralChemProps, potAdducts, potAdductsLib, absMzDev,
                               calcSPLASH)
{
    cd <- loadCacheData(cacheName, cacheHash)
    if (!is.null(cd))
        return(cd)

    chunks <- list()
    numRead <- 0L
    callback <- function(chunk)
    {
        chunk <- mslibPrepareChunk(chunk, prefCalcChemProps, neutralChemProps, potAdducts, potAdductsLib,
                                   absMzDev, calcSPLASH)
        chunks[[length(chunks) + 1L]] <<- chunk
        numRead <<- numRead + nrow(chunk$records)
        printf("Read %d records\n", numRead)
    }

    totalRead <- do.call(readFun, c(readArgs, list(chunkSize, callback)))
    ret <- mslibCombineMemoryChunks(if (totalRead == 0) list() else chunks, algorithm)
    saveCacheData(cacheName, ret, cacheHash)
    return(ret)
}

mslibCurateChunk <- function(rec, specs, prefCalcChemProps, neutralChemProps, potAdducts, potAdductsLib, absMzDev,
                             calcSPLASH)
{
    if (nrow(rec) == 0)
        return(rec)
    
    # C++ code sets "NA" as string, convert to NA. Similarly, library may have 'n/a' markers...
    for (j in seq_along(rec))
        set(rec, which(rec[[j]] %chin% c("NA", "n/a", "N/A")), j, NA_character_)
    
    # Ensure case of column names used by patRoon are consistent
    chCols <- c("Name", "SMILES", "InChI", "InChIKey", "formula", "Precursor_type", "Ion_mode", "Spectrum_type",
                "SPLASH")
    numCols <- c("neutralMass", "PrecursorMZ")
    allCols <- c(chCols, numCols)
    colInds <- match(tolower(allCols), tolower(names(rec)))
    setnames(rec, colInds[!is.na(colInds)], allCols[!is.na(colInds)])
    
    # ExactMass --> neutralMass (for consistency with other patRoon code)
    emInd <- match("exactmass", tolower(names(rec)))
    if (!is.na(emInd) && !"neutralMass" %in% names(rec))
        setnames(rec, emInd, "neutralMass")
    
    if (!all(c("Name", "DB_ID") %in% names(rec)))
        stop("Library file misses mandatory Name and/or DB# data.")
    
    rec <- makeDBIDsUnique(rec)
    
    # make sure columns at least exist, which makes future checks easier
    for (col in allCols)
    {
        if (is.null(rec[[col]]))
            rec[, (col) := if (col %in% chCols) NA_character_ else NA_real_]
    }
    
    # cleanup character data: trim whitespace and convert empties to NA
    rec[, (chCols) := lapply(.SD, function(x)
    {
        x <- trimws(x)
        return(fifelse(nzchar(x), x, NA_character_))
    }), .SDcols = chCols]
    
    # ensure mass data is numeric, but ignore conversion warnings
    suppressWarnings({
        rec[, (numCols) := lapply(.SD, as.numeric), .SDcols = numCols]
        if (!is.null(rec[["MW"]]))
            rec[, MW := as.numeric(MW)] # MW is not used by patRoon, but still make it numeric if present
    })
    
    printf("Clean up formulas... ")
    # remove ion species format ([formula]+/-)
    rec[!is.na(formula), formula := gsub("^\\[(.+)\\][[:digit:]]*[\\+\\-]+", "\\1", formula)]
    printf("Done!\n")
    
    rec <- prepareChemTable(rec, prefCalcChemProps = prefCalcChemProps, neutralChemProps = neutralChemProps)
    
    # normalize polarity: ensure uppercase, sometimes shortened as P/N
    rec[, Ion_mode := toupper(Ion_mode)]
    rec[Ion_mode == "P", Ion_mode := "POSITIVE"]
    rec[Ion_mode == "N", Ion_mode := "NEGATIVE"]
    
    # cleanup adducts: it's quite a mess in some DBs, for now convert a few common 'flavors'
    adductMapping <- c("^M\\+H$" = "[M+H]+",
                       "^\\(M\\+H\\)\\+$" = "[M+H]+",
                       "^M\\-H$" = "[M-H]-",
                       "^M\\+Na$" = "[M+Na]+",
                       "^M\\+K$" = "[M+K]+",
                       "^M\\+NH4$" = "[M+HN4]+",
                       "^M\\+Cl$" = "[M+Cl]-", # UNDONE: MoNA records say POSITIVE...
                       "^M\\+Na\\-2H$" = "[M+Na-2H]-",
                       "^M\\+2Na$" = "[M+2Na]2+",
                       "^M\\+$" = "[M]+",
                       "^M\\-$" = "[M]-",
                       "^M\\+H\\-H2O$" = "[M+H-H2O]+",
                       "\\]\\+\\+$" = "\\]2+", # ++ --> 2+
                       "\\]\\-\\-$" = "\\]2-", # -- --> 2-
                       "\\]\\+\\*$" = "\\]\\+", # +* (radical) --> +
                       "\\]\\-\\*$" = "\\]\\-", # -* (radical) --> -
                       "[\\-\\+]{1}ACN" = "C2H3N", # ACN
                       "[\\-\\+]{1}FA" = "CH2O2", # formic acid
                       "[\\-\\+]{1}Hac" = "C2H4O2", # acetic acid
                       "[\\-\\+]{1}DMSO" = "C2H6OS" # DMSO
    )
    for (i in seq_along(adductMapping))
        rec[, Precursor_type := sub(names(adductMapping)[i], adductMapping[i], Precursor_type)]
    
    printf("Verify/Standardize adducts... ")
    rec[!is.na(Precursor_type), Precursor_type := normalizeAdducts(Precursor_type, err = FALSE)]
    printf("Done!\n")
    
    if (!isFALSE(potAdducts))
    {
        printf("Guessing missing adducts...\n")
        
        if (isTRUE(potAdducts))
        {
            potAdducts <- union(GenFormAdducts()$adduct_generic, MetFragAdducts()$adduct_generic)
            if (potAdductsLib)
            {
                potAdducts <- union(potAdducts, rec$Precursor_type)
                potAdducts <- potAdducts[!is.na(potAdducts)]
            }
        }
        
        potAdducts <- lapply(potAdducts, checkAndToAdduct, .var.name = "potAdducts")
        potAdductsPos <- potAdducts[sapply(potAdducts, slot, "charge") > 0]
        potAdductsNeg <- potAdducts[sapply(potAdducts, slot, "charge") < 0]
        rec[is.na(Precursor_type) & !is.na(neutralMass) & !is.na(PrecursorMZ) & !is.na(Ion_mode),
            Precursor_type := withProg(.N, FALSE, mapply(neutralMass, PrecursorMZ, Ion_mode, FUN = function(em, pmz, im)
            {
                pa <- if (im == "POSITIVE") potAdductsPos else potAdductsNeg
                calcMZs <- calculateMasses(em, pa, "mz", err = FALSE) # set err to FALSE to ignore invalid adducts
                wh <- which(numLTE(abs(calcMZs - pmz), absMzDev))
                doProgress()
                # NOTE: multiple hits are ignored (=NA)
                return(if (length(wh) == 1) as.character(pa[[wh]]) else NA_character_)
            }))]
    }
    
    printf("Guessing missing ionization modes... ")
    rec[(is.na(Ion_mode) | !nzchar(Ion_mode)) & !is.na(Precursor_type), Ion_mode := {
        add <- tryCatch(as.adduct(Precursor_type[1]), error = function(...) NULL)
        if (is.null(add)) NA_character_ else if (add@charge > 0) "POSITIVE" else "NEGATIVE"
    }, by = "Precursor_type"]
    printf("Done!\n")
    
    printf("Calculating missing precursor m/z values...\n")
    rec[is.na(PrecursorMZ) & !is.na(neutralMass) & !is.na(Precursor_type),
        PrecursorMZ := withProg(.N, FALSE, mapply(neutralMass, Precursor_type, FUN = function(em, pt)
        {
            add <- tryCatch(as.adduct(pt), error = function(...) NULL)
            ret <- if (is.null(add)) NA_real_ else em + calculateMasses(em, add, type = "mz", err = FALSE)
            doProgress()
            return(ret)
        }))]
    
    if (calcSPLASH && any(is.na(rec$SPLASH)))
    {
        # UNDONE: this is rather slow... MassBank has SPLASH values, so not that important...
        printf("Calculating missing SPLASH values...\n")
        checkPackage("splashR", "berlinguyinca/spectra-hash", "splashR")
        whNA <- which(is.na(rec$SPLASH))
        rec[whNA, SPLASH := withProg(.N, FALSE, sapply(specs[whNA], function(sp)
        {
            doProgress()
            splashR::getSplash(sp)
        }))]
    }
    
    return(rec[])
}

#' Prepare merged records from two MSLibrary objects
#'
#' @param x,y MSLibrary objects to merge
#' @return Data.table of combined unique records
mslibMergePrepareRecords <- function(x, y)
{
    # Validate that SPLASH values are present
    if (any(is.na(records(x)$SPLASH)) || any(is.na(records(y)$SPLASH)))
        stop("x/y has missing SPLASH values. Please load the library with calcSPLASH=TRUE")
    
    # Get unique records from y that are not in x
    unY <- records(y)[!SPLASH %chin% records(x)$SPLASH]$DB_ID
    y <- y[unY]
    
    # Combine records
    recordsAll <- rbind(records(x), records(y), fill = TRUE)
    recordsAll <- makeDBIDsUnique(recordsAll)
    
    return(recordsAll)
}
