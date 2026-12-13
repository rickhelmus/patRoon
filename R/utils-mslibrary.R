# SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

combineMSLibraryChunks <- function(chunks)
{
    if (length(chunks) == 0)
        return(list(records = data.frame(), spectraMZs = list(), spectraInts = list(), annotations = list()))
    
    return(list(
        records = rbindlist(lapply(chunks, `[[`, "records"), fill = TRUE),
        spectraMZs = do.call(c, lapply(chunks, `[[`, "spectraMZs")),
        spectraInts = do.call(c, lapply(chunks, `[[`, "spectraInts")),
        annotations = do.call(c, lapply(chunks, `[[`, "annotations"))
    ))
}

makeDBIDsUnique <- function(records)
{
    if (anyDuplicated(records$DB_ID))
    {
        records[, DB_ID_orig := DB_ID]
        records[, DB_ID := make.unique(DB_ID, sep = "-")]
    }
    return(records)
}

# Build the in-memory spectra list (named by DB_ID) from the raw mz/intensity/annotation
# lists produced by the C++ readers, dropping records with empty spectra.
spectraListFromRaw <- function(spectraMZs, spectraInts, annotations)
{
    spectra <- Map(spectraMZs, spectraInts, annotations, f = function(mz, int, ann)
    {
        # NOTE: use setDT(list(...)) here since it seems to be quite a bit faster than data.table(...)
        if (length(ann) == 0)
            setDT(list(mz = mz, intensity = int))
        else
            setDT(list(mz = mz, intensity = int, annotation = ann))
    })
    return(pruneList(spectra, checkZeroRows = TRUE))
}

curateMSLibRecords <- function(records, getSpectra, validIds, prefCalcChemProps, neutralChemProps, potAdducts,
                               potAdductsLib, absMzDev, calcSPLASH)
{
    records <- as.data.table(records)
    
    if (nrow(records) == 0)
        return(data.table(DB_ID = character()))
    
    records <- records[DB_ID %chin% validIds]
    
    # C++ code sets "NA" as string, convert to NA. Similarly, library may have 'n/a' markers...
    for (j in seq_along(records))
        set(records, which(records[[j]] %chin% c("NA", "n/a", "N/A")), j, NA_character_)
    
    # Ensure case of column names used by patRoon are consistent
    chCols <- c("Name", "SMILES", "InChI", "InChIKey", "formula", "Precursor_type", "Ion_mode", "Spectrum_type",
                "SPLASH")
    numCols <- c("neutralMass", "PrecursorMZ")
    allCols <- c(chCols, numCols)
    colInds <- match(tolower(allCols), tolower(names(records)))
    setnames(records, colInds[!is.na(colInds)], allCols[!is.na(colInds)])
    
    # ExactMass --> neutralMass (for consistency with other patRoon code)
    emInd <- match("exactmass", tolower(names(records)))
    if (!is.na(emInd) && !"neutralMass" %in% names(records))
        setnames(records, emInd, "neutralMass")
    
    if (!all(c("Name", "DB_ID") %in% names(records)))
        stop("Library file misses mandatory Name and/or DB# data.")
    
    records <- makeDBIDsUnique(records)
    
    # make sure columns at least exist, which makes future checks easier
    for (col in allCols)
    {
        if (is.null(records[[col]]))
            records[, (col) := if (col %in% chCols) NA_character_ else NA_real_]
    }
    
    # cleanup character data: trim whitespace and convert empties to NA
    records[, (chCols) := lapply(.SD, function(x)
    {
        x <- trimws(x)
        return(fifelse(nzchar(x), x, NA_character_))
    }), .SDcols = chCols]
    
    # ensure mass data is numeric, but ignore conversion warnings
    suppressWarnings({
        records[, (numCols) := lapply(.SD, as.numeric), .SDcols = numCols]
        if (!is.null(records[["MW"]]))
            records[, MW := as.numeric(MW)] # MW is not used by patRoon, but still make it numeric if present
    })
    
    printf("Clean up formulas... ")
    # remove ion species format ([formula]+/-)
    records[!is.na(formula), formula := gsub("^\\[(.+)\\][[:digit:]]*[\\+\\-]+", "\\1", formula)]
    printf("Done!\n")
    
    records <- prepareChemTable(records, prefCalcChemProps = prefCalcChemProps, neutralChemProps = neutralChemProps)
    
    # normalize polarity: ensure uppercase, sometimes shortened as P/N
    records[, Ion_mode := toupper(Ion_mode)]
    records[Ion_mode == "P", Ion_mode := "POSITIVE"]
    records[Ion_mode == "N", Ion_mode := "NEGATIVE"]
    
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
        records[, Precursor_type := sub(names(adductMapping)[i], adductMapping[i], Precursor_type)]
    
    printf("Verify/Standardize adducts... ")
    records[!is.na(Precursor_type), Precursor_type := normalizeAdducts(Precursor_type, err = FALSE)]
    printf("Done!\n")
    
    if (!isFALSE(potAdducts))
    {
        printf("Guessing missing adducts...\n")
        
        if (isTRUE(potAdducts))
        {
            potAdducts <- union(GenFormAdducts()$adduct_generic, MetFragAdducts()$adduct_generic)
            if (potAdductsLib)
            {
                potAdducts <- union(potAdducts, records$Precursor_type)
                potAdducts <- potAdducts[!is.na(potAdducts)]
            }
        }
        
        potAdducts <- lapply(potAdducts, checkAndToAdduct, .var.name = "potAdducts")
        potAdductsPos <- potAdducts[sapply(potAdducts, slot, "charge") > 0]
        potAdductsNeg <- potAdducts[sapply(potAdducts, slot, "charge") < 0]
        records[is.na(Precursor_type) & !is.na(neutralMass) & !is.na(PrecursorMZ) & !is.na(Ion_mode),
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
    records[(is.na(Ion_mode) | !nzchar(Ion_mode)) & !is.na(Precursor_type), Ion_mode := {
        add <- tryCatch(as.adduct(Precursor_type[1]), error = function(...) NULL)
        if (is.null(add)) NA_character_ else if (add@charge > 0) "POSITIVE" else "NEGATIVE"
    }, by = "Precursor_type"]
    printf("Done!\n")
    
    printf("Calculating missing precursor m/z values...\n")
    records[is.na(PrecursorMZ) & !is.na(neutralMass) & !is.na(Precursor_type),
            PrecursorMZ := withProg(.N, FALSE, mapply(neutralMass, Precursor_type, FUN = function(em, pt)
            {
                add <- tryCatch(as.adduct(pt), error = function(...) NULL)
                ret <- if (is.null(add)) NA_real_ else em + calculateMasses(em, add, type = "mz", err = FALSE)
                doProgress()
                return(ret)
            }))]
    
    if (calcSPLASH && any(is.na(records$SPLASH)))
    {
        # UNDONE: this is rather slow... MassBank has SPLASH values, so not that important...
        printf("Calculating missing SPLASH values...\n")
        checkPackage("splashR", "berlinguyinca/spectra-hash", "splashR")
        whNA <- which(is.na(records$SPLASH))
        specs <- getSpectra(records$DB_ID[whNA])
        records[whNA, SPLASH := withProg(.N, FALSE, sapply(specs, function(sp)
        {
            doProgress()
            splashR::getSplash(sp)
        }))]
    }
    
    return(records)
}

# Backwards-compatible wrapper used by the in-memory loaders: builds the spectra list and
# curates the records in one go, returning list(records=, spectra=).
sanitizeMSLibrary <- function(lib, prefCalcChemProps, neutralChemProps, potAdducts, potAdductsLib, absMzDev, calcSPLASH)
{
    printf("Converting to tables... ")
    spectra <- spectraListFromRaw(lib$spectraMZs, lib$spectraInts, lib$annotations)
    printf("Done!\n")
    
    records <- as.data.table(lib$records)
    if (nrow(records) == 0)
        return(list(records = data.table(DB_ID = character()), spectra = makeEmptyListNamed(spectra)))
    
    records <- records[DB_ID %chin% names(spectra)]
    records <- curateMSLibRecords(records, function(ids) spectra[ids], names(spectra), prefCalcChemProps,
                                  neutralChemProps, potAdducts, potAdductsLib, absMzDev, calcSPLASH)
    spectra <- spectra[records$DB_ID]
    
    return(list(records = records, spectra = spectra))
}

mslibMergeSubsetY <- function(x, y)
{
    if (any(is.na(records(x)$SPLASH)) || any(is.na(records(y)$SPLASH)))
        stop("x/y has missing SPLASH values. Please load the library with calcSPLASH=TRUE")
    unY <- records(y)[!SPLASH %chin% records(x)$SPLASH]$DB_ID
    return(y[unY])
}
