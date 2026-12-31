# SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

peakCount <- function(msl) sum(sapply(spectra(msl), nrow))

mslibraryMSP <- loadMSLibrary(getMSLibMSPPath(), "msp")
mslibraryJSON <- loadMSLibrary(getMSLibJSONPath(), "json")
emptyFile <- tempfile(); file.create(emptyFile)

loadMSPFileWithoutField <- function(field, ...)
{
    out <- withr::local_tempfile(fileext = ".msp")
    MSPLines <- readLines(getMSLibMSPPath())
    writeLines(MSPLines[!grepl(paste0("^", field), MSPLines)], out)
    return(loadMSLibrary(out, "msp", ...))
}

loadMSPWithoutSPLASH <- function(...)
{
    out <- withr::local_tempfile(fileext = ".msp")
    MSPLines <- readLines(getMSLibMSPPath())
    # SPLASH values in this fixture are stored within MSP Comments fields.
    MSPLines <- MSPLines[!grepl("^Comments:", MSPLines)]
    writeLines(MSPLines, out)
    loadMSLibrary(out, "msp", ...)
}

test_that("verify library loading", {
    expect_known_val(mslibraryMSP, "mslibrary-msp")
    expect_known_val(mslibraryJSON, "mslibrary-json")
    expect_known_show(mslibraryMSP, "mslibrary-msp")
    expect_known_show(mslibraryJSON, "mslibrary-json")

    expect_length(loadMSLibrary(emptyFile, "msp"), 0)
    expect_length(loadMSLibrary(emptyFile, "json"), 0)

    malformedJSON <- withr::local_tempfile(fileext = ".json")
    writeLines('{"id": ', malformedJSON)
    expect_error(loadMSLibrary(malformedJSON, "json"), "JSON parse error")
    
    expect_gt(length(records(mslibraryMSP)), length(records(loadMSLibrary(getMSLibMSPPath(), "msp", parseComments = FALSE))))
    
    expect_setequal(records(loadMSPFileWithoutField("Precursor_type", potAdducts = "[M+H]+"))$Precursor_type, c(NA, "[M+H]+"))
    expect_true(any(!is.na(records(loadMSPFileWithoutField("PrecursorMZ"))$PrecursorMZ)))
})

mslibraryEmpty <- mslibraryMSP["none"]
test_that("C++ SPLASH calculation", {
    mslNoSplash <- loadMSPWithoutSPLASH(calcSPLASH = FALSE)
    expect_true(all(is.na(records(mslNoSplash)$SPLASH)))

    mslWithSplash <- loadMSPWithoutSPLASH(calcSPLASH = TRUE)
    calculated <- records(mslWithSplash)$SPLASH
    expect_true(all(!is.na(calculated)))
    expect_true(all(grepl("^splash10-", calculated)))

    sqlFile <- withr::local_tempfile(fileext = ".sqlite")
    sqlFile <- convertMSLibrary({
        out <- withr::local_tempfile(fileext = ".msp")
        MSPLines <- readLines(getMSLibMSPPath())
        writeLines(MSPLines[!grepl("^Comments:", MSPLines)], out)
        out
    }, "msp", dbFile = sqlFile, calcSPLASH = TRUE)
    mslSql <- loadMSLibrarySQLite(sqlFile)
    expect_equal(records(mslSql)$SPLASH, calculated)
})

test_that("basic usage",{
    expect_equal(names(mslibraryMSP[1:3]), names(mslibraryMSP)[1:3])
    expect_equal(names(mslibraryMSP[names(mslibraryMSP)[1:3]]), names(mslibraryMSP)[1:3])
    expect_equal(names(mslibraryMSP[c(TRUE, FALSE)]), names(mslibraryMSP)[c(TRUE, FALSE)])
    
    expect_length(mslibraryEmpty, 0)
    expect_length(mslibraryEmpty[1:5], 0)
    
    expect_equal(mslibraryMSP[[1]], spectra(mslibraryMSP)[[1]])
    expect_equal(mslibraryMSP[[names(mslibraryMSP)[1]]], spectra(mslibraryMSP)[[1]])
    expect_equal(callDollar(mslibraryMSP, names(mslibraryMSP)[2]), mslibraryMSP[[2]])

    expect_equal(nrow(records(mslibraryMSP)), length(mslibraryMSP))
    expect_equal(names(mslibraryMSP), records(mslibraryMSP)$DB_ID)
    expect_equal(nrow(as.data.table(mslibraryMSP)), peakCount(mslibraryMSP))
    expect_equal(nrow(as.data.table(mslibraryEmpty)), 0)
    
    expect_setequal(union(records(mslibraryMSP)$SPLASH, records(mslibraryJSON)$SPLASH),
                    records(merge(mslibraryMSP, mslibraryJSON))$SPLASH)
})

test_that("delete and filter", {
    checkmate::expect_names(names(delete(mslibraryMSP, i = 1)), disjunct.from = names(mslibraryMSP)[1])
    checkmate::expect_names(names(delete(mslibraryMSP, i = names(mslibraryMSP)[1])), disjunct.from = names(mslibraryMSP)[1])
    expect_length(delete(mslibraryMSP, i = names(mslibraryMSP)), 0)
    expect_length(delete(mslibraryMSP, i = 1:5), length(mslibraryMSP) - 5)
    expect_equal(records(delete(mslibraryMSP, i = 1:5)), records(mslibraryMSP)[-(1:5)])
    expect_length(delete(mslibraryMSP, i = function(...) 1:5), length(mslibraryMSP) - 5)
    expect_equal(delete(mslibraryMSP, j = 1)[[1]]$mz[1], mslibraryMSP[[1]]$mz[2])
    expect_equal(peakCount(delete(mslibraryMSP, j = 1:2)), peakCount(mslibraryMSP) - (length(mslibraryMSP) * 2))
    expect_false(delete(mslibraryMSP, j = function(...) 1)[[1]]$mz[1] == mslibraryMSP[[1]]$mz[1])
    expect_equal(peakCount(delete(mslibraryMSP, j = function(...) 1:2)), peakCount(mslibraryMSP) - (length(mslibraryMSP) * 2))
    expect_length(delete(mslibraryMSP, j = function(...) TRUE), 0)
    memPeakDel <- delete(mslibraryMSP, i = function(...) 1, j = 1)
    expect_equal(names(memPeakDel)[1], names(mslibraryMSP)[1])
    expect_equal(memPeakDel[[1]]$mz[1], mslibraryMSP[[1]]$mz[2])
    expect_equal(delete(mslibraryMSP, i = character()), mslibraryMSP)
    expect_equal(delete(mslibraryMSP, j = integer()), mslibraryMSP)
    expect_length(delete(mslibraryMSP), 0)
    expect_length(delete(mslibraryEmpty), 0)
    
    expect_true(all(records(filter(mslibraryMSP, properties = list(Instrument_type = "LC-ESI-QTOF")))$Instrument_type == "LC-ESI-QTOF"))
    expect_false(any(records(filter(mslibraryMSP,
                                    properties = list(Instrument_type = "LC-ESI-QTOF"),
                                    negate = TRUE))$Instrument_type == "LC-ESI-QTOF"))
    expect_range(records(filter(mslibraryMSP, massRange = c(100, 200)))$neutralMass, c(100, 200))
    expect_gt(min(records(filter(mslibraryMSP, massRange = c(0, 200), negate = TRUE))$neutralMass), 200)
    expect_range(as.data.table(filter(mslibraryMSP, mzRangeSpec = c(100, 200)))$mz, c(100, 200))
    expect_gt(min(as.data.table(filter(mslibraryMSP, mzRangeSpec = c(0, 200), negate = TRUE))$mz), 200)
    expect_gte(min(as.data.table(filter(mslibraryMSP, relMinIntensity = 0.1))$intensity), 10)
    expect_lt(max(as.data.table(filter(mslibraryMSP, relMinIntensity = 0.1, negate = TRUE))$intensity), 10)
    expect_lte(max(sapply(spectra(filter(mslibraryMSP, topMost = 3)), nrow)), 3)
    expect_lte(max(sapply(spectra(filter(mslibraryMSP, topMost = 3, negate = TRUE)), nrow)), 3)
    expect_length(filter(mslibraryMSP, onlyAnnotated = TRUE), 0)
    expect_equal(filter(mslibraryMSP, onlyAnnotated = TRUE, negate = TRUE), mslibraryMSP)
    expect_true(all(nzchar(as.data.table(filter(mslibraryJSON, onlyAnnotated = TRUE))$annotation)))
    # HACK: merge MSP/JSON to get library containing records with and without annotations
    expect_null(as.data.table(filter(merge(mslibraryMSP, mslibraryJSON), onlyAnnotated = TRUE, negate = TRUE))[["annotation"]])
})

suspColl <- convertToSuspects(mslibraryMSP, collapse = TRUE, adduct = "[M+H]+")
suspAmend <- convertToSuspects(mslibraryJSON, suspects = patRoonData::suspectsPos, adduct = "[M+H]+")
expPath <- withr::local_tempfile(fileext = ".msp")
export(mslibraryJSON, "msp", expPath)
mslibraryExp <- loadMSLibrary(expPath, "msp")
test_that("conversion",{
    expect_equal(nrow(records(mslibraryMSP)[Precursor_type == "[M+H]+"]),
                 nrow(convertToSuspects(mslibraryMSP, collapse = FALSE, adduct = "[M+H]+")))
    checkmate::expect_names(names(suspColl), must.include = c("name", "SMILES", "InChI", "InChIKey",
                                                              "formula", "neutralMass", "fragments_mz"))
    checkmate::expect_names(names(suspAmend), must.include = c(names(patRoonData::suspectsPos), "fragments_mz"))
    checkmate::expect_names(names(convertToSuspects(mslibraryMSP, adduct = NULL)), disjunct.from = "fragments_mz")
    expect_warning(convertToSuspects(mslibraryMSP, adduct = NULL, suspects = patRoonData::suspectsPos))
    expect_equal(nrow(suspColl), uniqueN(getIKBlock1(records(mslibraryMSP)[Precursor_type == "[M+H]+"]$InChIKey)))
    expect_equal(as.data.frame(suspAmend[, names(patRoonData::suspectsPos), with = FALSE]), patRoonData::suspectsPos)
    
    expect_length(mslibraryExp, length(mslibraryJSON))
    expect_equal(records(mslibraryExp), records(mslibraryJSON))
})

mslibMSPSqlFile <- withr::local_tempfile(fileext = ".sqlite")
mslibJSONSqlFile <- withr::local_tempfile(fileext = ".sqlite")
convertMSLibrary(getMSLibMSPPath(), "msp", dbFile = mslibMSPSqlFile)
convertMSLibrary(getMSLibJSONPath(), "json", dbFile = mslibJSONSqlFile)
mslibraryMSPSql <- loadMSLibrarySQLite(mslibMSPSqlFile)
mslibraryJSONSql <- loadMSLibrarySQLite(mslibJSONSqlFile)
test_that("SQLite backend", {
    expect_s4_class(mslibraryMSPSql, "MSLibrarySQLite")
    expect_s4_class(mslibraryJSONSql, "MSLibrarySQLite")
    expect_true(isVirtualClass("MSLibrary"))

    # parity with the in-memory backend
    expect_equal(records(mslibraryMSPSql), records(mslibraryMSP))
    expect_equal(spectra(mslibraryMSPSql), spectra(mslibraryMSP))
    expect_equal(records(mslibraryJSONSql), records(mslibraryJSON))
    expect_equal(spectra(mslibraryJSONSql), spectra(mslibraryJSON))
    
    expect_equal(mslibraryMSPSql[[1]], mslibraryMSP[[1]])
    expect_equal(mslibraryMSPSql[[names(mslibraryMSPSql)[1]]], mslibraryMSP[[1]])
    expect_equal(callDollar(mslibraryMSPSql, names(mslibraryMSPSql)[2]), mslibraryMSPSql[[2]])
    expect_equal(nrow(as.data.table(mslibraryMSPSql)), peakCount(mslibraryMSPSql))
    
    # empty library
    expect_length(loadMSLibrarySQLite(convertMSLibrary(emptyFile, "msp",
                                                       dbFile = withr::local_tempfile(fileext = ".sqlite"))), 0)
    expect_length(loadMSLibrarySQLite(convertMSLibrary(emptyFile, "json",
                                                       dbFile = withr::local_tempfile(fileext = ".sqlite"))), 0)
    
    # delete records
    expect_equal(records(delete(mslibraryMSPSql, i = 1:5)), records(mslibraryMSP)[-(1:5)])
    expect_equal(spectra(delete(mslibraryMSPSql, i = 1:5)), spectra(delete(mslibraryMSP, i = 1:5)))
    expect_length(delete(mslibraryMSPSql, i = names(mslibraryMSPSql)), 0)
    
    # delete peaks (treatment queue)
    expect_equal(delete(mslibraryMSPSql, j = 1)[[1]]$mz[1], mslibraryMSP[[1]]$mz[2])
    expect_equal(peakCount(delete(mslibraryMSPSql, j = 1:2)), peakCount(mslibraryMSP) - (length(mslibraryMSP) * 2))
    sqlPeakDel <- delete(mslibraryMSPSql, i = function(...) 1, j = 1)
    expect_equal(names(sqlPeakDel)[1], names(mslibraryMSPSql)[1])
    expect_equal(sqlPeakDel[[1]]$mz[1], mslibraryMSPSql[[1]]$mz[2])
    # peak-level deletes are queued and applied lazily in spectra(); they do not change the
    # records table, so length() stays the same but all spectra become empty.
    allEmpty <- delete(mslibraryMSPSql, j = function(...) TRUE)
    expect_length(spectra(allEmpty), 0)
    expect_length(allEmpty, length(mslibraryMSPSql))
    
    # filter parity
    expect_equal(spectra(filter(mslibraryMSPSql, mzRangeSpec = c(100, 200))),
                 spectra(filter(mslibraryMSP, mzRangeSpec = c(100, 200))))
    expect_equal(records(filter(mslibraryMSPSql, massRange = c(100, 200))),
                 records(filter(mslibraryMSP, massRange = c(100, 200))))
    
    # operations must not alter the underlying SQLite file
    dbHash <- tools::md5sum(mslibraryMSPSql@dbFile)
    invisible(delete(mslibraryMSPSql, i = 1:5))
    invisible(delete(mslibraryMSPSql, j = 1:2))
    invisible(filter(mslibraryMSPSql, mzRangeSpec = c(100, 200)))
    expect_identical(dbHash, tools::md5sum(mslibraryMSPSql@dbFile))
    
    # conversion parity
    expect_equal(convertToSuspects(mslibraryMSPSql, collapse = FALSE, adduct = "[M+H]+"),
                 convertToSuspects(mslibraryMSP, collapse = FALSE, adduct = "[M+H]+"))
    
    # export parity
    expSql <- withr::local_tempfile(fileext = ".msp")
    export(mslibraryJSONSql, "msp", expSql)
    expect_equal(readLines(expSql), readLines(expPath))
    
    # merge returns a SQLite object with parity to the in-memory merge
    merged <- merge(mslibraryMSPSql, mslibraryJSONSql, dbFile = withr::local_tempfile(fileext = ".sqlite"))
    expect_s4_class(merged, "MSLibrarySQLite")
    expect_equal(records(merged), records(merge(mslibraryMSP, mslibraryJSON)))
    expect_equal(spectra(merged), spectra(merge(mslibraryMSP, mslibraryJSON)))
})

test_that("selective spectra loading", {
    for (msl in list(mslibraryMSP, mslibraryMSPSql))
    {
        allSpecs <- spectra(msl)
        # NULL loads everything (unchanged behaviour)
        expect_equal(spectra(msl, which = NULL), allSpecs)
        # by position
        expect_equal(spectra(msl, which = 1:3), allSpecs[1:3])
        # by name
        expect_equal(spectra(msl, which = names(msl)[2:4]), allSpecs[names(msl)[2:4]])
        # single record matches [[ and $
        expect_equal(spectra(msl, which = names(msl)[1])[[1]], msl[[1]])
        expect_equal(spectra(msl, which = 2)[[1]], msl[[2]])
        # order is preserved and missing ids are dropped
        expect_equal(names(spectra(msl, which = names(msl)[c(3, 1)])), names(msl)[c(3, 1)])
        expect_length(spectra(msl, which = "doesnotexist"), 0)
    }
})
