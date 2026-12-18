# SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

#' @include mslibrary.R
NULL

# Create the `records` table with all metadata columns and the small `meta` table storing
# the source algorithm, in a freshly created, empty connection.
mslibCreateRecordsSchema <- function(db, algorithm)
{
    DBI::dbExecute(db, "CREATE TABLE records (DB_ID TEXT PRIMARY KEY, spectrum BLOB NOT NULL)")
    DBI::dbExecute(db, "CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT)")
    DBI::dbExecute(db, "INSERT INTO meta (key, value) VALUES ('algorithm', ?)", params = list(algorithm))
    invisible(NULL)
}

# Write a chunk of curated records + spectra to the DB in one call.
# Returns the character vector of DB_IDs that were written (i.e. have non-empty spectra).
mslibWriteChunkToDB <- function(db, chunk)
{
    if (nrow(chunk$records) == 0)
        return(character())
    
    validIds <- names(chunk$spectra)
    if (length(validIds) > 0)
    {
        validRecords <- chunk$records[DB_ID %chin% validIds]
        validRecords <- validRecords[match(validIds, DB_ID)]
        
        metaCols <- setdiff(names(validRecords), c("DB_ID", "spectrum"))
        colType <- \(x) if (is.integer(x)) "INTEGER" else if (is.numeric(x)) "REAL" else "TEXT"
        existingCols <- DBI::dbListFields(db, "records")
        quoted <- sapply(metaCols, \(col) as.character(DBI::dbQuoteIdentifier(db, col)))
        
        DBI::dbExecute(db, "BEGIN")
        tryCatch({
            for (i in seq_along(metaCols))
            {
                if (!metaCols[i] %chin% existingCols)
                    DBI::dbExecute(db, sprintf("ALTER TABLE records ADD COLUMN %s %s",
                                               quoted[i], colType(validRecords[[metaCols[i]]])))
            }
            
            rows <- as.data.frame(validRecords[, c("DB_ID", metaCols), with = FALSE])
            rows$spectrum <- lapply(chunk$spectra[validIds], serialize, connection = NULL)
            DBI::dbWriteTable(db, "records", rows, append = TRUE)
            DBI::dbExecute(db, "COMMIT")
        }, error = function(e)
        {
            DBI::dbExecute(db, "ROLLBACK")
            stop(e, call. = FALSE)
        })
    }
    
    # Store the curated column order
    DBI::dbExecute(db, "INSERT OR REPLACE INTO meta (key, value) VALUES ('columns', ?)",
                   params = list(paste(setdiff(names(chunk$records), "spectrum"), collapse = ",")))
    
    return(validIds)
}

# Read spectra for the given DB_IDs from the SQLite file, returning a named list of data.tables (in the order of `ids`;
# missing ids are omitted).
mslibReadSpectraFromDB <- function(dbFile, ids)
{
    if (length(ids) == 0)
        return(list())
    db <- withr::local_db_connection(DBI::dbConnect(RSQLite::SQLite(), dbFile))
    
    # fetch in chunks to avoid overly long IN clauses
    groups <- split(seq_along(ids), ceiling(seq_along(ids) / 500))
    res <- list()
    for (inds in groups)
    {
        sub <- ids[inds]
        placeholders <- paste0(rep("?", length(sub)), collapse = ",")
        df <- DBI::dbGetQuery(db, sprintf("SELECT DB_ID, spectrum FROM records WHERE DB_ID IN (%s)", placeholders),
                              params = as.list(sub))
        if (nrow(df) == 0)
            next
        specs <- lapply(seq_len(nrow(df)), \(i) unserialize(df$spectrum[[i]]))
        names(specs) <- df$DB_ID
        res <- c(res, specs)
    }
    if (length(res) == 0)
        return(list())
    return(res[intersect(ids, names(res))])
}

# Read the records metadata table (all columns except the spectrum `spectrum` BLOB) from a finalized SQLite file,
# restoring the original curated column order (stored in the `meta` table) if available.
mslibReadRecordsFromDB <- function(dbFile)
{
    db <- withr::local_db_connection(DBI::dbConnect(RSQLite::SQLite(), dbFile))
    if (!"records" %in% DBI::dbListTables(db))
        stop("SQLite file is not a converted patRoon MS library (missing 'records' table)", call. = FALSE)
    cols <- setdiff(DBI::dbListFields(db, "records"), "spectrum")
    quotedCols <- as.character(DBI::dbQuoteIdentifier(db, cols))
    df <- DBI::dbGetQuery(db, sprintf("SELECT %s FROM records", paste(quotedCols, collapse = ", ")))
    dt <- as.data.table(df)
    if ("meta" %in% DBI::dbListTables(db))
    {
        colVal <- DBI::dbGetQuery(db, "SELECT value FROM meta WHERE key = 'columns'")$value
        if (length(colVal) > 0)
        {
            order <- intersect(strsplit(colVal, ",")[[1]], names(dt))
            order <- c(order, setdiff(names(dt), order))
            setcolorder(dt, order)
        }
    }
    return(dt)
}

mslibReadAlgorithmFromDB <- function(dbFile)
{
    db <- withr::local_db_connection(DBI::dbConnect(RSQLite::SQLite(), dbFile))
    if (!"meta" %in% DBI::dbListTables(db))
        stop("SQLite file is not a converted patRoon MS library (missing 'meta' table)", call. = FALSE)
    val <- DBI::dbGetQuery(db, "SELECT value FROM meta WHERE key = 'algorithm'")$value
    return(if (length(val) == 0) NULL else val)
}

# Apply the queued spectrum treatments to a named list of spectra. Each queue entry is a function(id, sp) -> filtered sp
# (or NULL/0-row to drop).
mslibApplySpecQueue <- function(spectra, queue)
{
    if (length(queue) == 0 || length(spectra) == 0)
        return(spectra)
    for (op in queue)
    {
        spectra <- Map(names(spectra), spectra, f = function(id, sp)
        {
            res <- op(id, sp)
            if (is.null(res) || nrow(res) == 0)
                return(NULL)
            return(res)
        })
        spectra <- pruneList(spectra, checkZeroRows = TRUE)
        if (length(spectra) == 0)
            break
    }
    return(spectra)
}

# Shared conversion body: streams the library in chunks via the C++ reader, curating each chunk and writing curated
# metadata + spectra directly into the `records` table. Returns the normalized path to the SQLite file.
convertMSLibraryCommon <- function(readFun, dbFile, prefCalcChemProps, neutralChemProps, potAdducts, potAdductsLib,
                                   absMzDev, calcSPLASH, algorithm, ...)
{
    if (file.exists(dbFile))
        file.remove(dbFile)
    db <- withr::local_db_connection(DBI::dbConnect(RSQLite::SQLite(), dbFile))
    mslibCreateRecordsSchema(db, algorithm)
    
    validIds <- character()
    numRead <- 0L
    callback <- function(chunk)
    {
        chunk <- mslibPrepareChunk(chunk, prefCalcChemProps, neutralChemProps, potAdducts, potAdductsLib,
                                   absMzDev)
        
        # Write curated metadata + spectra to DB
        validIds <<- c(validIds, mslibWriteChunkToDB(db, chunk))
        numRead <<- numRead + nrow(chunk$records)
        printf("Read %d records\n", numRead)
    }
    
    do.call(readFun, c(list(...), list(callback = callback)))
    
    return(invisible(normalizePath(dbFile)))
}

#' Class to store MS library data with spectra on disk (SQLite)
#'
#' \code{\link{MSLibrary}} subclass that keeps the records metadata in memory but stores the spectra on disk in
#' a SQLite file. Spectra are read on demand via the \code{spectra} method. Modifications to spectra are recorded in a
#' treatment queue and applied lazily when the spectra are read; the underlying SQLite file is never modified.
#'
#' Such an object is obtained by first converting an MSP/JSON library to a SQLite file with
#' \code{\link{convertMSLibrary}} and then loading it with \code{\link{loadMSLibrarySQLite}}.
#'
#' @param x,obj,object \code{MSLibrarySQLite} object to be accessed.
#'
#' @seealso \code{\link{MSLibrary}}, \code{\link{MSLibraryMem}}, \code{\link{convertMSLibrary}},
#'   \code{\link{loadMSLibrarySQLite}}
#'
#' @param dbFile The path to the SQLite file holding the records metadata and spectra data.
#' @param specQueue A \code{list} of queued spectrum treatments (functions) that are applied on the fly when spectra are
#'   read.
#'
#' @templateVar class MSLibrarySQLite
#' @template class-hierarchy
#'
#' @export
MSLibrarySQLite <- setClass("MSLibrarySQLite", slots = c(dbFile = "character", specQueue = "list"),
                            contains = "MSLibrary")

setMethod("initialize", "MSLibrarySQLite", function(.Object, ...)
{
    .Object <- callNextMethod(.Object, ...)
    if (is.null(.Object@specQueue))
        .Object@specQueue <- list()
    return(.Object)
})

setMethod("spectra", "MSLibrarySQLite", function(obj, which = NULL)
{
    ids <- if (is.null(which))
        obj@records$DB_ID
    else if (is.numeric(which))
        obj@records$DB_ID[which]
    else
        which
    specs <- mslibReadSpectraFromDB(obj@dbFile, ids)
    specs <- mslibApplySpecQueue(specs, obj@specQueue)
    # keep only records that still have (non-empty) spectra after the queue was applied
    return(specs)
})

setMethod("delete", "MSLibrarySQLite", function(obj, i = NULL, j = NULL, ...)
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
        # record-level removal: only the in-memory records table changes; spectra() already
        # restricts to the records that are still present.
        obj@records <- obj@records[!DB_ID %chin% targetIds]
    }
    else
    {
        # peak-level removal: queue a treatment applied lazily in spectra(). The treatment
        # only affects the records targeted by i (all records if i is a function/NULL).
        obj@specQueue <- c(obj@specQueue, list(function(id, sp)
        {
            if (!is.null(targetIds) && !id %chin% targetIds)
                return(sp)
            if (is.function(j))
            {
                rm <- j(id, sp, ...)
                if (is.logical(rm))
                    return(sp[!rm])
                return(sp[setdiff(seq_len(nrow(sp)), rm)])
            }
            inds <- j[j <= nrow(sp)]
            return(if (length(inds) > 0) sp[-inds] else sp)
        }))
    }
    
    return(obj)
})

#' @describeIn MSLibrary Merges two \code{MSLibrarySQLite} objects. The merged records and spectra are written to the
#'   SQLite file given by \code{dbFile}. See the \code{\link{MSLibrary}} \code{merge} method for details.
setMethod("merge", c("MSLibrarySQLite", "MSLibrarySQLite"), function(x, y, dbFile, overwrite = FALSE, chunkSize = 25000L, ...)
{
    checkmate::assertFlag(overwrite)
    
    if (!overwrite && file.exists(dbFile))
        stop("SQLite file already exists; set overwrite=TRUE to replace it", call. = FALSE)
    
    checkmate::assertPathForOutput(dbFile, overwrite = TRUE)
    checkmate::assertCount(chunkSize, positive = TRUE)
    
    if (length(x) == 0)
        return(y)
    else if (length(y) == 0)
        return(x)
    
    # Prepare combined records
    recordsAll <- mslibMergePrepareRecords(x, y)
    
    # build a new combined SQLite file holding the (treated) records and spectra of both libraries
    if (file.exists(dbFile))
        file.remove(dbFile)
    db <- withr::local_db_connection(DBI::dbConnect(RSQLite::SQLite(), dbFile))
    mslibCreateRecordsSchema(db, "merged")
    
    # Write records and spectra in chunks
    totalRecords <- nrow(recordsAll)
    numChunks <- ceiling(totalRecords / chunkSize)
    
    for (i in seq_len(numChunks))
    {
        startIdx <- (i - 1) * chunkSize + 1
        endIdx <- min(i * chunkSize, totalRecords)
        chunkRecords <- recordsAll[startIdx:endIdx]
        
        # Get spectra for this chunk
        chunkSpectra <- c(spectra(x, which = chunkRecords$DB_ID), spectra(y, which = chunkRecords$DB_ID))
        names(chunkSpectra) <- chunkRecords$DB_ID
        
        # Write chunk to database
        mslibWriteChunkToDB(db, list(records = chunkRecords, spectra = chunkSpectra))
        
        printf("Merged %d/%d records\n", endIdx, totalRecords)
    }
    
    return(MSLibrarySQLite(records = recordsAll[], dbFile = normalizePath(dbFile), specQueue = list(),
                           algorithm = "merged"))
})

#' Convert MS library data to a SQLite-backed library file
#'
#' Loads, parses, verifies and curates MS library data from an MSP or MoNA JSON file and stores it in a SQLite file,
#' which can subsequently be opened with \code{\link{loadMSLibrarySQLite}}. This separates the (slow) conversion step
#' from the (fast) loading step: a library only needs to be converted once, after which it can be loaded quickly
#' without re-parsing or re-curating the source file.
#'
#' @details This function uses the same \code{C++} loaders as \code{\link{loadMSLibrary}} (selected via the
#'   \code{algorithm} argument) to parse and curate the library, but writes the result to a SQLite file instead of
#'   returning it in memory.
#'
#' @param file A \code{character} string that specifies the file path to the library.
#' @param algorithm A \code{character} string describing the format of the input library: \code{"msp"} or
#'   \code{"json"}.
#' @param dbFile The path to the SQLite file to write the converted library to.
#' @param overwrite If \code{TRUE}, the SQLite file will be overwritten if it already exists.
#' @param parseComments If \code{TRUE} then comments in MSP files are parsed to obtain additional fields (ignored for
#'   JSON). See \code{\link{loadMSLibraryMSP}}.
#' @param \dots Any additional parameters passed to the underlying loader (see \code{\link{loadMSLibraryMSP}} and
#'   \code{\link{loadMSLibraryMoNAJSON}}).
#'
#' @templateVar whatCP MS library
#' @template chemPropCalc
#'
#' @return The normalized path to the created SQLite file (invisibly). Use \code{\link{loadMSLibrarySQLite}} to obtain
#'   a \code{\link{MSLibrarySQLite}} object from it.
#'
#' @seealso \code{\link{loadMSLibrarySQLite}}, \code{\link{MSLibrarySQLite}}
#'
#' @export
convertMSLibrary <- function(file, algorithm, dbFile, overwrite = FALSE, parseComments = TRUE,
                             prefCalcChemProps = TRUE, neutralChemProps = FALSE, potAdducts = TRUE,
                             potAdductsLib = TRUE, absMzDev = defaultLim("mz", "narrow"), calcSPLASH = TRUE,
                             chunkSize = 25000L)
{
    checkmate::assertFlag(overwrite)
    if (!overwrite && file.exists(dbFile))
        stop("SQLite file already exists; set overwrite=TRUE to replace it", call. = FALSE)
    
    ac <- checkmate::makeAssertCollection()
    checkmate::assertChoice(algorithm, c("msp", "json"), add = ac)
    if (algorithm == "msp")
    {
        assertLoadMSLibraryArgs(file, prefCalcChemProps, neutralChemProps, potAdducts, potAdductsLib, absMzDev,
                                calcSPLASH, chunkSize, parseComments = parseComments, dbFile = dbFile, add = ac)
    }
    else
    {
        assertLoadMSLibraryArgs(file, prefCalcChemProps, neutralChemProps, potAdducts, potAdductsLib, absMzDev,
                                calcSPLASH, chunkSize, dbFile = dbFile, add = ac)
    }
    checkmate::reportAssertions(ac)
    
    if (algorithm == "msp")
        convertMSLibraryCommon(readMSP, dbFile, prefCalcChemProps, neutralChemProps, potAdducts, potAdductsLib,
                               absMzDev, calcSPLASH, "msp", normalizePath(file), parseComments, chunkSize, calcSPLASH)
    else
        convertMSLibraryCommon(readMoNAJSON, dbFile, prefCalcChemProps, neutralChemProps, potAdducts, potAdductsLib,
                               absMzDev, calcSPLASH, "json", normalizePath(file), chunkSize, calcSPLASH)
}

#' Load a previously converted SQLite-backed MS library
#'
#' Constructs a \code{\link{MSLibrarySQLite}} object from a SQLite file previously created by
#' \code{\link{convertMSLibrary}}. The records metadata is read into memory while the spectra remain on disk and are
#' read on demand. This is much faster than \code{\link{convertMSLibrary}} because the source file does not need to be
#' re-parsed or re-curated.
#'
#' @param dbFile The path to a SQLite file created by \code{\link{convertMSLibrary}}.
#'
#' @return A \code{\link{MSLibrarySQLite}} object.
#'
#' @seealso \code{\link{convertMSLibrary}}, \code{\link{MSLibrarySQLite}}
#'
#' @export
loadMSLibrarySQLite <- function(dbFile)
{
    checkmate::assertFileExists(dbFile, "r")
    records <- mslibReadRecordsFromDB(dbFile)
    algorithm <- mslibReadAlgorithmFromDB(dbFile)
    return(MSLibrarySQLite(records = records, dbFile = normalizePath(dbFile), specQueue = list(),
                           algorithm = algorithm))
}
