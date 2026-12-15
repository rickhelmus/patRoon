# SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

#' @include mslibrary.R
NULL

# Create the `records` table (initially just DB_ID + the serialized spectrum BLOB) and the small `meta` table storing
# the source algorithm, in a freshly created, empty connection. The curated metadata columns are added afterwards via
# mslibAddRecordsMetadata() once the records have been curated, so that the spectra can be streamed into the table
# during reading without ever holding all spectra in memory at once.
mslibCreateRecordsSchema <- function(db, algorithm)
{
    DBI::dbExecute(db, "CREATE TABLE records (DB_ID TEXT PRIMARY KEY, spectrum BLOB NOT NULL)")
    DBI::dbExecute(db, "CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT)")
    DBI::dbExecute(db, "INSERT INTO meta (key, value) VALUES ('algorithm', ?)", params = list(algorithm))
    invisible(NULL)
}

# Stream a single chunk (as returned by the C++ readers) of spectra into the `records` table (DB_ID + serialized
# spectrum BLOB). Records with empty spectra are skipped. Returns the character vector of DB_IDs that were written
# (i.e. have non-empty spectra). `db` must already have the records schema created.
mslibWriteSpectraChunk <- function(db, chunk)
{
    if (nrow(chunk$records) == 0)
        return(character())

    specs <- spectraListFromRaw(chunk$spectraMZs, chunk$spectraInts, chunk$annotations)
    validIds <- names(specs)
    if (length(validIds) == 0)
        return(character())

    rows <- data.frame(DB_ID = validIds,
                       spectrum = lapply(specs[validIds], serialize, connection = NULL))
    DBI::dbWriteTable(db, "records", rows, append = TRUE)
    return(validIds)
}

# Add the curated metadata columns to the existing `records` table (which currently only holds DB_ID + spectrum) and fill
# them per record. Columns are added with a type matching the R data and updated in a single transaction for speed.
# `records` must contain a DB_ID column matching the DB_IDs already present in the table.
mslibAddRecordsMetadata <- function(db, records)
{
    cols <- setdiff(names(records), c("DB_ID", "spectrum"))
    if (length(cols) == 0 || nrow(records) == 0)
        return(invisible(NULL))

    colType <- \(x) if (is.integer(x)) "INTEGER" else if (is.numeric(x)) "REAL" else "TEXT"
    quoted <- sapply(cols, \(col) as.character(DBI::dbQuoteIdentifier(db, col)))
    ids <- records$DB_ID

    DBI::dbExecute(db, "BEGIN")
    tryCatch({
        for (i in seq_along(cols))
            DBI::dbExecute(db, sprintf("ALTER TABLE records ADD COLUMN %s %s", quoted[i], colType(records[[cols[i]]])))
        for (i in seq_along(cols))
            DBI::dbExecute(db, sprintf("UPDATE records SET %s = ? WHERE DB_ID = ?", quoted[i]),
                           params = list(records[[cols[i]]], ids))
        DBI::dbExecute(db, "COMMIT")
    }, error = function(e)
    {
        DBI::dbExecute(db, "ROLLBACK")
        stop(e, call. = FALSE)
    })
    # store the curated column order (excluding the spectrum BLOB) so it can be restored on load
    DBI::dbExecute(db, "INSERT OR REPLACE INTO meta (key, value) VALUES ('columns', ?)",
                   params = list(paste(setdiff(names(records), "spectrum"), collapse = ",")))
    invisible(NULL)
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
    res <- pruneList(lapply(groups, function(inds)
    {
        sub <- ids[inds]
        placeholders <- paste0(rep("?", length(sub)), collapse = ",")
        df <- DBI::dbGetQuery(db, sprintf("SELECT DB_ID, spectrum FROM records WHERE DB_ID IN (%s)", placeholders),
                              params = as.list(sub))
        if (nrow(df) == 0)
            return(NULL)
        specs <- lapply(seq_len(nrow(df)), \(i) unserialize(df$spectrum[[i]]))
        names(specs) <- df$DB_ID
        return(specs)
    }))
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
    df <- DBI::dbGetQuery(db, "SELECT * FROM records")
    df$spectrum <- NULL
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

# Shared conversion body: streams the library in chunks via the C++ reader, writing each chunk's spectra directly
# into the `records` table (so only one chunk of spectra is ever in memory). Only the records metadata is kept in
# memory and curated (SPLASH is computed by reading spectra back from the `records` table on demand). Finally the
# curated metadata columns are added to the `records` table. Returns the normalized path to the SQLite file.
convertMSLibraryCommon <- function(readFun, dbFile, prefCalcChemProps, neutralChemProps, potAdducts, potAdductsLib,
                                   absMzDev, calcSPLASH, algorithm, ...)
{
    if (file.exists(dbFile))
        file.remove(dbFile)
    db <- withr::local_db_connection(DBI::dbConnect(RSQLite::SQLite(), dbFile))
    mslibCreateRecordsSchema(db, algorithm)

    recChunks <- list()
    validIds <- character()
    numRead <- 0L
    callback <- function(chunk)
    {
        # ensure DB_IDs are unique before writing (DB has a PRIMARY KEY on DB_ID)
        chunk$records <- as.data.table(chunk$records)
        if (anyDuplicated(chunk$records$DB_ID) || any(chunk$records$DB_ID %chin% validIds))
            chunk$records <- makeDBIDsUnique(chunk$records)
        recChunks[[length(recChunks) + 1L]] <<- chunk$records
        validIds <<- c(validIds, mslibWriteSpectraChunk(db, chunk))
        numRead <<- numRead + nrow(chunk$records)
        printf("Read %d records\n", numRead)
    }

    do.call(readFun, c(list(callback = callback), list(...)))

    records <- if (length(recChunks) == 0) data.table(DB_ID = character()) else rbindlist(recChunks, fill = TRUE)
    obj <- MSLibrarySQLite(records = records, dbFile = normalizePath(dbFile), specQueue = list(),
                           algorithm = algorithm)
    # curate the records; SPLASH values are read back from the `records` table via spectra()
    obj <- curateMSLibRecords(obj, validIds, prefCalcChemProps, neutralChemProps, potAdducts,
                              potAdductsLib, absMzDev, calcSPLASH)

    mslibAddRecordsMetadata(db, obj@records)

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
#' @slot dbFile The path to the SQLite file holding the records metadata and spectra data.
#' @slot specQueue A \code{list} of queued spectrum treatments (functions) that are applied on the fly when spectra are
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
    if (is.function(i) && is.function(j))
        stop("i and j cannot both be functions")

    if (length(i) == 0 || (!is.null(j) && length(j) == 0))
        return(obj) # nothing to remove...
    
    if (is.null(j))
    {
        # record-level removal: only the in-memory records table changes; spectra() already
        # restricts to the records that are still present.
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
    }
    else
    {
        # peak-level removal: queue a treatment applied lazily in spectra(). The treatment
        # only affects the records targeted by i (all records if i is a function/NULL).
        targetIds <- if (is.function(i)) NULL else i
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
setMethod("merge", c("MSLibrarySQLite", "MSLibrarySQLite"), function(x, y, dbFile, overwrite = FALSE, ...)
{
    checkmate::assertFlag(overwrite)
    
    if (!overwrite && file.exists(dbFile))
        stop("SQLite file already exists; set overwrite=TRUE to replace it", call. = FALSE)
    
    checkmate::assertPathForOutput(dbFile, overwrite = TRUE)
    
    if (length(x) == 0)
        return(y)
    else if (length(y) == 0)
        return(x)
    
    y <- mslibMergeSubsetY(x, y)
    
    # build a new combined SQLite file holding the (treated) records and spectra of both libraries
    if (file.exists(dbFile))
        file.remove(dbFile)
    db <- withr::local_db_connection(DBI::dbConnect(RSQLite::SQLite(), dbFile))
    mslibCreateRecordsSchema(db, "merged")
    
    recordsAll <- rbind(records(x), records(y), fill = TRUE)
    recordsAll <- makeDBIDsUnique(recordsAll)
    
    # stream each source's (treated) spectra into the records table, one source at a time to limit memory usage
    haveIds <- character()
    writeSide <- function(lib)
    {
        specs <- spectra(lib)
        if (length(specs) == 0)
            return(invisible(NULL))
        rows <- data.table(DB_ID = names(specs),
                           spectrum = lapply(specs, serialize, connection = NULL))
        DBI::dbWriteTable(db, "records", as.data.frame(rows), append = TRUE)
        haveIds <<- c(haveIds, names(specs))
    }
    writeSide(x)
    writeSide(y)
    
    # keep only records that actually have a spectrum, then add the curated metadata columns
    recordsAll <- recordsAll[DB_ID %chin% haveIds]
    mslibAddRecordsMetadata(db, recordsAll[])
    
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
                               absMzDev, calcSPLASH, "msp", normalizePath(file), parseComments, chunkSize)
    else
        convertMSLibraryCommon(readMoNAJSON, dbFile, prefCalcChemProps, neutralChemProps, potAdducts, potAdductsLib,
                               absMzDev, calcSPLASH, "json", normalizePath(file), chunkSize)
    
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
