# SPDX-FileCopyrightText: 2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

# Classes whose initialize() forces a fixed algorithm must not receive algorithm again (it would be a duplicated
# argument)
serConstrFixedAlgo <- function(gen)
{
    force(gen)
    function(fields)
    {
        fields$algorithm <- NULL
        do.call(gen, fields)
    }
}

# Same as serConstrFixedAlgo, but restores the serialized algorithm afterwards: some classes (eg
# featureGroupsSetScreeningUnset) force a base algorithm in initialize() while their actual algorithm carries a
# derived suffix (eg "..._unset")
serConstrFixedAlgoRestore <- function(gen)
{
    force(gen)
    function(fields)
    {
        algo <- fields$algorithm
        fields$algorithm <- NULL
        obj <- do.call(gen, fields)
        if (!is.null(algo))
            obj@algorithm <- algo
        obj
    }
}

serConstr <- function(gen)
{
    force(gen)
    function(fields) do.call(gen, fields)
}

# The registry is intentionally closed: each registered class must declare a
# schema and mapping beside its class, and have a reconstruction codec here.
.serializationRegistry <- list(
    features = list(
        schema = .featuresJSONSchema,
        mapping = .featuresJSONMapping,
        construct = NULL
    ),
    featuresOpenMS = list(
        schema = .featuresOpenMSSchema,
        mapping = .featuresOpenMSMapping,
        construct = serConstrFixedAlgo(featuresOpenMS)
    ),
    featuresXCMS3 = list(
        schema = .featuresXCMS3Schema,
        mapping = .featuresXCMS3Mapping,
        construct = serConstrFixedAlgo(featuresXCMS3)
    ),
    featuresXCMS = list(
        schema = .featuresXCMSSchema,
        mapping = .featuresXCMSMapping,
        construct = serConstrFixedAlgo(featuresXCMS)
    ),
    featuresBruker = list(
        schema = .featuresBrukerSchema,
        mapping = .featuresBrukerMapping,
        construct = serConstrFixedAlgo(featuresBruker)
    ),
    featuresBrukerTASQ = list(
        schema = .featuresBrukerTASQSchema,
        mapping = .featuresBrukerTASQMapping,
        construct = serConstrFixedAlgo(featuresBrukerTASQ)
    ),
    featuresEnviPick = list(
        schema = .featuresEnviPickSchema,
        mapping = .featuresEnviPickMapping,
        construct = serConstrFixedAlgo(featuresEnviPick)
    ),
    featuresKPIC2 = list(
        schema = .featuresKPIC2Schema,
        mapping = .featuresKPIC2Mapping,
        construct = serConstrFixedAlgo(featuresKPIC2)
    ),
    featuresPiek = list(
        schema = .featuresPiekSchema,
        mapping = .featuresPiekMapping,
        construct = serConstrFixedAlgo(featuresPiek)
    ),
    featuresSAFD = list(
        schema = .featuresSAFDSchema,
        mapping = .featuresSAFDMapping,
        construct = serConstrFixedAlgo(featuresSAFD)
    ),
    featuresSIRIUS = list(
        schema = .featuresSIRIUSSchema,
        mapping = .featuresSIRIUSMapping,
        construct = serConstrFixedAlgo(featuresSIRIUS)
    ),
    featuresTable = list(
        schema = .featuresTableSchema,
        mapping = .featuresTableMapping,
        construct = serConstrFixedAlgo(featuresTable)
    ),
    featuresFromFeatGroups = list(
        schema = .featuresFromFeatGroupsSchema,
        mapping = .featuresFromFeatGroupsMapping,
        construct = serConstrFixedAlgo(featuresFromFeatGroups)
    ),
    featuresConsensus = list(
        schema = .featuresConsensusSchema,
        mapping = .featuresConsensusMapping,
        construct = serConstr(featuresConsensus)
    ),
    featuresSet = list(
        schema = .featuresSetSchema,
        mapping = .featuresSetMapping,
        construct = serConstr(featuresSet)
    ),
    featuresUnset = list(
        schema = .featuresUnsetSchema,
        mapping = .featuresUnsetMapping,
        construct = serConstr(featuresUnset)
    ),
    featureGroups = list(
        schema = .featureGroupsJSONSchema,
        mapping = .featureGroupsJSONMapping,
        construct = NULL
    ),
    featureGroupsBruker = list(
        schema = .featureGroupsBrukerSchema,
        mapping = .featureGroupsBrukerMapping,
        construct = serConstrFixedAlgo(featureGroupsBruker)
    ),
    featureGroupsEnviMass = list(
        schema = .featureGroupsEnviMassSchema,
        mapping = .featureGroupsEnviMassMapping,
        construct = serConstrFixedAlgo(featureGroupsEnviMass)
    ),
    featureGroupsGreedy = list(
        schema = .featureGroupsGreedySchema,
        mapping = .featureGroupsGreedyMapping,
        construct = serConstrFixedAlgo(featureGroupsGreedy)
    ),
    featureGroupsKPIC2 = list(
        schema = .featureGroupsKPIC2Schema,
        mapping = .featureGroupsKPIC2Mapping,
        construct = serConstrFixedAlgo(featureGroupsKPIC2)
    ),
    featureGroupsOpenMS = list(
        schema = .featureGroupsOpenMSSchema,
        mapping = .featureGroupsOpenMSMapping,
        construct = serConstrFixedAlgo(featureGroupsOpenMS)
    ),
    featureGroupsSIRIUS = list(
        schema = .featureGroupsSIRIUSSchema,
        mapping = .featureGroupsSIRIUSMapping,
        construct = serConstrFixedAlgo(featureGroupsSIRIUS)
    ),
    featureGroupsTable = list(
        schema = .featureGroupsTableSchema,
        mapping = .featureGroupsTableMapping,
        construct = serConstrFixedAlgo(featureGroupsTable)
    ),
    featureGroupsBrukerTASQ = list(
        schema = .featureGroupsBrukerTASQSchema,
        mapping = .featureGroupsBrukerTASQMapping,
        construct = serConstrFixedAlgo(featureGroupsBrukerTASQ)
    ),
    featureGroupsXCMS = list(
        schema = .featureGroupsXCMSSchema,
        mapping = .featureGroupsXCMSMapping,
        construct = serConstrFixedAlgo(featureGroupsXCMS)
    ),
    featureGroupsXCMS3 = list(
        schema = .featureGroupsXCMS3Schema,
        mapping = .featureGroupsXCMS3Mapping,
        construct = serConstrFixedAlgo(featureGroupsXCMS3)
    ),
    featureGroupsSet = list(
        schema = .featureGroupsSetSchema,
        mapping = .featureGroupsSetMapping,
        construct = serConstr(featureGroupsSet)
    ),
    featureGroupsUnset = list(
        schema = .featureGroupsUnsetSchema,
        mapping = .featureGroupsUnsetMapping,
        construct = serConstr(featureGroupsUnset)
    ),
    featureGroupsConsensus = list(
        schema = .featureGroupsConsensusSchema,
        mapping = .featureGroupsConsensusMapping,
        construct = serConstr(featureGroupsConsensus)
    ),
    featureGroupsScreening = list(
        schema = .featureGroupsScreeningSchema,
        mapping = .featureGroupsScreeningMapping,
        construct = serConstrFixedAlgo(featureGroupsScreening)
    ),
    featureGroupsScreeningSet = list(
        schema = .featureGroupsScreeningSetSchema,
        mapping = .featureGroupsScreeningSetMapping,
        construct = serConstrFixedAlgo(featureGroupsScreeningSet)
    ),
    featureGroupsSetScreeningUnset = list(
        schema = .featureGroupsSetScreeningUnsetSchema,
        mapping = .featureGroupsSetScreeningUnsetMapping,
        construct = serConstrFixedAlgoRestore(featureGroupsSetScreeningUnset)
    )
)

serializationSchema <- function(class)
{
    reg <- .serializationRegistry[[class]]
    if (is.null(reg))
        stop("Unsupported serialized class: ", class, call. = FALSE)
    schema <- reg$schema
    if (!is.null(schema$include))
    {
        parent <- serializationSchema(schema$include)
        schema$fields <- c(parent$fields, schema$fields)
        schema$optional <- unique(c(parent$optional, schema$optional))
        schema$tables <- utils::modifyList(parent$tables, schema$tables)
        schema$description <- paste(parent$description, schema$description)
    }
    schema
}

serializationMapping <- function(class)
{
    reg <- .serializationRegistry[[class]]
    if (is.null(reg))
        stop("Unsupported serialized class: ", class, call. = FALSE)
    mapping <- reg$mapping
    parent <- reg$schema$include
    if (!is.null(parent))
        mapping <- c(serializationMapping(parent), mapping)
    mapping
}

jsonEncodeValue <- function(x, opaqueBlobs = TRUE)
{
    if (is.null(x))
        return(list(`$Rtype` = "null"))
    # nested workflow objects (eg the features slot of featureGroups): encode as a full embedded document so they
    # round-trip through their own registry entry; must precede the isS4 branch as all workflow objects are S4
    if (inherits(x, "workflowStep"))
        return(c(list(`$Rtype` = "workflow"), encodeWorkflowDoc(x, opaqueBlobs = opaqueBlobs)))
    if (checkmate::testDataFrame(x))
    {
        n <- if (length(names(x)))
            nrow(x)
        else
        {
            rn <- attr(x, "row.names")
            if (checkmate::testInteger(rn, len = 2L) && is.na(rn[[1]]) && rn[[2]] < 0L)
                -rn[[2]]
            else
                length(rn)
        }
        return(list(`$Rtype` = "table", columns = lapply(x, jsonEncodeValue, opaqueBlobs = opaqueBlobs),
                    names = names(x), types = lapply(x, typeof), nrow = n))
    }
    if (isS4(x))
    {
        # opaque binary payload (eg xcms objects in ANY slots); can be skipped with opaqueBlobs=FALSE
        if (!opaqueBlobs)
            return(list(`$Rtype` = "null"))
        return(list(`$Rtype` = "s4", class = class(x)[1],
                    data = jsonlite::base64_enc(serialize(x, connection = NULL, ascii = FALSE))))
    }
    if (checkmate::testList(x))
        return(lapply(x, jsonEncodeValue, opaqueBlobs = opaqueBlobs))
    cls <- class(x)
    if (is.factor(x)) x <- as.character(x)
    if (length(x) == 0)
        return(list(`$Rtype` = "vector", type = typeof(x), class = cls, values = list()))
    vals <- lapply(seq_along(x), function(i)
    {
        if (is.na(x[i]))
            list(`$Rtype` = "NA", type = typeof(x))
        else
            unname(x[i])
    })
    list(`$Rtype` = "vector", type = typeof(x), class = cls, values = vals)
}

jsonDecodeValue <- function(x)
{
    if (checkmate::testList(x) && identical(x$`$Rtype`, "workflow"))
    {
        x$`$Rtype` <- NULL
        return(reconstructWorkflowDoc(x))
    }
    if (checkmate::testList(x) && identical(x$`$Rtype`, "null"))
        return(NULL)
    if (checkmate::testList(x) && identical(x$`$Rtype`, "s4"))
        return(unserialize(jsonlite::base64_dec(x$data)))
    if (checkmate::testList(x) && identical(x$`$Rtype`, "NA"))
        return(switch(x$type, logical = NA, integer = NA_integer_, double = NA_real_, character = NA_character_, NA))
    if (checkmate::testList(x) && identical(x$`$Rtype`, "vector"))
    {
        vals <- lapply(x$values, jsonDecodeValue)
        if (!length(vals))
        {
            out <- switch(x$type,
                          logical = logical(),
                          integer = integer(),
                          double = double(),
                          character = character(),
                          list = list(),
                          raw = raw(),
                          expression = expression(),
                          vector(mode = x$type))
        }
        else
        {
            out <- switch(x$type,
                          logical = as.logical(unlist(vals)),
                          integer = as.integer(unlist(vals)),
                          double = as.numeric(unlist(vals)),
                          character = as.character(unlist(vals)),
                          unlist(vals))
        }
        if (identical(x$class, "factor"))
            out <- factor(out)
        return(out)
    }
    if (checkmate::testList(x) && identical(x$`$Rtype`, "table"))
    {
        cols <- lapply(x$columns, jsonDecodeValue)
        names(cols) <- x$names
        for (i in seq_along(cols))
        {
            typ <- x$types[[i]]
            if (!is.null(typ))
            {
                cols[[i]] <- switch(typ,
                                    logical = as.logical(cols[[i]]),
                                    integer = as.integer(cols[[i]]),
                                    double = as.numeric(cols[[i]]),
                                    character = as.character(cols[[i]]),
                                    cols[[i]])
            }
        }
        if (!length(cols)) {
            n <- if (length(x$nrow) == 1L) as.integer(x$nrow) else 0L
            if (n > 0L)
                return(structure(list(), class = "data.frame", row.names = seq_len(n)))
            return(as.data.table(stats::setNames(list(), character())))
        }
        return(as.data.table(cols))
    }
    if (checkmate::testList(x))
        return(lapply(x, jsonDecodeValue))
    
    return(x)
}

validateSerializedValue <- function(value, type, name)
{
    ok <- switch(type,
        `table-list` = checkmate::testList(value, types = "data.frame"),
        table = checkmate::testDataFrame(value),
        character = checkmate::testCharacter(value),
        string = checkmate::testString(value, na.ok = FALSE),
        logical = checkmate::testFlag(value),
        logChar = checkmate::testCharacter(value, len = 1L, any.missing = FALSE) || checkmate::testFlag(value),
        list = checkmate::testList(value),
        workflow = checkmate::testClass(value, "workflowStep"),
        any = TRUE,
        TRUE) # UNDONE: or FALSE?
    if (!ok)
        stop("Invalid value for declared field '", name, "' (expected ", type, ")", call. = FALSE)
}

validateSerializedFields <- function(fields, schema)
{
    unknown <- setdiff(names(fields), names(schema$fields))
    if (length(unknown))
        stop("Unknown serialized field(s): ", paste(unknown, collapse = ", "), call. = FALSE)
    missing <- setdiff(names(schema$fields), c(names(fields), schema$optional))
    if (length(missing))
        stop("Missing required serialized field(s): ", paste(missing, collapse = ", "), call. = FALSE)
    for (nm in names(fields))
        validateSerializedValue(fields[[nm]], schema$fields[[nm]], nm)

    for (nm in names(schema$tables))
    {
        if (is.null(fields[[nm]]))
            next
        if (schema$fields[[nm]] == "table-list")
        {
            for (tab in fields[[nm]])
                validateTableSchema(tab, schema$tables[[nm]], nm, fields)
        }
        else
            validateTableSchema(fields[[nm]], schema$tables[[nm]], nm, fields)
    }
}

# A table rule may declare:
#   columns: named list of list(type = <typeof or vector of typeofs>, optional = <bool>) for fixed columns
#   additional: if TRUE extra columns are allowed, otherwise they cause an error
#   additionalType: optional typeof (or vector) that all extra (additional) columns must have
#   additionalPattern: optional regex that all extra (additional) column names must match
#   validate: optional function(tab, fields, name) for runtime checks that need the whole decoded
#             field set (eg dynamic columns named after feature groups or analyses)
validateTableSchema <- function(tab, rule, name, fields = NULL)
{
    # empty objects legitimately hold zero-column tables: skip required-column presence checks then
    # (type checks below still apply to any present column)
    nonEmpty <- ncol(tab) > 0
    for (nm in names(rule$columns))
    {
        col <- rule$columns[[nm]]
        if (nonEmpty && !nm %in% names(tab) && !isTRUE(col$optional))
            stop("Missing required column '", nm, "' in ", name, call. = FALSE)
        if (nm %in% names(tab) && !typeof(tab[[nm]]) %in% col$type)
            stop("Bad declared type for column '", nm, "' in ", name,
                 " (expected ", paste(col$type, collapse = " or "), ")", call. = FALSE)
    }
    extra <- setdiff(names(tab), names(rule$columns))
    if (length(extra) && !isTRUE(rule$additional))
        stop("Unknown columns in ", name, call. = FALSE)
    if (length(extra) && !is.null(rule$additionalType))
    {
        bad <- extra[sapply(extra, \(nm) !typeof(tab[[nm]]) %in% rule$additionalType)]
        if (length(bad))
            stop("Bad type for additional column(s) ", paste(bad, collapse = ", "), " in ", name,
                 " (expected ", paste(rule$additionalType, collapse = " or "), ")", call. = FALSE)
    }
    if (length(extra) && !is.null(rule$additionalPattern))
    {
        bad <- extra[!grepl(rule$additionalPattern, extra)]
        if (length(bad))
            stop("Additional column(s) ", paste(bad, collapse = ", "), " in ", name,
                 " do not match pattern '", rule$additionalPattern, "'", call. = FALSE)
    }
    if (checkmate::testFunction(rule$validate))
        rule$validate(tab, fields, name)
}

upgradeSerializedObject <- function(document, schema)
{
    if (!checkmate::testInt(document$version, lower = 1L, upper = schema$version))
        stop("Unsupported ", document$class, " JSON version: ", document$version, call. = FALSE)
    while (document$version < schema$version)
    {
        migration <- schema$migrations[[as.character(document$version)]]
        if (!checkmate::testFunction(migration))
            stop("No migration available for ", document$class, " JSON version ", document$version, call. = FALSE)
        document <- migration(document)
    }
    return(document)
}

# Encode a registered workflow object into a document list (class/version/description/fields) with JSON-encoded
# fields. Nested workflow objects (eg featureGroups' features slot) are encoded recursively via jsonEncodeValue.
encodeWorkflowDoc <- function(object, opaqueBlobs = TRUE)
{
    cls <- class(object)[1]
    schema <- serializationSchema(cls)
    mapping <- serializationMapping(cls)
    fields <- lapply(mapping, \(m) jsonEncodeValue(m$get(object), opaqueBlobs = opaqueBlobs))
    validateSerializedFields(lapply(fields, jsonDecodeValue), schema)
    list(class = cls, version = schema$version, description = schema$description, fields = fields)
}

# Reconstruct a registered workflow object from an (already parsed) document list.
reconstructWorkflowDoc <- function(doc)
{
    if (is.null(doc$class))
        stop("Unknown serialized class", call. = FALSE)
    schema <- serializationSchema(doc$class)
    doc <- upgradeSerializedObject(doc, schema)
    fields <- lapply(doc$fields, jsonDecodeValue)
    validateSerializedFields(fields, schema)
    constructor <- .serializationRegistry[[doc$class]]$construct
    if (!checkmate::testFunction(constructor))
        stop("Serialized class cannot be instantiated: ", doc$class, call. = FALSE)
    constructor(fields)
}

#' Serialize supported workflow objects to JSON
#'
#' Uses class schemas and mappings to encode registered workflow objects (currently all concrete
#' \code{features} and \code{featureGroups} classes). Declared core columns are validated while additional
#' algorithm-specific columns are retained. Dynamic columns (\emph{e.g.} feature-group-named columns in
#' \code{groups}/\code{ftindex}, analysis-named columns in \code{concentrations}, or \verb{-<set>}-suffixed
#' merged columns in screening results) are verified at runtime against the other serialized fields. Typed
#' missing values and NULL are encoded with explicit sentinels. Objects can be reconstructed when
#' their registered class declares a constructor. Nested workflow objects (\emph{e.g.} the
#' \code{features} object embedded in a \code{featureGroups} object) are encoded recursively as an embedded
#' document and reconstructed as well.
#' @param object A registered workflow object.
#' @param pretty Format JSON for readability.
#' @param opaqueBlobs If \code{TRUE} (default), S4 objects (\emph{e.g.} vendor objects stored in
#'   \code{ANY} slots such as \code{featuresXCMS3}'s \code{xdata}) are encoded as an opaque base64
#'   blob so they round-trip losslessly. If \code{FALSE}, they are encoded as \code{NULL}.
#' @return A character scalar containing JSON.
#' @export
serializeObj <- function(object, pretty = FALSE, opaqueBlobs = TRUE)
{
    checkmate::assertClass(object, "workflowStep")
    checkmate::assertFlag(opaqueBlobs)
    doc <- encodeWorkflowDoc(object, opaqueBlobs = opaqueBlobs)
    return(jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null", pretty = pretty))
}

#' Deserialize supported workflow objects from JSON
#'
#' Validates document version, schema fields, declared columns and dynamic (feature-group/analysis/set-named)
#' columns before reconstruction. The registered class must declare a reconstruction constructor. Embedded
#' workflow objects (see \code{\link{serializeObj}}) are reconstructed recursively.
#' @param json JSON text or path to a JSON file.
#' @return A reconstructed object of the registered class.
#' @export
deserializeObj <- function(json)
{
    checkmate::assertString(json, na.ok = FALSE, min.chars = 1)
    if (file.exists(json))
        json <- paste(readLines(json, warn = FALSE), collapse = "\n")
    doc <- jsonlite::fromJSON(json, simplifyVector = FALSE)
    reconstructWorkflowDoc(doc)
}
