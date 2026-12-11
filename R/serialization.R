# SPDX-FileCopyrightText: 2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

# Uniform reconstruction codec for every registered concrete workflow class: constructs the object with dummy
# args (enough to satisfy initialize() and validObject(), eg triggering an "empty object" early return for
# classes with complex initialize(), or supplying valid data.table slots / a placeholder algorithm), then
# overwrites ALL slots from the serialized fields. Since the serialized state is already post-processed by
# initialize(), skipping initialize()'s post processing is correct for round-tripping, and the serialized
# algorithm string is restored exactly via the slot override.
serConstrBypassInit <- function(gen, dummyArgs = list())
{
    force(gen)
    force(dummyArgs)
    function(fields)
    {
        obj <- do.call(gen, dummyArgs)
        for (nm in names(fields))
        {
            # NULL cannot be assigned to a classed slot (eg MS2QuantMeta "list"): keep the empty value
            # the dummy construction produced (or skip the assignment entirely)
            if (is.null(fields[[nm]]) && !checkmate::testList(methods::slot(obj, nm)))
                next
            if (is.null(fields[[nm]]) && checkmate::testList(methods::slot(obj, nm)) && length(methods::slot(obj, nm)) == 0)
                fields[[nm]] <- methods::slot(obj, nm) # substitute empty list to satisfy the classed slot
            methods::slot(obj, nm) <- fields[[nm]]
        }
        obj
    }
}

# The registry is intentionally closed: each registered class must declare a
# schema beside its class, and have a reconstruction codec here. Serialized
# fields map 1:1 onto S4 slot names, so no separate mapping is needed.
# All concrete classes use the uniform serConstrBypassInit codec; dummyArgs only need to satisfy initialize()
# (eg an empty-object early return for classes with complex initialize(), or a placeholder algorithm for
# workflowStep-derived classes without a custom initialize()).
# UNDONE: all these dummy things are a bit hacky; consider adjusting current constructors to avoid this need
.serDummyFeaturesArgs <- list(analysisInfo = data.table()) # minimal features init payload (algorithm forced by subclass init or supplied)
.serDummyComponentsArgs <- list(componentInfo = data.table()) # minimal components init payload (algorithm forced by subclass init or supplied)
.serDummyRCArgs <- list(componentInfo = data.table(), RC = structure(list(), class = "hclust")) # + valid empty hclust slot
.serDummyFGroups <- list(features = featuresUnset(algorithm = "ser", analysisInfo = data.table(),
                                                  features = list())) # minimal featureGroups init payload
.serDummyComponentsFeatArgs <- list(fGroups = list(), minSize = 1L, absMzDev = 0, relMinAdductAbundance = 0,
                                    adductConflictsUsePref = FALSE, NMConflicts = character(),
                                    prefAdducts = character())
.serDummyComponentsClustArgs <- list(distm = NULL, method = "complete", gInfo = data.table(), properties = list(),
                                     maxTreeHeight = 0, deepSplit = 0, minModuleSize = 1L, algorithm = "ser")
.serDummyMSPeakListsArgs <- list(algorithm = "ser", doAverage = FALSE) # skip averaging in MSPeakLists init
.serDummyMSPeakListsSetArgs <- c(.serDummyMSPeakListsArgs, list(setObjects = list(), analysisInfo = data.table()))
.serDummyFormulasArgs <- list(algorithm = "ser", specSimParams = NULL, MSPeakLists = NULL) # formulas init references these
.serDummyFormulasSetArgs <- c(.serDummyFormulasArgs, list(setObjects = list(), setThreshold = 0, setThresholdAnn = 0,
                                                          setAvgSpecificScores = FALSE, origFGNames = character(),
                                                          MS2QuantMeta = list()))
.serDummyCompoundsArgs <- list(algorithm = "ser", specSimParams = NULL, MSPeakLists = NULL) # featureAnnotations init references these
.serDummyCompoundsSetArgs <- c(.serDummyCompoundsArgs, list(setObjects = list(), setThreshold = 0, setThresholdAnn = 0,
                                                            setAvgSpecificScores = FALSE, origFGNames = character()))
.serializationRegistry <- list(
    features = list(
        schema = .featuresJSONSchema,
        construct = NULL
    ),
    featuresOpenMS = list(
        schema = .featuresOpenMSSchema,
        construct = serConstrBypassInit(featuresOpenMS, .serDummyFeaturesArgs)
    ),
    featuresXCMS3 = list(
        schema = .featuresXCMS3Schema,
        construct = serConstrBypassInit(featuresXCMS3, .serDummyFeaturesArgs)
    ),
    featuresXCMS = list(
        schema = .featuresXCMSSchema,
        construct = serConstrBypassInit(featuresXCMS, .serDummyFeaturesArgs)
    ),
    featuresBruker = list(
        schema = .featuresBrukerSchema,
        construct = serConstrBypassInit(featuresBruker, .serDummyFeaturesArgs)
    ),
    featuresBrukerTASQ = list(
        schema = .featuresBrukerTASQSchema,
        construct = serConstrBypassInit(featuresBrukerTASQ, .serDummyFeaturesArgs)
    ),
    featuresEnviPick = list(
        schema = .featuresEnviPickSchema,
        construct = serConstrBypassInit(featuresEnviPick, .serDummyFeaturesArgs)
    ),
    featuresKPIC2 = list(
        schema = .featuresKPIC2Schema,
        construct = serConstrBypassInit(featuresKPIC2, .serDummyFeaturesArgs)
    ),
    featuresPiek = list(
        schema = .featuresPiekSchema,
        construct = serConstrBypassInit(featuresPiek, .serDummyFeaturesArgs)
    ),
    featuresSAFD = list(
        schema = .featuresSAFDSchema,
        construct = serConstrBypassInit(featuresSAFD, .serDummyFeaturesArgs)
    ),
    featuresSIRIUS = list(
        schema = .featuresSIRIUSSchema,
        construct = serConstrBypassInit(featuresSIRIUS, .serDummyFeaturesArgs)
    ),
    featuresTable = list(
        schema = .featuresTableSchema,
        construct = serConstrBypassInit(featuresTable, .serDummyFeaturesArgs)
    ),
    featuresFromFeatGroups = list(
        schema = .featuresFromFeatGroupsSchema,
        construct = serConstrBypassInit(featuresFromFeatGroups, .serDummyFeaturesArgs)
    ),
    featuresConsensus = list(
        schema = .featuresConsensusSchema,
        construct = serConstrBypassInit(featuresConsensus, c(.serDummyFeaturesArgs, list(algorithm = "ser")))
    ),
    featuresSet = list(
        schema = .featuresSetSchema,
        construct = serConstrBypassInit(featuresSet, c(.serDummyFeaturesArgs, list(algorithm = "ser")))
    ),
    featuresUnset = list(
        schema = .featuresUnsetSchema,
        construct = serConstrBypassInit(featuresUnset, c(.serDummyFeaturesArgs, list(algorithm = "ser")))
    ),
    featureGroups = list(
        schema = .featureGroupsJSONSchema,
        construct = NULL
    ),
    featureGroupsBruker = list(
        schema = .featureGroupsBrukerSchema,
        construct = serConstrBypassInit(featureGroupsBruker, .serDummyFGroups)
    ),
    featureGroupsEnviMass = list(
        schema = .featureGroupsEnviMassSchema,
        construct = serConstrBypassInit(featureGroupsEnviMass, .serDummyFGroups)
    ),
    featureGroupsGreedy = list(
        schema = .featureGroupsGreedySchema,
        construct = serConstrBypassInit(featureGroupsGreedy, .serDummyFGroups)
    ),
    featureGroupsKPIC2 = list(
        schema = .featureGroupsKPIC2Schema,
        construct = serConstrBypassInit(featureGroupsKPIC2, .serDummyFGroups)
    ),
    featureGroupsOpenMS = list(
        schema = .featureGroupsOpenMSSchema,
        construct = serConstrBypassInit(featureGroupsOpenMS, .serDummyFGroups)
    ),
    featureGroupsSIRIUS = list(
        schema = .featureGroupsSIRIUSSchema,
        construct = serConstrBypassInit(featureGroupsSIRIUS, c(.serDummyFGroups, list(groupInfoSIR = data.table())))
    ),
    featureGroupsTable = list(
        schema = .featureGroupsTableSchema,
        construct = serConstrBypassInit(featureGroupsTable, .serDummyFGroups)
    ),
    featureGroupsBrukerTASQ = list(
        schema = .featureGroupsBrukerTASQSchema,
        construct = serConstrBypassInit(featureGroupsBrukerTASQ, .serDummyFGroups)
    ),
    featureGroupsXCMS = list(
        schema = .featureGroupsXCMSSchema,
        construct = serConstrBypassInit(featureGroupsXCMS, .serDummyFGroups)
    ),
    featureGroupsXCMS3 = list(
        schema = .featureGroupsXCMS3Schema,
        construct = serConstrBypassInit(featureGroupsXCMS3, .serDummyFGroups)
    ),
    featureGroupsSet = list(
        schema = .featureGroupsSetSchema,
        construct = serConstrBypassInit(featureGroupsSet, c(.serDummyFGroups, list(algorithm = "ser")))
    ),
    featureGroupsUnset = list(
        schema = .featureGroupsUnsetSchema,
        construct = serConstrBypassInit(featureGroupsUnset, c(.serDummyFGroups, list(algorithm = "ser")))
    ),
    featureGroupsConsensus = list(
        schema = .featureGroupsConsensusSchema,
        construct = serConstrBypassInit(featureGroupsConsensus, c(.serDummyFGroups, list(algorithm = "ser")))
    ),
    featureGroupsScreening = list(
        schema = .featureGroupsScreeningSchema,
        construct = serConstrBypassInit(featureGroupsScreening, c(.serDummyFGroups, list(screenInfo = data.table())))
    ),
    featureGroupsScreeningSet = list(
        schema = .featureGroupsScreeningSetSchema,
        construct = serConstrBypassInit(featureGroupsScreeningSet, c(.serDummyFGroups, list(screenInfo = data.table())))
    ),
    featureGroupsSetScreeningUnset = list(
        schema = .featureGroupsSetScreeningUnsetSchema,
        construct = serConstrBypassInit(featureGroupsSetScreeningUnset, c(.serDummyFGroups, list(screenInfo = data.table())))
    ),
    components = list(
        schema = .componentsJSONSchema,
        construct = NULL
    ),
    componentsRC = list(
        schema = .componentsRCSchema,
        construct = serConstrBypassInit(componentsRC, .serDummyRCArgs)
    ),
    componentsCamera = list(
        schema = .componentsCameraSchema,
        construct = serConstrBypassInit(componentsCamera, .serDummyComponentsArgs)
    ),
    componentsFeatures = list(
        schema = .componentsFeaturesSchema,
        construct = NULL
    ),
    componentsOpenMS = list(
        schema = .componentsOpenMSSchema,
        construct = serConstrBypassInit(componentsOpenMS, .serDummyComponentsFeatArgs)
    ),
    componentsCliqueMS = list(
        schema = .componentsCliqueMSSchema,
        construct = serConstrBypassInit(componentsCliqueMS, .serDummyComponentsFeatArgs)
    ),
    componentsClust = list(
        schema = .componentsClustSchema,
        construct = NULL
    ),
    componentsIntClust = list(
        schema = .componentsIntClustSchema,
        construct = serConstrBypassInit(componentsIntClust, .serDummyComponentsClustArgs)
    ),
    componentsSpecClust = list(
        schema = .componentsSpecClustSchema,
        construct = serConstrBypassInit(componentsSpecClust, .serDummyComponentsClustArgs)
    ),
    componentsTPs = list(
        schema = .componentsTPsSchema,
        construct = serConstrBypassInit(componentsTPs, .serDummyComponentsArgs)
    ),
    componentsNet = list(
        schema = .componentsNetSchema,
        construct = serConstrBypassInit(componentsNet, c(.serDummyComponentsArgs, list(algorithm = "ser")))
    ),
    componentsSet = list(
        schema = .componentsSetSchema,
        construct = serConstrBypassInit(componentsSet, c(.serDummyComponentsArgs, list(algorithm = "ser")))
    ),
    componentsUnset = list(
        schema = .componentsUnsetSchema,
        construct = serConstrBypassInit(componentsUnset, c(.serDummyComponentsArgs, list(algorithm = "ser")))
    ),
    componentsNetSet = list(
        schema = .componentsNetSetSchema,
        construct = serConstrBypassInit(componentsNetSet, c(.serDummyComponentsArgs, list(algorithm = "ser")))
    ),
    componentsNetUnset = list(
        schema = .componentsNetUnsetSchema,
        construct = serConstrBypassInit(componentsNetUnset, c(.serDummyComponentsArgs, list(algorithm = "ser")))
    ),
    MSPeakLists = list(
        schema = .MSPeakListsSchema,
        construct = serConstrBypassInit(MSPeakLists, .serDummyMSPeakListsArgs)
    ),
    MSPeakListsSet = list(
        schema = .MSPeakListsSetSchema,
        construct = serConstrBypassInit(MSPeakListsSet, .serDummyMSPeakListsSetArgs)
    ),
    MSPeakListsUnset = list(
        schema = .MSPeakListsUnsetSchema,
        construct = serConstrBypassInit(MSPeakListsUnset, .serDummyMSPeakListsArgs)
    ),
    featureAnnotations = list(
        schema = .featureAnnotationsSchema,
        construct = NULL
    ),
    formulas = list(
        schema = .formulasSchema,
        construct = serConstrBypassInit(formulas, .serDummyFormulasArgs)
    ),
    formulasConsensus = list(
        schema = .formulasConsensusSchema,
        construct = serConstrBypassInit(formulasConsensus, c(.serDummyFormulasArgs, list(mergedConsensusNames = character())))
    ),
    formulasSIRIUS = list(
        schema = .formulasSIRIUSSchema,
        construct = serConstrBypassInit(formulasSIRIUS, c(.serDummyFormulasArgs, list(fingerprints = list(),
                                                                                       MS2QuantMeta = list())))
    ),
    formulasSet = list(
        schema = .formulasSetSchema,
        construct = serConstrBypassInit(formulasSet, .serDummyFormulasSetArgs)
    ),
    formulasConsensusSet = list(
        schema = .formulasConsensusSetSchema,
        construct = serConstrBypassInit(formulasConsensusSet, c(.serDummyFormulasSetArgs,
                                                                list(mergedConsensusNames = character())))
    ),
    formulasUnset = list(
        schema = .formulasUnsetSchema,
        construct = serConstrBypassInit(formulasUnset, .serDummyFormulasArgs)
    ),
    compounds = list(
        schema = .compoundsSchema,
        construct = serConstrBypassInit(compounds, .serDummyCompoundsArgs)
    ),
    compoundsConsensus = list(
        schema = .compoundsConsensusSchema,
        construct = serConstrBypassInit(compoundsConsensus, c(.serDummyCompoundsArgs,
                                                              list(mergedConsensusNames = character())))
    ),
    compoundsMF = list(
        schema = .compoundsMFSchema,
        construct = serConstrBypassInit(compoundsMF, list(settings = list())) # init forces algorithm="metfrag"
    ),
    compoundsSIRIUS = list(
        schema = .compoundsSIRIUSSchema,
        construct = serConstrBypassInit(compoundsSIRIUS, c(.serDummyCompoundsArgs, list(fingerprints = list())))
    ),
    compoundsSet = list(
        schema = .compoundsSetSchema,
        construct = serConstrBypassInit(compoundsSet, .serDummyCompoundsSetArgs)
    ),
    compoundsConsensusSet = list(
        schema = .compoundsConsensusSetSchema,
        construct = serConstrBypassInit(compoundsConsensusSet, c(.serDummyCompoundsSetArgs,
                                                                 list(mergedConsensusNames = character())))
    ),
    compoundsUnset = list(
        schema = .compoundsUnsetSchema,
        construct = serConstrBypassInit(compoundsUnset, .serDummyCompoundsArgs)
    ),
    compoundsCluster = list(
        schema = .compoundsClusterSchema,
        construct = serConstrBypassInit(compoundsCluster, list()) # not a workflowStep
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
    if (isS4(x) || is.matrix(x) || inherits(x, c("hclust", "dist")))
    {
        # opaque binary payload (eg xcms objects in ANY slots, hclust/dist objects, matrices such as
        # componentsIntClust's clusterm); can be skipped with opaqueBlobs=FALSE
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
        `table-list-list` = checkmate::testList(value, types = "list") &&
            all(vapply(value, function(inner) checkmate::testList(inner, types = "data.frame"), logical(1L))),
        `table-list-list-list` = checkmate::testList(value, types = "list") &&
            all(vapply(value, function(l1) checkmate::testList(l1, types = "list") &&
                all(vapply(l1, function(l2) checkmate::testList(l2, types = "list") &&
                    all(vapply(l2, checkmate::testDataFrame, logical(1L))), logical(1L))), logical(1L))),
        table = checkmate::testDataFrame(value),
        character = checkmate::testCharacter(value),
        string = checkmate::testString(value, na.ok = FALSE),
        logical = checkmate::testFlag(value),
        logChar = checkmate::testCharacter(value, len = 1L, any.missing = FALSE) || checkmate::testFlag(value),
        numeric = checkmate::testNumeric(value, any.missing = FALSE),
        integer = checkmate::testInteger(value, any.missing = FALSE),
        `workflow-list` = checkmate::testList(value, types = "workflowStep"),
        list = checkmate::testList(value),
        workflow = checkmate::testClass(value, "workflowStep"),
        opaque = TRUE, # any R object; encoded/decoded via the s4 blob sentinel (or null when opaqueBlobs=FALSE)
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
        rule <- schema$tables[[nm]]
        if (checkmate::testFunction(rule$listValidate))
            rule$listValidate(fields[[nm]], fields, nm)
        if (schema$fields[[nm]] == "table-list")
        {
            for (tab in fields[[nm]])
                validateTableSchema(tab, rule, nm, fields)
        }
        else if (schema$fields[[nm]] == "table-list-list")
        {
            for (inner in fields[[nm]])
                for (tab in inner)
                    validateTableSchema(tab, rule, nm, fields)
        }
        else if (schema$fields[[nm]] == "table-list-list-list")
        {
            for (l1 in fields[[nm]])
                for (l2 in l1)
                    for (tab in l2)
                        validateTableSchema(tab, rule, nm, fields)
        }
        else
            validateTableSchema(fields[[nm]], rule, nm, fields)
    }
}

# A table rule may declare:
#   columns: named list of list(type = <typeof or vector of typeofs>, optional = <bool>) for fixed columns
#   additional: if TRUE extra columns are allowed, otherwise they cause an error
#   additionalType: optional typeof (or vector) that all extra (additional) columns must have
#   additionalPattern: optional regex that all extra (additional) column names must match
#   validate: optional function(tab, fields, name) for runtime checks that need the whole decoded
#             field set (eg dynamic columns named after feature groups or analyses)
#   listValidate: optional function(value, fields, name) for nested list fields (table-list-list(-list)),
#             receives the whole decoded field value to check list keys/nesting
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
    # schema field names map 1:1 onto S4 slot names (including inherited ones via schema$include)
    fields <- lapply(names(schema$fields), \(nm)
    {
        val <- methods::slot(object, nm)
        # fields declared "opaque" (eg MS2QuantMeta) always use the blob sentinel, whatever their type
        if (identical(schema$fields[[nm]], "opaque"))
        {
            if (is.null(val) || !opaqueBlobs)
                return(list(`$Rtype` = "null"))
            return(list(`$Rtype` = "s4", class = class(val)[1],
                        data = jsonlite::base64_enc(serialize(val, connection = NULL, ascii = FALSE))))
        }
        jsonEncodeValue(val, opaqueBlobs = opaqueBlobs)
    })
    names(fields) <- names(schema$fields)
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
#' Uses class schemas to encode registered workflow objects (currently all concrete
#' \code{features}, \code{featureGroups}, \code{components}, \code{MSPeakLists}, \code{formulas} and
#' \code{compounds} classes, plus \code{compoundsCluster}). Declared core columns are validated
#' while additional algorithm-specific columns are retained. Dynamic columns (\emph{e.g.} feature-group-named
#' columns in \code{groups}/\code{ftindex}, analysis-named columns in \code{concentrations},
#' \verb{-<set>}-suffixed merged columns in screening results, or component-named list entries in
#' \code{components}, \code{peakLists}, \code{featureFormulas}, \code{groupAnnotations}) are verified at
#' runtime against the other serialized fields. Typed
#' missing values and NULL are encoded with explicit sentinels. Objects can be reconstructed when
#' their registered class declares a constructor. Nested workflow objects (\emph{e.g.} the
#' \code{features} object embedded in a \code{featureGroups} object, or the per-set objects in a
#' \code{componentsSet} object's \code{setObjects} list) are encoded recursively as embedded
#' documents and reconstructed as well.
#' @param object A registered workflow object.
#' @param pretty Format JSON for readability.
#' @param opaqueBlobs If \code{TRUE} (default), S4 objects (\emph{e.g.} vendor objects stored in
#'   \code{ANY} slots such as \code{featuresXCMS3}'s \code{xdata}), \code{hclust}/\code{dist} objects
#'   and matrices are encoded as an opaque base64 blob so they round-trip losslessly. If \code{FALSE},
#'   they are encoded as \code{NULL}.
#' @return A character scalar containing JSON.
#' @export
serializeObj <- function(object, pretty = FALSE, opaqueBlobs = TRUE)
{
    if (is.null(.serializationRegistry[[class(object)[1]]]))
        stop("Unsupported serialized class: ", class(object)[1], call. = FALSE)
    checkmate::assertFlag(opaqueBlobs)
    doc <- encodeWorkflowDoc(object, opaqueBlobs = opaqueBlobs)
    return(jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null", pretty = pretty))
}

#' Deserialize supported workflow objects from JSON
#'
#' Validates document version, schema fields, declared columns and dynamic (feature-group/analysis/set-named,
#' component-named) columns before reconstruction. The registered class must declare a reconstruction
#' constructor. Embedded workflow objects (see \code{\link{serializeObj}}) are reconstructed recursively.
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
