# minimal but schema-complete feature table (all mandatory columns present)
makeFeatTab <- function(...) data.table::data.table(ID = "1", ret = 2, retmin = 1, retmax = 3, mz = 100,
                                                     mzmin = 99.9, mzmax = 100.1, intensity = 3, area = 7.5, ...)

test_that("production serialize/deserialize preserves typed missing and NULL values", {
    ai <- data.table::data.table(analysis = "a", replicate = NA_character_, blank = "", optional = list(NULL))
    ft <- makeFeatTab(mz = NA_real_, ret = NA_real_, intensity = NA_real_,
                      logicalNA = NA, integerNA = NA_integer_, doubleNA = NA_real_,
                      characterNA = NA_character_, extra = I(list(NULL, NA_integer_)))
    obj <- featuresOpenMS(analysisInfo = ai, features = list(a = ft), featureQualityNames = character(),
                         hasIMS = FALSE, fromIMS = FALSE)
    decoded <- deserializeObj(serializeObj(obj))
    expect_s4_class(decoded, "featuresOpenMS")
    expect_identical(decoded@analysisInfo$replicate, NA_character_)
    expect_null(decoded@analysisInfo$optional[[1]])
    expect_identical(decoded@features[[1]][, .(logicalNA, integerNA, doubleNA, characterNA)],
                     ft[, .(logicalNA, integerNA, doubleNA, characterNA)])
    expect_null(decoded@features[[1]]$extra[[1]])
    expect_identical(decoded@features[[1]]$extra[[2]], NA_integer_)
    expect_identical(algorithm(decoded), "openms")
})

test_that("JSON codecs distinguish NULL and NA", {
    x <- list(a = NULL, b = NA_character_, c = NA_real_)
    y <- jsonDecodeValue(jsonlite::fromJSON(jsonlite::toJSON(jsonEncodeValue(x), auto_unbox = TRUE), simplifyVector = FALSE))
    expect_null(y$a)
    expect_identical(y$b, NA_character_)
    expect_identical(y$c, NA_real_)
})

test_that("serialization schema resolves parent declarations and limits support", {
    sch <- serializationSchema("featuresOpenMS")
    mapping <- serializationMapping("featuresOpenMS")
    expect_true(all(c("algorithm", "features", "analysisInfo") %in% names(sch$fields)))
    expect_true(all(c("algorithm", "features", "analysisInfo") %in% names(mapping)))
    expect_true(all(c("mz", "ret", "intensity") %in% names(sch$tables$features$columns)))
    expect_true(sch$tables$features$additional)
    expect_error(serializationSchema("compounds"), "Unsupported serialized class")
})

test_that("all concrete features classes are registered", {
    classes <- c("featuresOpenMS", "featuresXCMS3", "featuresXCMS", "featuresBruker", "featuresBrukerTASQ",
                 "featuresEnviPick", "featuresKPIC2", "featuresPiek", "featuresSAFD", "featuresSIRIUS",
                 "featuresTable", "featuresFromFeatGroups", "featuresConsensus", "featuresSet", "featuresUnset")
    for (cls in classes)
    {
        expect_true(is.list(serializationSchema(cls)), info = cls)
        expect_true(is.list(serializationMapping(cls)), info = cls)
        expect_true(checkmate::testFunction(.serializationRegistry[[cls]]$construct), info = cls)
    }
    expect_null(.serializationRegistry$features$construct) # base class stays non-instantiable
})

test_that("S4 objects round-trip through the opaque blob sentinel", {
    s4 <- methods::setClass("dummyS4", slots = c(a = "numeric"))()
    s4@a <- 1.5
    enc <- jsonEncodeValue(s4)
    expect_identical(enc$`$Rtype`, "s4")
    dec <- jsonDecodeValue(jsonlite::fromJSON(jsonlite::toJSON(enc, auto_unbox = TRUE), simplifyVector = FALSE))
    expect_s4_class(dec, "dummyS4")
    expect_identical(dec@a, 1.5)
    # NULL stays NULL (never encoded as blob)
    expect_identical(jsonEncodeValue(NULL)$`$Rtype`, "null")
    # opaqueBlobs=FALSE encodes S4 as null
    expect_identical(jsonEncodeValue(s4, opaqueBlobs = FALSE)$`$Rtype`, "null")
})

test_that("deserialization uses each registered constructor", {
    expect_error(deserializeObj(jsonlite::toJSON(
        list(class = "features", version = 1L,
             fields = list(features = jsonEncodeValue(list()),
                           analysisInfo = jsonEncodeValue(data.table::data.table(analysis = character(),
                                                                                 replicate = character(),
                                                                                 blank = character())),
                           algorithm = jsonEncodeValue("openms"))), auto_unbox = TRUE)),
        "Serialized class cannot be instantiated: features")

    obj <- featuresOpenMS(analysisInfo = data.table::data.table(analysis = "a", replicate = "r1", blank = ""),
                          features = list(a = makeFeatTab()),
                          featureQualityNames = character(), hasIMS = FALSE, fromIMS = FALSE)
    expect_identical(algorithm(deserializeObj(serializeObj(obj))), "openms")
})

test_that("serialized table validation is driven by schema declarations", {
    schema <- list(fields = list(metadata = "table", metadataList = "table-list"), optional = character(),
                   tables = list(
                       metadata = list(columns = list(id = list(type = "integer", optional = FALSE)), additional = FALSE),
                       metadataList = list(columns = list(id = list(type = "integer", optional = FALSE)), additional = FALSE)))
    expect_error(validateSerializedFields(list(metadata = data.table::data.table(id = "bad"),
                                               metadataList = list(data.table::data.table(id = 1L))), schema),
                 "Bad declared type for column 'id' in metadata")
    expect_error(validateSerializedFields(list(metadata = data.table::data.table(id = 1L),
                                               metadataList = list(data.table::data.table(id = "bad"))), schema),
                 "Bad declared type for column 'id' in metadataList")

    optionalSchema <- list(fields = list(metadata = "table"), optional = "metadata",
                           tables = list(metadata = schema$tables$metadata))
    expect_no_error(validateSerializedFields(list(), optionalSchema))
})

test_that("feature documents enforce required and declared types", {
    base <- list(class = "featuresOpenMS", version = 1L, fields = list())
    expect_error(deserializeObj(jsonlite::toJSON(base, auto_unbox = TRUE)), "Missing required")
    obj <- featuresOpenMS(analysisInfo = data.table::data.table(analysis = "a", replicate = "r1", blank = ""),
                          features = list(a = makeFeatTab()),
                          featureQualityNames = character(), hasIMS = FALSE, fromIMS = FALSE)
    doc <- jsonlite::fromJSON(serializeObj(obj), simplifyVector = FALSE)
    doc$fields$analysisInfo <- jsonEncodeValue(data.table::data.table(analysis = "a", replicate = 1L, blank = ""))
    expect_error(deserializeObj(jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null")), "Bad declared type")
    doc <- jsonlite::fromJSON(serializeObj(obj), simplifyVector = FALSE)
    doc$fields$featureQualityNames <- NULL
    expect_no_error(deserializeObj(jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null")))
})

test_that("additional feature columns and empty typed tables survive", {
    obj <- featuresOpenMS(analysisInfo = data.table::data.table(analysis = "a", replicate = "r1", blank = ""),
                          features = list(a = makeFeatTab(ret = double(), retmin = double(), retmax = double(),
                                                          mz = double(), mzmin = double(), mzmax = double(),
                                                          intensity = double(), area = double(), extra = integer())),
                          featureQualityNames = character(), hasIMS = FALSE, fromIMS = FALSE)
    out <- deserializeObj(serializeObj(obj))
    expect_identical(out@features[[1]], obj@features[[1]])
    expect_equal(nrow(out@features[[1]]), 0L)
})

test_that("zero-column table row count survives encoding", {
    tab <- data.table::as.data.table(stats::setNames(list(), character()))
    data.table::setattr(tab, "row.names", .set_row_names(3L))
    decoded <- jsonDecodeValue(jsonlite::fromJSON(
        jsonlite::toJSON(jsonEncodeValue(tab), auto_unbox = TRUE), simplifyVector = FALSE))
    expect_equal(nrow(decoded), 3L)
})

test_that("empty typed vectors survive encoding", {
    expect_identical(jsonDecodeValue(jsonEncodeValue(integer())), integer())
    expect_identical(jsonDecodeValue(jsonEncodeValue(double())), double())
    expect_identical(jsonDecodeValue(jsonEncodeValue(character())), character())
    expect_identical(jsonDecodeValue(jsonEncodeValue(logical())), logical())
})

makeMinimalFeatures <- function(gen, ...)
{
    ai <- data.table::data.table(analysis = "a", replicate = "r1", blank = "")
    ft <- makeFeatTab()
    gen(analysisInfo = ai, features = list(a = ft), featureQualityNames = character(),
        hasIMS = FALSE, fromIMS = FALSE, ...)
}

test_that("fixed-algorithm features classes round-trip with their algorithm restored", {
    cases <- list(
        list(gen = featuresOpenMS, algo = "openms"),
        list(gen = featuresXCMS3, algo = "xcms3"),
        list(gen = featuresXCMS, algo = "xcms"),
        list(gen = featuresBruker, algo = "bruker_da"),
        list(gen = featuresBrukerTASQ, algo = "bruker_tasq"),
        list(gen = featuresEnviPick, algo = "envipick"),
        list(gen = featuresKPIC2, algo = "kpic2"),
        list(gen = featuresPiek, algo = "piek"),
        list(gen = featuresSAFD, algo = "safd"),
        list(gen = featuresSIRIUS, algo = "sirius"),
        list(gen = featuresTable, algo = "table"),
        list(gen = featuresFromFeatGroups, algo = "collapsed_feature_groups")
    )
    for (case in cases)
    {
        obj <- makeMinimalFeatures(case$gen)
        out <- deserializeObj(serializeObj(obj))
        expect_true(is(out, class(obj)[1]), info = case$algo)
        expect_identical(algorithm(out), case$algo, info = case$algo)
        expect_identical(out@analysisInfo, obj@analysisInfo, info = case$algo)
        expect_identical(out@features, obj@features, info = case$algo)
    }
})

test_that("set-derived features classes keep their algorithm string", {
    ai <- data.table::data.table(analysis = "a", replicate = "r1", blank = "", set = "S1")
    ft <- makeFeatTab()
    base <- list(analysisInfo = ai, features = list(a = ft), featureQualityNames = character(),
                 hasIMS = FALSE, fromIMS = FALSE)
    for (gen in list(featuresSet, featuresUnset, featuresConsensus))
    {
        obj <- do.call(gen, c(base, list(algorithm = "openms-set")))
        out <- deserializeObj(serializeObj(obj))
        expect_true(is(out, class(obj)[1]))
        expect_identical(algorithm(out), "openms-set")
        expect_identical(out@features, obj@features)
    }
})

test_that("class-specific slots round-trip (xcms3/xcms blobs, kpic2 picsList, piek profiles)", {
    s4 <- methods::setClass("dummyBlob", slots = c(v = "numeric"))()
    s4@v <- 42

    obj <- makeMinimalFeatures(featuresXCMS3, xdata = s4)
    out <- deserializeObj(serializeObj(obj))
    expect_s4_class(out@xdata, "dummyBlob")
    expect_identical(out@xdata@v, 42)

    # opaque blob omitted from JSON -> NULL slot
    doc <- jsonlite::fromJSON(serializeObj(obj), simplifyVector = FALSE)
    doc$fields$xdata <- NULL
    out <- deserializeObj(jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null"))
    expect_null(out@xdata)
    expect_identical(algorithm(out), "xcms3")

    # opaqueBlobs=FALSE -> NULL slot
    out <- deserializeObj(serializeObj(obj, opaqueBlobs = FALSE))
    expect_null(out@xdata)

    # legacy xcms slot
    obj <- makeMinimalFeatures(featuresXCMS, xs = s4)
    out <- deserializeObj(serializeObj(obj))
    expect_s4_class(out@xs, "dummyBlob")
    expect_identical(out@xs@v, 42)

    # kpic2 picsList (plain list round-trips)
    obj <- makeMinimalFeatures(featuresKPIC2, picsList = list(a = data.table::data.table(idx = 1L)))
    out <- deserializeObj(serializeObj(obj))
    expect_identical(out@picsList, obj@picsList)

    # piek profiles
    obj <- makeMinimalFeatures(featuresPiek, mzProfiles = list(a = list(mz = 1)), EIMs = list(a = list(e = 2)))
    out <- deserializeObj(serializeObj(obj))
    expect_identical(out@mzProfiles, obj@mzProfiles)
    expect_identical(out@EIMs, obj@EIMs)
})

test_that("all concrete featureGroups classes are registered (except unused featureGroupsIMS)", {
    classes <- c("featureGroupsBruker", "featureGroupsEnviMass", "featureGroupsGreedy", "featureGroupsKPIC2",
                 "featureGroupsOpenMS", "featureGroupsSIRIUS", "featureGroupsTable", "featureGroupsBrukerTASQ",
                 "featureGroupsXCMS", "featureGroupsXCMS3", "featureGroupsSet", "featureGroupsUnset",
                 "featureGroupsConsensus", "featureGroupsScreening", "featureGroupsScreeningSet",
                 "featureGroupsSetScreeningUnset")
    for (cls in classes)
    {
        expect_true(is.list(serializationSchema(cls)), info = cls)
        expect_true(is.list(serializationMapping(cls)), info = cls)
        expect_true(checkmate::testFunction(.serializationRegistry[[cls]]$construct), info = cls)
        sch <- serializationSchema(cls)
        expect_true(all(c("groups", "groupInfo", "features", "ftindex", "algorithm") %in% names(sch$fields)),
                    info = cls)
    }
    expect_null(.serializationRegistry$featureGroups$construct) # base class stays non-instantiable
    expect_error(serializationSchema("featureGroupsIMS"), "Unsupported serialized class")
})

makeMinimalFGroups <- function(gen, featGen = featuresOpenMS, ...)
{
    ai <- data.table::data.table(analysis = "a", replicate = "r1", blank = "")
    ft <- makeFeatTab()
    feat <- featGen(analysisInfo = ai, features = list(a = ft), featureQualityNames = character(),
                    hasIMS = FALSE, fromIMS = FALSE)
    gen(groups = data.table::data.table(G1 = 3), groupInfo = data.table::data.table(group = "G1", ret = 2, mz = 1),
        features = feat, ftindex = data.table::data.table(G1 = 1L), ...)
}

test_that("featureGroups round-trip with embedded features object", {
    for (case in list(list(gen = featureGroupsOpenMS, algo = "openms"),
                      list(gen = featureGroupsXCMS3, algo = "xcms3"),
                      list(gen = featureGroupsXCMS, algo = "xcms"),
                      list(gen = featureGroupsGreedy, algo = "greedy"),
                      list(gen = featureGroupsTable, algo = "table")))
    {
        obj <- makeMinimalFGroups(case$gen)
        out <- deserializeObj(serializeObj(obj))
        expect_true(is(out, class(obj)[1]), info = case$algo)
        expect_identical(algorithm(out), case$algo, info = case$algo)
        expect_identical(out@groups, obj@groups, info = case$algo)
        expect_identical(out@groupInfo, obj@groupInfo, info = case$algo)
        expect_identical(out@ftindex, obj@ftindex, info = case$algo)
        expect_s4_class(getFeatures(out), "featuresOpenMS")
        expect_identical(analysisInfo(getFeatures(out)), analysisInfo(getFeatures(obj)), info = case$algo)
        expect_identical(featureTable(getFeatures(out)), featureTable(getFeatures(obj)), info = case$algo)
    }
})

test_that("featureGroups workflow sentinel embeds and reconstructs the nested document", {
    obj <- makeMinimalFGroups(featureGroupsOpenMS)
    enc <- jsonEncodeValue(obj@features)
    expect_identical(enc$`$Rtype`, "workflow")
    expect_identical(enc$class, "featuresOpenMS")
    doc <- jsonlite::fromJSON(serializeObj(obj), simplifyVector = FALSE)
    expect_identical(doc$fields$features$`$Rtype`, "workflow")
    expect_identical(doc$fields$features$class, "featuresOpenMS")
    # tampering the nested class must fail through the registry
    doc$fields$features$class <- "compounds"
    expect_error(deserializeObj(jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null")),
                 "Unsupported serialized class")
})

test_that("featureGroups class-specific slots round-trip", {
    s4 <- methods::setClass("dummyFGBlob", slots = c(v = "numeric"))()
    s4@v <- 7

    obj <- makeMinimalFGroups(featureGroupsXCMS3, xdata = s4)
    out <- deserializeObj(serializeObj(obj))
    expect_s4_class(out@xdata, "dummyFGBlob")
    expect_identical(out@xdata@v, 7)

    # blob omitted from JSON -> NULL slot
    doc <- jsonlite::fromJSON(serializeObj(obj), simplifyVector = FALSE)
    doc$fields$xdata <- NULL
    out <- deserializeObj(jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null"))
    expect_null(out@xdata)
    expect_identical(algorithm(out), "xcms3")

    # opaqueBlobs=FALSE -> NULL slot
    out <- deserializeObj(serializeObj(obj, opaqueBlobs = FALSE))
    expect_null(out@xdata)

    obj <- makeMinimalFGroups(featureGroupsXCMS, xs = s4)
    out <- deserializeObj(serializeObj(obj))
    expect_s4_class(out@xs, "dummyFGBlob")
    expect_identical(out@xs@v, 7)

    obj <- makeMinimalFGroups(featureGroupsKPIC2, picsSetGrouped = list(a = data.table::data.table(idx = 1L)))
    out <- deserializeObj(serializeObj(obj))
    expect_identical(out@picsSetGrouped, obj@picsSetGrouped)

    obj <- makeMinimalFGroups(featureGroupsSIRIUS, groupInfoSIR = data.table::data.table(group = "G1", score = 0.9))
    out <- deserializeObj(serializeObj(obj))
    expect_identical(out@groupInfoSIR, obj@groupInfoSIR)
})

test_that("featureGroups set-derived classes keep algorithm and set slots", {
    base <- list(groups = data.table::data.table(G1 = 3),
                 groupInfo = data.table::data.table(group = "G1", ret = 2, mz = 1),
                 ftindex = data.table::data.table(G1 = 1L))
    ai <- data.table::data.table(analysis = "a", replicate = "r1", blank = "", set = "S1")
    ft <- makeFeatTab()
    feat <- featuresSet(analysisInfo = ai, features = list(a = ft), featureQualityNames = character(),
                        hasIMS = FALSE, fromIMS = FALSE, algorithm = "openms-set")

    obj <- do.call(featureGroupsSet,
                   c(base, list(features = feat, algorithm = "openms-set", groupAlgo = "openms",
                                groupArgs = list(ppm = 5), groupVerbose = TRUE)))
    out <- deserializeObj(serializeObj(obj))
    expect_s4_class(out, "featureGroupsSet")
    expect_identical(algorithm(out), "openms-set")
    expect_identical(out@groupAlgo, "openms")
    expect_identical(out@groupArgs, list(ppm = 5))
    expect_identical(out@groupVerbose, TRUE)
    expect_s4_class(getFeatures(out), "featuresSet")
    expect_identical(algorithm(getFeatures(out)), "openms-set")

    for (gen in list(featureGroupsUnset, featureGroupsConsensus))
    {
        obj <- do.call(gen, c(base, list(features = feat, algorithm = "openms_unset")))
        out <- deserializeObj(serializeObj(obj))
        expect_true(is(out, class(obj)[1]))
        expect_identical(algorithm(out), "openms_unset")
    }
})

test_that("screening featureGroups classes round-trip with their slots and algorithms", {
    sInfo <- data.table::data.table(group = "G1", name = "A", rt = 2, d_rt = 0.1, d_mz = 0.001, d_mz_rel = 0.5)
    obj <- makeMinimalFGroups(featureGroupsScreening, screenInfo = sInfo, MS2QuantMeta = list(a = 1L))
    out <- deserializeObj(serializeObj(obj))
    expect_s4_class(out, "featureGroupsScreening")
    expect_identical(algorithm(out), "screening")
    expect_identical(out@screenInfo, sInfo)
    expect_identical(out@MS2QuantMeta, list(a = 1L))

    obj <- makeMinimalFGroups(featureGroupsScreeningSet, screenInfo = sInfo, MS2QuantMeta = list(a = 1L),
                              groupAlgo = "openms", groupArgs = list(), groupVerbose = FALSE)
    out <- deserializeObj(serializeObj(obj))
    expect_s4_class(out, "featureGroupsScreeningSet")
    expect_identical(algorithm(out), "screening-set")
    expect_identical(out@screenInfo, sInfo)
    expect_identical(out@groupAlgo, "openms")
    expect_identical(out@groupVerbose, FALSE)

    # unset variant: initialize forces "screening", the serialized "_unset" algorithm must be restored
    obj <- makeMinimalFGroups(featureGroupsSetScreeningUnset, screenInfo = sInfo)
    obj@algorithm <- "screening_unset"
    out <- deserializeObj(serializeObj(obj))
    expect_s4_class(out, "featureGroupsSetScreeningUnset")
    expect_identical(algorithm(out), "screening_unset")
    expect_identical(out@screenInfo, sInfo)
})

test_that("serialization checks versions and required feature columns", {
    expect_error(deserializeObj('{"class":"featuresOpenMS","version":99,"fields":{}}'), "version")
    obj <- featuresOpenMS(analysisInfo = data.table::data.table(analysis = "a", replicate = "r1", blank = ""),
                          features = list(a = makeFeatTab()),
                          featureQualityNames = character(), hasIMS = FALSE, fromIMS = FALSE)
    doc <- jsonlite::fromJSON(serializeObj(obj), simplifyVector = FALSE)
    doc$fields$analysisInfo <- jsonEncodeValue(data.table::data.table(analysis = "a", blank = ""))
    expect_error(deserializeObj(jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null")), "Missing required column")
    doc <- jsonlite::fromJSON(serializeObj(obj), simplifyVector = FALSE)
    doc$fields$features[[1]] <- jsonEncodeValue(makeFeatTab()[, setdiff(names(makeFeatTab()), "mz"), with = FALSE])
    expect_error(deserializeObj(jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null")), "Missing required column 'mz'")
    doc <- jsonlite::fromJSON(serializeObj(obj), simplifyVector = FALSE)
    doc$fields$features[[1]]$columns$mz <- jsonEncodeValue(1L)
    doc$fields$features[[1]]$types$mz <- "integer"
    expect_error(deserializeObj(jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null")), "Bad declared type for column 'mz'")
})

test_that("dynamic featureGroups table columns are verified against other fields", {
    obj <- makeMinimalFGroups(featureGroupsOpenMS)
    rejson <- function(doc) jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null")

    # groups columns must match groupInfo$group
    doc <- jsonlite::fromJSON(serializeObj(obj), simplifyVector = FALSE)
    doc$fields$groups$names <- "G2"
    expect_error(deserializeObj(rejson(doc)), "do not match the feature groups")

    # groups additional columns must be numeric
    doc <- jsonlite::fromJSON(serializeObj(obj), simplifyVector = FALSE)
    doc$fields$groups$columns$G1 <- jsonEncodeValue("x")
    doc$fields$groups$types$G1 <- "character"
    expect_error(deserializeObj(rejson(doc)), "Bad type for additional column")

    # groups/ftindex row count must match the number of analyses in the embedded features object
    doc <- jsonlite::fromJSON(serializeObj(obj), simplifyVector = FALSE)
    doc$fields$groups$columns$G1$values <- list(3, 3)
    expect_error(deserializeObj(rejson(doc)), "does not match the number of analyses")
    doc <- jsonlite::fromJSON(serializeObj(obj), simplifyVector = FALSE)
    doc$fields$ftindex$columns$G1$values <- list(1L, 1L, 1L, 1L, 1L)
    expect_error(deserializeObj(rejson(doc)), "does not match the number of analyses")

    # ftindex additional columns must be integer-like
    doc <- jsonlite::fromJSON(serializeObj(obj), simplifyVector = FALSE)
    doc$fields$ftindex$columns$G1 <- jsonEncodeValue("x")
    doc$fields$ftindex$types$G1 <- "character"
    expect_error(deserializeObj(rejson(doc)), "Bad type for additional column")

    # group-keyed tables require a 'group' column with known groups
    doc <- jsonlite::fromJSON(serializeObj(obj), simplifyVector = FALSE)
    doc$fields$groupQualities <- jsonEncodeValue(data.table::data.table(score = 1))
    expect_error(deserializeObj(rejson(doc)), "Missing required column 'group'")
    doc <- jsonlite::fromJSON(serializeObj(obj), simplifyVector = FALSE)
    doc$fields$groupQualities <- jsonEncodeValue(data.table::data.table(group = "G9", score = 1))
    expect_error(deserializeObj(rejson(doc)), "Unknown feature group")

    # concentrations: extra columns must be analysis names or metadata columns
    doc <- jsonlite::fromJSON(serializeObj(obj), simplifyVector = FALSE)
    doc$fields$concentrations <- jsonEncodeValue(data.table::data.table(group = "G1", bogus = 1))
    expect_error(deserializeObj(rejson(doc)), "not an analysis or metadata column")
    doc <- jsonlite::fromJSON(serializeObj(obj), simplifyVector = FALSE)
    doc$fields$concentrations <- jsonEncodeValue(data.table::data.table(group = "G1", type = "suspect",
                                                                         a = 0.5))
    expect_s4_class(deserializeObj(rejson(doc)), "featureGroupsOpenMS")

    # screenInfo requires a character 'group' column with known groups
    sObj <- makeMinimalFGroups(featureGroupsScreening,
                               screenInfo = data.table::data.table(group = "G1", name = "A", d_mz = 0.1))
    doc <- jsonlite::fromJSON(serializeObj(sObj), simplifyVector = FALSE)
    doc$fields$screenInfo <- jsonEncodeValue(data.table::data.table(name = "A"))
    expect_error(deserializeObj(rejson(doc)), "Missing required column 'group'")
    doc <- jsonlite::fromJSON(serializeObj(sObj), simplifyVector = FALSE)
    doc$fields$screenInfo <- jsonEncodeValue(data.table::data.table(group = "G7", name = "A"))
    expect_error(deserializeObj(rejson(doc)), "Unknown feature group")

    # screening-set: "-<set>" suffixed screenInfo columns must refer to a known set
    ai <- data.table::data.table(analysis = "a", replicate = "r1", blank = "", set = "S1")
    ft <- makeFeatTab()
    featSet <- featuresSet(analysisInfo = ai, features = list(a = ft), featureQualityNames = character(),
                           hasIMS = FALSE, fromIMS = FALSE, algorithm = "openms-set")
    ssObj <- featureGroupsScreeningSet(
        groups = data.table::data.table(G1 = 3), groupInfo = data.table::data.table(group = "G1", ret = 2, mz = 1),
        features = featSet, ftindex = data.table::data.table(G1 = 1L), groupAlgo = "openms", groupArgs = list(),
        groupVerbose = FALSE,
        screenInfo = data.table::data.table(group = "G1", name = "A", formRank = 1, formRank_S1 = 2))
    out <- deserializeObj(serializeObj(ssObj))
    expect_identical(out@screenInfo$formRank_S1, 2)
    doc <- jsonlite::fromJSON(serializeObj(ssObj), simplifyVector = FALSE)
    doc$fields$screenInfo$columns$`formRank-S9` <- jsonEncodeValue(3)
    doc$fields$screenInfo$names <- c(doc$fields$screenInfo$names, "formRank-S9")
    doc$fields$screenInfo$types$`formRank-S9` <- "double"
    expect_error(deserializeObj(rejson(doc)), "Unknown set suffix")

    # tampering must also fail at encode time (in-memory object with mismatched groups names)
    bad <- makeMinimalFGroups(featureGroupsOpenMS)
    setnames(bad@groups, "G1", "G2")
    expect_error(serializeObj(bad), "do not match the feature groups")
})

test_that("mandatory columns are enforced for non-empty tables but not for empty ones", {
    rejson <- function(doc) jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null")
    dropCol <- function(doc, field, col) # remove a column from an encoded table field
    {
        idx <- match(col, doc$fields[[field]]$names)
        doc$fields[[field]]$names <- doc$fields[[field]]$names[-idx]
        doc$fields[[field]]$columns <- doc$fields[[field]]$columns[-idx]
        doc$fields[[field]]$types <- doc$fields[[field]]$types[-idx]
        doc
    }

    # features: analysisInfo requires analysis, replicate and blank in a non-empty table
    obj <- featuresOpenMS(analysisInfo = data.table::data.table(analysis = "a", replicate = "r1", blank = ""),
                          features = list(a = makeFeatTab()),
                          featureQualityNames = character(), hasIMS = FALSE, fromIMS = FALSE)
    doc <- dropCol(jsonlite::fromJSON(serializeObj(obj), simplifyVector = FALSE), "analysisInfo", "replicate")
    expect_error(deserializeObj(rejson(doc)), "Missing required column 'replicate'")

    # featureGroups: groupInfo requires group, ret and mz in a non-empty table
    fg <- makeMinimalFGroups(featureGroupsOpenMS)
    doc <- dropCol(jsonlite::fromJSON(serializeObj(fg), simplifyVector = FALSE), "groupInfo", "ret")
    expect_error(deserializeObj(rejson(doc)), "Missing required column 'ret'")

    # group-keyed tables require 'group' when non-empty
    doc <- jsonlite::fromJSON(serializeObj(fg), simplifyVector = FALSE)
    doc$fields$annotations <- jsonEncodeValue(data.table::data.table(adduct = "[M+H]+"))
    expect_error(deserializeObj(rejson(doc)), "Missing required column 'group'")

    # screenInfo requires group and name
    sObj <- makeMinimalFGroups(featureGroupsScreening,
                               screenInfo = data.table::data.table(group = "G1", name = "A", d_mz = 0.1))
    doc <- dropCol(jsonlite::fromJSON(serializeObj(sObj), simplifyVector = FALSE), "screenInfo", "name")
    expect_error(deserializeObj(rejson(doc)), "Missing required column 'name'")

    # groupInfoSIR requires 'group' when non-empty
    sirObj <- makeMinimalFGroups(featureGroupsSIRIUS,
                                 groupInfoSIR = data.table::data.table(group = "G1", SIRAlignedFeatureID = "s1"))
    doc <- dropCol(jsonlite::fromJSON(serializeObj(sirObj), simplifyVector = FALSE), "groupInfoSIR", "group")
    expect_error(deserializeObj(rejson(doc)), "Missing required column 'group'")

    # zero-column tables stay valid (empty objects hold empty data.tables)
    emptyFeat <- featuresOpenMS(analysisInfo = data.table::data.table(), features = list(),
                                featureQualityNames = character(), hasIMS = FALSE, fromIMS = FALSE)
    # empty per-analysis tables (zero rows but with the mandatory columns) are fine too
    emptyFeat2 <- featuresOpenMS(analysisInfo = data.table::data.table(analysis = "a", replicate = "r1", blank = ""),
                                 features = list(a = makeFeatTab()[0]),
                                 featureQualityNames = character(), hasIMS = FALSE, fromIMS = FALSE)
    expect_s4_class(deserializeObj(serializeObj(emptyFeat2)), "featuresOpenMS")
    emptyFG <- featureGroupsOpenMS(groups = data.table::data.table(), groupInfo = data.table::data.table(),
                                   features = emptyFeat, ftindex = data.table::data.table())
    expect_s4_class(deserializeObj(serializeObj(emptyFG)), "featureGroupsOpenMS")

    # encode-time enforcement: in-memory object with a non-empty groupInfo lacking 'ret' fails at serializeObj
    bad <- makeMinimalFGroups(featureGroupsOpenMS)
    bad@groupInfo <- bad@groupInfo[, .(group, mz)]
    expect_error(serializeObj(bad), "Missing required column 'ret'")
})

test_that("features slot requires the full core feature table columns", {
    rejson <- function(doc) jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null")
    dropTabCol <- function(doc, col) # remove a column from the first encoded feature table
    {
        idx <- match(col, doc$fields$features[[1]]$names)
        doc$fields$features[[1]]$names <- doc$fields$features[[1]]$names[-idx]
        doc$fields$features[[1]]$columns <- doc$fields$features[[1]]$columns[-idx]
        doc$fields$features[[1]]$types <- doc$fields$features[[1]]$types[-idx]
        doc
    }
    obj <- makeMinimalFeatures(featuresOpenMS)

    # each core column is mandatory in a non-empty feature table
    for (col in c("ID", "ret", "retmin", "retmax", "mz", "mzmin", "mzmax", "intensity", "area"))
    {
        doc <- dropTabCol(jsonlite::fromJSON(serializeObj(obj), simplifyVector = FALSE), col)
        expect_error(deserializeObj(rejson(doc)), paste0("Missing required column '", col, "'"), info = col)
    }

    # ID must be character: an integer ID is rejected
    doc <- jsonlite::fromJSON(serializeObj(obj), simplifyVector = FALSE)
    doc$fields$features[[1]]$columns$ID <- jsonEncodeValue(1L)
    doc$fields$features[[1]]$types$ID <- "integer"
    expect_error(deserializeObj(rejson(doc)), "Bad declared type for column 'ID'")

    # but a wrong type for a double column fails
    doc <- jsonlite::fromJSON(serializeObj(obj), simplifyVector = FALSE)
    doc$fields$features[[1]]$columns$area <- jsonEncodeValue("x")
    doc$fields$features[[1]]$types$area <- "character"
    expect_error(deserializeObj(rejson(doc)), "Bad declared type for column 'area'")

    # feature table names must match the analyses in analysisInfo
    doc <- jsonlite::fromJSON(serializeObj(obj), simplifyVector = FALSE)
    names(doc$fields$features) <- "b"
    expect_error(deserializeObj(rejson(doc)), "do not match the analyses")

    # encode-time: in-memory object with mismatched feature list names fails at serializeObj
    bad <- makeMinimalFeatures(featuresOpenMS)
    names(bad@features) <- "b"
    expect_error(serializeObj(bad), "do not match the analyses")

    # an empty feature table (zero rows, mandatory columns present) is valid
    emptyTab <- featuresOpenMS(analysisInfo = data.table::data.table(analysis = "a", replicate = "r1", blank = ""),
                               features = list(a = makeFeatTab()[0]),
                               featureQualityNames = character(), hasIMS = FALSE, fromIMS = FALSE)
    expect_s4_class(deserializeObj(serializeObj(emptyTab)), "featuresOpenMS")
})
