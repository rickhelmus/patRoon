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
    expect_true(all(c("algorithm", "features", "analysisInfo") %in% names(sch$fields)))
    expect_true(all(c("mz", "ret", "intensity") %in% names(sch$tables$features$columns)))
    expect_true(sch$tables$features$additional)
    expect_error(serializationSchema("param"), "Unsupported serialized class")
})

test_that("all concrete features classes are registered", {
    classes <- c("featuresOpenMS", "featuresXCMS3", "featuresXCMS", "featuresBruker", "featuresBrukerTASQ",
                 "featuresEnviPick", "featuresKPIC2", "featuresPiek", "featuresSAFD", "featuresSIRIUS",
                 "featuresTable", "featuresFromFeatGroups", "featuresConsensus", "featuresSet", "featuresUnset")
    for (cls in classes)
    {
        expect_true(is.list(serializationSchema(cls)), info = cls)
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
    doc$fields$features$class <- "param"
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

# minimal but schema-complete components fixtures
makeCompTab <- function(...) data.table::data.table(group = "G1", ret = 2, mz = 100, intensity = 5, ...)
makeCompInfo <- function(...) data.table::data.table(name = "CMP1", size = 1L, ...)

makeBaseComponents <- function(components = list(CMP1 = makeCompTab()), componentInfo = makeCompInfo(),
                               algorithm = "none")
{
    list(components = components, componentInfo = componentInfo, algorithm = algorithm)
}

# componentsFeatures/componentsClust subclasses require non-slot init args, so construct via their empty path
# and set the data slots afterwards (same pattern as the serConstrBypassInit codec)
makeFeatBasedComp <- function(gen, base = makeBaseComponents(), extra = list())
{
    obj <- do.call(gen, c(list(fGroups = list(), minSize = 1L, absMzDev = 0, relMinAdductAbundance = 0,
                               adductConflictsUsePref = FALSE, NMConflicts = character(),
                               prefAdducts = character()), extra))
    obj@components <- base$components
    obj@componentInfo <- base$componentInfo
    obj@featureComponents <- list()
    obj
}

makeClustComp <- function(gen, algo, base = makeBaseComponents(), extra = list())
{
    obj <- do.call(gen, c(list(distm = NULL, method = "complete", gInfo = data.table::data.table(),
                               properties = list(), maxTreeHeight = 0, deepSplit = 0, minModuleSize = 1L,
                               algorithm = algo), extra))
    obj@components <- base$components
    obj@componentInfo <- base$componentInfo
    obj@altered <- FALSE
    obj
}

test_that("all concrete components classes are registered (base/intermediate stay non-instantiable)", {
    classes <- c("componentsRC", "componentsCamera", "componentsOpenMS", "componentsCliqueMS",
                 "componentsIntClust", "componentsSpecClust", "componentsTPs", "componentsNet",
                 "componentsSet", "componentsUnset", "componentsNetSet", "componentsNetUnset")
    for (cls in classes)
    {
        expect_true(is.list(serializationSchema(cls)), info = cls)
        expect_true(checkmate::testFunction(.serializationRegistry[[cls]]$construct), info = cls)
        sch <- serializationSchema(cls)
        expect_true(all(c("components", "componentInfo", "algorithm") %in% names(sch$fields)), info = cls)
    }
    expect_null(.serializationRegistry$components$construct)
    expect_null(.serializationRegistry$componentsFeatures$construct)
    expect_null(.serializationRegistry$componentsClust$construct)
    expect_error(serializationSchema("workflowStep"), "Unsupported serialized class")
})

test_that("fixed-algorithm components classes round-trip with algorithm restored", {
    hc <- stats::hclust(stats::dist(matrix(1:4, 2, 2)))
    rc <- componentsRC(components = makeBaseComponents()$components, componentInfo = makeCompInfo(), RC = hc)
    out <- deserializeObj(serializeObj(rc))
    expect_s4_class(out, "componentsRC")
    expect_identical(algorithm(out), "ramclustr")
    expect_identical(out@components, rc@components)
    expect_identical(out@componentInfo, rc@componentInfo)
    expect_s3_class(out@RC, "hclust")
    expect_identical(out@RC$order, hc$order)

    s4 <- methods::setClass("dummyCompBlob", slots = c(v = "numeric"))()
    s4@v <- 11
    cam <- componentsCamera(components = makeBaseComponents()$components, componentInfo = makeCompInfo(), xsa = s4)
    out <- deserializeObj(serializeObj(cam))
    expect_s4_class(out, "componentsCamera")
    expect_identical(algorithm(out), "camera")
    expect_s4_class(out@xsa, "dummyCompBlob")
    expect_identical(out@xsa@v, 11)

    # opaque blob omitted from JSON -> NULL slot; opaqueBlobs=FALSE -> NULL slot
    doc <- jsonlite::fromJSON(serializeObj(cam), simplifyVector = FALSE)
    doc$fields$xsa <- NULL
    out <- deserializeObj(jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null"))
    expect_null(out@xsa)
    expect_identical(algorithm(out), "camera")
    out <- deserializeObj(serializeObj(cam, opaqueBlobs = FALSE))
    expect_null(out@xsa)

    tps <- componentsTPs(components = makeBaseComponents()$components, componentInfo = makeCompInfo(),
                         fromTPs = TRUE, parentsFromScreening = FALSE, TPsFromScreening = TRUE)
    out <- deserializeObj(serializeObj(tps))
    expect_s4_class(out, "componentsTPs")
    expect_identical(algorithm(out), "tp")
    expect_true(out@fromTPs)
    expect_false(out@parentsFromScreening)
    expect_true(out@TPsFromScreening)

    # the TPs-specific logical fields are mandatory: removing one from the JSON must fail
    doc <- jsonlite::fromJSON(serializeObj(tps), simplifyVector = FALSE)
    doc$fields$fromTPs <- NULL
    expect_error(deserializeObj(jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null")),
                 "Missing required serialized field")
    doc <- jsonlite::fromJSON(serializeObj(tps), simplifyVector = FALSE)
    doc$fields$TPsFromScreening <- jsonEncodeValue("yes")
    expect_error(deserializeObj(jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null")),
                 "Invalid value for declared field 'TPsFromScreening'")
})

test_that("feature-based components classes round-trip through the bypass-init construct", {
    om <- makeFeatBasedComp(componentsOpenMS)
    out <- deserializeObj(serializeObj(om))
    expect_s4_class(out, "componentsOpenMS")
    expect_identical(algorithm(out), "openms")
    expect_identical(out@components, om@components)
    expect_identical(out@componentInfo, om@componentInfo)
    expect_identical(out@featureComponents, om@featureComponents)

    cl <- makeFeatBasedComp(componentsCliqueMS, extra = list(cliques = list(a = 1L)))
    out <- deserializeObj(serializeObj(cl))
    expect_s4_class(out, "componentsCliqueMS")
    expect_identical(algorithm(out), "cliquems")
    expect_identical(out@cliques, list(a = 1L))
})

test_that("cluster-based components classes round-trip with opaque slots and tables", {
    dm <- stats::dist(matrix(1:4, 2, 2))
    hc <- stats::hclust(dm)
    base <- makeBaseComponents()
    ic <- makeClustComp(componentsIntClust, "intclust", extra = list(clusterm = matrix(1:4, 2, 2)))
    ic@distm <- dm
    ic@clust <- hc
    ic@cutClusters <- c(1, 2)
    ic@gInfo <- data.table::data.table(group = "G1", ret = 2, mz = 100)
    ic@properties <- list(metric = "euclidean")
    out <- deserializeObj(serializeObj(ic))
    expect_s4_class(out, "componentsIntClust")
    expect_identical(algorithm(out), "intclust")
    expect_identical(out@clusterm, ic@clusterm) # matrix via opaque blob
    expect_s3_class(out@distm, "dist")
    expect_s3_class(out@clust, "hclust")
    expect_identical(out@cutClusters, c(1, 2))
    expect_identical(out@gInfo, ic@gInfo)
    expect_identical(out@properties, ic@properties)
    expect_false(out@altered)
    expect_identical(out@components, base$components)

    sp <- makeClustComp(componentsSpecClust, "specclust")
    out <- deserializeObj(serializeObj(sp))
    expect_s4_class(out, "componentsSpecClust")
    expect_identical(algorithm(out), "specclust")
})

# minimal but schema-complete feature component fixture for componentsNet (per analysis: list of component tables)
makeNetFeatComp <- function(...) list(list(data.table::data.table(group = "G1", degree = 0, corMin = NA_real_,
                                                                 corMax = NA_real_, corMean = NA_real_, ...)))

test_that("componentsNet and set/unset components classes round-trip incl. nested setObjects", {
    base <- makeBaseComponents()
    net <- do.call(componentsNet, list(components = base$components, componentInfo = base$componentInfo,
                                       algorithm = "net", featureComponents = list(a = makeNetFeatComp()[[1]]),
                                       featureGraphs = list(), annotationObjects = list()))
    out <- deserializeObj(serializeObj(net))
    expect_s4_class(out, "componentsNet")
    expect_identical(algorithm(out), "net")
    expect_identical(out@featureComponents, net@featureComponents)

    # featureComponents is mandatory: removing it from the JSON must fail
    doc <- jsonlite::fromJSON(serializeObj(net), simplifyVector = FALSE)
    doc$fields$featureComponents <- NULL
    expect_error(deserializeObj(jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null")),
                 "Missing required serialized field")
    # a feature component table without the mandatory columns must fail
    doc <- jsonlite::fromJSON(serializeObj(net), simplifyVector = FALSE)
    doc$fields$featureComponents$a[[1]]$columns$degree <- jsonEncodeValue(1)
    doc$fields$featureComponents$a[[1]]$names <- setdiff(doc$fields$featureComponents$a[[1]]$names, "degree")
    doc$fields$featureComponents$a[[1]]$columns <- doc$fields$featureComponents$a[[1]]$columns[names(doc$fields$featureComponents$a[[1]]$columns) != "degree"]
    doc$fields$featureComponents$a[[1]]$types <- doc$fields$featureComponents$a[[1]]$types[names(doc$fields$featureComponents$a[[1]]$types) != "degree"]
    expect_error(deserializeObj(jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null")),
                 "Missing required column 'degree'")

    cu <- do.call(componentsUnset, list(components = base$components, componentInfo = base$componentInfo,
                                        algorithm = "openms_unset"))
    out <- deserializeObj(serializeObj(cu))
    expect_s4_class(out, "componentsUnset")
    expect_identical(algorithm(out), "openms_unset")

    cs <- do.call(componentsSet, list(components = base$components, componentInfo = base$componentInfo,
                                      algorithm = "openms-set", setObjects = list(S1 = cu)))
    out <- deserializeObj(serializeObj(cs))
    expect_s4_class(out, "componentsSet")
    expect_identical(algorithm(out), "openms-set")
    expect_named(out@setObjects, "S1")
    expect_s4_class(out@setObjects$S1, "componentsUnset")
    expect_identical(algorithm(out@setObjects$S1), "openms_unset")
    expect_identical(out@setObjects$S1@components, cu@components)

    nu <- do.call(componentsNetUnset, list(components = base$components, componentInfo = base$componentInfo,
                                           algorithm = "net_unset", featureComponents = list(a = makeNetFeatComp()[[1]]),
                                           featureGraphs = list(), annotationObjects = list()))
    out <- deserializeObj(serializeObj(nu))
    expect_s4_class(out, "componentsNetUnset")
    expect_identical(algorithm(out), "net_unset")

    ns <- do.call(componentsNetSet, list(components = base$components, componentInfo = base$componentInfo,
                                         algorithm = "net-set", setObjects = list(S1 = nu)))
    out <- deserializeObj(serializeObj(ns))
    expect_s4_class(out, "componentsNetSet")
    expect_identical(algorithm(out), "net-set")
    expect_s4_class(out@setObjects$S1, "componentsNetUnset")
    expect_identical(algorithm(out@setObjects$S1), "net_unset")

    # tampering a nested setObjects class must fail through the registry
    doc <- jsonlite::fromJSON(serializeObj(cs), simplifyVector = FALSE)
    doc$fields$setObjects$S1$class <- "param"
    expect_error(deserializeObj(jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null")),
                 "Unsupported serialized class")
})

test_that("components table validation enforces mandatory columns and name consistency", {
    rejson <- function(doc) jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null")
    dropCol <- function(doc, field, col)
    {
        idx <- match(col, doc$fields[[field]]$names)
        doc$fields[[field]]$names <- doc$fields[[field]]$names[-idx]
        doc$fields[[field]]$columns <- doc$fields[[field]]$columns[-idx]
        doc$fields[[field]]$types <- doc$fields[[field]]$types[-idx]
        doc
    }
    dropTabCol <- function(doc, col) # remove a column from the first encoded component table
    {
        idx <- match(col, doc$fields$components[[1]]$names)
        doc$fields$components[[1]]$names <- doc$fields$components[[1]]$names[-idx]
        doc$fields$components[[1]]$columns <- doc$fields$components[[1]]$columns[-idx]
        doc$fields$components[[1]]$types <- doc$fields$components[[1]]$types[-idx]
        doc
    }

    obj <- componentsTPs(components = makeBaseComponents()$components, componentInfo = makeCompInfo(),
                         fromTPs = FALSE, parentsFromScreening = FALSE, TPsFromScreening = FALSE)

    # componentInfo requires name and size in a non-empty table
    doc <- dropCol(jsonlite::fromJSON(serializeObj(obj), simplifyVector = FALSE), "componentInfo", "name")
    expect_error(deserializeObj(rejson(doc)), "Missing required column 'name' in componentInfo")
    doc <- dropCol(jsonlite::fromJSON(serializeObj(obj), simplifyVector = FALSE), "componentInfo", "size")
    expect_error(deserializeObj(rejson(doc)), "Missing required column 'size'")
    # wrong type for size
    doc <- jsonlite::fromJSON(serializeObj(obj), simplifyVector = FALSE)
    doc$fields$componentInfo$columns$size <- jsonEncodeValue("x")
    doc$fields$componentInfo$types$size <- "character"
    expect_error(deserializeObj(rejson(doc)), "Bad declared type for column 'size'")

    # component tables require a 'group' column when non-empty
    doc <- dropTabCol(jsonlite::fromJSON(serializeObj(obj), simplifyVector = FALSE), "group")
    expect_error(deserializeObj(rejson(doc)), "Missing required column 'group'")

    # component list names must match componentInfo$name
    doc <- jsonlite::fromJSON(serializeObj(obj), simplifyVector = FALSE)
    names(doc$fields$components) <- "CMP2"
    expect_error(deserializeObj(rejson(doc)), "do not match the component names")

    # encode-time: in-memory object with mismatched component names fails at serializeObj
    bad <- componentsTPs(components = list(CMP2 = makeCompTab()), componentInfo = makeCompInfo(),
                         fromTPs = FALSE, parentsFromScreening = FALSE, TPsFromScreening = FALSE)
    expect_error(serializeObj(bad), "do not match the component names")

    # empty components object (zero-column tables) stays valid
    empty <- componentsUnset(algorithm = "none_unset", components = list(), componentInfo = data.table::data.table())
    expect_s4_class(deserializeObj(serializeObj(empty)), "componentsUnset")
})

# ---- MSPeakLists / formulas / compounds (annotation) classes ----

makePLTab <- function(...) data.table::data.table(ID = 1:2, mz = c(100, 101), intensity = c(10, 5),
                                                  precursor = c(TRUE, FALSE), ...)
makePL <- function() list(a = list(G1 = list(MS = makePLTab(), MSMS = makePLTab())))
# averaged peak lists are nested one level less than peakLists: list(group -> list(MS/MSMS -> table))
makeAvgPL <- function() list(G1 = list(MS = makePLTab()))
makeFragInfo <- function() list(data.table::data.table(PLID = 1L))
makeAnnTab <- function(...) data.table::data.table(UID = "C2H6O", neutral_formula = "C2H6O", score = 0.9,
                                                    annSim = 0.8, fragInfo = makeFragInfo(), ...)
makeCompAnnTab <- function(...) data.table::data.table(UID = "X", InChIKey1 = "X", score = 0.5, annSim = 0.7,
                                                        fragInfo = makeFragInfo(), identifier = "1",
                                                        SMILES = "C", neutral_formula = "CH4",
                                                        compoundName = "methane", ...)

test_that("all concrete MSPeakLists/formulas/compounds classes are registered", {
    classes <- c("MSPeakLists", "MSPeakListsSet", "MSPeakListsUnset",
                 "formulas", "formulasConsensus", "formulasSIRIUS", "formulasSet", "formulasConsensusSet",
                 "formulasUnset", "compounds", "compoundsConsensus", "compoundsMF", "compoundsSIRIUS",
                 "compoundsSet", "compoundsConsensusSet", "compoundsUnset", "compoundsCluster")
    for (cls in classes)
    {
        expect_true(is.list(serializationSchema(cls)), info = cls)
        expect_true(checkmate::testFunction(.serializationRegistry[[cls]]$construct), info = cls)
    }
    expect_null(.serializationRegistry$featureAnnotations$construct) # virtual base stays non-instantiable
    expect_error(serializationSchema("featureGroupsIMS"), "Unsupported serialized class") # unrelated class still rejected
})

test_that("MSPeakLists classes round-trip incl. nested peak list tables and algorithm", {
    pl <- MSPeakLists(peakLists = makePL(), metadata = list(), averagedPeakLists = makeAvgPL(),
                      avgPeakListArgs = list(clusterMzWindow = 0.01), origFGNames = "G1", algorithm = "patroon",
                      doAverage = FALSE)
    out <- deserializeObj(serializeObj(pl))
    expect_s4_class(out, "MSPeakLists")
    expect_identical(algorithm(out), "patroon")
    expect_identical(out@peakLists, pl@peakLists)
    expect_identical(out@averagedPeakLists, pl@averagedPeakLists)
    expect_identical(out@origFGNames, "G1")

    ai <- data.table::data.table(analysis = "a", replicate = "r1", blank = "")
    mspl <- MSPeakLists(peakLists = makePL(), metadata = list(), averagedPeakLists = makeAvgPL(),
                        avgPeakListArgs = list(), origFGNames = "G1", algorithm = "mzr_unset", doAverage = FALSE)
    pls <- MSPeakListsSet(setObjects = list(S1 = mspl), analysisInfo = ai, peakLists = makePL(),
                          metadata = list(), averagedPeakLists = makeAvgPL(), avgPeakListArgs = list(),
                          origFGNames = "G1", algorithm = "mzr-set", doAverage = FALSE)
    # setObjects is mandatory now: removing it must fail
    doc <- jsonlite::fromJSON(serializeObj(pls), simplifyVector = FALSE)
    doc$fields$setObjects <- NULL
    expect_error(deserializeObj(jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null")),
                 "Missing required serialized field")
    out <- deserializeObj(serializeObj(pls))
    expect_s4_class(out, "MSPeakListsSet")
    expect_identical(algorithm(out), "mzr-set")
    expect_identical(out@analysisInfo, ai)
    expect_named(out@setObjects, "S1")
    expect_s4_class(out@setObjects$S1, "MSPeakLists")
    expect_identical(algorithm(out@setObjects$S1), "mzr_unset")
    expect_identical(out@setObjects$S1@peakLists, mspl@peakLists)

    plu <- MSPeakListsUnset(peakLists = makePL(), metadata = list(), averagedPeakLists = makeAvgPL(),
                            avgPeakListArgs = list(), origFGNames = "G1", algorithm = "patroon_unset",
                            doAverage = FALSE)
    out <- deserializeObj(serializeObj(plu))
    expect_s4_class(out, "MSPeakListsUnset")
    expect_identical(algorithm(out), "patroon_unset")
})

test_that("MSPeakLists validation checks nested keys and peak list columns", {
    rejson <- function(doc) jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null")
    pl <- MSPeakLists(peakLists = makePL(), metadata = list(), averagedPeakLists = makeAvgPL(),
                      avgPeakListArgs = list(), origFGNames = "G1", algorithm = "patroon", doAverage = FALSE)

    # unknown analysis name (checked against analysisInfo in MSPeakListsSet)
    ai <- data.table::data.table(analysis = "a", replicate = "r1", blank = "")
    pls <- MSPeakListsSet(setObjects = list(), analysisInfo = ai, peakLists = makePL(), metadata = list(),
                          averagedPeakLists = makeAvgPL(), avgPeakListArgs = list(), origFGNames = "G1",
                          algorithm = "patroon-set", doAverage = FALSE)
    doc <- jsonlite::fromJSON(serializeObj(pls), simplifyVector = FALSE)
    names(doc$fields$peakLists) <- "b"
    expect_error(deserializeObj(rejson(doc)), "Unknown analysis name")

    # unknown feature group name
    doc <- jsonlite::fromJSON(serializeObj(pl), simplifyVector = FALSE)
    names(doc$fields$peakLists$a) <- "G9"
    expect_error(deserializeObj(rejson(doc)), "Unknown feature group name")

    # unknown peak list type
    doc <- jsonlite::fromJSON(serializeObj(pl), simplifyVector = FALSE)
    names(doc$fields$peakLists$a$G1) <- c("MS", "MS3")
    expect_error(deserializeObj(rejson(doc)), "Unknown peak list type")

    # averagedPeakLists is group-level: unknown group and unknown type are checked at that level
    doc <- jsonlite::fromJSON(serializeObj(pl), simplifyVector = FALSE)
    names(doc$fields$averagedPeakLists) <- "G9"
    expect_error(deserializeObj(rejson(doc)), "Unknown feature group name")
    doc <- jsonlite::fromJSON(serializeObj(pl), simplifyVector = FALSE)
    names(doc$fields$averagedPeakLists$G1) <- "MS3"
    expect_error(deserializeObj(rejson(doc)), "Unknown peak list type")

    # averagedPeakLists with an extra analysis level is rejected by the field type check
    doc <- jsonlite::fromJSON(serializeObj(pl), simplifyVector = FALSE)
    doc$fields$averagedPeakLists <- list(a = doc$fields$averagedPeakLists)
    expect_error(deserializeObj(rejson(doc)), "Invalid value for declared field 'averagedPeakLists'")

    # missing mz column in an innermost peak list table
    dropInnerCol <- function(doc, mode, col)
    {
        idx <- match(col, doc$fields$peakLists$a$G1[[mode]]$names)
        doc$fields$peakLists$a$G1[[mode]]$names <- doc$fields$peakLists$a$G1[[mode]]$names[-idx]
        doc$fields$peakLists$a$G1[[mode]]$columns <- doc$fields$peakLists$a$G1[[mode]]$columns[-idx]
        doc$fields$peakLists$a$G1[[mode]]$types <- doc$fields$peakLists$a$G1[[mode]]$types[-idx]
        doc
    }
    for (col in c("mz", "precursor", "ID", "intensity"))
    {
        doc <- dropInnerCol(jsonlite::fromJSON(serializeObj(pl), simplifyVector = FALSE), "MS", col)
        expect_error(deserializeObj(rejson(doc)), paste0("Missing required column '", col, "'"), info = col)
    }

    # empty MSPeakLists object stays valid
    empty <- MSPeakLists(peakLists = list(), metadata = list(), averagedPeakLists = list(), avgPeakListArgs = list(),
                         origFGNames = character(), algorithm = "patroon", doAverage = FALSE)
    expect_s4_class(deserializeObj(serializeObj(empty)), "MSPeakLists")
})

test_that("formulas classes round-trip incl. featureFormulas and nested setObjects", {
    rejson <- function(doc) jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null")
    ann <- list(G1 = makeAnnTab())
    f <- formulas(groupAnnotations = ann,
                  featureFormulas = list(a = list(G1 = makeAnnTab())),
                  scoreTypes = "score", scoreRanges = list(G1 = list(score = c(0, 1))), algorithm = "genform",
                  specSimParams = NULL, MSPeakLists = NULL)
    out <- deserializeObj(serializeObj(f))
    expect_s4_class(out, "formulas")
    expect_identical(algorithm(out), "genform")
    expect_identical(out@groupAnnotations, f@groupAnnotations)
    expect_identical(out@featureFormulas, f@featureFormulas)
    expect_identical(out@scoreRanges, f@scoreRanges)

    fc <- formulasConsensus(groupAnnotations = ann, featureFormulas = list(), scoreTypes = "score",
                            scoreRanges = list(G1 = list(score = c(0, 1))), mergedConsensusNames = "G1",
                            algorithm = "genform-consensus", specSimParams = NULL, MSPeakLists = NULL)
    out <- deserializeObj(serializeObj(fc))
    expect_s4_class(out, "formulasConsensus")
    expect_identical(out@mergedConsensusNames, "G1")

    fs <- formulasSIRIUS(groupAnnotations = ann, featureFormulas = list(), scoreTypes = "score",
                         scoreRanges = list(), fingerprints = list(G1 = data.table::data.table(fp = 1)),
                         MS2QuantMeta = list(), algorithm = "sirius", specSimParams = NULL, MSPeakLists = NULL)
    out <- deserializeObj(serializeObj(fs))
    expect_s4_class(out, "formulasSIRIUS")
    expect_identical(algorithm(out), "sirius")
    expect_identical(out@fingerprints, fs@fingerprints)

    fu <- formulasUnset(groupAnnotations = ann, featureFormulas = list(), scoreTypes = "score",
                        scoreRanges = list(), algorithm = "genform_unset", specSimParams = NULL, MSPeakLists = NULL)
    fset <- formulasSet(groupAnnotations = ann, featureFormulas = list(), scoreTypes = "score",
                        scoreRanges = list(), setThreshold = 0.5, setThresholdAnn = 0.2,
                        setAvgSpecificScores = TRUE, origFGNames = "G1", MS2QuantMeta = list(),
                        setObjects = list(S1 = fu), algorithm = "genform-set", specSimParams = NULL,
                        MSPeakLists = NULL)
    out <- deserializeObj(serializeObj(fset))
    expect_s4_class(out, "formulasSet")
    expect_identical(algorithm(out), "genform-set")
    expect_identical(out@setThreshold, 0.5)
    expect_s4_class(out@setObjects$S1, "formulasUnset")
    expect_identical(algorithm(out@setObjects$S1), "genform_unset")

    fcs <- formulasConsensusSet(groupAnnotations = ann, featureFormulas = list(), scoreTypes = "score",
                                scoreRanges = list(), setThreshold = 0.5, setThresholdAnn = 0.2,
                                setAvgSpecificScores = FALSE, origFGNames = "G1", MS2QuantMeta = list(),
                                mergedConsensusNames = "G1", algorithm = "genform-set-consensus",
                                specSimParams = NULL, MSPeakLists = NULL)
    out <- deserializeObj(serializeObj(fcs))
    expect_s4_class(out, "formulasConsensusSet")
    expect_identical(algorithm(out), "genform-set-consensus")
    expect_identical(out@mergedConsensusNames, "G1")

    # featureFormulas group names must exist in groupAnnotations
    doc <- jsonlite::fromJSON(serializeObj(f), simplifyVector = FALSE)
    names(doc$fields$featureFormulas$a) <- "G9"
    expect_error(deserializeObj(jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null")),
                 "not present in groupAnnotations")

    # group annotation tables require UID and neutral_formula; UID must be unique
    doc <- jsonlite::fromJSON(serializeObj(f), simplifyVector = FALSE)
    idx <- match("neutral_formula", doc$fields$groupAnnotations$G1$names)
    doc$fields$groupAnnotations$G1$names <- doc$fields$groupAnnotations$G1$names[-idx]
    doc$fields$groupAnnotations$G1$columns <- doc$fields$groupAnnotations$G1$columns[-idx]
    doc$fields$groupAnnotations$G1$types <- doc$fields$groupAnnotations$G1$types[-idx]
    expect_error(deserializeObj(jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null")),
                 "Missing required column 'neutral_formula'")

    badUID <- f
    dupTab <- data.table::rbindlist(list(badUID@groupAnnotations$G1,
                                         makeAnnTab(UID = "C2H6O", neutral_formula = "C2H6O")), fill = TRUE)
    badUID@groupAnnotations$G1 <- dupTab
    expect_error(serializeObj(badUID), "Duplicated UID")

    # missing required set field must fail
    doc <- jsonlite::fromJSON(serializeObj(fset), simplifyVector = FALSE)
    doc$fields$setThreshold <- NULL
    expect_error(deserializeObj(jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null")),
                 "Missing required serialized field")

    # annSim and fragInfo are mandatory on non-empty group annotation tables
    dropCol <- function(doc, col)
    {
        idx <- match(col, doc$fields$groupAnnotations$G1$names)
        doc$fields$groupAnnotations$G1$names <- doc$fields$groupAnnotations$G1$names[-idx]
        doc$fields$groupAnnotations$G1$columns <- doc$fields$groupAnnotations$G1$columns[-idx]
        doc$fields$groupAnnotations$G1$types <- doc$fields$groupAnnotations$G1$types[-idx]
        doc
    }
    for (col in c("annSim", "fragInfo"))
    {
        doc <- dropCol(jsonlite::fromJSON(serializeObj(f), simplifyVector = FALSE), col)
        expect_error(deserializeObj(rejson(doc)), paste0("Missing required column '", col, "'"), info = col)
    }
    # featureFormulas tables require fragInfo as well
    doc <- jsonlite::fromJSON(serializeObj(f), simplifyVector = FALSE)
    idx <- match("fragInfo", doc$fields$featureFormulas$a$G1$names)
    doc$fields$featureFormulas$a$G1$names <- doc$fields$featureFormulas$a$G1$names[-idx]
    doc$fields$featureFormulas$a$G1$columns <- doc$fields$featureFormulas$a$G1$columns[-idx]
    doc$fields$featureFormulas$a$G1$types <- doc$fields$featureFormulas$a$G1$types[-idx]
    expect_error(deserializeObj(rejson(doc)), "Missing required column 'fragInfo'")

    # set/consensus-suffixed annSim/fragInfo columns satisfy the mandatory check (formulasSet with S1)
    annSuf <- list(G1 = makeAnnTab(annSim = NULL, fragInfo = NULL, `annSim-S1` = 0.8,
                                   `fragInfo-S1` = makeFragInfo()))
    fsetSuf <- formulasSet(groupAnnotations = annSuf, featureFormulas = list(), scoreTypes = "score",
                           scoreRanges = list(), setThreshold = 0.5, setThresholdAnn = 0.2,
                           setAvgSpecificScores = TRUE, origFGNames = "G1", MS2QuantMeta = list(),
                           setObjects = list(S1 = fu), algorithm = "genform-set", specSimParams = NULL,
                           MSPeakLists = NULL)
    expect_s4_class(deserializeObj(serializeObj(fsetSuf)), "formulasSet")
})

test_that("compounds classes round-trip incl. fixed algorithm, opaque MS2QuantMeta and opaque clusters", {
    ann <- list(G1 = makeCompAnnTab())
    ms2q <- list(meta = data.table::data.table(a = 1), when = as.POSIXct("2026-01-01", tz = "UTC"))
    c <- compounds(groupAnnotations = ann, scoreTypes = "score", scoreRanges = list(G1 = list(score = c(0, 1))),
                   algorithm = "library", specSimParams = NULL, MSPeakLists = NULL, MS2QuantMeta = ms2q)
    out <- deserializeObj(serializeObj(c))
    expect_s4_class(out, "compounds")
    expect_identical(algorithm(out), "library")
    expect_identical(out@groupAnnotations, c@groupAnnotations)
    # MS2QuantMeta is opaque: round-trips losslessly via the blob sentinel
    expect_identical(out@MS2QuantMeta, ms2q)
    # opaqueBlobs=FALSE encodes it as NULL; the codec keeps the empty list slot from dummy construction
    out <- deserializeObj(serializeObj(c, opaqueBlobs = FALSE))
    expect_s4_class(out, "compounds")
    expect_identical(out@MS2QuantMeta, list())

    # group annotation tables require InChIKey1 and the generator-produced structure columns
    doc0 <- jsonlite::fromJSON(serializeObj(c), simplifyVector = FALSE)
    dropAnnCol <- function(doc, col)
    {
        idx <- match(col, doc$fields$groupAnnotations$G1$names)
        doc$fields$groupAnnotations$G1$names <- doc$fields$groupAnnotations$G1$names[-idx]
        doc$fields$groupAnnotations$G1$columns <- doc$fields$groupAnnotations$G1$columns[-idx]
        doc$fields$groupAnnotations$G1$types <- doc$fields$groupAnnotations$G1$types[-idx]
        doc
    }
    for (col in c("InChIKey1", "identifier", "SMILES", "neutral_formula", "compoundName", "annSim", "fragInfo"))
    {
        doc <- dropAnnCol(jsonlite::fromJSON(serializeObj(c), simplifyVector = FALSE), col)
        expect_error(deserializeObj(jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null")),
                     paste0("Missing required column '", col, "'"), info = col)
    }
    expect_no_error(deserializeObj(serializeObj(c))) # sanity: full table passes

    mf <- compoundsMF(groupAnnotations = ann, scoreTypes = "score", scoreRanges = list(), settings = list(a = 1),
                      specSimParams = NULL, MSPeakLists = NULL)
    out <- deserializeObj(serializeObj(mf))
    expect_s4_class(out, "compoundsMF")
    expect_identical(algorithm(out), "metfrag") # forced by initialize, restored from serialized fields
    expect_identical(out@settings, list(a = 1))

    cs <- compoundsSIRIUS(groupAnnotations = ann, scoreTypes = "score", scoreRanges = list(),
                          fingerprints = list(G1 = data.table::data.table(fp = 2)), algorithm = "sirius",
                          specSimParams = NULL, MSPeakLists = NULL)
    out <- deserializeObj(serializeObj(cs))
    expect_s4_class(out, "compoundsSIRIUS")
    expect_identical(algorithm(out), "sirius")
    expect_identical(out@fingerprints, cs@fingerprints)

    cu <- compoundsUnset(groupAnnotations = ann, scoreTypes = "score", scoreRanges = list(),
                         algorithm = "library_unset", specSimParams = NULL, MSPeakLists = NULL)
    cset <- compoundsSet(groupAnnotations = ann, scoreTypes = "score", scoreRanges = list(),
                         setThreshold = 0.5, setThresholdAnn = 0.2, setAvgSpecificScores = FALSE,
                         origFGNames = "G1", setObjects = list(S1 = cu), algorithm = "library-set",
                         specSimParams = NULL, MSPeakLists = NULL)
    out <- deserializeObj(serializeObj(cset))
    expect_s4_class(out, "compoundsSet")
    expect_identical(algorithm(out), "library-set")
    expect_s4_class(out@setObjects$S1, "compoundsUnset")
    expect_identical(algorithm(out@setObjects$S1), "library_unset")

    # tampering a nested setObjects class must fail through the registry
    doc <- jsonlite::fromJSON(serializeObj(cset), simplifyVector = FALSE)
    doc$fields$setObjects$S1$class <- "param"
    expect_error(deserializeObj(jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null")),
                 "Unsupported serialized class")

    # compoundsCluster is not a workflowStep but is serializable; hclust/dist go through opaque blobs
    dm <- stats::dist(matrix(1:4, 2, 2))
    hc <- stats::hclust(dm)
    cc <- compoundsCluster(clusters = list(G1 = hc), dists = list(G1 = dm), SMILES = list(G1 = c("C", "CC")),
                           cutClusters = list(G1 = c(1L, 2L)), properties = list(metric = "tanimoto"))
    out <- deserializeObj(serializeObj(cc))
    expect_s4_class(out, "compoundsCluster")
    expect_s3_class(out@clusters$G1, "hclust")
    expect_identical(out@clusters$G1$order, hc$order)
    expect_s3_class(out@dists$G1, "dist")
    expect_identical(out@SMILES, cc@SMILES)
    expect_identical(out@properties, cc@properties)
    # opaqueBlobs=FALSE encodes hclust/dist as NULL
    out <- deserializeObj(serializeObj(cc, opaqueBlobs = FALSE))
    expect_null(out@clusters$G1)

    # unserializable object is rejected
    expect_error(serializeObj(data.table::data.table(a = 1)), "Unsupported serialized class")
})

test_that("shared analysisInfo rule validates unique non-empty analysis names", {
    rejson <- function(doc) jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null")
    ai <- data.table::data.table(analysis = "a", replicate = "r1", blank = "")
    pls <- MSPeakListsSet(setObjects = list(), analysisInfo = ai, peakLists = list(), metadata = list(),
                          averagedPeakLists = list(), avgPeakListArgs = list(), origFGNames = character(),
                          algorithm = "patroon-set", doAverage = FALSE)
    expect_s4_class(deserializeObj(serializeObj(pls)), "MSPeakListsSet")

    # duplicated analysis name
    doc <- jsonlite::fromJSON(serializeObj(pls), simplifyVector = FALSE)
    doc$fields$analysisInfo$columns$analysis$values <- list("a", "a")
    doc$fields$analysisInfo$nrow <- 2L
    expect_error(deserializeObj(rejson(doc)), "Duplicated analysis names")

    # empty analysis name
    doc <- jsonlite::fromJSON(serializeObj(pls), simplifyVector = FALSE)
    doc$fields$analysisInfo$columns$analysis$values <- list("")
    expect_error(deserializeObj(rejson(doc)), "Empty analysis name")

    # same rule applies to the features base schema
    obj <- featuresOpenMS(analysisInfo = data.table::data.table(analysis = "a", replicate = "r1", blank = ""),
                          features = list(a = makeFeatTab()), featureQualityNames = character(), hasIMS = FALSE,
                          fromIMS = FALSE)
    doc <- jsonlite::fromJSON(serializeObj(obj), simplifyVector = FALSE)
    doc$fields$analysisInfo$columns$analysis$values <- list("a", "a")
    doc$fields$analysisInfo$nrow <- 2L
    expect_error(deserializeObj(rejson(doc)), "Duplicated analysis names")
})
