test_that("production serialize/deserialize preserves typed missing and NULL values", {
    ai <- data.table::data.table(analysis = "a", replicate = NA_character_, optional = list(NULL))
    ft <- data.table::data.table(mz = NA_real_, ret = NA_real_, intensity = NA_real_,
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
                           analysisInfo = jsonEncodeValue(data.table::data.table(analysis = character())),
                           algorithm = jsonEncodeValue("openms"))), auto_unbox = TRUE)),
        "Serialized class cannot be instantiated: features")

    obj <- featuresOpenMS(analysisInfo = data.table::data.table(analysis = "a"),
                          features = list(a = data.table::data.table(mz = 1, ret = 2, intensity = 3)),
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
    obj <- featuresOpenMS(analysisInfo = data.table::data.table(analysis = "a"),
                          features = list(a = data.table::data.table(mz = 1, ret = 2, intensity = 3)),
                          featureQualityNames = character(), hasIMS = FALSE, fromIMS = FALSE)
    doc <- jsonlite::fromJSON(serializeObj(obj), simplifyVector = FALSE)
    doc$fields$analysisInfo <- jsonEncodeValue(data.table::data.table(analysis = 1L))
    expect_error(deserializeObj(jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null")), "Bad declared type")
    doc <- jsonlite::fromJSON(serializeObj(obj), simplifyVector = FALSE)
    doc$fields$featureQualityNames <- NULL
    expect_no_error(deserializeObj(jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null")))
})

test_that("additional feature columns and empty typed tables survive", {
    obj <- featuresOpenMS(analysisInfo = data.table::data.table(analysis = "a"),
                          features = list(a = data.table::data.table(mz = double(), ret = double(), intensity = double(), extra = integer())),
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
    ai <- data.table::data.table(analysis = "a")
    ft <- data.table::data.table(mz = 1, ret = 2, intensity = 3)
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
    ai <- data.table::data.table(analysis = "a", set = "S1")
    ft <- data.table::data.table(mz = 1, ret = 2, intensity = 3)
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

test_that("serialization checks versions and required feature columns", {
    expect_error(deserializeObj('{"class":"featuresOpenMS","version":99,"fields":{}}'), "version")
    obj <- featuresOpenMS(analysisInfo = data.table::data.table(analysis = "a"),
                          features = list(a = data.table::data.table(mz = 1, ret = 2, intensity = 3)),
                          featureQualityNames = character(), hasIMS = FALSE, fromIMS = FALSE)
    doc <- jsonlite::fromJSON(serializeObj(obj), simplifyVector = FALSE)
    doc$fields$analysisInfo <- jsonEncodeValue(data.table::data.table(replicate = "r"))
    expect_error(deserializeObj(jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null")), "Missing required column")
    doc <- jsonlite::fromJSON(serializeObj(obj), simplifyVector = FALSE)
    doc$fields$features[[1]] <- jsonEncodeValue(data.table::data.table(ret = 2, intensity = 3))
    expect_error(deserializeObj(jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null")), "Missing required column 'mz'")
    doc <- jsonlite::fromJSON(serializeObj(obj), simplifyVector = FALSE)
    doc$fields$features[[1]] <- jsonEncodeValue(data.table::data.table(mz = 1L, ret = 2, intensity = 3))
    expect_error(deserializeObj(jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null")), "Bad declared type for column 'mz'")
})
