test_that("production serialize/deserialize preserves typed missing and NULL values", {
    ai <- data.table::data.table(analysis = "a", replicate = NA_character_, optional = list(NULL))
    ft <- data.table::data.table(mz = NA_real_, rt = NA_real_, intensity = NA_real_,
                                 logicalNA = NA, integerNA = NA_integer_, doubleNA = NA_real_,
                                 characterNA = NA_character_, extra = I(list(NULL, NA_integer_)))
    obj <- featuresOpenMS(analysisInfo = ai, features = list(a = ft), featureQualityNames = character(),
                         hasIMS = FALSE, fromIMS = FALSE)
    decoded <- deserializeFeatures(serializeFeatures(obj))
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
    expect_true(all(c("mz", "rt", "intensity") %in% names(sch$tables$features$columns)))
    expect_true(sch$tables$features$additional)
    expect_error(serializationSchema("featuresBruker"), "Unsupported serialized class")
})

test_that("deserialization uses each registered constructor", {
    expect_error(deserializeFeatures(jsonlite::toJSON(
        list(class = "features", version = 1L,
             fields = list(features = jsonEncodeValue(list()),
                           analysisInfo = jsonEncodeValue(data.table::data.table(analysis = character())),
                           algorithm = jsonEncodeValue("openms"))), auto_unbox = TRUE)),
        "Serialized class cannot be instantiated: features")

    obj <- featuresOpenMS(analysisInfo = data.table::data.table(analysis = "a"),
                          features = list(a = data.table::data.table(mz = 1, rt = 2, intensity = 3)),
                          featureQualityNames = character(), hasIMS = FALSE, fromIMS = FALSE)
    expect_identical(algorithm(deserializeFeatures(serializeFeatures(obj))), "openms")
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
    expect_error(deserializeFeatures(jsonlite::toJSON(base, auto_unbox = TRUE)), "Missing required")
    obj <- featuresOpenMS(analysisInfo = data.table::data.table(analysis = "a"),
                          features = list(a = data.table::data.table(mz = 1, rt = 2, intensity = 3)),
                          featureQualityNames = character(), hasIMS = FALSE, fromIMS = FALSE)
    doc <- jsonlite::fromJSON(serializeFeatures(obj), simplifyVector = FALSE)
    doc$fields$analysisInfo <- jsonEncodeValue(data.table::data.table(analysis = 1L))
    expect_error(deserializeFeatures(jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null")), "Bad declared type")
    doc <- jsonlite::fromJSON(serializeFeatures(obj), simplifyVector = FALSE)
    doc$fields$featureQualityNames <- NULL
    expect_no_error(deserializeFeatures(jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null")))
})

test_that("additional feature columns and empty typed tables survive", {
    obj <- featuresOpenMS(analysisInfo = data.table::data.table(analysis = "a"),
                          features = list(a = data.table::data.table(mz = double(), rt = double(), intensity = double(), extra = integer())),
                          featureQualityNames = character(), hasIMS = FALSE, fromIMS = FALSE)
    out <- deserializeFeatures(serializeFeatures(obj))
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

test_that("serialization checks versions and required feature columns", {
    expect_error(deserializeFeatures('{"class":"featuresOpenMS","version":99,"fields":{}}'), "version")
    obj <- featuresOpenMS(analysisInfo = data.table::data.table(analysis = "a"),
                          features = list(a = data.table::data.table(mz = 1, rt = 2, intensity = 3)),
                          featureQualityNames = character(), hasIMS = FALSE, fromIMS = FALSE)
    doc <- jsonlite::fromJSON(serializeFeatures(obj), simplifyVector = FALSE)
    doc$fields$analysisInfo <- jsonEncodeValue(data.table::data.table(replicate = "r"))
    expect_error(deserializeFeatures(jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null")), "Missing required column")
    doc <- jsonlite::fromJSON(serializeFeatures(obj), simplifyVector = FALSE)
    doc$fields$features[[1]] <- jsonEncodeValue(data.table::data.table(rt = 2, intensity = 3))
    expect_error(deserializeFeatures(jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null")), "Missing required column 'mz'")
    doc <- jsonlite::fromJSON(serializeFeatures(obj), simplifyVector = FALSE)
    doc$fields$features[[1]] <- jsonEncodeValue(data.table::data.table(mz = 1L, rt = 2, intensity = 3))
    expect_error(deserializeFeatures(jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null")), "Bad declared type for column 'mz'")
})
