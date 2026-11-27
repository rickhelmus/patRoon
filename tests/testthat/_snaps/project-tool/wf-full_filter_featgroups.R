param <- list(
  name = "FilterFeatGroupsParam",
  classType = "FilterFeatGroupsParam" |>
    structure(package = "patRoon"),
  version = "1.0",
  date = as.POSIXct("<DATE>") |>
    structure(tzone = NULL),
  data = list(mzRange = NULL),
  advanced = list(
    relMinFeatures = .default(NULL),
    relMinIntensity = .default(NULL),
    preAbsMinIntensity = 100,
    replicates = .default(NULL),
    absMinConcTox = .default(NULL),
    withIMSPrecursor = .default(FALSE),
    blankThreshold = 5,
    IMS = .default(NULL),
    absMinFeatures = .default(NULL),
    retentionRange = NULL,
    absMinSets = .default(NULL),
    relMaxTox = .default(NULL),
    removeBlanks = TRUE,
    groupQualityRange = .default(NULL),
    removeNA = .default(FALSE),
    maxReplicateIntRSDPres = .default(NULL),
    absMinConc = .default(NULL),
    featQualityRange = .default(NULL),
    absMinReplicateAbundance = .default(NULL),
    chromWidthRange = .default(NULL),
    absMinMaxIntensity = .default(NULL),
    absMinAnalyses = .default(NULL),
    mzDefectRange = .default(NULL),
    negate = .default(FALSE),
    checkFeaturesSession = .default(NULL),
    relMinMaxIntensity = .default(NULL),
    relMinAnalyses = .default(NULL),
    removeISTDs = .default(FALSE),
    sets = .default(NULL),
    relMinReplicates = .default(NULL),
    absMinReplicates = .default(NULL),
    predAggrParams = list(
      candidateFunc = .default(
        (function(x, ...) UseMethod("mean")) |>
          (`environment<-`)(.BaseNamespaceEnv)
      ),
      typeFunc = .default(
        (function(x, ...) UseMethod("mean")) |>
          (`environment<-`)(.BaseNamespaceEnv)
      ),
      groupFunc = .default(
        (function(x, ...) UseMethod("mean")) |>
          (`environment<-`)(.BaseNamespaceEnv)
      ),
      preferType = .default("suspect")
    ),
    absMaxTox = .default(NULL),
    IMSRangeParams = .default(NULL),
    relMinSets = .default(NULL),
    relMinConc = .default(NULL),
    preRelMinIntensity = .default(NULL),
    relMinReplicateAbundance = 1,
    relMinConcTox = .default(NULL),
    absMinIntensity = 10000,
    maxReplicateIntRSD = 0.75,
    applyIMS = .default("both")
  )
)

