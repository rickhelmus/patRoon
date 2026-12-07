# SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

# NOTE: OpenTIMS is disabled in setup_all.R, enable it here so we can use it for testing
# NOTE: if OpenTIMS is unavailable then snapshots will be slightly different
withr::local_options(list(patRoon.MS.backends = getMSReadBackends()))

anaInfo <- getTestAnaInfo()

anaInfoOne <- getTestAnaInfo()[4, ]

fList <- getTestFeatures(noiseThrInt = 1E5)

fgOpenMS <- groupFeatures(fList, "openms")

test_that("TICs", {
    checkmate::expect_data_table(getTICs(anaInfoOne))
    expect_equal(unique(getTICs(anaInfoOne, MSLevel = 2)[["MSLevel"]]), 2)
    expect_equal(colnames(getTICs(anaInfoOne)), c("analysis", "replicate", "ret", "MSLevel", "intensity"))
    expect_equal(nrow(getTICs(anaInfoOne)), 759)
    expect_lt(nrow(getTICs(anaInfoOne, retentionRange = c(10, 200))), 759)
    checkmate::expect_data_table(getTICs(fList, MSLevel = 2))
    checkmate::expect_data_table(getTICs(fgOpenMS))
})

test_that("BPCs", {
    checkmate::expect_data_table(getBPCs(anaInfoOne))
    expect_equal(colnames(getBPCs(anaInfoOne)), c("analysis", "replicate", "ret", "MSLevel", "intensity"))
    expect_equal(nrow(getBPCs(anaInfoOne)), 759)
    checkmate::expect_data_table(getBPCs(fList))
    checkmate::expect_data_table(getBPCs(fgOpenMS))
})

test_that("test plot TICs and BPCs", {
    expect_doppel("raw-tic", function() plotTICs(anaInfoOne))
    expect_doppel("raw-tic-col", function() plotTICs(fList, groupBy = "replicate", MSLevel = 1))
    expect_doppel("raw-ms2", function() plotTICs(fgOpenMS[2:4, ], groupBy = "replicate", MSLevel = 2))
    expect_doppel("raw-bpc", function() plotBPCs(anaInfo[2:3, ]))
    expect_doppel("raw-tic-feat", function() plotTICs(fList[1, ]))
    expect_doppel("raw-tic-fg", function() plotTICs(fgOpenMS[1, ]))
})

test_that("availableBackends", {
    backends <- availableBackends(verbose = FALSE)
    # if on macOS
    if (Sys.info()["sysname"] == "Darwin")
        expect_setequal(backends, c("mstoolkit", "streamcraft", "mzr"))
    else
        expect_setequal(backends, c("mstoolkit", "streamcraft", "mzr", "opentims"))

    expect_setequal(availableBackends(patRoonData::exampleAnalysisInfo(), verbose = FALSE),
                    c("mstoolkit", "streamcraft", "mzr"))
    
    aiIMSWithPaths <- \(...) patRoonDataIMS::exampleAnalysisInfo()[, c("analysis", "replicate", "blank", ...)]
    expect_setequal(availableBackends(aiIMSWithPaths("path_centroid"), verbose = FALSE),
                    c("mstoolkit", "streamcraft", "mzr"))
    expect_setequal(availableBackends(aiIMSWithPaths("path_ims", "path_centroid"), verbose = FALSE),
                    c("mstoolkit", "streamcraft", "mzr"))
    expect_setequal(availableBackends(aiIMSWithPaths("path_ims", "path_centroid"), needTypes = "ims", verbose = FALSE),
                    c("mstoolkit", "streamcraft"))
    expect_setequal(availableBackends(aiIMSWithPaths("path_ims"), verbose = FALSE),
                    c("mstoolkit", "streamcraft"))
    skip_on_os("mac") # opentims not available on MacOS
    expect_setequal(availableBackends(aiIMSWithPaths("path_raw"), verbose = FALSE), "opentims")
})

test_that("EICs", {
    # NOTE: doGetEICs() is called here in case functionality is tested that getEICs() does not (yet) expose
    
    anaInfoIMSOne <- as.data.table(getTestAnaInfoIMS()[4, ])
    susps <- as.data.table(patRoonDataIMS::suspectsPos)[name %in% c("Sulfamethoxazole", "Benzotriazole", "Metoprolol")]
    
    EICInfoList <- setNames(list(
        data.table::data.table(mzmin = susps$mz-0.01, mzmax = susps$mz+0.01, retmin = 200, retmax = 300,
                               precursorMZ = susps$mz, mobmin = 0.5, mobmax = 0.9)
    ), anaInfoIMSOne$analysis)
    EICInfoListOne <- EICInfoList
    EICInfoListOne[[1]] <- EICInfoListOne[[1]][1]
    
    eicsRef <- getEICs(anaInfoIMSOne, EICInfoList[1], output = "raw")
    
    # Test adjacency and intensity filters
    # NOTE: the thresholds were based on manual EIC inspection...
    eicsAdjP <- doGetEICs(anaInfoIMSOne, EICInfoListOne, minEICAdjIntensity = 5E3, maxGap = 10,
                          minEICAdjPoints = 7, minEICAdjTime = 0, mode = "simple")
    eicsAdjT <- doGetEICs(anaInfoIMSOne, EICInfoListOne, minEICAdjIntensity = 5E3, maxGap = 10,
                          minEICAdjPoints = 0, minEICAdjTime = 4, mode = "simple")
    eicsI <- doGetEICs(anaInfoIMSOne, EICInfoListOne, minEICIntensity = 3E4, maxGap = 10, mode = "simple")
    
    expect_length(pruneList(eicsAdjP[[1]], checkZeroRows = TRUE), 0)
    expect_length(pruneList(eicsAdjT[[1]], checkZeroRows = TRUE), 0)
    expect_length(pruneList(eicsI[[1]], checkZeroRows = TRUE), 0)
    expect_gt(length(pruneList(eicsRef[[1]])), 0)
    
    # Test smoothing and frame summing affects mz or mobility results
    eicsSummed <- doGetEICs(anaInfoIMSOne, EICInfoListOne, mode = "full", sumWindowMZ = 7,
                            sumWindowMob = 7, maxGap = 10)
    eicsSmoothed <- doGetEICs(anaInfoIMSOne, EICInfoListOne, mode = "full", smoothWindowMZ = 3,
                              smoothExtMZ = 0.02, smoothWindowMob = 7, smoothExtMob = 0.1, maxGap = 10)
    for (col in c("mz", "mzBP", "mobility", "mobilityBP"))
    {
        expect_true(any(eicsSummed[[1]][[1]][, col] != eicsRef[[1]][[1]][, col]))
        expect_true(any(eicsSmoothed[[1]][[1]][, col] != eicsRef[[1]][[1]][, col]))
    }

    # Test topMost filter
    eicsTop1 <- doGetEICs(anaInfoIMSOne, EICInfoList, topMost = 1, mode = "full", maxGap = 10)
    expect_length(pruneList(eicsTop1[[1]], checkZeroRows = TRUE), 1)
    
    # Test pad=TRUE
    eicsPadded <- getEICs(anaInfoIMSOne, EICInfoListOne, output = "pad")
    expect_true(nrow(eicsPadded[[1]][[1]]) >= nrow(eicsRef[[1]][[1]]))
    expect_false(any(eicsRef[[1]][[1]][, "intensity"] == 0))
    expect_true(any(eicsPadded[[1]][[1]][, "intensity"] == 0))
    
    # Gap filling: there is a ~60 sec timegap in the test data
    EICInfoListGap <- setNames(list(
        data.table::data.table(mzmin = 100, mzmax = 150, retmin = 0, retmax = 90, mobmin = 0.5, mobmax = 0.9)
    ), anaInfoIMSOne$analysis)
    eicsGap <- getEICs(anaInfoIMSOne, EICInfoListGap, output = "pad", maxGap = 100)
    eicsNoGap <- getEICs(anaInfoIMSOne, EICInfoListGap, output = "pad", maxGap = 30)
    expect_doppel("eic-raw-gap", \() plot(eicsGap[[1]][[1]], type = "l"))
    expect_doppel("eic-raw-nogap", \() plot(eicsNoGap[[1]][[1]], type = "l"))
    
    # MS2. NOTE: precursor is set above
    eicsMS2 <- getEICs(anaInfoIMSOne, EICInfoListOne, output = "fill", MSLevel = 2)
    eicsMS2Pad <- getEICs(anaInfoIMSOne, EICInfoListOne, output = "pad", MSLevel = 2)
    eicsMS2NoIso <- getEICs(anaInfoIMSOne, EICInfoListOne, output = "fill", MSLevel = 2, fixedIsolationWidth = NA)
    expect_gt(nrow(eicsMS2[[1]][[1]]), nrow(eicsMS2Pad[[1]][[1]]))
    expect_lt(sum(eicsMS2[[1]][[1]][, "intensity"]), sum(eicsMS2NoIso[[1]][[1]][, "intensity"]))
    expect_error(getEICs(anaInfoIMSOne, EICInfoListOne, output = "raw", MSLevel = 2))
    
    expect_snapshot_value(list(
        eicsRef,
        eicsI,
        eicsSummed,
        eicsSmoothed,
        pruneList(eicsTop1[[1]], checkZeroRows = TRUE),
        eicsPadded,
        eicsMS2,
        eicsMS2Pad,
        eicsMS2NoIso
    ),  style = "json2")
    
    # test if backends give same results
    anaInfoHRMSOne <- as.data.table(getTestAnaInfo()[4, ])
    suspsHRMS <- as.data.table(patRoonData::suspectsPos)[name %in% c("Sulfamethoxazole", "1H-benzotriazole", "Metoprolol")]
    EICInfoListHRMS <- setNames(list(
        data.table::data.table(mzmin = suspsHRMS$mz-0.01, mzmax = suspsHRMS$mz+0.01, retmin = suspsHRMS$rt-6,
                               retmax = suspsHRMS$rt+6, precursorMZ = suspsHRMS$mz)
    ), anaInfoHRMSOne$analysis)
    
    backEICsHRMS <- lapply(c("mstoolkit", "streamcraft", "mzr"), function(backend)
    {
        withOpt(MS.backends = backend, {
            list(MS1 = getEICs(anaInfoHRMSOne, EICInfoListHRMS[1], output = "raw"),
                 MS2 = getEICs(anaInfoHRMSOne, EICInfoListHRMS[1], output = "fill", MSLevel = 2))
        })
    })
    expect_equal(backEICsHRMS[["mstoolkit"]], backEICsHRMS[["streamcraft"]])
    expect_equal(backEICsHRMS[["mstoolkit"]], backEICsHRMS[["mzr"]])
    
    backEICsIMS <- lapply(c("mstoolkit", "streamcraft", "opentims"), function(backend)
    {
        if (!backend %in% availableBackends(verbose = FALSE))
            return(NULL)
        withOpt(MS.backends = backend, {
            list(MS1 = getEICs(anaInfoIMSOne, EICInfoList[1], output = "raw"),
                 MS2 = getEICs(anaInfoIMSOne, EICInfoList[1], output = "fill", MSLevel = 2))
        })
    })
    expect_equal(backEICsIMS[["mstoolkit"]], backEICsIMS[["streamcraft"]])
    
    skip_if_not("opentims" %in% availableBackends(verbose = FALSE))
    expect_equal(backEICsIMS[["mstoolkit"]], backEICsIMS[["opentims"]])
})

test_that("EIMs", {
    anaInfoIMSOne <- as.data.table(getTestAnaInfoIMS()[4, ])
    susps <- as.data.table(patRoonDataIMS::suspectsPos)[name == "Sulfamethoxazole"]
    
    EIMInfoList <- setNames(list(
        data.table::data.table(mzmin = susps$mz-0.01, mzmax = susps$mz+0.01, retmin = susps$rt-6, retmax = susps$rt+6,
                               mobmin = 0, mobmax = 2)
    ), anaInfoIMSOne$analysis)
    
    # Test compress=TRUE
    eimsCompressed <- doGetEIMs(anaInfoIMSOne, EIMInfoList, minIntensity = 0, smooth = "none", smLength = 0,
                                sgOrder = 0, compress = TRUE)
    eimsUncompressed <- doGetEIMs(anaInfoIMSOne, EIMInfoList, minIntensity = 0, smooth = "none", smLength = 0,
                                  sgOrder = 0, compress = FALSE)
    expect_lte(nrow(eimsCompressed[[1]][[1]]), nrow(eimsUncompressed[[1]][[1]]))
    expect_gt(sum(eimsUncompressed[[1]][[1]][, "intensity"] == 0), sum(eimsCompressed[[1]][[1]][, "intensity"] == 0))
})
