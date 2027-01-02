# SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

getTestDataPathGeneric <- function() "test_data"

getTestDataPath <- function() getTestDataPathGeneric()
testFile <- function(f, ..., text = FALSE) file.path(getTestDataPath(), paste0(f, ..., if (!text) ".Rds" else ".txt", collapse = ""))
getWorkPath <- function(...) file.path(sprintf("temp_temp-%d", Sys.getpid()), ...)

getTestAnaInfo <- function()
{
    return(rbind(patRoonData::exampleAnalysisInfo("positive"), patRoonData::exampleAnalysisInfo("negative")))
}
getTestAnaInfoNS <- function() patRoonData::exampleAnalysisInfo()
getTestAnaInfoIMS <- function()
{
    return(rbind(patRoonDataIMS::exampleAnalysisInfo("positive"), patRoonDataIMS::exampleAnalysisInfo("negative")))
}
getTestAnaInfoPos <- function(anaInfo = getTestAnaInfo()) anaInfo[!grepl("\\-neg", anaInfo$analysis), ]
getDAAnaInfo <- function(pat = NULL)
{
    path <- getOption("patRoon.test.DAAnalyses")
    if (is.null(path))
        return(NULL)
    ret <- generateAnalysisInfo(fromRaw = c(file.path(path, "neg"), file.path(path, "pos")),
                                replicate = c(rep("solvent-neg", 3), rep("standard-neg", 3),
                                           rep("solvent-pos", 3), rep("standard-pos", 3)),
                                blank = "solvent")
    if (!is.null(pat))
        ret <- ret[grepl(pat, ret$analysis), ]
    return(ret)
}
isAnaInfoNeg <- function(anaInfo) grepl("\\-neg", anaInfo$analysis)

getTestFeatures <- function(anaInfo = getTestAnaInfo(), noiseThrInt = 3E4, ...)
{
    an <- isAnaInfoNeg(anaInfo)
    if (any(an))
        ret <- makeSet(findFeatures(anaInfo[!an, ], "openms", noiseThrInt = noiseThrInt, ...),
                       findFeatures(anaInfo[an, ], "openms", noiseThrInt = noiseThrInt, ...),
                       adducts = c("[M+H]+", "[M-H]-"))
    else
        ret <- makeSet(findFeatures(anaInfo, "openms", noiseThrInt = noiseThrInt, ...), adducts = "[M+H]+")
    return(ret)
}
getTestFeaturesNS <- function(anaInfo = getTestAnaInfoNS(), noiseThrInt = 3E4, ...)
{
    ret <- findFeatures(anaInfo, "openms", noiseThrInt = noiseThrInt, ...)
    return(ret)
}
getTestFeaturesIMS <- function(anaInfo = getTestAnaInfoIMS(), intThr = 3E4, DMA = FALSE)
{
    an <- isAnaInfoNeg(anaInfo)
    featArgs <- list(algorithm = "piek", IMS = DMA,
                     genEICParams = getPiekEICParams(mzRange = c(200, 300),
                                                     mobRange = c(0.5, 0.8), minEICIntensity = intThr),
                     peakParams = getDefPeakParams("chrom", "piek", minIntensity = intThr * 0.3))
    if (any(an))
        ret <- makeSet(do.call(findFeatures, c(list(anaInfo[!an, ]), featArgs)),
                       do.call(findFeatures, c(list(anaInfo[an, ]), featArgs)),
                       adducts = c("[M+H]+", "[M-H]-"))
    else
        ret <- makeSet(do.call(findFeatures, c(list(anaInfo), featArgs)), adducts = "[M+H]+")
    return(ret)
}

getTestFGroups <- function(anaInfo = getTestAnaInfo(), ...) groupFeatures(getTestFeatures(anaInfo, ...), "openms")
getTestFGroupsNS <- function(anaInfo = getTestAnaInfoNS(), ...) groupFeatures(getTestFeaturesNS(anaInfo, ...), "openms")
getTestFGroupsIMS <- function(anaInfo = getTestAnaInfoIMS(), ...) groupFeatures(getTestFeaturesIMS(anaInfo, ...), "openms")
getTestFGroupsIMSDMA <- function(anaInfo = getTestAnaInfoIMS(), ...) groupFeatures(getTestFeaturesIMS(anaInfo, DMA = TRUE, ...), "greedy")
getEmptyFeatures <- function(anaInfo = getTestAnaInfo(), ...) getTestFeatures(anaInfo, noiseThrInt = 1E9, ...)
getEmptyFeaturesNS <- function(anaInfo = getTestAnaInfoNS(), ...) getTestFeaturesNS(anaInfo, noiseThrInt = 1E9, ...)
getEmptyFeaturesIMS <- function(anaInfo = getTestAnaInfoIMS(), ...) getTestFeaturesIMS(anaInfo, intThr = 1E9, ...)
getEmptyTestFGroups <- function(anaInfo = getTestAnaInfo()) getTestFGroups(anaInfo)[, "none"]

getTestFGroupsDA <- function(anaInfo)
{
    an <- isAnaInfoNeg(anaInfo)
    if (any(isAnaInfoNeg(anaInfo)))
        feats <- makeSet(findFeatures(anaInfo[!an, ], "bruker"),
                         findFeatures(anaInfo[an, ], "bruker"),
                         adducts = c("[M+H]+", "[M-H]-"))
    else
        feats <- makeSet(findFeatures(anaInfo[!an, ], "bruker"), adducts = c("[M+H]+", "[M-H]-"))
    return(groupFeatures(feats, "openms"))
}

doAssignMobs <- function(fg, mobPeakParams = getDefPeakParams("bruker_ims", "piek"),
                         chromPeakParams = getDefPeakParams("chrom", "piek"), ...)
{
    assignMobilities(fg, mobPeakParams = mobPeakParams, chromPeakParams = chromPeakParams, parallel = FALSE,
                     CCSParams = getCCSParams("mason-schamp_1/k"), ...)
}

getFormFGroups <- function()
{
    # lower intensity threshold a bit to get benzotriazole in both polarities with sets
    fGroups <- getTestFGroups(getTestAnaInfoAnn(), noiseThrInt = 2E4)
    # convert to screening results to simplify things a bit
    # focus on some +/- suspects and one with a non C fragment
    return(doScreen(fGroups, patRoonData::suspectsPos[c(1:7, 33, 34, 36), ], onlyHits = TRUE))
    
}

getMFTestDBPath <- function() file.path(getTestDataPath(), "test-mf-db.csv")
getCompFGroups <- function()
{
    fGroups <- doScreen(getTestFGroups(getTestAnaInfoAnn(), noiseThrInt = 1E4), patRoonData::suspectsPos, onlyHits = TRUE)
    # just focus on few targets also present in MF test DB
    return(fGroups[, suspects = fread(getMFTestDBPath())$Name])
}
getCompFGroupsIMS <- function()
{
    fGroups <- doScreen(getTestFGroupsIMS(getTestAnaInfoAnnIMS()), patRoonDataIMS::suspectsPos, onlyHits = TRUE)
    # just focus on few targets also present in MF test DB (NOTE: not all are present in IMS data)
    return(fGroups[, suspects = fread(getMFTestDBPath())$Name])
}

callMF <- function(fGroups, plists, scoreTypes = "fragScore", db = getMFTestDBPath(), to = 300, ...)
{
    doGenComps(fGroups, plists, "metfrag", timeout = to, database = "csv", scoreTypes = scoreTypes,
               extraOpts = list(LocalDatabasePath = db), ...)
}

getMSLibMSPPath <- function() file.path(getTestDataPathGeneric(), "MoNA-export-CASMI_2012.msp")
getMSLibJSONPath <- function() file.path(getTestDataPathGeneric(), "MoNA-export-CASMI_2016.json")

makeOneEmptySetFGroups <- function(fGroups) delete(fGroups, which(analysisInfo(fGroups)$set == "negative"), function(...) TRUE)

doExportXCMS <- function(x, ...)
{
    # HACK: if x is a SIRIUS fGroups object, it will not be a set object
    if (is(x, "featureGroupsSIRIUS"))
        getXCMSSet(x, ...)
    else
        getXCMSSet(x, ..., set = "positive")
}
doExportXCMS3 <- function(x, ...)
{
    # HACK: if x is a SIRIUS fGroups object, it will not be a set object
    if (is(x, "featureGroupsSIRIUS"))
        getXCMSnExp(x, ...)
    else
        getXCMSnExp(x, ..., set = "positive")
}
doExportXCMSNS <- function(x, ...) getXCMSSet(x, ...)
doExportXCMS3NS <- function(x, ...) getXCMSnExp(x, ...)
getExpAnaInfo <- function() getTestAnaInfoPos()
getExpFeats <- function(x) x[, sets = "positive"]
getExpFG <- function(x) x[, sets = "positive"]
doExport <- function(x, ...) export(x, ..., set = "positive")

getISTDAssignments <- function(fg) internalStandardAssignments(fg, "positive")

getTestAnaInfoAnn <- function() getTestAnaInfo()[grepl("standard\\-.+\\-[2-3]", getTestAnaInfo()$analysis), ]
getTestAnaInfoAnnNS <- function() getTestAnaInfoNS()[4:5, ]
getTestAnaInfoAnnIMS <- function() getTestAnaInfoIMS()[grepl("standard\\-.+\\-[2-3]", getTestAnaInfoIMS()$analysis), ]
getTestAnaInfoComponents <- function() getTestAnaInfo()[grepl("(solvent|standard)\\-.+\\-1", getTestAnaInfo()$analysis), ]

getSIRFormFPsProjPath <- function() file.path(getTestDataPath(), paste0("SIRProjFormFPs", c("-pos", "-neg"), ".sirius"))
getSIRCompProjPath <- function() file.path(getTestDataPath(), paste0("SIRProjComp", c("-pos", "-neg"), ".sirius"))

doScreen <- function(fg, susp, ...)
{
    cols <- !grepl("^mz$", names(susp))
    susp <- if (is.data.table(susp)) susp[, cols, with = FALSE] else susp[, cols, drop = FALSE]
    screenSuspects(fg, susp, ...)
}

doNormInts <- function(fg, ...) normInts(fg, ..., ISTDRTWindow = 120, ISTDMZWindow = 300,
                                         standards = list(patRoonData::ISTDListPos, patRoonData::ISTDListNeg))
doNormIntsIMS <- function(fg, ...) normInts(fg, ..., ISTDRTWindow = 120, ISTDMZWindow = 300,
                                            standards = list(patRoonDataIMS::ISTDListPos, patRoonDataIMS::ISTDListNeg))

# zero threshold makes comparisons in testing much easier
doGenForms <- function(..., setThresholdAnn = 0) generateFormulas(..., setThresholdAnn = setThresholdAnn)
doFormCons <- function(..., setThresholdAnn = 0) consensus(..., setThresholdAnn = setThresholdAnn)
doGenComps <- function(..., setThresholdAnn = 0) generateCompounds(..., setThresholdAnn = setThresholdAnn)
doCompCons <- function(..., setThresholdAnn = 0) consensus(..., setThresholdAnn = setThresholdAnn)

# to make testing a bit easier: precursors don't have to follow filter rules
removePrecursors <- function(plists)
{
    doRmPrecs <- function(obj)
    {
        obj@peakLists <- pruneList(lapply(obj@peakLists,
                                             function(pa) pruneList(lapply(pa, function(pg)
                                                 pruneList(lapply(pg, function(pl) pl[precursor == FALSE]), checkZeroRows = TRUE)),
                                                 checkEmptyElements = TRUE)), checkEmptyElements = TRUE)
        obj@averagedPeakLists <- pruneList(lapply(obj@averagedPeakLists,
                                                     function(pg) pruneList(lapply(pg, function(pl) pl[precursor == FALSE]),
                                                                            checkZeroRows = TRUE)),
                                              checkEmptyElements = TRUE)
        return(obj)
    }
    
    plists <- doRmPrecs(plists)
    
    plists@setObjects <- lapply(plists@setObjects, doRmPrecs)
    
    return(plists)
}

removeMSPlists <- function(plists, type)
{
    clearpl <- function(pl) { pl[[type]] <- NULL; return(pl) }
    
    doRemove <- function(obj)
    {
        obj@peakLists <- lapply(obj@peakLists,
                                function(pa) pruneList(lapply(pa, clearpl), checkEmptyElements = TRUE))
        obj@averagedPeakLists <- pruneList(lapply(obj@averagedPeakLists, clearpl), checkEmptyElements = TRUE)
        return(obj)
    }
    
    plists <- doRemove(plists)
    
    plists@setObjects <- lapply(plists@setObjects, doRemove)
    
    return(plists)
}

doDATests <- function() !is.null(getOption("patRoon.test.DAAnalyses"))

makeMZXMLs <- function(anaInfo)
{
    # BUG/HACK: mzR cannot read mzXML files produced by OpenMS. The latter sets the .mzML source file as parentFile,
    # which is currently not supported by pwiz (pwiz keeps the original instrument raw data format). However, pwiz does
    # recognize mzXML as source format so simply convert the files twice...
    outpath <- getWorkPath()
    convertMSFilesOpenMS(file.path(anaInfo$path_centroid, paste0(anaInfo$analysis, ".mzML")),
                         file.path(outpath, paste0(anaInfo$analysis, ".mzXML")), "mzXML")
    anaInfo$path_centroid <- outpath
    convertMSFiles(anaInfo = anaInfo, typeFrom = "centroid", formatFrom = "mzXML", formatTo = "mzXML",
                   algorithm = "openms", overwrite = TRUE)
    return(anaInfo)
}

testRegrTab <- function(fg, feat, rb, avg)
{
    tab <- as.data.table(fg, regression = TRUE, features = feat, regressionBy = if (rb) "set", average = avg)
    
    regrCols <- getADTRegCols()
    if (feat)
        regrCols <- c(regrCols, "x_reg")
    else if (rb)
        regrCols <- unlist(lapply(sets(fg), function(x) paste0(regrCols, "_", x)))
    checkmate::expect_names(names(tab), must.include = regrCols)
    if (feat && rb)
        checkmate::expect_names(names(tab), must.include = c(regrCols, "regression_group"))
    
    # check if there are any non-NA/NaN values (except p values for regressionBy+average, as there are insufficient observations)    
    if (rb && avg)
        regrCols <- setdiff(regrCols, c("p", paste0("p_", sets(fg))))
    for (col in regrCols)
        expect_true(any(!is.na(tab[[col]]) & !is.nan(tab[[col]])), info = col)
}

doGenFormsSIRFPs <- function(fGroups, plists, ...) doGenForms(fGroups, plists, "sirius", runMode = "read", calculateFeatures = FALSE,
                                                              getFingerprints = TRUE,
                                                              projectPath = c(testSIRFormFPs = getSIRFormFPsProjPath()), ...)
doGenCompsSIR <- function(fGroups, plists, ...) doGenComps(fGroups, plists, "sirius", runMode = "read", login = FALSE,
                                                           projectPath = c(testSIRComps = getSIRCompProjPath()), ...)

updateSIRIUSFormFPsProj <- function(...)
{
    unlink(getSIRFormFPsProjPath(), recursive = TRUE)
    withOpt(cache.mode = "none", doGenForms(..., algorithm = "sirius", projectPath = getSIRFormFPsProjPath(),
                                            calculateFeatures = FALSE, getFingerprints = TRUE))
}

updateSIRIUSCompProj <- function(...)
{
    unlink(getSIRCompProjPath(), recursive = TRUE)
    withOpt(cache.mode = "none", doGenComps(..., algorithm = "sirius", projectPath = getSIRCompProjPath()))
}

expect_file <- function(object, file, removeIfExists = TRUE)
{
    if (removeIfExists && file.exists(file))
        file.remove(file)

    act <- quasi_label(rlang::enquo(object))
    expect(file.exists(file), sprintf("failed to generate %s", file))
    invisible(act$val)
}

expect_range <- function(object, r, na.rm = TRUE)
{
    act <- quasi_label(rlang::enquo(object))
    act$r <- range(act$val, na.rm = na.rm)
    expect(numGTE(act$r[1], r[1]) && numLTE(act$r[2], r[2]),
           sprintf("range of %s is %f - %f which is outside %f - %f",
                   act$lab, act$r[1], act$r[2], r[1], r[2]))
    invisible(act$val)
}

expect_gt_or_zero <- function(object, expected)
{
    act <- quasi_label(rlang::enquo(object))
    expect(all(object == 0 | object > expected), "object not greater than or zero")
    invisible(act$val)
}

expect_min_gte <- function(x, thr, na.rm = FALSE) expect_gte(min(x, na.rm = na.rm), thr)
expect_max_lte <- function(x, thr, na.rm = FALSE) expect_lte(max(x, na.rm = na.rm), thr)
expect_max_gt <- function(x, thr, na.rm = FALSE) expect_gt(max(x, na.rm = na.rm), thr)
expect_max_lt <- function(x, thr, na.rm = FALSE) expect_lt(max(x, na.rm = na.rm), thr)

# Snapshot expectations for reference values/output. These use testthat file snapshots so that references remain
# regular (compressed) files that can be inspected directly. Note: names must be unique within each test file.
# Mismatches are reported with a waldo diff in the failure message; the new reference is written as a .new.rds
# file that can be accepted with testthat::snapshot_accept() (see also review_val_snapshots()).
expect_snapshot_val <- function(object, name, tolerance = testthat::testthat_tolerance(), ...)
{
    dots <- list(...)
    tf <- tempfile(fileext = ".rds")
    saveRDS(object, tf)
    diff <- NULL
    old_path <- NULL
    expect_snapshot_file(tf, name = paste0(name, ".rds"), compare = function(old, new)
    {
        # capture the diff and stay quiet here, so that the failure below can include it
        old_path <<- old
        diff <<- do.call(waldo::compare, c(list(x = readRDS(old), y = readRDS(new), tolerance = tolerance), dots))
        return(TRUE)
    })
    if (length(diff))
    {
        # write the .new file ourselves (same naming as testthat: .new before the extension)
        new_path <- file.path(dirname(old_path), sub("(\\.[^.]+)$", ".new\\1", basename(old_path)))
        file.copy(tf, new_path, overwrite = TRUE)
        fail(sprintf("reference value of %s has changed:\n%s\nRun testthat::snapshot_accept() to accept the new reference.",
                     name, paste0(diff, collapse = "\n")))
    }
    invisible(object)
}

expect_snapshot_show <- function(object, name)
{
    object <- force(object)
    text <- capture_output_lines(show(object))
    # remove object size as it may vary even if object remain the same
    text <- text[!grepl("Object size", text)]
    tf <- tempfile(fileext = ".txt")
    # collapse to a single string, as was done by the legacy expect_known_show(), so that existing references
    # could be migrated verbatim
    cat(paste0(text, collapse = ""), file = tf)
    expect_snapshot_file(tf, name = paste0(name, ".txt"))
    invisible(object)
}

# Print waldo diffs for all pending (not yet accepted) val snapshot updates, i.e. .new.rds files under _snaps.
# Show (.txt) references are text files and are handled natively by testthat::snapshot_review().
# After inspecting, accept or reject the updates with testthat::snapshot_accept()/testthat::snapshot_reject().
review_val_snapshots <- function(path = file.path("tests", "testthat", "_snaps"), tolerance = testthat::testthat_tolerance())
{
    new_files <- list.files(path, pattern = "[.]new[.]rds$", recursive = TRUE, full.names = TRUE)
    if (length(new_files) == 0)
    {
        message("No pending val snapshot updates.")
        return(invisible(character()))
    }
    for (nf in new_files)
    {
        cat(sprintf("=== %s/%s ===\n", basename(dirname(nf)), basename(nf)))
        cur <- sub("[.]new[.]rds$", ".rds", nf)
        if (!file.exists(cur))
        {
            cat("new snapshot (no previous reference)\n\n")
            next
        }
        cmp <- waldo::compare(readRDS(cur), readRDS(nf), tolerance = tolerance)
        if (length(cmp) == 0)
            cat("no differences within tolerance\n\n")
        else
            cat(paste0(cmp, collapse = "\n"), "\n\n", sep = "")
    }
    invisible(new_files)
}

expect_plot <- function(object)
{
    tf <- tempfile()
    withr::with_png(tf, act <- quasi_label(rlang::enquo(object)))
    expect(file.exists(tf), "failed to generate plot")
    invisible(act$val)
}

expect_ggplot <- function(object)
{
    act <- quasi_label(rlang::enquo(object))
    expect(!is.null(object), "NULL plot")

    if (!is.null(object))
    {
        tf <- tempfile()
        withr::with_png(tf, print(object))
        expect(file.exists(tf), "failed to generate plot")
    }

    invisible(act$val)
}

makeReportHTML <- function(fGroups, path = getWorkPath(), overrideSettings = list(), ...)
{
    overrideSettings <- modifyList(
        list(
            general = list(noDate = TRUE), # for reproducibility
            # limits to speed up a bit
            formulas = list(topMost = 5),
            compounds = list(topMost = 5)
        ),
        overrideSettings, keep.null = TRUE
    )
    
    report(fGroups, path = path, openReport = FALSE, parallel = FALSE, overrideSettings = overrideSettings, ...)
}

expect_reportHTML <- function(object)
{
    rpFile <- getWorkPath("report.html")
    unlink(rpFile) # in case it already exists
    unlink(getWorkPath("report_files"), recursive = TRUE)
    
    if (FALSE)
    {
        # UNDONE? for now just make the reports once: this saves a lot of time and this test doesn't seem _that_ useful
        # also, unsure about stability for parallel tests
        
        # generate report twice: without and with cached results
        
        clearCache("reportHTML") # reset cached plots
        act <- quasi_label(rlang::enquo(object))
        
        expect(file.exists(rpFile), "failed to generate report")
        
        uniqueLines <- function(path)
        {
            # HACK: bslib sets random IDs on creation --> remove IDs to allow reproducible report generation
            lines <- readLines(path)
            lines <- gsub("data-tabsetid=\"[[:digit:]]+\"", "", lines)
            lines <- gsub("bslib-card\\-[[:digit:]]+", "", lines)
            lines <- gsub("navbar-collapse-[[:digit:]]+", "", lines)
            lines <- gsub("bslib-accordion-[[:digit:]]+", "", lines)
            lines <- gsub("bslib-accordion-panel-[[:digit:]]+", "", lines)
            return(gsub("\"[#]?tab\\-[[:digit:]]+\\-[[:digit:]]+\"", "", lines))
        }
        
        if (file.exists(rpFile))
        {
            rpLines <- uniqueLines(rpFile)
            act <- quasi_label(rlang::enquo(object))
            if (!isTRUE(all.equal(rpLines, uniqueLines(rpFile))))
                browser()
            expect(isTRUE(all.equal(rpLines, uniqueLines(rpFile))), "cached report differs")
        }
    }
    else
    {
        act <- quasi_label(rlang::enquo(object))
        if (file.exists(rpFile))
            pass()
        else
            fail("report file does not exist")
    }
    invisible(act$val)
}

expect_HTML <- function(object)
{
    # UNDONE: use vdiffr when it supports it (https://github.com/r-lib/vdiffr/issues/60)
    
    out <- tempfile(fileext = ".html")
    htmlwidgets::saveWidget({
        act <- quasi_label(rlang::enquo(object))
        act$val
    }, out)
    expect(file.exists(out), "failed to plot HTML widget")
    invisible(act$val)
}

expect_equal_scr <- function(object, expected, ...)
{
    act <- quasi_label(rlang::enquo(object))
    rmCols <- c("InChI", "InChIKey", "SMILES", "neutralMass", "formula", "adduct")
    expect(isTRUE(all.equal(object[, setdiff(names(object), rmCols), with = FALSE], expected[, setdiff(names(expected), rmCols), with = FALSE], ...)),
           "screening results differ")
    invisible(act$val)
}

expect_doppel <- function(...) vdiffr::expect_doppelganger(...)

expect_doppel_same_as <- function(title, titleSameAs, fig)
{
    expect_doppel(title, fig)
    # HACK: figure out where actual snapshot files are...
    snapDir <- file.path(testthat:::get_snapshotter()$snap_dir, testthat:::get_snapshotter()$file)
    expect_true(compare_file_text(file.path(snapDir, paste0(title, ".svg")),
                                  file.path(snapDir, paste0(titleSameAs, ".svg"))),
                info = sprintf("snapshots for %s and %s differ", title, titleSameAs))
}

# HACK: workaround for non imported checkmate namespace
makeExpectation <- checkmate::makeExpectation
vname <- checkmate::vname

expect_csv_file <- checkmate::makeExpectationFunction(patRoon:::checkCSVFile)

# call dollar operator with string
callDollar <- function(x, name) eval(substitute(x$NAME_ARG, list(NAME_ARG = name)))

initXCMS <- function()
{
    # temporary workaround, fixed in https://github.com/sneumann/xcms/pull/462
    if (utils::packageVersion("xcms") < "3.10")
        library(xcms)
}

testFeatAnnADT <- function(obj)
{
    expect_setequal(as.data.table(obj)$group, groupNames(obj))
    expect_equal(nrow(as.data.table(obj)), length(obj))
    
    checkmate::expect_names(names(as.data.table(obj, fragments = TRUE)),
                            must.include = c("frag_ion_formula", "frag_mz"))
    expect_gt(nrow(as.data.table(obj, fragments = TRUE)), length(obj))
    
    checkmate::expect_names(names(as.data.table(obj, countElements = c("C", "H"))),
                            must.include = c("C", "H"))
    checkmate::expect_names(names(as.data.table(obj, countFragElements = c("C", "H"))),
                            must.include = c("frag_C", "frag_H"))

    OMTab <- as.data.table(obj, OM = TRUE)
    checkmate::qexpectr(OMTab[, c(unlist(strsplit("CHNOPS", "")), paste0(unlist(strsplit("HNOPS", "")), "C"),
                                  "DBE_AI", "AI")], "N+")
    checkmate::expect_character(OMTab[["classification"]], min.chars = 1, any.missing = FALSE, len = nrow(OMTab))
}

testSIRFPSubset <- function(obj)
{
    grp <- names(which.max(sapply(obj@fingerprints, ncol)))[1] # get fg with FP results for multiple candidates
    candidates <- intersect(names(obj@fingerprints[[grp]]), obj[[grp]]$neutral_formula)
    delOne <- delete(obj, i = grp, j = function(ann, ...) ann$neutral_formula == candidates[1])
    delAll <- delete(obj, i = grp)
    if (length(candidates) == 1)
        # UNDONE: unfortunately SIRIUS compounds test results have only one formula candidate for each group, so we
        # cannot test this. But for formulas we do, and the code used should be the same so we stick with the current
        # situation for now...
        expect_null(delAll@fingerprints[[grp]])
    else
        checkmate::expect_names(names(delOne@fingerprints[[grp]]), disjunct.from = candidates[1])
}

getOldNewRefs <- function(ref)
{
    # refs are now file snapshots under _snaps/<test file>/<name>.rds; names are unique across test files
    all <- list.files(file.path("tests", "testthat", "_snaps"), pattern = "[.]rds$", recursive = TRUE, full.names = TRUE)
    newref <- all[basename(all) == paste0(ref, ".rds")]
    stopifnot(length(newref) == 1)
    oldref <- tempfile(fileext = ".rds")
    status <- executeCommand("git", c("show", paste0("HEAD:", newref)), stdout = oldref)
    if (status != 0) # not committed at this path yet (e.g. during the migration): use the legacy location
        executeCommand("git", c("show", paste0("HEAD:tests/testthat/test_data/", ref, ".Rds")), stdout = oldref)
    return(list(old = readRDS(oldref), new = readRDS(newref)))
}

compareRef <- function(ref, tol = 0.00001)
{
    on <- getOldNewRefs(ref)
    waldo::compare(on$old, on$new, tolerance = tol, max_diffs = Inf)
}

# to compare with old TP components format
compareCompRef <- function(ref)
{
    on <- getOldNewRefs(ref)
    tabOld <- as.data.table(on$old)
    tabNew <- as.data.table(on$new, candidates = TRUE)
    setnames(tabOld, c("TP_name", paste0("fragmentMatches", c("", "-positive", "-negative")),
                       paste0("neutralLossMatches", c("", "-positive", "-negative"))),
             c("candidate_name", paste0("totalFragmentMatches", c("", "-positive", "-negative")),
               paste0("totalNeutralLossMatches", c("", "-positive", "-negative"))),
             skip_absent = TRUE)
    tabNew <- removeDTColumnsIfPresent(tabNew, c("fragmentMatches", "neutralLossMatches"))
    waldo::compare(tabOld, tabNew, tolerance = 0.001, max_diffs = Inf)
}

getAllProjectToolDiffs <- function(out)
{
    ref <- file.path("tests", "testthat", "_snaps", "project-tool", "default_process.R")
    allSnaps <- Sys.glob(file.path("tests", "testthat", "_snaps", "project-tool", "*.R"))
    allSnaps <- setdiff(allSnaps, ref)
    file.remove(out)
    for (sn in allSnaps)
    {
        cat(
            sprintf("Snapshot: %s\n", basename(sn)),
            "----\n",
            as.character(diffobj::diffFile(ref, sn, pager = "off", format = "raw", mode = "unified", rds = FALSE,
                                           disp.width = 200)),
            "----\n",
            file = out, sep = "\n", append = TRUE
        )
    }
}
