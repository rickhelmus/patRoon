# SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

scriptGeneratorP <- setRefClass("scriptGeneratorP",
                               fields = list(settings = "list", txtCon = "ANY"))
scriptGeneratorP$methods(
    initialize = function(...)
    {
        txtCon <<- textConnection(NULL, "w")
        return(callSuper(...))
    },
    
    finalize = function()
    {
        if (!is.null(txtCon))
        {
            close(txtCon)
            txtCon <<- NULL
        }
    },
    
    getCode = function() paste0(textConnectionValue(txtCon), collapse = "\n"),
    
    doQuote = function(txt) paste0("\"", txt, "\""),
    
    addText = function(txt) writeLines(txt, txtCon),
    
    addNL = function(count = 1) addText(rep("", count)),
    
    addComment = function(txt, condition = TRUE) { if (condition) addText(paste("#", txt)) },
    
    addHeader = function(title)
    {
        hd <- strrep("-", 25)
        addNL()
        addComment(c(hd, title, hd))
        addNL()
    },
    
    addAssignment = function(var, val, quote = FALSE) addText(paste(var, "<-", if (quote) doQuote(val) else val)),
    
    addCall = function(var, func, args, condition = TRUE, indent = 0)
    {
        if (!condition)
            return(NULL)
        
        if (!is.list(args[[1]]))
            args <- list(args) # HACK: allow unnested lists for cases with one arg
        
        args <- lapply(args, function(a)
        {
            # handle args
            #   - add names if necessary
            #   - handle conditional args
            #   - handle strings
            #   - handle conditional NULLs
            
            if (!is.null(a[["condition"]]) && !a$condition)
                return(NULL)
            
            ret <- a$value
            if (is.null(a[["value"]]) || (!is.null(a[["isNULL"]]) && a$isNULL) ||
                (!is.null(a[["zeroToNULL"]]) && a$zeroToNULL && a$value == 0))
                ret <- "NULL"
            else if (!is.null(a[["quote"]]) && a$quote)
                ret <- doQuote(ret)
            
            if (length(ret) > 1)
                ret <- paste0("c(", paste0(ret, collapse = ", "), ")")
            
            if (!is.null(a[["name"]]))
                ret <- paste(a$name, "=", ret)
            
            return(ret)
        })
        args <- pruneList(args)
        
        argText <- paste0(args, collapse = ", ")
        callPrefix <- paste0(strrep(" ", indent), if (!is.null(var)) paste0(var, " <- ") else "", func, "(")
        singleLineLength <- nchar(callPrefix) + nchar(argText) + nchar(")")
        
        if (singleLineLength > 120)
        {
            argStart <- nchar(callPrefix)
            argPos <- argStart
            argText <- ""
            for (i in seq_along(args))
            {
                a <- args[[i]]
                isLast <- i == length(args)
                if (!isLast)
                    a <- paste0(a, ", ")
                na <- nchar(a)
                if (isLast)
                    na <- na + 1 # +1: for trailing ")" NOTE: the actual addition of ")" is done below
                
                if (argPos > argStart && (argPos + na) > 120)
                {
                    # add a newline and indent if adding the next argument would make the line longer than 120 chars
                    # NOTE: this will not work if the first argument is longer than 120 chars, ignoring that...
                    # NOTE: use trimws() as there might be a trailing whitespace of the previous arg from the addition
                    # of ", " above
                    argText <- paste0(trimws(argText, "right", " "), "\n", strrep(" ", argStart), a)
                    argPos <- argStart + na
                }
                else
                {
                    argText <- paste0(argText, a)
                    argPos <- argPos + na
                }
            }
        }
        
        cl <- paste0(callPrefix, argText, ")")
        addText(cl)
    },
    
    addLoadSuspCall = function(var, file)
    {
        addCall(var, "read.csv", list(
            list(value = file, quote = TRUE)
        ))
    },
    
    addLoadSuspList = function(ionization, suspects, varBase)
    {
        if (ionization != "both")
            addLoadSuspCall(varBase, suspects$single)
        else
        {
            varPos <- paste0(varBase, "Pos"); varNeg <- paste0(varBase, "Neg")
            addLoadSuspCall(varPos, suspects$sets$pos)
            if (nzchar(suspects$sets$neg))
                addLoadSuspCall(varNeg, suspects$sets$neg)
            else
                addAssignment(varNeg, paste0(varBase, "Pos"))
        }
    },
    
    addSuspListEx = function(ionization, exPos, exNeg, varBase)
    {
        if (ionization == "positive")
            addAssignment(varBase, exPos)
        else if (ionization == "negative")
            addAssignment(varBase, exNeg)
        else
        {
            addAssignment(paste0(varBase, "Pos"), exPos)
            addAssignment(paste0(varBase, "Neg"), exNeg)
        }
    },
    
    addScreenCall = function(susp, adductArg, oh = TRUE, am = NULL)
    {
        addCall("fGroups", "screenSuspectsP", list(
            list(value = "fGroups"),
            list(value = susp),
            adductArg,
            # UNDONE: see if below should be moved to param
            list(name = "onlyHits", value = oh),
            list(name = "amend", value = am, condition = !is.null(am))
        ))
    }
)

genScriptInitBlockP <- function(CCSCalibrant, anaInfoData, settingsGen, settingsAna, settingsPre, generator)
{
    addAnaInfo <- function(anaInfoVarName, aid, comment, exPol)
    {
        if (settingsAna$generateAnaInfo == "table")
        {
            if (settingsAna$analysisTableFileType == "embedded")
            {
                generator$addComment("Create analysis table", condition = comment)
                generator$addText(makeAnaInfoR(aid$tab, anaInfoVarName))
            }
            else
            {
                generator$addComment("Load analysis table", condition = comment)
                if (settingsAna$analysisTableFileType == "CSV")
                    generator$addCall(anaInfoVarName, "read.csv", list(value = aid$file, quote = TRUE))
                else # R: NOTE: cannot use addCall() as there is a nested function call
                    generator$addAssignment(anaInfoVarName, sprintf("eval(parse(\"%s\"))", aid$file))
            }
        }
        else if (settingsAna$generateAnaInfo == "dynamic")
        {
            generator$addCall(anaInfoVarName, "generateAnalysisInfo", list(
                list(name = "fromRaw", value = aid$fromRaw, quote = TRUE),
                list(name = "fromCentroid", value = aid$fromCentroid, quote = TRUE),
                list(name = "fromProfile", value = aid$fromProfile, quote = TRUE),
                list(name = "fromIMS", value = aid$fromIMS, quote = TRUE),
                list(name = "convCentroid", value = settingsPre$output$centroid, quote = TRUE),
                list(name = "convProfile", value = settingsPre$output$profile, quote = TRUE),
                list(name = "convIMS", value = settingsPre$output$ims, quote = TRUE)
            ))
        }
        else if (settingsAna$generateAnaInfo == "example")
        {
            pd <- if (settingsGen$IMS$mode != "none") "patRoonDataIMS" else "patRoonData"
            generator$addComment(sprintf("Example data from %s package (triplicate solvent blank + triplicate standard)",
                                         pd), condition = comment)
            generator$addCall(anaInfoVarName, sprintf("%s::exampleAnalysisInfo", pd), list(value = exPol, quote = TRUE))
        }
        else # none
        {
            generator$addComment("NOTE: please set to a valid data.frame with analysis information. See ?`analysis-information` for more details.",
                                 condition = comment)
            generator$addCall(anaInfoVarName, "data.frame", list(
                list(name = "path_centroid", value = "character()"),
                list(name = "analysis", value = "character()"),
                list(name = "replicate", value = "character()"),
                list(name = "blank", value = "character()")
            ))
        }
    }
    addPrepBlock <- function(anaInfoVarName, DAMethodVarName)
    {
        generator$addCall(NULL, "setDAMethod", list(
            list(value = anaInfoVarName),
            list(value = settingsPre$brukerCalib[[DAMethodVarName]], quote = TRUE)
        ), condition = settingsPre$brukerCalib$enabled && nzchar(settingsPre$brukerCalib[[DAMethodVarName]]), indent = 4)
        generator$addCall(NULL, "recalibrarateDAFiles", list(value = anaInfoVarName),
                          condition = settingsPre$brukerCalib$enabled, indent = 4)
        itf <- splitConvTypeFormat(settingsPre$steps$from); otf <- splitConvTypeFormat(settingsPre$steps$to)
        for (i in seq_len(nrow(settingsPre$steps)))
        {
            generator$addCall(NULL, "convertMSFilesP", list(
                list(value = anaInfoVarName)
            ), indent = 4)
        }
    }
    
    generator$addHeader("initialization")
    
    generator$addAssignment("workPath", settingsGen$destination, quote = TRUE)
    generator$addCall(NULL, "setwd", list(value = "workPath"))
    generator$addNL()
    
    if (settingsGen$ionization != "both")
        addAnaInfo("anaInfo", anaInfoData, TRUE, settingsGen$ionization)
    else
    {
        addAnaInfo("anaInfoPos", anaInfoData$positive, TRUE, "positive")
        addAnaInfo("anaInfoNeg", anaInfoData$negative, FALSE, "negative")
    }
    
    if (nrow(settingsPre$steps) > 0 || settingsPre$brukerCalib$enabled)
    {
        generator$addNL()
        generator$addComment("Set to FALSE to skip data pre-treatment")
        generator$addAssignment("doDataPretreatment", TRUE)
        generator$addText("if (doDataPretreatment)\n{")
        if (settingsGen$ionization != "both")
            addPrepBlock("anaInfo", "method")
        else
        {
            addPrepBlock("anaInfoPos", "methodPos")
            generator$addNL()
            addPrepBlock("anaInfoNeg", "methodNeg")
        }
        generator$addText("}")
    }
    
    if (settingsGen$IMS$mode != "none" && settingsGen$IMS$CCSMethod != "none")
    {
        generator$addNL()
        generator$addCall("CCSParams", "getCCSParams", list(
            list(name = "method", value = settingsGen$IMS$CCSMethod, quote = TRUE),
            list(name = "calibrant", value = CCSCalibrant, quote = TRUE,
                 condition = settingsGen$IMS$CCSMethod == "agilent")
        ))
    }
}

genScriptSuspListsBlockP <- function(ionization, IMS, settingsFeat, doSusps, doPiekSusps, doISTDs, generator)
{
    generator$addHeader("setup suspect lists")
    
    pd <- if (IMS$mode != "none") "patRoonDataIMS" else "patRoonData"
    
    if (doSusps)
    {
        if (settingsFeat$exSuspList)
        {
            generator$addComment("Get example suspect list")
            generator$addSuspListEx(ionization, sprintf("%s::suspectsPos", pd), sprintf("%s::suspectsNeg", pd), "suspList")
        }
        else
        {
            generator$addComment("Load suspect list")
            generator$addLoadSuspList(ionization, settingsFeat$suspects, "suspList")
        }
        
        if (IMS$mode != "none" && settingsFeat$IMSSuspCCSPred != "none")
        {
            # UNDONE: also call if IMSSuspCCSPred == "none"?
            
            addACall <- function(varName, add)
            {
                generator$addCall(varName, "assignMobilities", list(
                    list(value = varName),
                    list(name = "from", value = settingsFeat$IMSSuspCCSPred, quote = TRUE),
                    list(name = "CCSParams", value = "CCSParams", condition = IMS$CCSMethod != "none"),
                    list(name = "adducts", value = c(paste0('"', add, '"'), NA)),
                    list(name = "overwrite", value = FALSE)
                ))
            }
            
            generator$addNL()
            generator$addComment("Add mobility and CCS to suspect list(s)")
            if (ionization != "both")
                addACall("suspList", if (ionization == "positive") "[M+H]+" else "[M-H]-")
            else
            {
                addACall("suspListPos", "[M+H]+")
                addACall("suspListNeg", "[M-H]-")
            }
        }
    }
    
    if (doPiekSusps)
    {
        if (doSusps)
            generator$addNL()
        generator$addComment("Init suspect list for piek")
        
        copySusps <- (ionization != "both" && !nzchar(settingsFeat$piekParams$suspects$single)) ||
            (ionization == "both" && !nzchar(settingsFeat$piekParams$suspects$sets$pos))
        if (copySusps)
        {
            if (ionization != "both")
                generator$addAssignment("suspListPiek", "suspList")
            else
            {
                generator$addAssignment("suspListPiekPos", "suspListPos")
                generator$addAssignment("suspListPiekNeg", "suspListNeg")
            }
        }
        else
            generator$addLoadSuspList(ionization, settingsFeat$piekParams$suspects, "suspListPiek")
    }
    
    if (doISTDs)
    {
        if (doSusps || doPiekSusps)
            generator$addNL()
        
        doEx <- (ionization != "both" && !nzchar(settingsFeat$fGroupsAdv$ISTDLists$single)) ||
            (ionization == "both" && !nzchar(settingsFeat$fGroupsAdv$ISTDLists$sets$pos))
        if (doEx)
        {
            generator$addComment("Get example ISTD list")
            generator$addSuspListEx(ionization, sprintf("%s::ISTDListPos", pd), sprintf("%s::ISTDListNeg", pd), "ISTDList")
        }
        else
        {
            generator$addComment("Load ISTD list")
            generator$addLoadSuspList(ionization, settingsFeat$fGroupsAdv$ISTDLists, "ISTDList")
        }
    }
}

genScriptFeaturesBlockP <- function(ionization, IMS, settingsFeat, generator)
{
    addFindFeatures <- function(varName, anaInfoVarName, suspPiekL, suspPiekA)
    {
        fa <- settingsFeat$featAlgo
        generator$addCall(varName, "findFeaturesP", list(
            list(value = anaInfoVarName),
            list(value = if (fa == "XCMS") "xcms3" else tolower(fa), quote = TRUE),
            list(name = "suspects", value = suspPiekL,
                 condition = fa == "piek" && settingsFeat$piekParams$filter == "suspects"),
            list(name = "adduct", value = suspPiekA, quote = TRUE,
                 condition = fa == "piek" && settingsFeat$piekParams$filter == "suspects")
        ))
    }
    
    generator$addHeader("features")
    
    if (settingsFeat$fGroupsAlgo != "SIRIUS") # NOTE: never the case with sets
    {
        generator$addComment("Find all features")
        generator$addComment("NOTE: see the reference manual for many more options",
                             condition = settingsFeat$featAlgo != "Bruker")
        
        if (ionization != "both")
            addFindFeatures("fList", "anaInfo", "suspListPiek", if (ionization == "positive") "[M+H]+" else "[M-H]-")
        else
        {
            addFindFeatures("fListPos", "anaInfoPos", "suspListPiekPos", "[M+H]+")
            addFindFeatures("fListNeg", "anaInfoNeg", "suspListPiekNeg", "[M-H]-")
            generator$addCall("fList", "makeSet", list(
                list(value = "fListPos"),
                list(value = "fListNeg"),
                list(name = "adducts", value = c("[M+H]+", "[M-H]-"), quote = TRUE)
            ))
        }
        generator$addNL()
    }
    
    generator$addComment("Group and align features between analyses")
    generator$addCall("fGroups", "groupFeaturesP", list(
        list(value = "fList", condition = settingsFeat$fGroupsAlgo != "SIRIUS"),
        list(value = "anaInfo", condition = settingsFeat$fGroupsAlgo == "SIRIUS"),
        list(value = if (settingsFeat$fGroupsAlgo == "XCMS") "xcms3" else tolower(settingsFeat$fGroupsAlgo), quote = TRUE)
    ))
    
    generator$addNL()
    generator$addComment("Basic rule based filtering")
    generator$addCall("fGroups", "filterP", list(
        list(value = "fGroups"),
        list(value = "FilterFeatGroupsParam()")
    ))
    
    generator$addNL()
    generator$addComment("Update group properties")
    generator$addCall("fGroups", "updateGroups", list(
        list(value = "fGroups"),
        list(name = "what", value = c("ret", "mz", "mobility"), quote = TRUE),
        list(name = "intWeight", value = FALSE)
    ))
    
    # NOTE: for direct we only want to add CCS calculations, for post there is also the mobility assignment, which can
    # be done better later
    if (IMS$mode == "direct" && IMS$CCSMethod != "none")
    {
        generator$addNL()
        generator$addComment("Assign CCS values")
        generator$addCall("fGroups", "assignMobilitiesP", list(
            list(value = "fGroups"),
            list(value = "AssignMobilitiesFeatureGroupsParam(CCSParams = CCSParams)") # UNDONE: no CCSParams?
        ))
    }
}

genScriptMSPLBlockP <- function(generator)
{
    generator$addHeader("retrieve MS peak lists")
    generator$addCall("mslists", "generateMSPeakListsP", list(
        list(value = "fGroups"),
        list(value = "MSPeakListsParam()")
    ))
}

genScriptComponBlockP <- function(ionization, settingsAnnon, generator)
{
    generator$addHeader("componentization")
    
    generator$addComment("Perform automatic generation of components")
    generator$addCall("components", "generateComponentsP", list(
        list(value = "fGroups"),
        list(value = tolower(settingsAnnon$componAlgo), quote = TRUE),
        list(name = "ionization", value = ionization, quote = TRUE, condition = ionization != "both"),
        list(name = "MSPeakLists", value = "mslists", condition = settingsAnnon$componAlgo == "net" && settingsAnnon$annotateISF)
    ))
    
    if (settingsAnnon$selectIons && settingsAnnon$componAlgo != "nontarget")
    {
        pa <- switch(ionization,
                     positive = "[M+H]+",
                     negative = "[M-H]-",
                     both = c("[M+H]+", "[M-H]-"))
        generator$addCall("fGroups", "selectIonsP", list(
            list(value = "fGroups"),
            list(value = "SelectIonsParam()"),
            list(name = "components", value = "components")
        ))
    }
}

genScriptFGNormBlockP <- function(ionization, settingsFeat, adductArg, generator)
{
    adductArg$condition <- adductArg$condition && settingsFeat$fGroupsAdv$featNorm == "istd"
    
    generator$addHeader("normalization")
    
    if (settingsFeat$fGroupsAdv$featNorm == "istd")
    {
        generator$addNL()
        if (ionization != "both")
            generator$addComment("Set adduct to NULL if ISTD list contains an adduct column")
        
        standards <- if (ionization != "both") "ISTDList" else c("ISTDListPos", "ISTDListNeg")
    }
    else
        standards <- NULL
    
    generator$addCall("fGroups", "normIntsP", list(
        list(value = "fGroups"),
        list(value = "NormIntsParam()"),
        list(name = "standards", value = standards, condition = settingsFeat$fGroupsAdv$featNorm == "istd"),
        adductArg
    ))
}

genScriptScreenBlockP <- function(ionization, settingsFeat, adductArg, amendScrForTPs, generator)
{
    generator$addHeader("suspect screening")
    
    # UNDONE: check relevancy comments below
    if (amendScrForTPs)
        generator$addComment("NOTE: onlyHits is set to FALSE to ensure TPs can be found below")
    else
        generator$addComment("Set onlyHits to FALSE to retain features without suspects (eg for full NTA)")
    if (ionization != "both")
        generator$addComment("Set adduct to NULL if suspect list contains an adduct column")
    
    if (ionization != "both")
        generator$addScreenCall("suspList", adductArg, !amendScrForTPs)
    else
        generator$addScreenCall("list(suspListPos, suspListNeg)", adductArg, !amendScrForTPs)
}

genScriptTPInitBlockP <- function(ionization, IMS, settingsTP, adductArg, amendScrForTPs, generator)
{
    adductArg$condition <- adductArg$condition && settingsTP$TPsAlgo == "logic"
    
    generator$addHeader("transformation products")
    
    if (settingsTP$TPsAlgo != "logic" && settingsTP$TPGenInput == "suspects")
    {
        generator$addComment("Load parent suspect list")
        generator$addLoadSuspCall("suspListParents", settingsTP$TPSuspectList)
        generator$addNL()
    }
    
    generator$addComment("Obtain TPs")
    generator$addCall("TPs", "generateTPsP", list(
        list(value = settingsTP$TPsAlgo, quote = TRUE),
        list(name = "parents", value = switch(settingsTP$TPGenInput,
                                              suspects = "suspListParents",
                                              screening = "fGroups",
                                              all = "NULL"),
             condition = settingsTP$TPsAlgo != "logic"),
        list(name = "fGroups", value = "fGroups", condition = settingsTP$TPsAlgo == "logic"),
        adductArg,
        list(name = "formulas", value = "formulas", condition = settingsTP$TPsAlgo == "ann_form"),
        list(name = "compounds", value = "compounds", condition = settingsTP$TPsAlgo == "ann_comp"),
        list(name = "TPsRef", value = "NULL", condition = settingsTP$TPsAlgo == "ann_comp"),
        list(name = "fGroupsComps", value = "fGroups", condition = settingsTP$TPsAlgo == "ann_comp")
    ))
    
    if (!settingsTP$TPsAlgo %in% c("ann_form", "ann_comp"))
    {
        generator$addNL()
        generator$addComment("Screen TPs")
        generator$addCall("suspListTPs", "convertToSuspects", list(
            list(value = "TPs"),
            list(name = "includeParents", value = FALSE)
        ))
        if (IMS$mode != "none" && settingsTP$suspCCSPred != "none")
        {
            generator$addCall("suspListTPs", "assignMobilities", list(
                list(value = "suspListTPs"),
                list(name = "from", value = settingsTP$suspCCSPred, quote = TRUE),
                list(name = "CCSParams", value = "CCSParams", condition = IMS$CCSMethod != "none"),
                list(name = "adducts", value = c('"[M+H]+"', '"[M-H]-"', NA)),
                list(name = "overwrite", value = FALSE)
            ))
        }
        if (amendScrForTPs)
            generator$addComment("Amend with TP screening")
        generator$addScreenCall("suspListTPs", adductArg, am = if (amendScrForTPs) TRUE else NULL)
    }
}

genScriptFeatMobBlockP <- function(IMS, settingsFeat, doSusps, generator)
{
    defIMM <- getIMSMatchParams("mobility")
    
    generator$addHeader("mobility assignment")
    generator$addCall("fGroups", "assignMobilitiesP", list(
        list(value = "fGroups"),
        list(value = "AssignMobilitiesFeatureGroupsParam(CCSParams = CCSParams)") # UNDONE: no CCSParams?
    ))
}

genScriptAnnBlockP <- function(ionization, IMS, settingsAnn, adductArg, doSusps, addMFDB, generator)
{
    doForms <- nzchar(settingsAnn$formulasAlgo); doComps <- nzchar(settingsAnn$compoundsAlgo)
    
    generator$addHeader("annotation")
    
    generator$addComment("Rule based filtering of MS peak lists. You may want to tweak this. See the manual for more information.")
    generator$addCall("mslists", "filterP", list(
        list(value = "mslists"),
        list(value = "FilterMSPeakListsParam()")
    ))
    
    if (doForms)
    {
        generator$addNL()
        generator$addComment("Calculate formula candidates")
        generator$addCall("formulas", "generateFormulasP", list(
            list(value = "fGroups"),
            list(value = tolower(settingsAnn$formulasAlgo), quote = TRUE),
            list(name = "MSPeakLists", value = "mslists"),
            adductArg
        ))
        if ("formulas" %in% settingsAnn$estIDConf)
        {
            generator$addCall("formulas", "estimateIDConfidenceP", list(
                list(value = "formulas"),
                list(value = "EstimateIDConfidenceParam()"),
                list(name = "IDFile", value = "idlevelrules.yml", quote = TRUE)
            ))
        }
    }
    
    if (doComps)
    {
        generator$addNL()
        
        if (settingsAnn$compoundsAlgo == "Library")
        {
            generator$addComment("Load MS library. You may want to filter it, please see the manuals for more details.")
            generator$addCall("mslibrary", "loadMSLibrary", list(
                list(value = settingsAnn$MSLibraryPath, quote = TRUE),
                list(value = settingsAnn$MSLibraryFormat, quote = TRUE)
            ))
        }
        
        addMFDB <- settingsAnn$compoundsAlgo == "MetFrag" && addMFDB
        if (addMFDB)
        {
            # UNDONE: pass TPs directly to generateCompounds
            generator$addCall(NULL, "convertToMFDB", list(
                list(value = "TPs"),
                list(value = "TP-database.csv", quote = TRUE),
                list(name = "includeParents", value = TRUE)))
        }
        
        generator$addComment("Calculate compound structure candidates")
        
        if (settingsAnn$compoundsAlgo == "SIRIUS")
            generator$addComment("Please see the handbook for SIRIUS login options. If you want to disable automatic login set login=FALSE")
        
        generator$addCall("compounds", "generateCompoundsP", list(
            list(value = "fGroups"),
            list(value = tolower(settingsAnn$compoundsAlgo), quote = TRUE),
            list(name = "MSPeakLists", value = "mslists"),
            adductArg,
            list(name = "config", value = "getSIRIUSConfig()", condition = settingsAnn$compoundsAlgo == "SIRIUS"),
            list(name = "MSLibrary", value = "mslibrary", condition = settingsAnn$compoundsAlgo == "Library")
        ))
        if (settingsAnn$compoundsAlgo == "MetFrag" && doForms)
        {
            generator$addCall("compounds", "addFormulaScoring", list(
                list(value = "compounds"),
                list(value = "formulas"),
                list(name = "updateScore", value = TRUE)
            ))
        }
        if (IMS$mode != "none")
        {
            doConv <- IMS$CCSMethod != "none"; doPred <- settingsAnn$compCCSPred != "none"
            if (doConv || doPred)
            {
                generator$addNL()
                if (doConv && doPred)
                    generator$addComment("Predict and convert mobility and CCS data")
                else if (doConv)
                    generator$addComment("Convert mobility and CCS data (if possible)")
                else
                    generator$addComment("Predict CCS data")
                generator$addCall("compounds", "assignMobilitiesP", list(
                    list(value = "AssignMobilitiesCompoundsParam()"),
                    list(name = "compounds", value = "compounds"),
                    adductArg,
                    list(name = "CCSParams", value = "CCSParams", condition = doConv)
                ))
            }
        }
        if ("compounds" %in% settingsAnn$estIDConf)
        {
            generator$addNL()
            generator$addCall("compounds", "estimateIDConfidenceP", list(
                list(value = "EstimateIDConfidenceParam()"),
                list(name = "compounds", value = "compounds"),
                list(name = "MSPeakLists", value = "mslists"),
                list(name = "formulas", value = "formulas", isNULL = !doForms),
                list(name = "IDFile", value = "idlevelrules.yml", quote = TRUE)
            ))
        }
    }
    
    if (doSusps && "suspects" %in% settingsAnn$estIDConf && (doForms || doComps))
    {
        generator$addNL()
        generator$addComment("Annotate suspects")
        generator$addCall("fGroups", "estimateIDConfidenceP", list(
            list(value = "EstimateIDConfidenceParam()"),
            list(name = "fGroups", value = "fGroups"),
            list(name = "formulas", value = "formulas", isNULL = !doForms),
            list(name = "compounds", value = "compounds", isNULL = !doComps),
            list(name = "MSPeakLists", value = "mslists"),
            list(name = "IDFile", value = "idlevelrules.yml", quote = TRUE)
        ))
    }
}

genScriptTPCompBlockP <- function(doFormAnn, doCompAnn, TPsAlgo, generator)
{
    generator$addHeader("Parent and TP linkage")
    
    generator$addComment("You probably want to prioritize the data before componentization. Please see the handbook for more info.")
    generator$addCall("componentsTP", "generateComponentsP", list(
        list(value = "fGroups"),
        list(value = "tp", quote = TRUE),
        list(name = "fGroupsTPs", value = "fGroups"),
        list(name = "TPs", value = "TPs"),
        list(name = "MSPeakLists", value = "mslists", condition = doFormAnn || doCompAnn),
        list(name = "formulas", value = "formulas", condition = doFormAnn),
        list(name = "compounds", value = "compounds", condition = doCompAnn)
    ))
    
    generator$addNL()
    # UNDONE: comment fine?
    generator$addComment("You may want to configure the filtering step below. By default it does nothing.")
    generator$addCall("componentsTP", "filterP", list(
        list(value = "componentsTP"),
        list(value = "FilterComponentsTPsParam()"),
        list(name = "formulas", value = "formulas", isNULL = !doFormAnn, TPsAlgo == "logic")
    ))
    
    generator$addNL()
    generator$addComment("Only keep linked feature groups")
    generator$addAssignment("fGroups", "fGroups[results = componentsTP]")
}

genScriptReportBlockP <- function(settingsAnn, settingsReport, doTPs, generator)
{
    # UNDONE: for now TP components are always reported instead of others
    componVal <- if (doTPs)
        "componentsTP"
    else if (nzchar(settingsAnn$componAlgo) && (!settingsAnn$selectIons || settingsAnn$componAlgo == "nontarget"))
        "components"
    else
        "NULL"
    doForms <- nzchar(settingsAnn$formulasAlgo); doComps <- nzchar(settingsAnn$compoundsAlgo)
    
    generator$addHeader("reporting")
    
    if ("HTML" %in% settingsReport$reportGen)
    {
        generator$addComment("Advanced report settings can be edited in the report.yml file.")
        generator$addCall(NULL, "report", list(
            list(value = "fGroups"),
            list(name = "MSPeakLists", value = "mslists", isNULL = !doForms && !doComps),
            list(name = "formulas", value = "formulas", isNULL = !doForms),
            list(name = "compounds", value = "compounds", isNULL = !doComps),
            list(name = "components", value = componVal),
            list(name = "TPs", value = "TPs", condition = doTPs),
            list(name = "settingsFile", value = "report.yml", quote = TRUE),
            list(name = "openReport", value = TRUE)
        ))
    }
    
    if ("legacy" %in% settingsReport$reportGen)
    {
        if ("HTML" %in% settingsReport$reportGen)
            generator$addNL()
        
        generator$addComment("Generate reports with legacy interface.")
        generator$addCall(NULL, "reportCSV", condition = "CSV" %in% settingsReport$reportLegacy, list(
            list(value = "fGroups"),
            list(name = "path", value = "report", quote = TRUE),
            list(name = "formulas", value = "formulas", isNULL = !doForms),
            list(name = "compounds", value = "compounds", isNULL = !doComps),
            list(name = "components", value = componVal)
        ))
        generator$addCall(NULL, "reportPDF", condition = "PDF" %in% settingsReport$reportLegacy, list(
            list(value = "fGroups"),
            list(name = "path", value = "report", quote = TRUE),
            list(name = "formulas", value = "formulas", isNULL = !doForms),
            list(name = "compounds", value = "compounds", isNULL = !doComps),
            list(name = "MSPeakLists", value = "mslists", isNULL = !doForms && !doComps),
            list(name = "components", value = componVal)
        ))
    }
}

getScriptCodeP <- function(CCSCalibrant, anaInfoData, settings, noDate)
{
    ionization <- settings$general$ionization
    doSusps <- settings$features$exSuspList || (ionization != "both" && nzchar(settings$features$suspects$single)) ||
        (ionization == "both" && nzchar(settings$features$suspects$sets$pos))
    doPiekSusps <- settings$features$featAlgo == "piek" && settings$features$piekParams$filter == "suspects"
    doMSPLCompon <- settings$annotation$componAlgo == "net" && settings$annotation$annotateISF
    doFGNorm <- settings$features$fGroupsAdv$featNorm != "none" || settings$features$fGroupsAdv$groupNorm
    doISTDs <- doFGNorm && settings$features$fGroupsAdv$featNorm == "istd"
    doTPs <- nzchar(settings$TP$TPsAlgo)
    doTPsStructScr <- doTPs && settings$TP$TPsAlgo %in% c("biotransformer", "cts", "library")
    doTPsAnn <- doTPs && settings$TP$TPsAlgo %in% c("ann_form", "ann_comp")
    amendScrForTPs <- doSusps && doTPsStructScr && settings$TP$TPGenInput == "screening"
    
    # This will be passed to script generators for suspect screening, annotation etc. We do the conditional here, so we
    # don't need to pass all the conditional variables to the generator functions.
    adductArg <- list(
        name = "adduct", value = if (ionization == "positive") "[M+H]+" else "[M-H]-",
        quote = TRUE,
        condition = ionization != "both" &&
            (!nzchar(settings$annotation$componAlgo) || settings$annotation$componAlgo == "nontarget" || !settings$annotation$selectIons)
    )
    
    generator <- scriptGeneratorP$new()
    
    if (!noDate)
        generator$addComment(paste("Script automatically generated on", date()))
    generator$addNL()
    generator$addCall(NULL, "library", list(value = "patRoon"))
    
    genScriptInitBlock(CCSCalibrant, anaInfoData, settings$general, settings$analyses, settings$preTreatment, generator)
    
    if (doSusps || doPiekSusps || doISTDs)
        genScriptSuspListsBlockP(ionization, settings$general$IMS, settings$features, doSusps, doPiekSusps, doISTDs, generator)
    
    genScriptFeaturesBlockP(ionization, settings$general$IMS, settings$features, generator)
    
    if (nzchar(settings$annotation$componAlgo))
    {
        if (doMSPLCompon)
            genScriptMSPLBlockP(generator) # needed for ISF annotations
        genScriptComponBlockP(ionization, settings$annotation, generator)
    }
    
    if (doFGNorm)
        genScriptFGNormBlockP(ionization, settings$features, adductArg, generator)
    
    if (doSusps)
        genScriptScreenBlockP(ionization, settings$features, adductArg, amendScrForTPs, generator)
    
    # NOTE: we do TPs from ann_form/ann_comp later as it needs feature annotations (and doesn't need screening of TP
    # suspects)
    if (doTPs && !doTPsAnn)
        genScriptTPInitBlockP(ionization, settings$general$IMS, settings$TP, adductArg, amendScrForTPs, generator)
    
    if (settings$general$IMS$mode == "post")
        genScriptFeatMobBlockP(settings$general$IMS, settings$features, doSusps, generator)
    
    if (nzchar(settings$annotation$formulasAlgo) || nzchar(settings$annotation$compoundsAlgo))
    {
        if (!doMSPLCompon)
            genScriptMSPLBlockP(generator)
        addMFDB <- doTPsStructScr && settings$TP$TPDoMFDB
        genScriptAnnBlockP(ionization, settings$general$IMS, settings$annotation, adductArg, doSusps, addMFDB, generator)
    }
    
    if (doTPs)
    {
        if (doTPsAnn)
            genScriptTPInitBlockP(ionization, settings$general$IMS, settings$TP, adductArg, amendScrForTPs, generator)
        genScriptTPCompBlockP(nzchar(settings$annotation$formulasAlgo), nzchar(settings$annotation$compoundsAlgo),
                             settings$TP$TPsAlgo, generator)
    }
    
    if (length(settings$report$reportGen) > 0)
        genScriptReportBlockP(settings$annotation, settings$report, doTPs, generator)
    
    generator$addNL()
    
    return(generator$getCode())
}
