# SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

scriptGeneratorP <- setRefClass("scriptGeneratorP",
                               fields = list(settings = "list", txtCon = "ANY", pipeActive = "logical",
                                             pipePending = "character", pipePendingOp = "character"))
scriptGeneratorP$methods(
    initialize = function(...)
    {
        txtCon <<- textConnection(NULL, "w")
        pipeActive <<- FALSE
        pipePending <<- NA_character_
        pipePendingOp <<- NA_character_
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

    addNL = function(count = 1)
    {
        if (pipeActive)
            flushPipePending()
        addText(rep("", count))
    },

    addComment = function(txt, condition = TRUE)
    {
        if (condition)
        {
            if (pipeActive)
                flushPipePending()
            addText(paste("#", txt))
        }
    },

    addHeader = function(title)
    {
        hd <- strrep("-", 25)
        addNL()
        addComment(c(hd, title, hd))
        addNL()
    },

    addAssignment = function(var, val, quote = FALSE) addText(paste(var, "<-", if (quote) doQuote(val) else val)),

    # Renders a call (without writing it), so it can be reused for regular calls and pipe steps
    formatCall = function(var, func, args, indent = 0)
    {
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

        if (any(grepl("\n", args, fixed = TRUE)))
        {
            # Expanded rendering for arguments containing newlines (eg a nested pipe): put func( on its own
            # line, one argument per line at indent + 4 and the closing ) at indent. Newlines inside the
            # arguments are kept as-is, so nested calls must be rendered with the correct absolute indent.
            innerIndent <- strrep(" ", indent + 4)
            argLines <- paste0(innerIndent, args)
            if (length(argLines) > 1)
                argLines[-length(argLines)] <- paste0(argLines[-length(argLines)], ",")
            return(paste0(callPrefix, "\n", paste0(argLines, collapse = "\n"), "\n", strrep(" ", indent), ")"))
        }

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

        return(paste0(callPrefix, argText, ")"))
    },

    addCall = function(var, func, args, condition = TRUE, indent = 0)
    {
        if (!condition)
            return(NULL)

        addText(formatCall(var, func, args, indent))
    },

    # Pipe functionality: a linearized workflow is generated as 'wf <- workflow(...) %>% step1 %>% ... %>% stepN'.
    # Steps are buffered in pipePending (with its operator in pipePendingOp) and only written once the next
    # step/comment/NL arrives; endPipe() writes the last step without a trailing pipe operator. The operator
    # defaults to %>% but can be %T>% (tee pipe, via setPipeOp) for steps that should not consume the piped value.
    setPipeOp = function(op)
    {
        if (pipeActive && !is.na(pipePending))
            pipePendingOp <<- op
    },

    flushPipePending = function()
    {
        if (pipeActive && !is.na(pipePending))
        {
            addText(paste0(pipePending, " ", pipePendingOp))
            pipePending <<- NA_character_
            pipePendingOp <<- NA_character_
        }
    },

    startPipe = function(lhs, func, args)
    {
        pipeActive <<- TRUE
        pipePending <<- NA_character_
        pipePendingOp <<- NA_character_
        addText(paste0(lhs, " <- ", formatCall(NULL, func, args, 0), " %>%"))
    },

    addPipeStep = function(func, args, condition = TRUE, op = "%>%")
    {
        if (!condition)
            return(NULL)

        flushPipePending()
        pipePending <<- formatCall(NULL, func, args, 4)
        pipePendingOp <<- op
    },

    addPipeRaw = function(txt, condition = TRUE, op = "%>%")
    {
        if (!condition)
            return(NULL)

        flushPipePending()
        pipePending <<- paste0(strrep(" ", 4), txt)
        pipePendingOp <<- op
    },

    addPipeComment = function(txt, condition = TRUE)
    {
        if (!condition)
            return(NULL)

        flushPipePending()
        addText(paste0(strrep(" ", 4), "# ", txt))
    },

    endPipe = function()
    {
        if (pipeActive && !is.na(pipePending))
        {
            addText(pipePending)
            pipePending <<- NA_character_
            pipePendingOp <<- NA_character_
        }
        pipeActive <<- FALSE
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

    addScreenPipeStep = function(susp, adductArg, oh = TRUE, am = NULL)
    {
        flushPipePending()
        pipePending <<- formatCall(NULL, "screenSuspectsP", list(
            list(name = "suspects", value = susp),
            adductArg,
            # UNDONE: see if below should be moved to param
            list(name = "onlyHits", value = oh),
            list(name = "amend", value = am, condition = !is.null(am))
        ), 4)
        pipePendingOp <<- "%>%"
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
    fa <- settingsFeat$featAlgo
    ga <- settingsFeat$fGroupsAlgo
    featAlgo <- if (fa == "XCMS") "xcms3" else tolower(fa)
    groupAlgo <- if (ga == "XCMS") "xcms3" else tolower(ga)

    generator$addPipeComment("Features")

    if (ga != "SIRIUS") # NOTE: never the case with sets
    {
        generator$addPipeComment("Find all features")
        generator$addPipeComment("NOTE: see the reference manual for many more options",
                                 condition = fa != "Bruker")

        piekSusps <- fa == "piek" && settingsFeat$piekParams$filter == "suspects"
        generator$addPipeStep("findFeaturesP", list(
            list(value = featAlgo, quote = TRUE),
            list(name = "suspects",
                 value = if (ionization != "both") "suspListPiek" else "list(suspListPiekPos, suspListPiekNeg)",
                 condition = piekSusps),
            list(name = "adduct", value = if (ionization == "positive") "[M+H]+" else "[M-H]-", quote = TRUE,
                 condition = piekSusps && ionization != "both")
        ))
        if (ionization == "both")
            generator$addPipeStep("makeSet", list(
                list(name = "adducts", value = c("[M+H]+", "[M-H]-"), quote = TRUE)
            ))
    }

    generator$addPipeComment("Group and align features between analyses")
    generator$addPipeStep("groupFeaturesP", list(
        list(value = groupAlgo, quote = TRUE)
    ))

    generator$addPipeComment("Basic rule based filtering")
    generator$addPipeStep("filterP", list(
        list(value = "FilterFeatGroupsParam()")
    ))

    generator$addPipeComment("Update group properties")
    generator$addPipeStep("updateGroups", list(
        list(name = "what", value = c("ret", "mz", "mobility"), quote = TRUE),
        list(name = "intWeight", value = FALSE)
    ))

    # NOTE: for direct we only want to add CCS calculations, for post there is also the mobility assignment, which can
    # be done better later
    if (IMS$mode == "direct" && IMS$CCSMethod != "none")
    {
        generator$addPipeComment("Assign CCS values")
        generator$addPipeStep("assignMobilitiesP", list(
            list(value = "AssignMobilitiesFeatureGroupsParam(CCSParams = CCSParams)") # UNDONE: no CCSParams?
        ))
    }
}

genScriptMSPLBlockP <- function(generator)
{
    generator$addPipeStep("generateMSPeakListsP", list(
        list(value = "MSPeakListsParam()")
    ))

    generator$addPipeComment("Rule based filtering of MS peak lists. You may want to tweak this. See the manual for more information.")
    generator$addPipeStep("filterP", list(
        list(value = "FilterMSPeakListsParam()")
    ))
}

genScriptComponBlockP <- function(ionization, settingsAnnon, generator)
{
    generator$addPipeComment("Componentization")
    generator$addPipeComment("Perform automatic generation of components")
    generator$addPipeStep("generateComponentsP", list(
        list(value = tolower(settingsAnnon$componAlgo), quote = TRUE),
        list(name = "ionization", value = ionization, quote = TRUE, condition = ionization != "both")
    ))

    if (settingsAnnon$selectIons && settingsAnnon$componAlgo != "nontarget")
    {
        pa <- switch(ionization,
                     positive = "[M+H]+",
                     negative = "[M-H]-",
                     both = c("[M+H]+", "[M-H]-"))
        generator$addPipeStep("selectIonsP", list(
            list(value = "SelectIonsParam()"),
            list(name = "prefAdduct", value = pa, quote = TRUE)
        ))
    }
}

genScriptFGNormBlockP <- function(ionization, settingsFeat, adductArg, generator)
{
    adductArg$condition <- adductArg$condition && settingsFeat$fGroupsAdv$featNorm == "istd"

    generator$addPipeComment("Normalization")

    if (settingsFeat$fGroupsAdv$featNorm == "istd")
    {
        if (ionization != "both")
            generator$addPipeComment("Set adduct to NULL if ISTD list contains an adduct column")

        standards <- if (ionization != "both") "ISTDList" else c("ISTDListPos", "ISTDListNeg")
    }
    else
        standards <- NULL

    generator$addPipeStep("normIntsP", list(
        list(value = "NormIntsParam()"),
        list(name = "standards", value = standards, condition = settingsFeat$fGroupsAdv$featNorm == "istd"),
        adductArg
    ))
}

genScriptScreenBlockP <- function(ionization, settingsFeat, adductArg, amendScrForTPs, generator)
{
    generator$addPipeComment("Suspect screening")

    # UNDONE: check relevancy comments below
    if (amendScrForTPs)
        generator$addPipeComment("NOTE: onlyHits is set to FALSE to ensure TPs can be found below")
    else
        generator$addPipeComment("Set onlyHits to FALSE to retain features without suspects (eg for full NTA)")
    if (ionization != "both")
        generator$addPipeComment("Set adduct to NULL if suspect list contains an adduct column")

    if (ionization != "both")
        generator$addScreenPipeStep("suspList", adductArg, !amendScrForTPs)
    else
        generator$addScreenPipeStep("list(suspListPos, suspListNeg)", adductArg, !amendScrForTPs)
}

genScriptTPInitBlockP <- function(ionization, IMS, settingsTP, adductArg, amendScrForTPs, generator)
{
    adductArg$condition <- adductArg$condition && settingsTP$TPsAlgo == "logic"

    generator$addPipeComment("Transformation products")
    generator$addPipeComment("Obtain TPs")
    generator$addPipeStep("generateTPsP", list(
        list(value = tolower(settingsTP$TPsAlgo), quote = TRUE),
        list(name = "parents", value = settingsTP$TPSuspectList, quote = TRUE,
             condition = settingsTP$TPsAlgo != "logic" && settingsTP$TPGenInput == "suspects" && nzchar(settingsTP$TPSuspectList)),
        list(name = "parents", value = "NULL",
             condition = settingsTP$TPsAlgo != "logic" && settingsTP$TPGenInput == "all"),
        # NOTE: TPGenInput == "screening" uses the default parents = "fGroups"
        adductArg
    ))

    if (!settingsTP$TPsAlgo %in% c("ann_form", "ann_comp"))
    {
        generator$addPipeComment("Screen TPs")
        suspTPs <- "convertToSuspects(.$TPs)"
        if (IMS$mode != "none" && settingsTP$suspCCSPred != "none")
        {
            # nested pipe inside the suspects argument
            suspTPs <- paste0(suspTPs, " %>%\n",
                              generator$formatCall(NULL, "assignMobilities", list(
                                  list(name = "from", value = settingsTP$suspCCSPred, quote = TRUE),
                                  list(name = "CCSParams", value = "CCSParams", condition = IMS$CCSMethod != "none"),
                                  list(name = "adducts", value = c('"[M+H]+"', '"[M-H]-"', NA)),
                                  list(name = "overwrite", value = FALSE)
                              ), 12))
        }
        if (amendScrForTPs)
            generator$addPipeComment("Amend with TP screening")
        generator$addScreenPipeStep(suspTPs, adductArg, TRUE, am = if (amendScrForTPs) TRUE else NULL)
    }
}

genScriptFeatMobBlockP <- function(IMS, settingsFeat, doSusps, generator)
{
    generator$addPipeComment("Mobility assignment")
    generator$addPipeStep("assignMobilitiesP", list(
        list(value = "AssignMobilitiesFeatureGroupsParam(CCSParams = CCSParams)") # UNDONE: no CCSParams?
    ))
}

genScriptAnnBlockP <- function(ionization, IMS, settingsAnn, adductArg, doSusps, addMFDB, generator)
{
    doForms <- nzchar(settingsAnn$formulasAlgo); doComps <- nzchar(settingsAnn$compoundsAlgo)

    generator$addPipeComment("Annotation")

    if (doForms)
    {
        generator$addPipeComment("Calculate formula candidates")
        generator$addPipeStep("generateFormulasP", list(
            list(value = tolower(settingsAnn$formulasAlgo), quote = TRUE),
            adductArg
        ))
    }

    if (doComps)
    {
        addMFDB <- settingsAnn$compoundsAlgo == "MetFrag" && addMFDB

        generator$addPipeComment("Calculate compound structure candidates")

        if (settingsAnn$compoundsAlgo == "SIRIUS")
            generator$addPipeComment("Please see the handbook for SIRIUS login options. If you want to disable automatic login set login=FALSE")

        generator$addPipeStep("generateCompoundsP", list(
            list(value = tolower(settingsAnn$compoundsAlgo), quote = TRUE),
            adductArg,
            list(name = "database", value = ".$TPs", condition = addMFDB),
            list(name = "config", value = "getSIRIUSConfig()", condition = settingsAnn$compoundsAlgo == "SIRIUS"),
            list(name = "MSLibrary", value = "mslibrary", condition = settingsAnn$compoundsAlgo == "Library")
        ))
        if (settingsAnn$compoundsAlgo == "MetFrag" && doForms)
        {
            generator$addPipeStep("addFormulaScoring", list(
                list(name = "updateScore", value = TRUE)
            ))
        }
        if (IMS$mode != "none")
        {
            doConv <- IMS$CCSMethod != "none"; doPred <- settingsAnn$compCCSPred != "none"
            if (doConv || doPred)
            {
                if (doConv && doPred)
                    generator$addPipeComment("Predict and convert mobility and CCS data")
                else if (doConv)
                    generator$addPipeComment("Convert mobility and CCS data (if possible)")
                else
                    generator$addPipeComment("Predict CCS data")
                generator$addPipeStep("assignMobilitiesP", list(
                    list(value = "AssignMobilitiesCompoundsParam()"),
                    adductArg,
                    list(name = "CCSParams", value = "CCSParams", condition = doConv)
                ))
            }
        }
    }

    # NOTE: called only once here (after all objects are generated); the workflow method automatically applies it to
    # formulas, compounds and screening feature groups
    doIDConf <- (doForms && "formulas" %in% settingsAnn$estIDConf) ||
        (doComps && "compounds" %in% settingsAnn$estIDConf) ||
        (doSusps && "suspects" %in% settingsAnn$estIDConf && (doForms || doComps))
    if (doIDConf)
    {
        generator$addPipeComment("Estimate ID confidence levels")
        generator$addPipeStep("estimateIDConfidenceP", list(
            list(value = "EstimateIDConfidenceParam()"),
            list(name = "IDFile", value = "idlevelrules.yml", quote = TRUE)
        ))
    }
}

genScriptTPCompBlockP <- function(doFormAnn, doCompAnn, TPsAlgo, generator)
{
    generator$addPipeComment("Parent and TP linkage")

    generator$addPipeComment("You probably want to prioritize the data before componentization. Please see the handbook for more info.")
    generator$addPipeStep("generateComponentsP", list(
        list(value = "tp", quote = TRUE)
    ))

    # UNDONE: comment fine?
    generator$addPipeComment("You may want to configure the filtering step below. By default it does nothing.")
    generator$addPipeStep("filterP", list(
        list(value = "FilterComponentsTPsParam()")
    ))

    generator$addPipeComment("Only keep linked feature groups")
    generator$addPipeRaw(".[, results = TRUE]")
}

genScriptReportBlockP <- function(settingsReport, generator)
{
    if ("HTML" %in% settingsReport$reportGen)
    {
        generator$addPipeComment("Reporting")
        generator$addPipeComment("Advanced report settings can be edited in the report.yml file.")
        generator$addPipeStep("report", list(
            list(name = "settingsFile", value = "report.yml", quote = TRUE),
            list(name = "openReport", value = TRUE)
        ))
    }
}

# Legacy reports are added to the pipe with the tee pipe (%T>%): they work on featureGroups and related objects
# (accessed via .$...), not on the workflow object itself. The tee operator is set on the *previous* step, so the
# workflow value keeps flowing through the chain (the legacy calls use the . placeholder and return NULL).
genScriptReportLegacyBlockP <- function(settingsAnn, settingsReport, doTPs, generator)
{
    if (!("legacy" %in% settingsReport$reportGen))
        return(NULL)

    doForms <- nzchar(settingsAnn$formulasAlgo); doComps <- nzchar(settingsAnn$compoundsAlgo)
    componVal <- if (doTPs || (nzchar(settingsAnn$componAlgo) && (!settingsAnn$selectIons || settingsAnn$componAlgo == "nontarget")))
        ".$components"
    else
        "NULL"

    doCSV <- "CSV" %in% settingsReport$reportLegacy; doPDF <- "PDF" %in% settingsReport$reportLegacy
    if (doCSV || doPDF)
        generator$setPipeOp("%T>%") # tee operator on the previous step, before comments flush it
    generator$addPipeComment("Reporting (legacy interface)")
    generator$addPipeComment("Generate reports with legacy interface.")
    # NOTE: every legacy call needs a tee operator (%T>%): magrittr would otherwise insert the previous return
    # value (NULL) as first argument of the next call. formatCall(indent = 0) is unindented; addPipeRaw adds indent.
    if (doCSV)
        generator$addPipeRaw(generator$formatCall(NULL, "reportCSV", list(
            list(value = ".$fGroups"),
            list(name = "path", value = "report", quote = TRUE),
            list(name = "formulas", value = ".$formulas", isNULL = !doForms),
            list(name = "compounds", value = ".$compounds", isNULL = !doComps),
            list(name = "components", value = componVal)
        ), 0), op = "%T>%")
    if (doPDF)
        generator$addPipeRaw(generator$formatCall(NULL, "reportPDF", list(
            list(value = ".$fGroups"),
            list(name = "path", value = "report", quote = TRUE),
            list(name = "formulas", value = ".$formulas", isNULL = !doForms),
            list(name = "compounds", value = ".$compounds", isNULL = !doComps),
            list(name = "MSPeakLists", value = ".$MSPeakLists", isNULL = !doForms && !doComps),
            list(name = "components", value = componVal)
        ), 0), op = "%T>%")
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

    genScriptInitBlockP(CCSCalibrant, anaInfoData, settings$general, settings$analyses, settings$preTreatment, generator)

    if (doSusps || doPiekSusps || doISTDs)
        genScriptSuspListsBlockP(ionization, settings$general$IMS, settings$features, doSusps, doPiekSusps, doISTDs, generator)

    if (settings$annotation$compoundsAlgo == "Library")
    {
        generator$addNL()
        generator$addComment("Load MS library. You may want to filter it, please see the manuals for more details.")
        generator$addCall("mslibrary", "loadMSLibrary", list(
            list(value = settings$annotation$MSLibraryPath, quote = TRUE),
            list(value = settings$annotation$MSLibraryFormat, quote = TRUE)
        ))
    }

    generator$addHeader("workflow")
    if (ionization != "both")
        generator$startPipe("wf", "workflow", list(list(value = "anaInfo")))
    else
        generator$startPipe("wf", "workflowSet", list(
            list(name = "positive", value = "anaInfoPos"),
            list(name = "negative", value = "anaInfoNeg")
        ))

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
        genScriptReportBlockP(settings$report, generator)

    genScriptReportLegacyBlockP(settings$annotation, settings$report, doTPs, generator)

    generator$endPipe()

    generator$addNL()

    return(generator$getCode())
}
