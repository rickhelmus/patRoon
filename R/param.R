# SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

#' @include generics.R
NULL

paramListFillDefaults <- function(paramList, definitions)
{
    fillDefaults <- function(li, defs)
    {
        Map(names(li), li, f = function(name, value)
        {
            if (isDefault(value))
                return(defs[[name]])
            else if (is.list(value) && !is.data.frame(value))
                return(fillDefaults(value, defs[[name]]))
            else
                return(value)
        })
    }
    return(fillDefaults(paramList, sapply(definitions, "[[", "default", simplify = FALSE)))
}

getParamImportClosure <- function()
{
    cachedImports <- list()
    function(configDir, subDir, baseName)
    {
        configFiles <- file.path(configDir, subDir, paste0(baseName, c(".R", ".json", ".yml")))
        configTypes <- c("R", "json", "yaml")
        configFileInd <- which(file.exists(configFiles))[1]
        if (is.na(configFileInd))
            return(NULL)
        
        configFile <- configFiles[[configFileInd]]
        configHash <- makeFileHash(configFile)
        cached <- cachedImports[[configFile]]
        if (is.null(cached) || cached$hash != configHash)
        {
            cached <- list(hash = configHash, object = importParam(configTypes[[configFileInd]], configFile))
            cachedImports[[configFile]] <<- cached
        }
        return(cached$object)
    }
}

doGetParamImport <- getParamImportClosure()

param <- setClass("param", slots = c(name = "character", baseName = "character", subDir = "character",
                                     description = "character", version = "character", date = "POSIXct",
                                     definitions = "ParamConfigDefs", data = "list"),
                  contains = "VIRTUAL")


setMethod("initialize", "param", function(.Object, name, baseName, subDir, description, version,
                                          definitions, ..., configDir = file.path(getwd(), "config"),
                                          template = character())
{
    if (!is.null(configDir))
        checkmate::assertString(configDir)

    date <- Sys.time()
    data <- NULL
    if (!is.null(configDir))
    {
        objImp <- doGetParamImport(configDir, subDir, baseName)
        if (!is.null(objImp))
        {
            if (class(objImp) != class(.Object))
                stop(sprintf("Imported parameter class is wrong; is '%s' but should be '%s'", class(objImp),
                             class(.Object)), call. = FALSE)
            name <- objImp@name; version <- objImp@version; date <- objImp@date; data <- objImp@data
        }
    }

    if (is.null(data))
    {
        # construct template data with defaults
        makeDefsFromList <- function(li)
        {
            sapply(li, function(e)
            {
                return(if (is.list(e) && !is.data.frame(e) && length(e) > 0) makeDefsFromList(e) else .default(e))
            }, simplify = FALSE)
        }
        data <- sapply(definitions, "[[", "default", simplify = FALSE)
        data <- makeDefsFromList(data)
    }
    data <- modifyList(data, list(...), keep.null = TRUE)
 
    callNextMethod(.Object, name = name, baseName = baseName, subDir = subDir, description = description, version = version,
                   date = date, definitions = definitions, data = data)
})

setValidity("param", function(object)
{
    ac <- checkmate::makeAssertCollection()
    
    parsFilled <- paramListFillDefaults(object@data, object@definitions)

    # Automated validation using definitions
    for (paramName in names(object@definitions))
    {
        def <- object@definitions[[paramName]]
        value <- parsFilled[[paramName]]

        if (is.null(value) && (!is.null(def[["null.ok"]]) && def$null.ok))
            next
        if (is.null(def[["type"]]))
            next # checked elsewhere
        
        cmfunc <- switch(def$type,
            number = checkmate::assertNumber,
            character = checkmate::assertCharacter,
            numeric = checkmate::assertNumeric,
            string = checkmate::assertString,
            flag = checkmate::assertFlag,
            choice = checkmate::assertChoice,
            subset = checkmate::assertSubset,
            list = checkmate::assertList,
            data.frame = checkmate::assertDataFrame,
            count = checkmate::assertCount,
            "function" = \(x, ...) match.fun(x),
            range = assertRange,
            scoreRange = assertScoreRange,
            sets = assertSetsType,
            EICParams = assertEICParams,
            specSimParams = assertSpecSimParams,
            normalizationMethod = assertNormalizationMethod,
            IMS = assertIMSArg,
            IMSMatchParams = assertIMSMatchParams,
            IMSRangeParams = assertIMSRangeParams,
            applyIMS = assertApplyIMSArg,
            CCSParams = assertCCSParams,
            TPStructParams = assertTPStructParams,
            concUnit = assertConcUnit,
            predAggrParams = assertPredAggrParams
        )
        
        if (is.null(cmfunc))
            stop(sprintf("Unknown type '%s' for parameter '%s'", def$type, paramName), call. = FALSE)
        
        do.call(cmfunc, c(list(x = value), def$typeCheckArgs, list(add = ac)))
    }

    OK <- tryCatch(checkmate::reportAssertions(ac), error = function(e) e)

    return(OK)
})

setMethod("as.list", "param", function(x, fill = TRUE) if (fill) paramListFillDefaults(x@data, x@definitions) else x@data)
setAs("param", "list", function(from) as.list(from))

setMethod("show", "param", function(object)
{
    objL <- as.list(object)
    
    printf("Parameter class: %s\n", object@name)
    printf("Base name: %s\n", object@baseName)
    printf("Sub-directory: %s\n", object@subDir)
    printf("Description: %s\n", object@description)
    printf("Version: %s\n", object@version)
    printf("Date created: %s\n", format(object@date))
    printf("Parameters (%d in total)\n", length(objL))
    # UNDONE: mark defaults
    values <- sapply(objL, \(x) if (is.function(x)) paste0(deparse(x, nlines = 2), collapse = "") else as.character(x))
    print(data.table(parameter = names(object@definitions), value = values,
                     description = sapply(object@definitions, "[[", "description")))
})

setMethod("[[", c("param", "ANY", "missing"), function(x, i, j)
{
    return(x@data[[i]])
})

setReplaceMethod("[[", c("param", "ANY", "missing"), function(x, i, j, value)
{
    checkmate::assertChoice(i, names(x@definitions))
    x@data[[i]] <- value
    validObject(x)
    return(x)
})

setMethod("$", "param", function(x, name)
{
    eval(substitute(x@data$NAME_ARG, list(NAME_ARG = name)))
})

setReplaceMethod("$", "param", function(x, name, value)
{
    checkmate::assertChoice(name, names(x@definitions))
    eval(substitute(x@data$NAME_ARG <- VALUE_ARG, list(NAME_ARG = name, VALUE_ARG = value)))
    validObject(x)
    return(x)
})

setMethod("names", "param", function(x) names(x@definitions))
setMethod("length", "param", function(x) length(x@definitions))

setMethod("export", "param", function(obj, type, out, advanced = TRUE)
{
    checkmate::assertChoice(type, c("R", "json", "yaml"))
    checkmate::assertFlag(advanced)
    regularNames <- names(obj@definitions)[!sapply(as.list(obj@definitions), \(def) isTRUE(def$advanced))]
    advancedNames <- setdiff(names(obj@definitions), regularNames)
    exp <- list(
        name = obj@name,
        classType = class(obj),
        version = obj@version,
        date = obj@date, # UNDONE: fix this for YAML export
        data = obj@data[regularNames]
    )
    if (advanced && length(advancedNames) > 0)
        exp$advanced <- obj@data[advancedNames]
    
    if (type != "R")
    {
        # prep defaults
        exp$data <- rapply(exp$data, classes = ".default", how = "replace", function(x)
        {
            if (!hasDefaultSet(x))
                return(if (type == "json") jsonlite::unbox(".default") else ".default")

            return(list(.default = x@def))
        })
    }
    
    if (type == "R")
        constructive::construct_dump(list(param = exp), out)
    else if (type == "json")
    {
        # unbox scalars
        n <- c("name", "classType", "version", "date")
        exp[n] <- lapply(exp[n], jsonlite::unbox)
        unboxData <- function(data)
        {
            Map(names(data), data, f = function(name, value)
            {
                if (!is.null(obj@definitions[[name]]$type) && obj@definitions[[name]]$type %in% c("number", "string", "flag", "choice", "count") && !is.list(value))
                    value <- tryCatch(jsonlite::unbox(value), error = function(...) NULL)
                return(value)
            })
        }
        exp$data <- unboxData(exp$data)
        if (!is.null(exp$advanced))
            exp$advanced <- unboxData(exp$advanced)
        jsonlite::write_json(exp, out, pretty = TRUE)
    }
    else if (type == "yaml")
        yaml::write_yaml(exp, out) # UNDONE: keep this? Format is probably only suitable for simple params
})

importParam <- function(type, inFile)
{
    checkmate::assertChoice(type, c("R", "json", "yaml"))
    imp <- if (type == "R")
        eval(parse(inFile))
    else if (type == "json")
        jsonlite::read_json(inFile, simplifyVector = TRUE)
    else # if (type == "yaml")
        yaml::read_yaml(inFile)
    
    if (type != "R")
    {
        convertDefaults <- function(x)
        {
            if (is.character(x) && length(x) == 1 && identical(x, ".default"))
                return(.default())

            if (is.list(x) && !is.data.frame(x))
            {
                if (length(x) == 1 && identical(names(x), ".default"))
                    return(.default(x[[1]]))

                return(lapply(x, convertDefaults))
            }

            return(x)
        }
        imp <- convertDefaults(imp)
    }
    
    ret <- new(imp$class, configDir = NULL)
    ret@version <- imp$version
    ret@date <- as.POSIXct(imp$date)
    
    if (!is.null(imp$advanced))
        ret@data <- modifyList(imp$data, imp$advanced, keep.null = TRUE)
    
    # UNDONE: handle version updates
    
    validObject(ret)
    return(ret)
}

#' Export parameter classes with their default values, workflow parameters, or given param objects
#'
#' By default, discovers all concrete classes derived from the internal param class,
#' constructs each class with its defaults or uses its recorded parameters from
#' a workflow, and exports it using the same format as export for an individual
#' parameter object. Alternatively, a list of param objects can be given via
#' \code{params} (eg from the newProject() UI), in which case exactly those objects
#' are exported.
#'
#' Files are written below outDir, in the sub-directory specified by
#' each object's subDir slot. Their names are constructed from the baseName
#' slot and the selected format.
#'
#' @param type The output format: R, json, or yaml.
#' @param outDir The root output directory. Defaults to the current working
#'   directory.
#' @param workflow Optional workflow object whose recorded parameters should be
#'   exported instead of defaults. If a parameter class was recorded more than
#'   once, the first recorded object is exported and a warning is issued.
#' @param params Optional named list of \code{param} objects to export as-is
#'   (eg from the newProject() UI settings). When given, \code{workflow} is
#'   ignored and no classes are discovered.
#'
#' @return Invisibly, a character vector with the paths of the files written.
#' @export
exportAllParams <- function(type = "R", outDir = file.path(getwd(), "config"), overwrite = FALSE, clear = FALSE,
                            workflow = NULL, params = NULL, advanced = TRUE)
{
    # UNDONE: update LLM'd docs
    # UNDONE: other function name?
    # UNDONE: see why function is slow
    
    ac <- checkmate::makeAssertCollection()
    aapply(checkmate::assertFlag, . ~ overwrite, clear, advanced, fixed = list(add = ac))
    checkmate::assertChoice(type, c("R", "json", "yaml"), add = ac)
    checkmate::assertPathForOutput(outDir, overwrite = overwrite || clear, add = ac)
    checkmate::assertClass(workflow, "workflow", null.ok = TRUE, add = ac)
    checkmate::assertList(params, types = "param", null.ok = TRUE, min.len = 1, add = ac)
    checkmate::reportAssertions(ac)
    
    if (clear && dir.exists(outDir))
        unlink(outDir, recursive = TRUE)
    
    if (!is.null(params))
        objs <- unname(params)
    else
    {
        getSubclasses <- function(className)
        {
            classDef <- methods::getClassDef(className)
            subclasses <- names(classDef@subclasses)
            if (!length(subclasses))
                return(character())
            return(unique(c(subclasses, unlist(lapply(subclasses, getSubclasses)))))
        }
        
        classes <- getSubclasses("param")
        classes <- classes[!sapply(classes, \(cn) methods::getClassDef(cn)@virtual)]
    
        if (!is.null(workflow))
        {
            wfSteps <- copy(steps(workflow))
            classes <- classes[classes %in% wfSteps$paramClass]
            if (length(classes) == 0)
                stop("No parameter classes found for the specified workflow", call. = FALSE)

            wfSteps[, pHash := sapply(param, \(p) if (is.null(p)) NA else makeHash(p@data))]
            wfStepsUn <- unique(wfSteps, by = c("paramClass", "pHash"))
            duplicateClasses <- wfStepsUn[duplicated(paramClass)]$paramClass

            if (length(duplicateClasses) > 0)
                warning(sprintf("Multiple parameter objects recorded for %s; exporting the first recorded object for each class",
                                paste(duplicateClasses, collapse = ", ")), call. = FALSE)

            workflowParams <- sapply(classes, \(cn) wfSteps$param[[match(cn, wfSteps$paramClass)]], simplify = FALSE)
        }
        
        objs <- lapply(classes, \(cn) if (is.null(workflow)) new(cn, configDir = NULL) else workflowParams[[cn]])
    }
    
    ext <- if (type == "yaml") "yml" else type
    files <- sapply(objs, \(o) file.path(outDir, o@subDir, paste0(o@baseName, ".", ext)))
    for (i in seq_along(objs))
    {
        dir <- baseName(files[[i]])
        if (!dir.exists(dir) && !dir.create(dir, recursive = TRUE))
            stop(sprintf("Unable to create output directory '%s'", dir), call. = FALSE)
        export(objs[[i]], type, files[[i]], advanced = advanced)
    }
    
    return(invisible(files))
}
