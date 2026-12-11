# SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

#' @include param.R
#' @include utils-param.R
NULL

# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

# Generate a unique input ID from a path vector (e.g. c("specSimParams", "method"))
paramInputId <- function(path)
{
    paste0("param_", paste(path, collapse = "__"))
}
# Generate the ID of the "use default" checkbox for a path vector
paramDefaultId <- function(path)
{
    paste0(paramInputId(path), "__default")
}


# Extract the effective default value from a definition, handling .default()
getDefaultValue <- function(def)
{
    d <- def$default
    if (isDefault(d))
        return(if (hasDefaultSet(d)) d@def else .default())
    return(d)
}

# Recursively replace .default leaves in a (possibly nested) value with their
# filled values, using template as fallback for unset .default objects
fillDefaultsInValue <- function(value, template)
{
    if (isDefault(value))
    {
        d <- value@def
        unset <- is.null(d) ||
            (length(d) == 1 && is.na(d) && !is.null(attr(d, "missing")) && isTRUE(attr(d, "missing")))
        if (unset)
            return(if (!is.null(template) && !isDefault(template)) template else NULL)
        return(d)
    }
    if (is.list(value) && !is.data.frame(value) && is.list(template) && !is.data.frame(template))
    {
        return(Map(names(value), value, f = function(nm, v)
            fillDefaultsInValue(v, if (nm %in% names(template)) template[[nm]] else NULL)))
    }
    return(value)
}

# Check whether the current value differs from the definition default.
# .default leaves are filled first so that untouched nested objects (lists of
# .default leaves) compare equal to their plain definition defaults.
isParamModified <- function(def, currentValue)
{
    defVal <- getDefaultValue(def)
    if (isDefault(defVal))
        return(!isDefault(currentValue))
    if (isDefault(currentValue))
    {
        # a .default means "use the default"; only a .default wrapping a
        # different explicit value counts as modified
        if (!hasDefaultSet(currentValue))
            return(FALSE)
        return(!isTRUE(all.equal(currentValue@def, defVal, check.attributes = FALSE)))
    }
    filledCurrent <- fillDefaultsInValue(currentValue, defVal)
    filledDef <- fillDefaultsInValue(defVal, defVal)
    return(!isTRUE(all.equal(filledCurrent, filledDef, check.attributes = FALSE)))
}

# Split a comma-separated string into a trimmed character vector (NULL if empty)
splitCommaInput <- function(x)
{
    if (is.null(x) || !nzchar(x))
        return(NULL)
    parts <- trimws(strsplit(x, ",", fixed = TRUE)[[1]])
    parts[nzchar(parts)]
}

# Join a character vector into a comma-separated string for display
joinCommaInput <- function(x)
{
    if (is.null(x) || length(x) == 0)
        return("")
    paste(x, collapse = ", ")
}

# Compact string representation of a default value (for placeholders/hints)
formatDefaultValue <- function(val)
{
    if (is.null(val))
        return("NULL")
    if (isDefault(val))
        return(if (hasDefaultSet(val)) formatDefaultValue(val@def) else "")
    if (is.function(val))
        return(paste(deparse(val), collapse = " "))
    if (is.list(val) && !is.data.frame(val))
        return(toJSONSafe(val))
    s <- paste(as.character(val), collapse = ", ")
    if (nchar(s) > 80)
        s <- paste0(substr(s, 1, 77), "...")
    return(s)
}

# The .default marker to store when a parameter is at its definition default
defaultMarker <- function(def, currentValue = NULL)
{
    if (!is.null(currentValue) && isDefault(currentValue))
        return(currentValue)
    defRaw <- def$default
    return(if (isDefault(defRaw)) defRaw else .default(defRaw))
}

# Serialise a value to JSON for text area inputs (NULL-safe)
toJSONSafe <- function(val)
{
    if (is.null(val))
        return("null")
    tryCatch(
        jsonlite::toJSON(val, auto_unbox = TRUE, pretty = TRUE, na = "null"),
        error = function(e) "{}"
    )
}

# Parse JSON from a text area, returning NULL on empty/invalid input
parseJSONSafe <- function(raw)
{
    if (is.null(raw) || !nzchar(trimws(raw)) || identical(trimws(raw), "null"))
        return(NULL)
    tryCatch(jsonlite::fromJSON(raw, simplifyVector = FALSE), error = function(e) NULL)
}

# Complex (nested) parameter types: name -> function returning a template list
# with the known sub-fields. Used to render structured sub-inputs.
complexTypeTemplates <- list(
    specSimParams = function() getDefSpecSimParams(),
    EICParams = function() getDefEICParams(),
    EIMParams = function() getDefEIMParams(),
    MSPLEICParams = function() getDefMSPLEICParams(),
    TPStructParams = function() getDefTPStructParams(),
    predAggrParams = function() getDefPredAggrParams(),
    IMSMatchParams = function() getIMSMatchParams("mobility"),
    IMSRangeParams = function() getIMSRangeParams("mobility", 0, 1),
    CCSParams = function() getCCSParams("mason-schamp_k"),
    genEICParams = function() getPiekEICParams(),
    peakParams = function() tryCatch(getDefPeakParams("chrom", "piek"), error = function(e) list())
)

# Derive per-sub-field definitions for a complex type by inspecting the
# template (or current value) list. Each sub-field gets a synthetic def with
# an inferred type.
complexTypeSubDefs <- function(type, value, defDefault = NULL)
{
    template <- NULL
    tmplFunc <- complexTypeTemplates[[type]]
    if (!is.null(tmplFunc))
        template <- tryCatch(tmplFunc(), error = function(e) NULL)

    # merge template and current value names so user-added fields also show up
    src <- template
    if (!is.null(value) && is.list(value) && !is.data.frame(value))
        src <- utils::modifyList(if (is.null(src)) list() else src, value, keep.null = TRUE)
    # fall back to the definition default when neither template nor value is
    # available (eg plain "list" types such as genEICParams/peakParams when
    # collecting values without a current value at hand)
    if ((is.null(src) || length(src) == 0) && !is.null(defDefault) && is.list(defDefault) &&
        !is.data.frame(defDefault))
        src <- defDefault
    if (is.null(src) || length(src) == 0)
        return(list())

    # unwrap .default leaves so sub-field types are inferred from actual values
    # (and not misdetected as generic "list"/JSON inputs)
    src <- lapply(src, function(v)
    {
        if (!isDefault(v))
            return(v)
        d <- v@def
        if (is.null(d) || (length(d) == 1 && is.na(d) && !is.null(attr(d, "missing")) &&
                           isTRUE(attr(d, "missing"))))
            return(NULL)
        return(d)
    })

    inferSubDef <- function(v)
    {
        if (is.logical(v) && length(v) == 1)
            return(list(type = "flag", description = ""))
        if (is.function(v))
            return(list(type = "function", description = ""))
        if (is.character(v) && length(v) == 1)
            return(list(type = "string", description = ""))
        if (is.numeric(v) && length(v) == 1)
        {
            # integer-valued numbers are counts only when they are whole and
            # non-negative; fractional values (e.g. weights) stay "number"
            if (!is.na(v) && v == floor(v) && v >= 0)
                return(list(type = "count", description = "", typeCheckArgs = list(positive = TRUE)))
            return(list(type = "number", description = "", typeCheckArgs = list()))
        }
        if (is.numeric(v) && length(v) == 2)
            return(list(type = "range", description = "", typeCheckArgs = list(null.ok = TRUE)))
        if (is.character(v))
            return(list(type = "character", description = "", typeCheckArgs = list(null.ok = TRUE)))
        if (is.numeric(v))
            return(list(type = "numeric", description = "", typeCheckArgs = list(null.ok = TRUE)))
        if (is.list(v) && !is.data.frame(v))
            return(list(type = "list", description = "", typeCheckArgs = list(null.ok = TRUE)))
        return(list(type = "list", description = "", typeCheckArgs = list(null.ok = TRUE)))
    }

    Map(names(src), src, f = function(nm, v)
    {
        d <- inferSubDef(v)
        d$default <- v # carry the actual default so widgets show it and badges compare against it
        return(d)
    })
}

# Is this definition a complex/nested type that should render as a sub-panel?
isComplexType <- function(def)
{
    t <- def$type
    !is.null(t) && (t %in% names(complexTypeTemplates) || t == "list" && is.list(def$default) &&
                    !is.data.frame(def$default) && length(def$default) > 0)
}

# ---------------------------------------------------------------------------
# Recursive UI rendering
# ---------------------------------------------------------------------------

# Create the label tag for a parameter (name + description only; the default /
# modified state is now shown via the inline "use default" checkbox instead of
# badges)
paramLabel <- function(name, def, currentValue = NULL)
{
    desc <- if (!is.null(def$description) && nzchar(def$description))
        shiny::tags$small(style = "display:block;color:#666;font-weight:normal;", def$description)

    shiny::tagList(shiny::strong(name), desc)
}

# Build the actual widget for a scalar/simple type.
# `val` is the display value (already filled via fillDefaultsInValue), so widgets
# always show the concrete value — also when the parameter is at its default (the
# "use default" checkbox then disables the widget).
scalarWidget <- function(id, val, def)
{
    tca <- if (is.null(def$typeCheckArgs)) list() else def$typeCheckArgs
    type <- def$type

    switch(type,
        flag = shiny::checkboxInput(id, NULL, value = isTRUE(val)),
        choice = shiny::selectInput(id, NULL, choices = if (is.null(tca$choices)) character() else tca$choices,
                                    selected = if (is.null(val)) NULL else val),
        subset = shiny::selectInput(id, NULL, choices = if (is.null(tca$choices)) character() else tca$choices,
                                    selected = if (is.null(val)) character() else val, multiple = TRUE),
        count = shiny::numericInput(id, NULL, value = if (is.null(val) || !is.finite(val)) NULL else val,
                                    step = 1,
                                    min = if (!is.null(tca$lower)) tca$lower else if (isTRUE(tca$positive)) 0 else NA),
        number = {
            step <- if (!is.null(val) && is.finite(val) && abs(val) >= 100) 1 else
                if (!is.null(val) && is.finite(val) && abs(val) >= 1) 0.1 else 0.001
            shiny::numericInput(id, NULL, value = if (is.null(val) || !is.finite(val)) NULL else val,
                                min = if (!is.null(tca$lower)) tca$lower else NA,
                                max = if (!is.null(tca$upper)) tca$upper else NA,
                                step = step)
        },
        string = shiny::textInput(id, NULL, value = if (is.null(val)) "" else as.character(val)),
        character = shiny::textInput(id, NULL, value = joinCommaInput(val)),
        numeric = {
            # len==2 numeric vectors render as two numeric inputs (range-like)
            if (identical(tca$len, 2L) || identical(tca$len, 2))
            {
                # numericInput cannot hold non-finite values (Inf/-Inf); show those as empty
                rangePart <- function(v) if (is.null(v) || !is.finite(v)) NULL else v
                lo <- rangePart(if (!is.null(val) && length(val) >= 1) val[[1]] else NULL)
                hi <- rangePart(if (!is.null(val) && length(val) >= 2) val[[2]] else NULL)
                shiny::tagList(
                    shiny::div(style = "display:flex;gap:8px;",
                               shiny::div(style = "flex:1;", shiny::numericInput(paste0(id, "__lo"), "lower", lo,
                                    min = if (!is.null(tca$lower)) tca$lower else NA)),
                               shiny::div(style = "flex:1;", shiny::numericInput(paste0(id, "__hi"), "upper", hi,
                                    min = if (!is.null(tca$lower)) tca$lower else NA)))
                )
            }
            else
                shiny::textInput(id, NULL, value = if (is.null(val)) "" else paste(val, collapse = ", "))
        },
        range = {
            rangePart <- function(v) if (is.null(v) || !is.finite(v)) NULL else v
            lo <- rangePart(if (!is.null(val) && length(val) >= 1) val[[1]] else NULL)
            hi <- rangePart(if (!is.null(val) && length(val) >= 2) val[[2]] else NULL)
            shiny::tagList(
                shiny::div(style = "display:flex;gap:8px;",
                           shiny::div(style = "flex:1;", shiny::numericInput(paste0(id, "__lo"), "lower", lo, min = 0)),
                           shiny::div(style = "flex:1;", shiny::numericInput(paste0(id, "__hi"), "upper", hi, min = 0)))
            )
        },
        scoreRange = shiny::textAreaInput(id, NULL, value = toJSONSafe(val), rows = 4, width = "100%"),
        sets = shiny::textInput(id, NULL, value = joinCommaInput(val)),
        IMS = shiny::selectInput(id, NULL,
                                 choices = list("TRUE" = "TRUE", "FALSE" = "FALSE", "maybe" = "maybe", "both" = "both"),
                                 selected = if (isTRUE(val)) "TRUE" else if (isFALSE(val)) "FALSE" else as.character(val)),
        applyIMS = shiny::selectInput(id, NULL,
                                      choices = list("TRUE" = "TRUE", "FALSE" = "FALSE", "both" = "both"),
                                      selected = if (isTRUE(val)) "TRUE" else if (isFALSE(val)) "FALSE" else as.character(val)),
        concUnit = {
            bases <- c("n", "u", "m", "")
            units <- c(paste0(bases, "gL"), paste0(bases, "M"))
            units <- c(units, paste("log", units), paste("log10", units), paste("log2", units))
            shiny::selectInput(id, NULL, choices = units, selected = val)
        },
        normalizationMethod = {
            ch <- c("max", "minmax")
            if (is.null(tca$withNone) || isTRUE(tca$withNone))
                ch <- c(ch, "none")
            shiny::selectInput(id, NULL, choices = ch, selected = val)
        },
        "function" = shiny::textInput(id, NULL,
                                      value = if (is.function(val)) paste(deparse(val), collapse = " ") else ""),
        # list / data.frame / unknown: JSON text area
        shiny::textAreaInput(id, NULL, value = toJSONSafe(val), rows = 4, width = "100%")
    )
}

# Recursively render a single parameter node.
# path: character vector of names from the root
# val: current value (may be .default)
# def: definition list
# The inline "use default" checkbox, placed after the widget (right side of the
# row). Checked = parameter stays at its definition default (widget disabled).
# IMPORTANT: never wrap this checkbox in shinyjs::disabled(), otherwise Shiny
# stops syncing it and the change never reaches the server (widget stays
# disabled / state reverts).
defaultCheckbox <- function(path, atDefault)
{
    shiny::tags$span(
        class = "param-default-toggle",
        style = "margin-left:8px;white-space:nowrap;",
        title = "Use default value",
        shiny::checkboxInput(paramDefaultId(path), NULL, value = atDefault)
    )
}

renderParamNode <- function(path, val, def, forceUnchecked = character())
{
    id <- paramInputId(path)
    name <- path[[length(path)]]
    label <- paramLabel(name, def, val)

    # atDefault: TRUE when the value equals the definition default (also handles
    # .default leaves wrapping an explicit non-default value correctly).
    # forceUnchecked: checkbox ids the user explicitly unchecked; those win over
    # the computed state so a re-render does not re-check them.
    atDefault <- !isParamModified(def, val)
    if (paramDefaultId(path) %in% forceUnchecked)
        atDefault <- FALSE
    # Display the effective (filled) value; .default leaves are unwrapped so widgets
    # always show concrete values — also when the parameter is at its default.
    dispVal <- fillDefaultsInValue(val, getDefaultValue(def))

    # Complex/nested types render as a collapsible <details> panel with
    # recursive sub-inputs derived from the type template. The default checkbox
    # sits in the <summary> after the label; when checked it cascades to all
    # sub-fields (handled by JS).
    if (isComplexType(def))
    {
        subDefs <- complexTypeSubDefs(def$type, dispVal, getDefaultValue(def))
        subWidgets <- lapply(names(subDefs), function(subNm)
        {
            # When the parent is NOT at default, seed sub-fields from the current
            # value when available, otherwise from the (filled) default template,
            # so an unchecked complex panel shows editable concrete values instead
            # of NULLs.
            subVal <- if (!is.null(val) && is.list(val) && !is.data.frame(val) && subNm %in% names(val))
                val[[subNm]]
            else if (atDefault)
                defaultMarker(subDefs[[subNm]])
            else
                dispVal[[subNm]]
            renderParamNode(c(path, subNm), subVal, subDefs[[subNm]], forceUnchecked = forceUnchecked)
        })
        # Do not disable the child default controls: only actual widget inputs are disabled.
        body <- shiny::div(
            class = "param-widget",
            style = "margin-left:12px;border-left:2px solid #dee2e6;padding-left:12px;",
            do.call(shiny::tagList, subWidgets)
        )
        widget <- shiny::tags$details(
            id = paste0(id, "__details"),
            shiny::tags$summary(
                shiny::tags$span(style = "display:flex;align-items:center;justify-content:space-between;",
                                 shiny::tags$span(label), defaultCheckbox(path, atDefault))
            ),
            body
        )
    }
    else
    {
        widgetBody <- scalarWidget(id, dispVal, def)
        widget <- shiny::div(
            class = "param-row",
            style = "display:flex;align-items:flex-start;gap:8px;",
            shiny::div(style = "flex:0 0 220px;", label),
            shiny::div(class = if (atDefault) "param-widget param-widget-disabled" else "param-widget",
                       style = "flex:1;", widgetBody),
            defaultCheckbox(path, atDefault)
        )
    }

    shiny::div(
        style = "margin-bottom:15px;padding-bottom:10px;border-bottom:1px solid #eee;",
        widget
    )
}

# ---------------------------------------------------------------------------
# Recursive value collection
# ---------------------------------------------------------------------------

# Parse a scalar input value according to the definition type
parseScalarValue <- function(id, def, input)
{
    tca <- if (is.null(def$typeCheckArgs)) list() else def$typeCheckArgs
    type <- def$type
    raw <- input[[id]]

    switch(type,
        flag = isTRUE(raw),
        choice = raw,
        subset = if (is.null(raw)) character() else raw,
        count = if (is.null(raw) || is.na(raw)) NA_integer_ else as.integer(raw),
        number = if (is.null(raw) || is.na(raw)) NA_real_ else as.numeric(raw),
        string = if (is.null(raw)) "" else raw,
        character = splitCommaInput(raw),
        numeric = {
            if (identical(tca$len, 2L) || identical(tca$len, 2))
            {
                lo <- input[[paste0(id, "__lo")]]
                hi <- input[[paste0(id, "__hi")]]
                if (is.null(lo) && is.null(hi))
                    return(NULL)
                c(if (is.null(lo) || is.na(lo)) NA_real_ else as.numeric(lo),
                  if (is.null(hi) || is.na(hi)) NA_real_ else as.numeric(hi))
            }
            else
            {
                parts <- splitCommaInput(raw)
                if (is.null(parts)) return(NULL)
                as.numeric(parts)
            }
        },
        range = {
            lo <- input[[paste0(id, "__lo")]]
            hi <- input[[paste0(id, "__hi")]]
            if ((is.null(lo) || is.na(lo)) && (is.null(hi) || is.na(hi)))
                return(NULL)
            c(if (is.null(lo) || is.na(lo)) NA_real_ else as.numeric(lo),
              if (is.null(hi) || is.na(hi)) NA_real_ else as.numeric(hi))
        },
        scoreRange = parseJSONSafe(raw),
        sets = splitCommaInput(raw),
        IMS = if (identical(raw, "TRUE")) TRUE else if (identical(raw, "FALSE")) FALSE else raw,
        applyIMS = if (identical(raw, "TRUE")) TRUE else if (identical(raw, "FALSE")) FALSE else raw,
        concUnit = raw,
        normalizationMethod = raw,
        "function" = {
            if (is.null(raw) || !nzchar(trimws(raw))) return(NULL)
            tryCatch(match.fun(trimws(raw)), error = function(e) NULL)
        },
        parseJSONSafe(raw) # list / data.frame / fallback
    )
}

# Is the raw input of a text-like widget "empty" (meaning: use default)?
# numericInput sends NA when cleared; text inputs send "".
isEmptyInput <- function(raw)
{
    is.null(raw) ||
        (length(raw) == 1 && is.atomic(raw) && is.na(raw)) ||
        (is.character(raw) && !nzchar(trimws(raw)))
}

# Recursively collect the value for a parameter node from the inputs
collectParamValue <- function(path, def, input, currentValue = NULL)
{
    id <- paramInputId(path)
    # "use default" checkbox checked: store the .default marker without looking
    # at the (disabled) widget. For complex types this covers the whole subtree.
    useDefault <- isTRUE(input[[paramDefaultId(path)]])
    if (useDefault)
        return(defaultMarker(def, currentValue))


    # If no input widget for this node exists (eg hidden advanced section or
    # not yet rendered), keep the current value untouched
    widgetMissing <- is.null(input[[id]]) && is.null(input[[paste0(id, "__lo")]]) &&
        is.null(input[[paste0(id, "__hi")]])
    if (widgetMissing && !isComplexType(def))
        return(if (is.null(currentValue)) getDefaultValue(def) else currentValue)

    # Complex nested type: collect sub-fields recursively (each sub-field has
    # its own "use default" checkbox, handled by the recursive call above).
    if (isComplexType(def))
    {
        # Derive nested inputs from the definition default rather than the live
        # value: the latter may contain .default leaves and can lose fields
        # after an earlier partial collection.
        subDefs <- complexTypeSubDefs(def$type, getDefaultValue(def), getDefaultValue(def))
        if (length(subDefs) > 0)
        {
            subVals <- lapply(names(subDefs), function(subNm)
                collectParamValue(c(path, subNm), subDefs[[subNm]], input,
                                  currentValue = if (!is.null(currentValue) && is.list(currentValue) &&
                                                  subNm %in% names(currentValue)) currentValue[[subNm]] else NULL))
            names(subVals) <- names(subDefs)
            return(subVals)
        }
    }

    raw <- input[[id]]
    # Empty text-like input means "use default": restore/keep the .default marker so
    # untouched parameters keep their .default semantics (clean exports)
    textLike <- def$type %in% c("string", "character", "numeric", "sets", "scoreRange", "function",
                                "list", "data.frame", "count", "number") || is.null(def$type)
    if (textLike && isEmptyInput(raw))
        return(defaultMarker(def, currentValue))
    if (def$type %in% c("range", "numeric"))
    {
        lo <- input[[paste0(id, "__lo")]]
        hi <- input[[paste0(id, "__hi")]]
        if (isEmptyInput(lo) && isEmptyInput(hi))
            return(defaultMarker(def, currentValue))
    }

    parsed <- parseScalarValue(id, def, input)

    # Range-like widgets cannot hold non-finite values (Inf/-Inf are shown empty and
    # come back as NA); fill NA components from the definition default so untouched
    # ranges (eg c(0, Inf)) round-trip instead of failing validation
    defVal <- getDefaultValue(def)
    if (!isDefault(parsed) && !is.null(parsed) && is.numeric(parsed) && length(parsed) == 2 &&
        anyNA(parsed) && !isDefault(defVal) && is.numeric(defVal) && length(defVal) == 2)
    {
        parsed <- ifelse(is.na(parsed), defVal, parsed)
    }

    # A value equal to the definition default is stored as .default (clean exports),
    # mirroring the "use default" checkbox behaviour
    if (!isDefault(parsed) && !isParamModified(def, parsed))
        return(defaultMarker(def, currentValue))

    return(parsed)
}

# ---------------------------------------------------------------------------
# Main UI constructor
# ---------------------------------------------------------------------------

#' Shiny UI for configuring param objects
#'
#' This module provides a user interface for viewing and editing the \code{data}
#' slot of \code{param} objects. It automatically generates appropriate input
#' widgets based on the parameter definitions, including recursive sub-inputs for
#' nested parameter lists, \code{.default()} handling, and advanced parameter
#' toggling.
#'
#' @param obj A \code{param} object to edit. If \code{NULL}, a default
#'   \code{FeaturesOpenMSParam} object will be created.
#'
#' @return A list containing \code{ui} and \code{server} components that can be
#'   passed to \code{shiny::shinyApp()}.
#'
#' @examples
#' \dontrun{
#' library(shiny)
#' paramObj <- FeaturesOpenMSParam()
#' gui <- createParamUI(paramObj)
#' shinyApp(gui$ui, gui$server)
#' }
#'
#' @export
createParamUI <- function(obj = NULL)
{
    if (is.null(obj))
        obj <- FeaturesOpenMSParam()

    initObj <- obj

    ui <- shiny::fluidPage(
        shinyjs::useShinyjs(),
        shiny::titlePanel("Parameter Configuration"),
        shiny::tags$script(shiny::HTML(paste(
            "window.paramDetailsState = {};",
            "window.applyParamDefault = function(cb) {",
            "    var checked = cb.checked;",
            "    var row = cb.closest('.param-row');",
            "    var widget = row ? row.querySelector(':scope > .param-widget') : null;",
            "    if (!widget) {",
            "        var summary = cb.closest('summary');",
            "        var det = summary ? summary.parentElement : null;",
            "        if (det && det.tagName === 'DETAILS') widget = det.querySelector(':scope > .param-widget');",
            "    }",
            "    if (widget) {",
            "        widget.querySelectorAll('input, select, textarea, button').forEach(function(el) {",
            "            if (el.closest('.param-default-toggle')) return;",
            "            el.disabled = checked;",
            "        });",
            "        widget.classList.toggle('param-widget-disabled', checked);",
            "    }",
            "};",
            "window.cascadeParamDefaults = function(cb) {",
            "    var summary = cb.closest('summary');",
            "    var details = summary ? summary.parentElement : null;",
            "    if (!details || details.tagName !== 'DETAILS' ||",
            "        summary.querySelector('input[id$=\"__default\"]') !== cb) return;",
            "    details.querySelectorAll('.param-widget input[type=checkbox][id$=\"__default\"]').forEach(function(child) {",
            "        if (child.checked === cb.checked) return;",
            "        child.checked = cb.checked;",
            "        child.dispatchEvent(new Event('change', {bubbles: true}));",
            "        if (window.Shiny) Shiny.setInputValue(child.id, cb.checked, {priority: 'event'});",
            "    });",
            "};",
            "window.syncParamDefaultStates = function(root) {",
            "    var scope = root || document;",
            "    scope.querySelectorAll('input[type=checkbox][id$=\"__default\"]').forEach(function(cb) {",
            "        window.applyParamDefault(cb);",
            "    });",
            "    if (scope.matches && scope.matches('input[type=checkbox][id$=\"__default\"]'))",
            "        window.applyParamDefault(scope);",
            "};",
            "window.syncParamDefaultStates(document);",
            "document.addEventListener('toggle', function(e) {",
            "    if (e.target.tagName === 'DETAILS' && e.target.id)",
            "        window.paramDetailsState[e.target.id] = e.target.open;",
            "}, true);",
            "function restoreParamDetails() {",
            "    document.querySelectorAll('details[id]').forEach(function(d) {",
            "        if (d.id in window.paramDetailsState) d.open = window.paramDetailsState[d.id];",
            "        else d.open = false;",
            "    });",
            "}",
            "document.addEventListener('change', function(e) {",
            "    if (e.target && e.target.id && e.target.id.endsWith('__default')) {",
            "        window.applyParamDefault(e.target);",
            "        window.cascadeParamDefaults(e.target);",
            "    }",
            "}, true);",
            "document.addEventListener('click', function(e) {",
            "    if (e.target && e.target.id && e.target.id.endsWith('__default'))",
            "        setTimeout(function(){ window.applyParamDefault(e.target); window.cascadeParamDefaults(e.target); }, 0);",
            "}, true);",
            "var paramInputsObs = new MutationObserver(function(muts) {",
            "    if (muts.some(function(m) { return m.addedNodes.length > 0; })) {",
            "        window.syncParamDefaultStates(document.getElementById('paramInputs') || document);",
            "        setTimeout(function() { restoreParamDetails(); window.syncParamDefaultStates(document); }, 50);",
            "        setTimeout(function() { restoreParamDetails(); window.syncParamDefaultStates(document); }, 250);",
            "    }",
            "});",
            "$(document).on('shiny:connected', function() {",
            "    var el = document.getElementById('paramInputs');",
            "    if (el) paramInputsObs.observe(el, {childList: true, subtree: true});",
            "    window.syncParamDefaultStates(document);",
            "});",
            "$(document).on('shiny:value', function(e) {",
            "    if (e.target.id === 'paramInputs') {",
            "        restoreParamDetails();",
            "        window.syncParamDefaultStates(document);",
            "        setTimeout(restoreParamDetails, 50);",
            "        setTimeout(function(){ window.syncParamDefaultStates(document); }, 50);",
            "        setTimeout(restoreParamDetails, 250);",
            "        setTimeout(function(){ window.syncParamDefaultStates(document); }, 250);",
            "    }",
            "});"
        ))),
        shiny::tags$style(shiny::HTML(
            ".param-widget-disabled { opacity: 0.65; }",
            ".param-default-toggle .checkbox { margin: 0; }",
            ".param-default-toggle label { font-weight: normal; font-size: 12px; color: #6c757d; }"
        )),
        shiny::sidebarLayout(
            shiny::sidebarPanel(
                width = 3,
                shiny::h4("Actions"),
                shiny::fileInput("loadParam", "Load config file",
                                 accept = c(".json", ".yml", ".yaml", ".R")),
                shiny::hr(),
                shiny::selectInput("exportFormat", "Export Format",
                                   choices = c("R" = "R", "JSON" = "json", "YAML" = "yaml")),
                shiny::downloadButton("exportParam", "Export"),
                shiny::hr(),
                shiny::checkboxInput("showAdvanced", "Show advanced parameters", value = FALSE),
                shiny::hr(),
                shiny::actionButton("resetParam", "Reset to Defaults", class = "btn-warning"),
                shiny::hr(),
                shiny::verbatimTextOutput("paramSummary"),
                shiny::hr(),
                shiny::uiOutput("validationStatus")
            ),
            shiny::mainPanel(
                width = 9,
                shiny::div(
                    style = "overflow-y:auto;max-height:85vh;padding-right:15px;",
                    shiny::h3("Parameter Values"),
                    shiny::uiOutput("paramInputs"),
                    shiny::hr(),
                    shiny::h4("Raw Data Preview"),
                    shiny::verbatimTextOutput("dataPreview")
                )
            )
        )
    )

    server <- function(input, output, session)
    {
        paramRV <- shiny::reactiveVal(obj)
        initParam <- initObj

        # Definitions remain stable for the session; edits change parameter data,
        # not the set of UI controls.
        getDefinitions <- function()
            as.list(shiny::isolate(paramRV())@definitions)

        # UI is regenerated only for explicit structural/model replacements, not
        # for every edit collected into paramRV. This keeps live input controls
        # stable while their values are changing.
        uiRefresh <- shiny::reactiveVal(0L)

        # Debounce the aggregate input snapshot so rapid text/numeric edits are
        # collected once the user pauses, rather than racing intermediate values.
        debouncedInputs <- shiny::debounce(
            shiny::reactive(shiny::reactiveValuesToList(input)),
            millis = 250
        )

        output$paramInputs <- shiny::renderUI({
            uiRefresh()
            currParam <- shiny::isolate(paramRV())
            defs <- as.list(currParam@definitions)
            data <- as.list(currParam, fill = FALSE)
            showAdv <- isTRUE(input$showAdvanced)

            if (length(defs) == 0)
                return(shiny::helpText("No parameters to display."))

            regularNames <- names(defs)[!vapply(defs, \(d) isTRUE(d$advanced), logical(1))]
            advancedNames <- setdiff(names(defs), regularNames)

            renderNames <- function(nms)
            {
                widgets <- lapply(nms, function(nm)
                    renderParamNode(nm, data[[nm]], defs[[nm]]))
                do.call(shiny::tagList, widgets)
            }

            advSection <- NULL
            if (length(advancedNames) > 0 && showAdv)
            {
                advSection <- shiny::tagList(
                    shiny::hr(),
                    shiny::h4("Advanced Parameters"),
                    renderNames(advancedNames)
                )
            }

            shiny::tagList(renderNames(regularNames), advSection)
        })

        # Collect values after the debounced input snapshot settles; changes to
        # paramRV itself must not retrigger collection or rebuild the input UI.
        shiny::observe({
            inputs <- debouncedInputs()
            defs <- shiny::isolate(getDefinitions())
            if (length(defs) == 0)
                return()

            changed <- FALSE
            currParam <- shiny::isolate(paramRV())
            inputNames <- names(inputs)
            if (is.null(inputNames) || !any(grepl("^param_", inputNames)))
                return()
            for (nm in names(defs))
            {
                newVal <- tryCatch(
                    collectParamValue(nm, defs[[nm]], inputs, currentValue = currParam@data[[nm]]),
                    error = function(e) currParam@data[[nm]]
                )
                if (!identical(newVal, currParam@data[[nm]]))
                {
                    changed <- TRUE
                    tryCatch(
                        currParam[[nm]] <- newVal,
                        error = function(e) shiny::showNotification(
                            sprintf("Invalid value for parameter '%s': %s", nm, e$message),
                            type = "warning")
                    )
                }
            }
            if (changed && !identical(currParam, shiny::isolate(paramRV())))
                paramRV(currParam)
        })

        output$paramSummary <- shiny::renderPrint({
            p <- paramRV()
            cat(sprintf("Class: %s\n", p@name))
            cat(sprintf("Base name: %s\n", p@baseName))
            cat(sprintf("Sub-directory: %s\n", p@subDir))
            cat(sprintf("Description: %s\n", p@description))
            cat(sprintf("Version: %s\n", p@version))
            cat(sprintf("Date: %s\n", format(p@date)))
        })

        output$dataPreview <- shiny::renderPrint({
            utils::str(as.list(paramRV(), fill = TRUE))
        })

        output$validationStatus <- shiny::renderUI({
            p <- paramRV()
            valid <- tryCatch({
                validObject(p)
                TRUE
            }, error = function(e) e$message)

            if (isTRUE(valid))
            {
                shiny::div(style = "color:green;font-weight:bold;",
                           shiny::icon("check-circle"), "Valid")
            }
            else
            {
                shiny::div(style = "color:red;",
                           shiny::icon("exclamation-triangle"), "Invalid: ", valid)
            }
        })

        shiny::observeEvent(input$loadParam, {
            shiny::req(input$loadParam)
            datapath <- input$loadParam$datapath
            nm <- input$loadParam$name
            ext <- tolower(tools::file_ext(nm))

            type <- switch(ext,
                "json" = "json",
                "yml" = , "yaml" = "yaml",
                "r" = "R",
                NULL
            )
            if (is.null(type))
            {
                shiny::showNotification("Unsupported file type; use .R, .json, .yml or .yaml", type = "error")
                return()
            }

            tryCatch({
                paramObj <- importParam(type, datapath)
                paramRV(paramObj)
                uiRefresh(shiny::isolate(uiRefresh()) + 1L)
                shiny::showNotification("Parameters loaded successfully", type = "message")
            }, error = function(e) {
                shiny::showNotification(paste("Error loading file:", e$message), type = "error")
            })
        })

        output$exportParam <- shiny::downloadHandler(
            filename = function() {
                ext <- switch(input$exportFormat,
                    "R" = ".R",
                    "json" = ".json",
                    "yaml" = ".yaml",
                    ".txt")
                paste0("param_", paramRV()@baseName, ext)
            },
            content = function(file) {
                export(paramRV(), input$exportFormat, file)
            }
        )

        shiny::observeEvent(input$resetParam, {
            shiny::showModal(shiny::modalDialog(
                title = "Confirm Reset",
                "Are you sure you want to reset all parameters to their default values?",
                footer = shiny::tagList(
                    shiny::modalButton("Cancel"),
                    shiny::actionButton("confirmReset", "Reset", class = "btn-warning")
                )
            ))
        })

        shiny::observeEvent(input$confirmReset, {
            shiny::removeModal()
            newObj <- tryCatch(
                new(class(initParam)[[1]], configDir = NULL),
                error = function(e) initParam
            )
            paramRV(newObj)
            uiRefresh(shiny::isolate(uiRefresh()) + 1L)
            shiny::showNotification("Parameters reset to defaults", type = "message")
        })
    }

    return(list(ui = ui, server = server))
}

#' Launch the parameter configuration UI
#'
#' @param obj A \code{param} object to edit. If \code{NULL}, a default
#'   \code{FeaturesOpenMSParam} object will be created.
#'
#' @return This function launches a Shiny app and does not return.
#'
#' @examples
#' \dontrun{
#' # Launch with default parameters
#' configureParams()
#'
#' # Launch with existing parameters
#' params <- FeaturesOpenMSParam()
#' configureParams(params)
#' }
#'
#' @export
configureParams <- function(obj = NULL)
{
    gui <- createParamUI(obj)
    shiny::shinyApp(gui$ui, gui$server)
}
