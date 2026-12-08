# SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

getIDConfUIOpts <- function()
{
    return(c(
        "Suspects" = "suspects",
        "Formula candidates" = "formulas",
        "Compound candidates" = "compounds"
    ))
}

newProjectAnnotationUI <- function(id)
{
    ns <- NS(id)
    
    miniUI::miniContentPanel(
        fillCol(
            flex = NA,
            fillCol(
                height = 55,
                selectInput(ns("componAlgo"), "Component generation",
                            c("None" = "", "Network" = "net", "RAMClustR", "CAMERA", "OpenMS", "cliqueMS"),
                            multiple = FALSE, width = "97.5%")
            ),
            conditionalPanel(
                condition = "input.componAlgo != \"\"",
                ns = ns,
                fillRow(
                    height = 25,
                    checkboxInput(ns("selectIons"), "Select feature adduct ions"),
                    conditionalPanel(
                        condition = "input.componAlgo == \"net\"",
                        ns = ns,
                        checkboxInput(ns("annotateISF"), "Annotate in-source fragments")
                    )
                )
            ),
            br(),
            fillCol(
                height = 55,
                selectInput(ns("formulasAlgo"), "Formula annotation",
                            c("None" = "", "GenForm", "SIRIUS", "Bruker DataAnalysis" = "Bruker"),
                            multiple = FALSE, width = "97.5%")
            ),
            conditionalPanel(
                condition = "input.formulasAlgo == \"Bruker\"",
                ns = ns,
                fillCol(
                    height = 25,
                    textNote("DataAnalysis only works with features from DataAnalysis")    
                )
            ),
            br(),
            fillCol(
                height = 60,
                selectInput(ns("compoundsAlgo"), "Compound annotation",
                            c("None" = "", "SIRIUS+CSI:FingerID" = "SIRIUS", "MetFrag", "Library"),
                            multiple = FALSE, width = "97.5%")
            ),
            conditionalPanel(
                condition = "input.compoundsAlgo == \"Library\"",
                ns = ns,
                fillRow(
                    height = 60,
                    fillCol(
                        width = "95%",
                        selectInput(ns("MSLibraryFormat"), "Library format",
                                    c("MSP" = "msp", "MoNA JSON" = "json"), multiple = FALSE, width = "100%")
                    ),
                    fillCol(
                        width = "95%",
                        fileSelect(ns("MSLibraryPath"), ns("MSLibraryPathButton"), "MS library path")
                    )
                )
            ),
            conditionalPanel(
                condition = "(input.componAlgo == \"net\" && input.annotateISF) || input.formulasAlgo != \"\" || input.compoundsAlgo != \"\"",
                ns = ns,
                fillCol(
                    height = 25,
                    checkboxInput(ns("deconvMSPL"), "deconvolution of MS peak lists (eg for DIA data)")
                )
            ),
            hr(),
            fillRow(
                flex = c(2, 1),
                fillCol(
                    flex = NA,
                    fillCol(
                        height = 90,
                        checkboxGroupInput(ns("estIDConf"), "Identification confidence estimation (if data is present)",
                                           getIDConfUIOpts(), getIDConfUIOpts(), width = "100%"),
                    ),
                    fillCol(
                        height = 25,
                        textNote("ID confidence estimation is currently only optimized for GenForm/MetFrag")
                    )
                ),
                conditionalPanel(
                    condition = "output.IMSMode != 'none'",
                    ns = ns,
                    fillRow(
                        height = 75,
                        radioButtons(ns("compCCSPred"), "CCS prediction", getCCSPredSelections())
                    )
                )
            )
        )
    )
}

newProjectAnnotationServer <- function(id, hasSuspects, IMSMode, settings)
{
    moduleServer(id, function(input, output, session)
    {
        observeEvent(settings(), {
            updateSelectInput(session, "componAlgo", selected = settings()$componAlgo)
            updateCheckboxInput(session, "annotateISF", value = settings()$annotateISF)
            updateCheckboxInput(session, "selectIons", value = settings()$selectIons)
            updateSelectInput(session, "formulasAlgo", selected = settings()$formulasAlgo)
            updateSelectInput(session, "compoundsAlgo", selected = settings()$compoundsAlgo)
            updateCheckboxInput(session, "deconvMSPL", value = settings()$deconvMSPL)
            updateSelectInput(session, "MSLibraryFormat", selected = settings()$MSLibraryFormat)
            updateTextInput(session, "MSLibraryPath", value = settings()$MSLibraryPath)
            updateCheckboxGroupInput(session, "estIDConf", selected = settings()$estIDConf)
            updateRadioButtons(session, "compCCSPred", selected = settings()$compCCSPred)
        })
        
        observeEvent(input$MSLibraryPathButton, {
            MSFile <- rstudioapi::selectFile(path = "~/")
            if (!is.null(MSFile))
                updateTextInput(session, "MSLibraryPath", value = MSFile)
        })

        output <- exportShinyOutputVal(output, "hasSuspects", hasSuspects)
        output <- exportShinyOutputVal(output, "IMSMode", IMSMode)
        
        list(
            valid = reactive({
                if (input$compoundsAlgo == "Library" && !nzchar(input$MSLibraryPath))
                    list(title = "No library path", msg = "Please select a library path!")
                else
                    TRUE
            }),
            settings = reactive(list(
                componAlgo = input$componAlgo,
                annotateISF = input$annotateISF,
                selectIons = input$selectIons,
                formulasAlgo = input$formulasAlgo,
                deconvMSPL = input$deconvMSPL,
                compoundsAlgo = input$compoundsAlgo,
                deconvMSPL = input$deconvMSPL,
                MSLibraryFormat = input$MSLibraryFormat,
                MSLibraryPath = input$MSLibraryPath,
                estIDConf = input$estIDConf,
                compCCSPred = input$compCCSPred
            ))
        )
    })
}

defaultAnnotationSettings <- function()
{
    return(list(
        componAlgo = "",
        annotateISF = FALSE,
        selectIons = TRUE,
        formulasAlgo = "",
        compoundsAlgo = "",
        deconvMSPL = FALSE,
        MSLibraryFormat = "msp",
        MSLibraryPath = "",
        estIDConf = unname(getIDConfUIOpts()),
        compCCSPred = "none"
    ))
}

upgradeAnnotationsSettings <- function(settings)
{
    ret <- settings
    if (settings$version == 1L)
    {    
        # NOTE: some settings are ignored (eg MSPL algos, DIA)
        ret <- modifyList(defaultAnnotationSettings(), settings[c("selectIons", "MSLibraryFormat", "MSLibraryPath")])
        ret$componAlgo <- settings$components
        ret$formulasAlgo <- settings$formulaGen
        ret$compoundsAlgo <- settings$compIdent
        if (!settings$annotateSus)
            ret$estIDConf <- setdiff(ret$estIDConf, "suspects")
    }
    else if (settings$version < curProjectSettingsVersion())
    {
        ret <- modifyList(defaultAnnotationSettings(), settings)
    }
    return(ret)
}
