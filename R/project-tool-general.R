# SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

newProjectGeneralUI <- function(id)
{
    ns <- NS(id)
    tagList(
        miniUI::miniContentPanel(
            fillCol(
                flex = NA,
                fillRow(
                    height = 140,
                    fillCol(
                        # height = 150,
                        flex = NA,
                        width = "90%",
                        fileSelect(ns("destination"), ns("destinationButton"), "Project destination"),
                        checkboxInput(ns("createRStudioProj"), "Create (and open) RStudio project"),
                        radioButtons(ns("interface"), "Script interface",
                                     c("Legacy" = "legacy", "Workflow" = "workflow"), inline = TRUE)
                    ),
                    fillCol(
                        height = 100,
                        textInput(ns("scriptFile"), label = "Script file", width = "90%"),
                        textNote("If empty then code is added to the currently opened file.")
                    )
                ),
                fillCol(
                    height = 30,
                    hr()
                ),
                fillRow(
                    flex = c(1, 2),
                    height = 90,
                    width = "90%",
                    radioButtons(ns("IMSMode"), "Mobility asignment",
                                 c("none", "directly during feature detection" = "direct",
                                   "post feature detection" = "post")),
                    conditionalPanel(
                        condition = "input.IMSMode != \"none\"",
                        ns = ns,
                        fillRow(
                            height = 130,
                            fillCol(
                                radioButtons(ns("IMSLimits"), "IMS defaults",
                                             c("Bruker" = "bruker", "Agilent" = "agilent")),
                                textNote("Sets default limits and tolerances.")
                            ),
                            fillCol(
                                selectInput(ns("CCSMethod"), "CCS calculation method",
                                            choices = c("none",
                                                        "Bruker (TIMS)" = "bruker",
                                                        "Mason-Schamp 1/k (TIMS)" = "mason-schamp_1/k",
                                                        "Agilent (DTIMS)" = "agilent",
                                                        "Mason-Schamp" = "mason-schamp_k"),
                                            selected = "none"),
                                conditionalPanel(
                                    condition = "input.CCSMethod == 'agilent'",
                                    ns = ns,
                                    fileSelect(ns("CCSCalibrant"), ns("CCSCalibrantButton"), NULL,
                                               placeholder = "Calibrant .d file")
                                )
                            )
                        )
                    )
                ),
                fillCol(
                    height = 30,
                    hr()
                ),
                fillCol(
                    height = 90,
                    radioButtons(ns("ionization"), "Ionization", c("positive", "negative", "both (sets)" = "both"))
                )
            )
        ),
        miniUI::miniButtonBlock(
            actionButton(ns("loadParams"), "Load parameters", icon("upload")),
            actionButton(ns("saveParams"), "Save parameters", icon("download")),
        )
    )
}

newProjectGeneralServer <- function(id, settings)
{
    moduleServer(id, function(input, output, session)
    {
        doObserveSelDir(input, session, "destination", "destinationButton")
        doObserveSelDir(input, session, "CCSCalibrant", "CCSCalibrantButton")
        
        observeEvent(settings(), {
            updateTextInput(session, "destination", value = settings()$destination)
            updateTextInput(session, "scriptFile", value = settings()$scriptFile)
            updateRadioButtons(session, "interface", selected = settings()$interface)
            updateCheckboxInput(session, "createRStudioProj", value = settings()$createRStudioProj)
            updateRadioButtons(session, "IMSMode", selected = settings()$IMS$mode)
            updateRadioButtons(session, "IMSLimits", selected = settings()$IMS$limits)
            updateSelectInput(session, "CCSMethod", selected = settings()$IMS$CCSMethod)
            updateRadioButtons(session, "ionization", selected = settings()$ionization)
        })
        
        list(
            valid = reactive({
                if (!nzchar(input$destination))
                    list(title = "Invalid destination", msg = "Please select a destination path!")
                else if (input$IMSMode != "none" && input$CCSMethod == "agilent" && !nzchar(input$CCSCalibrant))
                    list(title = "No CCS calibrant", msg = "Please select a CCS calibrant file!")
                else
                    TRUE
            }),
            settings = reactive(list(
                destination = input$destination,
                scriptFile = input$scriptFile,
                interface = input$interface,
                createRStudioProj = input$createRStudioProj,
                IMS = list(
                    mode = input$IMSMode,
                    limits = input$IMSLimits,
                    CCSMethod = input$CCSMethod
                ),
                ionization = input$ionization
            )),
            CCSCalibrant = reactive(input$CCSCalibrant),
            loadParams = reactive(input$loadParams),
            saveParams = reactive(input$saveParams)
        )
    })
}

defaultGeneralSettings <- function(destPath)
{
    return(list(
        destination = if (is.null(destPath)) "~/" else destPath,
        scriptFile = "process.R",
        interface = "legacy",
        createRStudioProj = TRUE,
        IMS = list(
            mode = "none",
            limits = "bruker",
            CCSMethod = "none"
        ),
        ionization = "positive"
    ))
}

upgradeGeneralSettings <- function(settings, destPath)
{
    if (settings$version == 1L)
        ret <- modifyList(defaultGeneralSettings(destPath),
                          settings[c("scriptFile", "createRStudioProj", "ionization")])
    else
        ret <- modifyList(defaultGeneralSettings(destPath), settings$general)

    return(ret)
}

