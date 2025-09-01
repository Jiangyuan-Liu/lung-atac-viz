#' Launch Gviz Shiny app
#'
#' This function automatically launches Gviz shiny app from users' RStudio without any parameters.
#'
#' @examples
#' Run_Gviz_Shiny_app()
#'
#' @export
Run_Gviz_Shiny_app <- function(){
  input_snps_index <- data.table::fread(system.file("prod.complete.closest.gene.tsv", package = "LungATACViz"))
  rsid <- input_snps_index$MarkerName
  gene <- input_snps_index$closest_gene
  chr <- input_snps_index$Chr
  rsLoc <- input_snps_index$bp

  Locations <- paste(chr, rsLoc, sep = ":")
  select_names <- paste(Locations, rsid, gene)
  chr <- paste0("chr", chr)
  Locations <- paste(chr, rsLoc, rsid, gene, sep = ":")
  names(Locations) <- select_names

  ui <- shinydashboard::dashboardPage(
    skin = "red",
    shinydashboard::dashboardHeader(title = shiny::span(shiny::tagList(shiny::icon("dna"), "LungATACViz"))),

    shinydashboard::dashboardSidebar(
      shinydashboard::sidebarMenu(
        shinydashboard::menuItem("Plot", tabName = "plot", icon = shiny::icon("image")),
        shinydashboard::menuItem("Table", tabName = "table", icon = shiny::icon("table"))
      )
    ),

    shinydashboard::dashboardBody(
      shinydashboard::tabItems(
        # First tab content
        shinydashboard::tabItem(tabName = "plot",
                shiny::fluidRow(
                  shiny::column(width = 4,
                    shinydashboard::box(width = 12, collapsible = TRUE,title = "Input parameters:",status="primary",
                    shiny::selectInput("snps", shiny::h4("SNPs:"), Locations),
                    shiny::numericInput("window", shiny::h4("Window size:"), 1000000),
                    shiny::numericInput("plot_height", shiny::h4("Plot height:"), 1500),
                    shiny::numericInput("plot_width", shiny::h4("Plot width:"), 1000),
                    shiny::actionButton("submitButton", "Generate plot", icon = NULL),
                    shiny::actionButton("saveRegion", "Record current region in the table", icon = NULL)
                    )
                    ),

                  shiny::column(width = 4,
                         shinyWidgets::pickerInput(
                           inputId = "rawATACPicker",
                           label = "Select/deselect ATAC-Seq raw tracks",
                           choices = c("LF_1_1", "16HBE_F1_1", "16HBE_F1_2", "16HBE_O1_1", "16HBE_O1_2", "NHBE_1_1", "NHBE_1_2", "SAEC_1_1", "SAEC_1_2", "SAEC_2_1", "SAEC_2_2", "ATII_1_1", "ATII_2_1", "ATII_3_1", "16HBE_merged_avg", "NHBE_merged_avg", "SAEC_merged_avg", "ATII_merged_avg"),
                           options = list(
                             `actions-box` = TRUE,
                             size = 10,
                             `selected-text-format` = "count > 3"
                           ),
                           multiple = TRUE,
                           selected = c("LF_1_1", "16HBE_merged_avg", "NHBE_merged_avg", "SAEC_merged_avg", "ATII_merged_avg")
                         ),
                         shinyWidgets::pickerInput(
                           inputId = "peakATACPickerMACS2",
                           label = "Select/deselect ATAC-Seq peak tracks from MACS2",
                           choices = c("LF_1_1_MACS2", "16HBE_F1_1_MACS2", "16HBE_F1_2_MACS2", "16HBE_O1_1_MACS2", "16HBE_O1_2_MACS2", "NHBE_1_1_MACS2", "NHBE_1_2_MACS2", "SAEC_1_1_MACS2", "SAEC_1_2_MACS2", "SAEC_2_1_MACS2", "SAEC_2_2_MACS2", "ATII_1_1_MACS2", "ATII_2_1_MACS2", "ATII_3_1_MACS2", "16HBE_merged_MACS2", "NHBE_merged_MACS2", "SAEC_merged_MACS2", "ATII_merged_MACS2"),
                           options = list(
                             `actions-box` = TRUE,
                             size = 10,
                             `selected-text-format` = "count > 3"
                           ),
                           multiple = TRUE,
                           selected = c("LF_1_1_MACS2", "16HBE_merged_MACS2", "NHBE_merged_MACS2", "SAEC_merged_MACS2", "ATII_merged_MACS2")
                         ),
                         shinyWidgets::pickerInput(
                           inputId = "peakATACPickerZINBA",
                           label = "Select/deselect ATAC-Seq peak tracks from ZINBA",
                           choices = c("LF_1_1_ZINBA", "16HBE_F1_1_ZINBA", "16HBE_F1_2_ZINBA", "16HBE_O1_1_ZINBA", "16HBE_O1_2_ZINBA", "NHBE_1_1_ZINBA", "NHBE_1_2_ZINBA", "SAEC_1_1_ZINBA", "SAEC_1_2_ZINBA", "SAEC_2_1_ZINBA", "SAEC_2_2_ZINBA", "ATII_1_1_ZINBA", "ATII_2_1_ZINBA", "ATII_3_1_ZINBA"),
                           options = list(
                             `actions-box` = TRUE,
                             size = 10,
                             `selected-text-format` = "count > 3"
                           ),
                           multiple = TRUE,
                           selected = NULL
                         ),
                         shinyWidgets::pickerInput(
                           inputId = "GwasPicker",
                           label = "Select/deselect GWAS tracks",
                           choices = c("COPD_GWAS"),
                           options = list(
                             `actions-box` = TRUE,
                             size = 10,
                             `selected-text-format` = "count > 3"
                           ),
                           multiple = TRUE,
                           selected = c("COPD_GWAS")
                         ),
                         shinyWidgets::pickerInput(
                           inputId = "DeltaSVMPicker",
                           label = "Select/deselect DeltaSVM tracks",
                           choices = c("DeltaSVM_16HBE", "DeltaSVM_ATII", "DeltaSVM_LF", "DeltaSVM_NHBE", "DeltaSVM_SAEC"),
                           options = list(
                             `actions-box` = TRUE,
                             size = 10,
                             `selected-text-format` = "count > 3"
                           ),
                           multiple = TRUE,
                           selected = c("DeltaSVM_16HBE", "DeltaSVM_ATII", "DeltaSVM_LF", "DeltaSVM_NHBE", "DeltaSVM_SAEC")
                         ),
                         shinyWidgets::pickerInput(
                           inputId = "referenceRnaSeqPicker",
                           label = "Select/deselect reference RNA-Seq tracks",
                           choices = c("Bulk_exon_counts_from_recount2", "IPF_scRNA_seq", "Ionocyte_single_cell_Broad"),
                           options = list(
                             `actions-box` = TRUE,
                             size = 10,
                             `selected-text-format` = "count > 3"
                           ),
                           multiple = TRUE,
                           selected = c("Bulk_exon_counts_from_recount2", "IPF_scRNA_seq", "Ionocyte_single_cell_Broad")
                         )
                         ),

                  shiny::column(width = 4,
                         shinydashboard::box(width = 12, collapsible = TRUE, title = "Download plot",status="primary",
                             shiny::textInput("plotDownloadPath", shiny::h4("File name of the downloaded PDF of your plot (e.g. myplot.pdf)"), "myplot.pdf"),
                             shiny::numericInput("pdf_height", shiny::h4("The height of PDF:"), 20),
                             shiny::numericInput("pdf_width", shiny::h4("The width of PDF:"), 15),
                             shiny::downloadButton("plotDownloadButton", "Download plot", icon = shiny::icon("download"))
                         )
                  )
                ),


                  shiny::fluidRow(shiny::column(12,
                    shinydashboard::box(width = 12, shiny::plotOutput("GvizPlot"))
                  )
                  )

        ),

        # Second tab content
        shinydashboard::tabItem(tabName = "table",
                shiny::fluidRow(
                  shiny::column(width = 12,
                         shinydashboard::box(width = 12, title = "Recorded regions:", status="primary",
                             DT::dataTableOutput("df_data_out"),
                             shiny::textInput("RegionsTableDownloadPath", shiny::h4("File name of the downloaded table (e.g. file.txt)"), "file.txt"),
                             shiny::downloadButton("downloadRegionsTable", "Download table"),
                             shiny::actionButton("reset", "Reset table")
                         )
                  )
                ),
                shiny::fluidRow(
                  shiny::column(width = 12,
                         shinydashboard::box(width = 12, collapsible = TRUE, title = "Session information of current R environment:", status="primary",
                                             shiny::downloadButton("downloadSessionInfo", "Download Session Info")
                         )

                  )
                )
        )

      )
    )
  )



  server <- shiny::shinyServer(function(input, output) {
    chr <- shiny::reactive({unlist(strsplit(input$snps, ":"))[1]})
    rsLoc <- shiny::reactive({as.numeric(unlist(strsplit(input$snps, ":"))[2])})
    output$chrText <- shiny::renderText({chr()})
    output$rsLocText <- shiny::renderText({rsLoc()})
    tracks <- reactive({c("gtrack", input$rawATACPicker, input$peakATACPickerMACS2, input$peakATACPickerZINBA, input$GwasPicker, input$DeltaSVMPicker, "ucscGenes", input$referenceRnaSeqPicker)})


    # create data frame for tab2: table
    values <- reactiveValues(df_data = NULL)

    observeEvent(input$saveRegion, {
      shiny::showModal(shiny::modalDialog(
        title = "The current region has been recorded in the table",
        "You can click Table on the left tab panel to check the most recent record."
      ))
      values$df_data <- rbind(data.frame(Chr = chr(), Input_central_SNP = input$snps, Start = rsLoc()-(input$window/2), End = rsLoc()+(input$window/2), Window_size = input$window, Plot_height = input$plot_height, Plot_width = input$plot_width, Tracks = paste(tracks()[! tracks() %in% c("gtrack", "ucscGenes")], collapse = ", "), Timestamp = as.character(Sys.time()), stringsAsFactors = FALSE), values$df_data)
      output$df_data_out <- isolate(DT::renderDataTable({values$df_data}))
    })

    observeEvent(input$reset, {
      values$df_data <- NULL
      output$df_data_out <- isolate(DT::renderDataTable({values$df_data}))
    })


    #Download region table
    output$downloadRegionsTable <- downloadHandler(
      filename = function(){
        input$RegionsTableDownloadPath
      },
      content = function(file) {
        data.table::fwrite(values$df_data, file, sep = "\t")
      }
    )


    # Generate plot
    observeEvent(input$submitButton, {
      shiny::showModal(shiny::modalDialog(
        title = "Submitted successfully!",
        "The plot is generating. Please be patient. This will take a while (~30s)."
      ))
      output$GvizPlot <- shiny::renderPlot({
        isolate(LungATACViz::Gviz_plot(chr(), rsLoc(), input$window, tracks = tracks()))
      }, height = input$plot_height, width = input$plot_width)
    })

    myPlot <- function(){
      LungATACViz::Gviz_plot(chr(), rsLoc(), input$window, tracks = tracks())
    }

    output$plotDownloadButton <- shiny::downloadHandler(
      filename =  function() {
        input$plotDownloadPath
      },
      content = function(file) {
        shiny::showModal(shiny::modalDialog(
          title = "Downloading...",
          "Please be patient. This will take a while (~30s)."
        ))
        pdf(file, height = input$pdf_height, width = input$pdf_width)
        myPlot()
        dev.off()
      }
    )

    #Download Session Info
    output$downloadSessionInfo <- downloadHandler(
      filename = "sessionInfo.txt",
      content = function(file) {
        writeLines(capture.output(sessionInfo()), file)
      }
    )

  })
  shiny::shinyApp(ui = ui, server = server)
}
