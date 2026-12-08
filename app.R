source("global.R")
setwd("/home/jorge/Downloads/SAR_Anomaly_Dashboard")
ui <- fluidPage(
  tags$head(
    tags$title("SAR Anomaly Analyzer"),
    tags$link(rel = "stylesheet", type = "text/css", href = "styles.css")
  ),
  div(class = "app-shell",
      div(class = "sidebar",
          div(class = "brand", span(class = "brand-mark", "SAR"), div("ANOMALY", span("ANALYZER"))),
          div(class = "sidebar-caption", "NAVEGAÇÃO"),
          sidebarMenu(
            id = "main_menu",
            menuItem("Visão geral", tabName = "overview", icon = icon("house")),
            menuItem("Imagem e regiões", tabName = "regions", icon = icon("draw-polygon")),
            menuItem("Modelagem", tabName = "modeling", icon = icon("sliders")),
            menuItem("Detecção", tabName = "detection", icon = icon("bullseye")),
            menuItem("Diagnósticos", tabName = "diagnostics", icon = icon("chart-line"))
          ),
          div(class = "sidebar-footer", "Protótipo de pesquisa • v0.1")
      ),
      div(class = "main-area",
          div(class = "topbar",
              div(class = "topbar-title", textOutput("page_title", inline = TRUE)),
              div(class = "status-pill", span(class = "status-dot"), " Ambiente de análise")
          ),
          tabItems(
            mod_overview_ui("overview"),
            mod_regions_ui("regions"),
            mod_modeling_ui("modeling"),
            mod_detection_ui("detection"),
            mod_diagnostics_ui("diagnostics")
          )
      )
  )
)

server <- function(input, output, session) {
image_state <- reactiveValues(
  path = NULL,
  preview = NULL,
  reduced = NULL,
  nrow = NA_integer_,
  ncol = NA_integer_,
  crs = NA_character_,
  loaded = FALSE,
  error = NULL
)
  regions <- reactiveValues(reference = NULL, test = NULL)
  model_state <- reactiveValues(
    selected = "ggamma", fit = NULL, fit_name = NULL, fit_status = "Não ajustado",
    fit_time = NULL, detection = NULL, diagnostics = NULL, message = NULL
  )

  observeEvent(input$main_menu, {
    titles <- c(overview = "Visão geral", regions = "Imagem e regiões",
                modeling = "Modelagem", detection = "Detecção", diagnostics = "Diagnósticos")
    output$page_title <- renderText(titles[[input$main_menu]] %||% "SAR Anomaly Analyzer")
  }, ignoreInit = FALSE)

  # Modules share these reactive objects. The image is loaded once and previewed
  # at reduced resolution; model integration should operate on selected ROIs.
  mod_regions_server("regions", image_state, regions)
  mod_overview_server("overview", image_state, regions, model_state)
  mod_modeling_server("modeling", image_state, regions, model_state)
  mod_detection_server("detection", image_state, regions, model_state)
  mod_diagnostics_server("diagnostics", model_state)
}

shinyApp(ui, server)
