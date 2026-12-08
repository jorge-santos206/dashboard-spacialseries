mod_diagnostics_ui <- function(id) {
  ns <- NS(id)
  tabItem(tabName = "diagnostics",
    div(class = "page-intro", h2("Resíduos e diagnósticos"),
        p("Painel reservado aos gráficos e testes de diagnóstico do modelo ajustado.")),
    fluidRow(
      box(width = 6, title = "Resíduos ao longo das observações", status = "primary", solidHeader = TRUE,
          plotOutput(ns("residuals_plot"), height = "300px")),
      box(width = 6, title = "Histograma dos resíduos", status = "primary", solidHeader = TRUE,
          plotOutput(ns("hist_plot"), height = "300px"))
    ),
    fluidRow(
      box(width = 6, title = "Gráfico Q-Q", status = "primary", solidHeader = TRUE,
          plotOutput(ns("qq_plot"), height = "300px")),
      box(width = 6, title = "ACF dos resíduos", status = "primary", solidHeader = TRUE,
          plotOutput(ns("acf_plot"), height = "300px"))
    ),
    fluidRow(
      box(width = 12, title = "Testes e estatísticas", status = "info", solidHeader = TRUE,
          DTOutput(ns("diagnostic_table")))
    )
  )
}

mod_diagnostics_server <- function(id, model_state) {
  moduleServer(id, function(input, output, session) {
    output$residuals_plot <- renderPlot({
      if (is.null(model_state$diagnostics$residuals)) return(placeholder_plot("Resíduos"))
      df <- data.frame(indice = seq_along(model_state$diagnostics$residuals),
                       residuo = as.numeric(model_state$diagnostics$residuals))
      ggplot(df, aes(indice, residuo)) + geom_line(linewidth = .35) + geom_hline(yintercept = 0, linetype = 2) +
        labs(x = "Índice", y = "Resíduo") + theme_minimal()
    })
    output$hist_plot <- renderPlot({
      if (is.null(model_state$diagnostics$residuals)) return(placeholder_plot("Histograma"))
      ggplot(data.frame(residuo = as.numeric(model_state$diagnostics$residuals)), aes(residuo)) +
        geom_histogram(bins = 30, colour = "white") + labs(x = "Resíduo", y = "Frequência") + theme_minimal()
    })
    output$qq_plot <- renderPlot({
      if (is.null(model_state$diagnostics$residuals)) return(placeholder_plot("Gráfico Q-Q"))
      ggplot(data.frame(residuo = as.numeric(model_state$diagnostics$residuals)), aes(sample = residuo)) +
        stat_qq() + stat_qq_line() + labs(x = "Quantis teóricos", y = "Quantis amostrais") + theme_minimal()
    })
    output$acf_plot <- renderPlot({
      if (is.null(model_state$diagnostics$residuals)) return(placeholder_plot("ACF"))
      ac <- acf(as.numeric(model_state$diagnostics$residuals), plot = FALSE)
      df <- data.frame(lag = as.numeric(ac$lag)[-1], acf = as.numeric(ac$acf)[-1])
      ggplot(df, aes(lag, acf)) + geom_hline(yintercept = 0) +
        geom_segment(aes(xend = lag, yend = 0)) + labs(x = "Defasagem", y = "ACF") + theme_minimal()
    })
    output$diagnostic_table <- renderDT({
      if (is.null(model_state$diagnostics$table)) {
        return(datatable(data.frame(Item = "Aguardando integração", Resultado = "—"),
                         rownames = FALSE, options = list(dom = "t")))
      }
      datatable(model_state$diagnostics$table, rownames = FALSE, options = list(pageLength = 8))
    })
  })
}
