mod_detection_ui <- function(id) {
  ns <- NS(id)
  tabItem(tabName = "detection",
    div(class = "page-intro", h2("Resultado da detecção"),
        p("Aplique o modelo ajustado à área de teste e examine as regiões estatisticamente discrepantes.")),
    fluidRow(
      box(width = 4, title = "Configuração da detecção", status = "primary", solidHeader = TRUE,
          # Modelo usado = modelo ajustado na aba Modelagem
          uiOutput(ns("fitted_model")),
          # Parâmetros dependem do modelo ajustado (RARMA: limiar; GΓ-ARMA: α e consolidação)
          uiOutput(ns("detection_params")),
          actionButton(ns("run_detection"), "Executar detecção", icon = icon("magnifying-glass"), class = "btn-primary"),
          br(), br(),
          uiOutput(ns("detection_feedback"))
      ),
      box(width = 8, title = "Mapa de detecção", status = "primary", solidHeader = TRUE,
          plotOutput(ns("detection_plot"), height = "480px"))
    ),
    fluidRow(
      valueBoxOutput(ns("n_pixels"), width = 4),
      valueBoxOutput(ns("pct_pixels"), width = 4),
      valueBoxOutput(ns("threshold_box"), width = 4)
    )
  )
}

mod_detection_server <- function(id, image_state, regions, model_state) {
  moduleServer(id, function(input, output, session) {

    ns <- session$ns

    # Tipo do modelo ajustado (ou selecionado, se ainda não houve ajuste).
    # reactiveVal só notifica quando o valor muda, então os campos abaixo
    # não são recriados (e zerados) a cada novo ajuste.
    tipo <- reactiveVal("ggamma")
    observe({
      tipo(model_state$fit$type %||% model_state$selected %||% "ggamma")
    })

    output$fitted_model <- renderUI({
      if (is.null(model_state$fit)) {
        p(class = "muted", "Nenhum modelo ajustado. Ajuste um modelo na aba Modelagem.")
      } else {
        p(strong("Modelo: "), model_state$fit_name,
          sprintf(" (p = %d, q = %d)", model_state$fit$p, model_state$fit$q))
      }
    })

    output$detection_params <- renderUI({
      if (identical(tipo(), "rarma")) {
        numericInput(ns("threshold"), "Limiar |resíduo quantílico|", 3, min = 0, step = .1)
      } else {
        tagList(
          numericInput(ns("alpha"), "Falsos alarmes por pixel na referência (α)",
                       0.01, min = 0.0001, max = 0.2, step = 0.005),
          fluidRow(
            column(6, numericInput(ns("k_smooth"), "Janela de consolidação (ímpar)",
                                   5, min = 1, max = 21, step = 2)),
            column(6, numericInput(ns("min_frac"), "Fração mínima na janela",
                                   0.5, min = 0.05, max = 1, step = 0.05))
          )
        )
      }
    })


    observeEvent(input$run_detection, {

      if (is.null(model_state$fit)) {
        model_state$detection <- NULL
        model_state$message <- "Ajuste um modelo na aba Modelagem antes de executar a detecção."
        showNotification("Ajuste um modelo antes de executar a detecção.", type = "warning")
        return()
      }
      if (is.null(regions$reference) || is.null(regions$test)) {
        showNotification("Defina as regiões de referência e de teste.", type = "error")
        return()
      }

      fit <- model_state$fit
      b   <- regions$test
      n_teste <- (b$xmax - b$xmin + 1) * (b$ymax - b$ymin + 1)
      if (n_teste > 16e6) {
        showNotification(
          sprintf("A área de teste tem %.1f milhões de pixels; reduza para no máximo 16 milhões (ex.: 4000 × 4000).",
                  n_teste / 1e6),
          type = "error", duration = 10)
        return()
      }

      # Parâmetros (com valores padrão caso os campos ainda não existam)
      thr  <- input$threshold %||% 3
      alfa <- input$alpha     %||% 0.01
      ks   <- input$k_smooth  %||% 5
      mf   <- input$min_frac  %||% 0.5

      if (!identical(fit$type, "rarma") && (ks < 1 || ks %% 2 == 0)) {
        showNotification("A janela de consolidação deve ser um inteiro ímpar.", type = "error")
        return()
      }

      model_state$message <- "Executando detecção..."
      t0 <- Sys.time()

      res <- tryCatch(
        withProgress(message = "Executando detecção...", value = 0.05, {

          roi_ref <- read_roi(image_state$path, regions$reference)
          incProgress(0.10, detail = "Referência lida")

          Y <- read_roi(image_state$path, regions$test)
          incProgress(0.10, detail = sprintf("Área de teste %d × %d lida", nrow(Y), ncol(Y)))

          out <- if (identical(fit$type, "rarma")) {
            detect_rarma_roi(roi_ref, Y, p = fit$p, q = fit$q, threshold = thr)
          } else {
            detect_ggamma_roi(fit$model, roi_ref, Y,
                              alpha = alfa, k_smooth = ks, min_frac = mf)
          }
          incProgress(0.55, detail = "Gerando mapa")

          out$preview <- make_preview(Y, out$bright, out$dark)
          out$box     <- regions$test
          out$bright  <- NULL          # não guarda cópias completas
          out$dark    <- NULL
          out$type    <- fit$type
          out
        }),
        error = function(e) e
      )

      if (inherits(res, "error")) {
        model_state$detection <- NULL
        model_state$message   <- conditionMessage(res)
        showNotification(conditionMessage(res), type = "error", duration = 10)
        return()
      }

      model_state$detection <- res
      model_state$message <- sprintf(
        "%s | %.1f s", res$info,
        as.numeric(difftime(Sys.time(), t0, units = "secs")))
    })


    output$detection_plot <- renderPlot({
      if (is.null(model_state$detection)) {
        plot.new()
        text(.5, .5, "Execute a detecção para ver o mapa da área de teste.",
             col = "#64748b", cex = 1.1)
      } else {
        draw_detection(model_state$detection)
      }
    })

    output$detection_feedback <- renderUI({
      p(class = "muted", model_state$message %||% "Aguardando execução.")
    })

    output$n_pixels <- renderValueBox(valueBox(
      if (is.null(model_state$detection)) "—"
      else format(model_state$detection$n_anom, big.mark = ".", decimal.mark = ","),
      "Pixels discrepantes", icon = icon("braille"), color = "red"))

    output$pct_pixels <- renderValueBox(valueBox(
      if (is.null(model_state$detection)) "—"
      else paste0(round(model_state$detection$pct, 2), "%"),
      "Proporção classificada", icon = icon("percent"), color = "yellow"))

    output$threshold_box <- renderValueBox({
      if (identical(tipo(), "rarma")) {
        valueBox(input$threshold %||% "—", "Limiar |resíduo|",
                 icon = icon("sliders"), color = "blue")
      } else {
        valueBox(input$alpha %||% "—", "α (falsos alarmes na referência)",
                 icon = icon("sliders"), color = "blue")
      }
    })
  })
}
