mod_modeling_ui <- function(id) {
  ns <- NS(id)

  tabItem(
    tabName = "modeling",

    div(
      class = "page-intro",
      h2("Configuração e ajuste dos modelos"),
      p("Selecione o modelo, configure seus parâmetros e execute o ajuste sobre a região de referência.")
    ),

    fluidRow(
      box(
        width = 4,
        title = "Modelo",
        status = "primary",
        solidHeader = TRUE,

        radioButtons(
          ns("model"),
          "Modelo estatístico",
          choices = c(
            "2D-RARMA" = "rarma",
            "GΓ-ARMA" = "ggamma"
          ),
          selected = "ggamma"
        ),

        uiOutput(ns("model_description"))
      ),

      box(
        width = 8,
        title = "Parâmetros do modelo",
        status = "primary",
        solidHeader = TRUE,

        conditionalPanel(
          condition = sprintf("input['%s'] == 'rarma'", ns("model")),

          fluidRow(
            column(
              6,
              numericInput(ns("rarma_p"), "Ordem autorregressiva (p)",
                           2, min = 0, max = 10, step = 1)
            ),
            column(
              6,
              numericInput(ns("rarma_q"), "Ordem de médias móveis (q)",
                           0, min = 0, max = 10, step = 1)
            )
          )
        ),

        conditionalPanel(
          condition = sprintf("input['%s'] == 'ggamma'", ns("model")),

          fluidRow(
            column(
              4,
              numericInput(ns("gg_p"), "Ordem autorregressiva (p)",
                           1, min = 0, max = 10, step = 1)
            ),
            column(
              4,
              numericInput(ns("gg_q"), "Ordem de médias móveis (q)",
                           0, min = 0, max = 10, step = 1)
            ),
            column(
              4,
              selectInput(ns("gg_link"), "Função de ligação",
                          choices = c("sqrt", "log", "boxcox"),
                          selected = "sqrt")
            )
          )
        ),

        actionButton(
          ns("fit"),
          "Executar ajuste",
          icon = icon("play"),
          class = "btn-primary"
        ),

        br(),
        br(),

        uiOutput(ns("fit_feedback"))
      )
    ),

    fluidRow(
      box(
        width = 12,
        title = "Resumo do ajuste",
        status = "info",
        solidHeader = TRUE,

        DTOutput(ns("parameter_table"))
      )
    ),

    fluidRow(
      box(
        width = 12,
        title = "Estabilidade entre raios (GΓ-ARMA)",
        status = "info",
        solidHeader = TRUE,
        collapsible = TRUE,
        collapsed = TRUE,

        p(class = "muted",
          "Parâmetros ajustados em cada linha (raio) da região de referência. ",
          "Devem ser parecidos entre as linhas; o modelo usado é o do raio com L mediano."),
        DTOutput(ns("rays_table"))
      )
    )
  )
}


mod_modeling_server <- function(id, image_state, regions, model_state) {

  moduleServer(id, function(input, output, session) {

    observeEvent(input$model, {
      model_state$selected <- input$model
    }, ignoreInit = FALSE)


    output$model_description <- renderUI({

      if (input$model == "rarma") {

        p(
          class = "muted",
          "Modelo autorregressivo e de médias móveis com estrutura espacial 2D. ",
          "As ordens p e q definem a vizinhança (defasagens até p linhas e p colunas)."
        )

      } else {

        p(
          class = "muted",
          "Modelo Gama generalizado com estrutura ARMA, ajustado em linhas (raios) da região de referência."
        )

      }
    })


    observeEvent(input$fit, {

      req(image_state$loaded)

      if (is.null(regions$reference)) {
        showNotification("Defina a região de referência antes do ajuste.",
                         type = "error")
        return()
      }

      is_rarma <- input$model == "rarma"
      p <- if (is_rarma) input$rarma_p else input$gg_p
      q <- if (is_rarma) input$rarma_q else input$gg_q

      if (anyNA(c(p, q)) || p < 0 || q < 0 || p != round(p) || q != round(q)) {
        showNotification("p e q devem ser inteiros não negativos.", type = "error")
        return()
      }
      if (is_rarma && p == 0 && q == 0) {
        showNotification("Para o 2D-RARMA escolha p ≥ 1 ou q ≥ 1.", type = "error")
        return()
      }

      model_state$fit_status <- "Ajustando..."
      t0 <- Sys.time()

      res <- tryCatch(
        withProgress(message = "Ajustando modelo...", value = 0.05, {

          roi <- read_roi(image_state$path, regions$reference)
          incProgress(0.25, detail = sprintf("ROI %d × %d lida", nrow(roi), ncol(roi)))

          out <- if (is_rarma) {
            fit_rarma_roi(roi, p = p, q = q)
          } else {
            fit_ggamma_roi(roi, p = p, q = q, link = input$gg_link)
          }

          incProgress(0.7)
          out
        }),
        error = function(e) e
      )

      if (inherits(res, "error")) {
        model_state$fit         <- NULL
        model_state$diagnostics <- NULL
        model_state$detection   <- NULL
        model_state$params      <- NULL
        model_state$rays        <- NULL
        model_state$fit_status  <- "Falha no ajuste"
        model_state$fit_name    <- NULL
        model_state$message     <- conditionMessage(res)
        model_state$fit_time    <- "—"
        showNotification(conditionMessage(res), type = "error", duration = 10)
        return()
      }

      # Um novo ajuste invalida a detecção anterior
      model_state$detection   <- NULL

      model_state$fit         <- res
      model_state$diagnostics <- res$diagnostics
      model_state$params      <- res$params
      model_state$rays        <- res$rays
      model_state$fit_name    <- if (is_rarma) "2D-RARMA" else "GΓ-ARMA"
      model_state$fit_status  <- "Ajustado"
      model_state$fit_time    <- sprintf(
        "%.1f s", as.numeric(difftime(Sys.time(), t0, units = "secs")))
      model_state$message     <- paste(c(res$info, res$warnings), collapse = " • ")

      if (length(res$warnings) > 0) {
        showNotification(paste(res$warnings, collapse = "\n"),
                         type = "warning", duration = 8)
      } else {
        showNotification("Ajuste concluído.", type = "message")
      }

    })


    output$fit_feedback <- renderUI({

      div(
        class = "feedback-card",

        p(strong("Status: "), model_state$fit_status),

        p(model_state$message %||% "Nenhum ajuste executado."),

        if (!is.null(model_state$fit_time)) {
          p(strong("Tempo: "), model_state$fit_time)
        }
      )

    })


    output$parameter_table <- renderDT({

      # Depois do ajuste, mostra as estimativas
      if (!is.null(model_state$params)) {
        return(datatable(
          model_state$params,
          rownames = FALSE,
          options = list(dom = "t", paging = FALSE)
        ))
      }

      # Antes do ajuste, mostra a configuração escolhida
      p <- if (input$model == "rarma") input$rarma_p else input$gg_p
      q <- if (input$model == "rarma") input$rarma_q else input$gg_q

      params <- data.frame(
        Parâmetro = c("Modelo", "p", "q", "ROI de referência"),
        Valor = c(
          if (input$model == "rarma") "2D-RARMA" else "GΓ-ARMA",
          p,
          q,
          if (is.null(regions$reference)) "Não definida" else "Definida"
        )
      )

      datatable(
        params,
        rownames = FALSE,
        options = list(dom = "t", paging = FALSE)
      )

    })


    output$rays_table <- renderDT({

      validate(need(!is.null(model_state$rays),
                    "Disponível após ajustar o GΓ-ARMA."))

      datatable(
        model_state$rays,
        rownames = FALSE,
        options = list(dom = "t", paging = FALSE)
      )

    })

  })
}
