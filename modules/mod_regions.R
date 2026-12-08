mod_regions_ui <- function(id) {
  ns <- NS(id)

  tabItem(
    tabName = "regions",

    div(
      class = "page-intro",
      h2("Seleção das regiões"),
      p("Defina as coordenadas da região de referência e da área de teste na imagem Sentinel-1.")
    ),

    fluidRow(

      # ROI DE REFERÊNCIA
      box(
        width = 6,
        title = "ROI de referência",
        status = "success",
        solidHeader = TRUE,

        p("Área homogênea utilizada para estimar o comportamento de referência."),

        fluidRow(
          column(6,
            numericInput(ns("ref_xmin"), "Coluna inicial (xmin)", 100, min = 1)
          ),
          column(6,
            numericInput(ns("ref_xmax"), "Coluna final (xmax)", 500, min = 1)
          )
        ),

        fluidRow(
          column(6,
            numericInput(ns("ref_ymin"), "Linha inicial (ymin)", 100, min = 1)
          ),
          column(6,
            numericInput(ns("ref_ymax"), "Linha final (ymax)", 500, min = 1)
          )
        ),

        actionButton(
          ns("set_ref"),
          "Aplicar referência",
          class = "btn-success",
          icon = icon("check")
        ),

        br(), br(),

        plotOutput(ns("reference_preview"), height = "420px"),

        verbatimTextOutput(ns("ref_status"))
      ),

      # ÁREA DE TESTE
      box(
        width = 6,
        title = "Área de teste",
        status = "danger",
        solidHeader = TRUE,

        p("Área onde o modelo será aplicado para identificar possíveis discrepâncias."),

        fluidRow(
          column(6,
            numericInput(ns("test_xmin"), "Coluna inicial (xmin)", 600, min = 1)
          ),
          column(6,
            numericInput(ns("test_xmax"), "Coluna final (xmax)", 1000, min = 1)
          )
        ),

        fluidRow(
          column(6,
            numericInput(ns("test_ymin"), "Linha inicial (ymin)", 600, min = 1)
          ),
          column(6,
            numericInput(ns("test_ymax"), "Linha final (ymax)", 1000, min = 1)
          )
        ),

        actionButton(
          ns("set_test"),
          "Aplicar área de teste",
          class = "btn-danger",
          icon = icon("check")
        ),

        br(), br(),

        plotOutput(ns("test_preview"), height = "420px"),

        verbatimTextOutput(ns("test_status"))
      )
    ),

    div(
      class = "note-box",
      strong("Convenção de coordenadas: "),
      "xmin/xmax representam colunas; ymin/ymax representam linhas. A origem está no canto superior esquerdo da imagem original."
    )
  )
}
mod_regions_server <- function(id, image_state, regions) {

  moduleServer(id, function(input, output, session) {

    # ==========================================================
    # CARREGAMENTO E REDUÇÃO DA IMAGEM
    # ==========================================================

    fixed_image_path <- file.path("data", "sentinel1_vv.tiff")

    tryCatch({

      if (!file.exists(fixed_image_path)) {
        stop("Imagem não encontrada em data/sentinel1_vv.tiff")
      }

      # Reduz a cena original por blocos de 16 x 16
      red <- reduzir_cena(
        arquivo = fixed_image_path,
        f = 16
      )

      image_state$path <- normalizePath(fixed_image_path)

      # Guarda a imagem reduzida
      image_state$reduced <- red

      # Dimensões da imagem original
      image_state$nrow <- red$nrow_orig
      image_state$ncol <- red$ncol_orig

      image_state$loaded <- TRUE
      image_state$error <- NULL

    }, error = function(e) {

      image_state$error <- conditionMessage(e)
      image_state$loaded <- FALSE

    })


    # ==========================================================
    # VALIDAR COORDENADAS
    # ==========================================================

    make_box <- function(prefix) {

      vals <- vapply(
        c("xmin", "xmax", "ymin", "ymax"),
        function(k) input[[paste0(prefix, "_", k)]],
        numeric(1)
      )

      err <- valid_rectangle(
        vals[1], vals[2],
        vals[3], vals[4],
        image_state$ncol,
        image_state$nrow
      )

      if (!is.null(err)) {
        return(err)
      }

      list(
        xmin = vals[1],
        xmax = vals[2],
        ymin = vals[3],
        ymax = vals[4]
      )
    }


    # ==========================================================
    # APLICAR ROI DE REFERÊNCIA
    # ==========================================================

    observeEvent(input$set_ref, {

      req(image_state$loaded)

      result <- make_box("ref")

      if (is.character(result)) {

        showNotification(
          result,
          type = "error"
        )

      } else {

        regions$reference <- result

        showNotification(
          "Região de referência definida.",
          type = "message"
        )

      }

    })


    # ==========================================================
    # APLICAR ÁREA DE TESTE
    # ==========================================================

    observeEvent(input$set_test, {

      req(image_state$loaded)

      result <- make_box("test")

      if (is.character(result)) {

        showNotification(
          result,
          type = "error"
        )

      } else {

        regions$test <- result

        showNotification(
          "Área de teste definida.",
          type = "message"
        )

      }

    })

# ==========================================================
# PAINEL DA ROI DE REFERÊNCIA
# ==========================================================

output$reference_preview <- renderPlot({

  validate(
    need(
      image_state$loaded,
      paste("Erro ao carregar imagem:", image_state$error)
    )
  )

  validate(
    need(
      !is.null(image_state$reduced),
      "A imagem reduzida não foi carregada."
    )
  )

  roi <- NULL

  if (!is.null(regions$reference)) {

    r <- regions$reference

    roi <- c(
      r$ymin,
      r$ymax,
      r$xmin,
      r$xmax
    )
  }

  plotar_cena(
    red = image_state$reduced,
    roi = roi,
    titulo = "Imagem completa — ROI de referência",
    cor_roi = "green"
  )

}, res = 100)


# ==========================================================
# PAINEL DA ÁREA DE TESTE
# ==========================================================

output$test_preview <- renderPlot({

  validate(
    need(
      image_state$loaded,
      paste("Erro ao carregar imagem:", image_state$error)
    )
  )

  validate(
    need(
      !is.null(image_state$reduced),
      "A imagem reduzida não foi carregada."
    )
  )

  roi <- NULL

  if (!is.null(regions$test)) {

    r <- regions$test

    roi <- c(
      r$ymin,
      r$ymax,
      r$xmin,
      r$xmax
    )
  }

  plotar_cena(
    red = image_state$reduced,
    roi = roi,
    titulo = "Imagem completa — Área de teste",
    cor_roi = "red"
  )

}, res = 100)

    # ==========================================================
    # STATUS DAS REGIÕES
    # ==========================================================

    output$ref_status <- renderText({

      if (is.null(regions$reference)) {

        "Região de referência ainda não aplicada."

      } else {

        paste(
          "ROI definida:",
          paste(unlist(regions$reference), collapse = " | ")
        )

      }

    })


    output$test_status <- renderText({

      if (is.null(regions$test)) {

        "Área de teste ainda não aplicada."

      } else {

        paste(
          "Área de teste definida:",
          paste(unlist(regions$test), collapse = " | ")
        )

      }

    })

  })
}
