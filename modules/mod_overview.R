mod_overview_ui <- function(id) {
  ns <- NS(id)

  tabItem(
    tabName = "overview",

    div(
      class = "page-intro",
      h2("Visão geral"),
      p("Ambiente para análise de padrões espaciais e identificação de regiões estatisticamente diferentes em imagens SAR.")
    ),

    # IMAGEM COMPLETA
    fluidRow(
      box(
        width = 12,
        title = "Imagem Sentinel-1 — Região de estudo",
        status = "primary",
        solidHeader = TRUE,

        img(
  src = "sentinel1_overview.png",
  style = "width: 100%; height: 520px; object-fit: contain;"
)
      )
    ),

    # INFORMAÇÕES DA IMAGEM
    fluidRow(

      box(
        width = 4,
        title = "Dimensões da imagem",
        status = "info",
        solidHeader = TRUE,

        uiOutput(ns("image_dimensions"))
      ),

      box(
        width = 8,
        title = "Descrição da imagem",
        status = "info",
        solidHeader = TRUE,

        uiOutput(ns("image_description"))
      )

    )
  )
}


mod_overview_server <- function(id, image_state, regions, model_state) {

  moduleServer(id, function(input, output, session) {

    # ==========================================================
    # IMAGEM COMPLETA
    # ==========================================================

    output$overview_image <- renderPlot({

      req(image_state$loaded)

      mat <- image_state$preview

      nr <- nrow(mat)
      nc <- ncol(mat)

      image(
        x = seq_len(nc),
        y = seq_len(nr),
        z = t(mat[nr:1, , drop = FALSE]),
        col = gray.colors(256, start = 0, end = 1),
        axes = FALSE,
        xlab = "Colunas",
        ylab = "Linhas",
        main = "Sentinel-1 — Polarização VV",
        asp = 1
      )

      axis(1)
      axis(2)

    }, res = 100)


    # ==========================================================
    # DIMENSÕES DA IMAGEM
    # ==========================================================
output$image_dimensions <- renderUI({

  ncol_img <- 16828
  nrow_img <- 25097

  tagList(

    p(
      strong("Número de colunas: "),
      format(ncol_img, big.mark = ".")
    ),

    p(
      strong("Número de linhas: "),
      format(nrow_img, big.mark = ".")
    ),

    p(
      strong("Total de pixels: "),
      format(ncol_img * nrow_img, big.mark = ".")
    ),

    p(
      strong("Formato: "),
      "tiff"
    ),

    p(
      strong("Dimensões: "),
      "16.828 × 25.097 pixels"
    )

  )

})
    # ==========================================================
    # DESCRIÇÃO DA IMAGEM
    # ==========================================================

    output$image_description <- renderUI({

      tagList(

        p(
          "A imagem utilizada neste estudo foi obtida pelo ",
          "satélite Sentinel-1, utilizando dados de ",
          "retroespalhamento na polarização VV."
        ),

        p(
          "O produto SAR permite analisar as características ",
          "de retroespalhamento da superfície terrestre, ",
          "possibilitando identificar diferenças nos padrões ",
          "espaciais presentes na região estudada."
        ),

        p(
          "A imagem será utilizada como entrada para os modelos ",
          "estatísticos 2D-RARMA e GΓ-ARMA, com o objetivo de ",
          "caracterizar uma região de referência e identificar ",
          "possíveis discrepâncias em uma área de teste."
        )

      )

    })

  })
}
