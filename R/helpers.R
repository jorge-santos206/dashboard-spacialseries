# Utilitários da interface. A integração com os modelos deve ser feita
# nos pontos marcados em modules/mod_modeling.R e mod_detection.R.

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0 || is.na(x[1])) y else x

read_preview <- function(path, max_dim = 1200) {
  r <- terra::rast(path)
  if (terra::nlyr(r) > 1) r <- r[[1]]
  dims <- dim(r)[1:2]
  fact <- max(1, ceiling(max(dims) / max_dim))
  preview <- if (fact > 1) terra::aggregate(r, fact = fact, fun = mean, na.rm = TRUE) else r
  list(preview = preview, nrow = dims[1], ncol = dims[2],
       crs = terra::crs(r, proj = TRUE))
}

valid_rectangle <- function(xmin, xmax, ymin, ymax, ncol, nrow) {
  vals <- suppressWarnings(as.numeric(c(xmin, xmax, ymin, ymax)))
  if (any(!is.finite(vals))) return("Informe quatro coordenadas numéricas.")
  if (vals[1] >= vals[2] || vals[3] >= vals[4]) return("xmin deve ser menor que xmax e ymin menor que ymax.")
  if (vals[1] < 1 || vals[2] > ncol || vals[3] < 1 || vals[4] > nrow)
    return("As coordenadas devem estar dentro das dimensões da imagem.")
  NULL
}

draw_image_with_regions <- function(preview, nrow, ncol, reference = NULL, test = NULL) {
  if (is.null(preview)) {
    plot.new()
    text(.5, .5, "Carregue uma imagem SAR para começar", cex = 1.2, col = "#64748b")
    return(invisible(NULL))
  }

  # O preview é uma versão reduzida. Coordenadas informadas pelo usuário
  # referem-se aos pixels da imagem original e são convertidas para o preview.
  mat <- as.matrix(preview, wide = TRUE)
  nrp <- nrow(mat); ncp <- ncol(mat)
  image(seq_len(ncp), seq_len(nrp), t(mat[nrp:1, , drop = FALSE]),
        col = gray.colors(256, start = 0, end = 1),
        xlab = "Coluna (preview)", ylab = "Linha (preview)",
        main = "Imagem SAR • regiões selecionadas", useRaster = TRUE)
  add_box <- function(box, border, lwd = 2.5) {
    if (is.null(box)) return()
    sx <- ncp / ncol; sy <- nrp / nrow
    # O eixo vertical do gráfico cresce de baixo para cima.
    xleft <- box$xmin * sx; xright <- box$xmax * sx
    ybottom <- (nrow - box$ymax) * sy
    ytop <- (nrow - box$ymin) * sy
    rect(xleft, ybottom, xright, ytop, border = border, lwd = lwd)
  }
  add_box(reference, "#16a34a")
  add_box(test, "#ef4444")
  legend("topright", legend = c("Referência", "Área de teste"),
         col = c("#16a34a", "#ef4444"), lwd = 2.5, bty = "n", cex = .85)
}

placeholder_plot <- function(title, subtitle = "Aguardando integração do modelo") {
  ggplot() + annotate("text", x = 0, y = 0, label = subtitle, colour = "#64748b", size = 5) +
    labs(title = title) + theme_void() +
    theme(plot.title = element_text(face = "bold", colour = "#1e293b", size = 13),
          plot.background = element_rect(fill = "white", colour = NA))
}


# ============================================================
# BIBLIOTECAS
# ============================================================

library(gdalraster)


# ============================================================
# 1. REDUÇÃO DA CENA SAR
# ============================================================

reduzir_cena <- function(arquivo, f = 16, linhas_saida_por_bloco = 32) {

  if (!file.exists(arquivo)) {
    stop("Arquivo GeoTIFF não encontrado: ", arquivo)
  }

  if (f < 1 || linhas_saida_por_bloco < 1) {
    stop("Os parâmetros de redução devem ser positivos.")
  }

  ds <- new(GDALRaster, arquivo)
  on.exit(ds$close())

  nc <- ds$getRasterXSize()
  nr <- ds$getRasterYSize()

  m <- nc %/% f
  n <- nr %/% f

  if (m < 1 || n < 1) {
    stop("Fator de redução incompatível com as dimensões da imagem.")
  }

  out <- matrix(NA_real_, nrow = n, ncol = m)

  for (i in seq(0, n - 1, by = linhas_saida_por_bloco)) {

    ni <- min(linhas_saida_por_bloco, n - i)

    z <- ds$read(
      band = 1,
      xoff = 0,
      yoff = i * f,
      xsize = m * f,
      ysize = ni * f,
      out_xsize = m * f,
      out_ysize = ni * f
    )

    x <- matrix(
      as.numeric(z)^2,
      nrow = ni * f,
      ncol = m * f,
      byrow = TRUE
    )

    rm(z)

    # Média das linhas de cada bloco
    x <- rowsum(
      x,
      group = rep(seq_len(ni), each = f)
    ) / f

    # Média das colunas de cada bloco
    x <- t(
      rowsum(
        t(x),
        group = rep(seq_len(m), each = f)
      )
    ) / f

    out[(i + 1):(i + ni), ] <- x

    rm(x)

    cat(sprintf(
      "Redução da imagem: %d%%\n",
      round(100 * (i + ni) / n)
    ))
  }

  list(
    int = out,
    f = f,
    nrow_orig = nr,
    ncol_orig = nc
  )
}

plotar_cena <- function(
    red,
    pct = c(0.02, 0.98),
    roi = NULL,
    titulo = "Sentinel-1 GRDH VV (dB)",
    cor_roi = "red") {

  x <- red$int

  h <- red$nrow_orig
  w <- red$ncol_orig

  db <- 10 * log10(x + 1e-12)

  validos <- is.finite(db) & x > 0

  if (!any(validos)) {
    stop("Não existem pixels válidos para representar a imagem.")
  }

  lim <- quantile(
    db[validos],
    probs = pct,
    na.rm = TRUE
  )

  if (!all(is.finite(lim)) || lim[2] <= lim[1]) {
    stop("Não foi possível determinar os limites de visualização.")
  }

  img <- (pmin(pmax(db, lim[1]), lim[2]) - lim[1]) /
    (lim[2] - lim[1])

  img[!is.finite(img)] <- 0

  op <- par(mar = c(4, 4, 3, 1))
  on.exit(par(op))

  plot(
    NA,
    xlim = c(0, w),
    ylim = c(h, 0),
    asp = 1,
    xlab = "Coluna",
    ylab = "Linha",
    main = titulo,
    xaxs = "i",
    yaxs = "i"
  )

  rasterImage(
    as.raster(img),
    0, h, w, 0,
    interpolate = FALSE
  )

  if (!is.null(roi)) {

    rect(
      xleft = roi[3],
      ybottom = roi[2],
      xright = roi[4],
      ytop = roi[1],
      border = cor_roi,
      lwd = 3
    )
  }

  invisible(img)
}
