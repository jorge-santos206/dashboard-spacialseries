# ============================================================
# Ponte entre o dashboard e os modelos
#
# Depende de (carregados no global.R, nesta ordem):
#   models/rarmaModel.R
#   models/ggamma_arma_SAR.R
#   models/ggamma_arma_anomalias.R
#
# NÃO carregar no app: garma.r (script solto, lê a cena inteira) nem
# detecta_anomalias_ggamma.R (executa a análise inteira ao ser carregado).
#
# Convenção das ROIs: lista com xmin, xmax, ymin, ymax em pixels
# (base 1, origem no canto superior esquerdo), coordenadas do ARQUIVO.
# ============================================================


# ------------------------------------------------------------
# 1. Leitura de uma ROI direto do GeoTIFF (amplitude, sem a cena toda)
# ------------------------------------------------------------
read_roi <- function(path, b) {
  ds <- new(gdalraster::GDALRaster, path)
  on.exit(ds$close(), add = TRUE)

  w <- as.integer(b$xmax - b$xmin + 1)
  h <- as.integer(b$ymax - b$ymin + 1)

  v <- ds$read(band = 1,
               xoff = as.integer(b$xmin - 1), yoff = as.integer(b$ymin - 1),
               xsize = w, ysize = h, out_xsize = w, out_ysize = h)

  m <- matrix(as.numeric(v), nrow = h, ncol = w, byrow = TRUE)

  # Os modelos exigem amplitude estritamente positiva
  n_ruim <- sum(!is.finite(m) | m <= 0)
  if (n_ruim > 0) {
    stop(sprintf(
      "A região contém %s pixels sem dado (zero ou NA). Escolha uma área dentro da parte válida da cena.",
      format(n_ruim, big.mark = ".", decimal.mark = ",")))
  }
  m
}


# ------------------------------------------------------------
# 2. Utilidades
# ------------------------------------------------------------
.amostrar <- function(x, n = 50000) {
  if (length(x) > n) { set.seed(1); x <- sample(x, n) }
  x
}

.arredondar <- function(df, dig = 5) {
  df[] <- lapply(df, function(x) if (is.numeric(x)) signif(x, dig) else x)
  df
}

.ljung_box_linha <- function(R, lag = 20) {
  # Ljung-Box numa linha central da matriz de resíduos (resíduos 2-D)
  r <- R[ceiling(nrow(R) / 2), ]
  r <- r[is.finite(r)]
  if (length(r) <= lag + 1) return(NULL)
  Box.test(r, lag = lag, type = "Ljung-Box")
}


# ------------------------------------------------------------
# 3. 2D-RARMA na ROI de referência
# ------------------------------------------------------------
fit_rarma_roi <- function(roi, p, q) {

  avisos <- character()
  fit <- withCallingHandlers(
    rarma_fit(roi, p = p, q = q),
    warning = function(w) {
      avisos <<- c(avisos, conditionMessage(w))
      invokeRestart("muffleWarning")
    })

  R <- rarma_residuals(roi, fit)
  r <- R[is.finite(R)]

  tab <- data.frame(
    Teste       = c("Média dos resíduos", "Desvio padrão dos resíduos"),
    Estatistica = c(mean(r), sd(r)),
    p_valor     = c(NA_real_, NA_real_),
    stringsAsFactors = FALSE
  )

  wald <- tryCatch(rarma_wald(fit), error = function(e) NULL)
  if (!is.null(wald)) {
    tab <- rbind(tab, data.frame(
      Teste = sprintf("Wald global (gl = %d)", wald$gl),
      Estatistica = wald$estatistica, p_valor = wald$p_valor,
      stringsAsFactors = FALSE))
  }

  lb <- .ljung_box_linha(R)
  if (!is.null(lb)) {
    tab <- rbind(tab, data.frame(
      Teste = "Ljung-Box (linha central, lag 20)",
      Estatistica = unname(lb$statistic), p_valor = lb$p.value,
      stringsAsFactors = FALSE))
  }

  params <- cbind(Parametro = rownames(rarma_tabela(fit)), rarma_tabela(fit))
  rownames(params) <- NULL

  list(
    model = fit, type = "rarma", p = p, q = q, link = "log",
    dim = dim(roi),
    params = .arredondar(params),
    diagnostics = list(residuals = .amostrar(r), table = .arredondar(tab)),
    info = sprintf("2D-RARMA(%d,%d) em ROI %d × %d | logLik = %.1f | AIC = %.1f | SIC = %.1f%s",
                   p, q, nrow(roi), ncol(roi), fit$logLik, fit$AIC, fit$SIC,
                   if (fit$convergence != 0) " | ATENÇÃO: sem convergência" else ""),
    warnings = unique(avisos)
  )
}


# ------------------------------------------------------------
# 4. GΓ-ARMA: ajuste em vários raios (linhas) da ROI de referência
#    e escolha do raio com L mediano (como nos seus scripts)
# ------------------------------------------------------------
fit_ggamma_roi <- function(roi, p, q, link = "sqrt",
                           n_rays = 7, max_len = 1500) {

  nr <- nrow(roi); nc <- ncol(roi)

  rows <- unique(pmax(1, round(seq(0.1 * nr, 0.9 * nr,
                                   length.out = min(n_rays, nr)))))
  cols <- seq_len(min(nc, max_len))

  aj <- gg_fit_rays(roi, rows = rows, cols = cols,
                    p = p, q = q, link = link, nu_sign = 1)

  if (length(aj$models) == 0 || is.null(aj$table)) {
    stop("Nenhum raio pôde ser ajustado. Tente outra região de referência ou uma ordem menor.")
  }

  tab  <- aj$table
  esc  <- order(tab$L)[ceiling(nrow(tab) / 2)]
  mod  <- aj$models[[esc]]

  dg <- tryCatch(ggamma_diagnostics(mod, lag.max = 20), error = function(e) NULL)

  tab_diag <- data.frame(
    Teste = "Dispersão (φ)", Estatistica = ggamma_dispersion(mod$L, mod$nu),
    p_valor = NA_real_, stringsAsFactors = FALSE)
  if (!is.null(dg)) {
    tab_diag <- rbind(
      data.frame(Teste = sprintf("Ljung-Box (raio da linha %d, lag 20)", tab$linha[esc]),
                 Estatistica = unname(dg$ljung_box$statistic),
                 p_valor = dg$ljung_box$p.value, stringsAsFactors = FALSE),
      tab_diag)
  }

  params <- data.frame(
    Parametro = c("L", "nu", "alpha",
                  if (p > 0) paste0("phi", seq_len(p)),
                  if (q > 0) paste0("theta", seq_len(q))),
    Estimativa = c(mod$L, mod$nu, mod$alpha, mod$phi, mod$theta),
    stringsAsFactors = FALSE)

  conv_ruim <- sum(tab$conv != 0)

  list(
    model = mod, type = "ggamma", p = p, q = q, link = link,
    dim = dim(roi),
    params = .arredondar(params),
    rays = .arredondar(tab),             # estabilidade dos parâmetros entre raios
    diagnostics = list(residuals = if (!is.null(dg)) dg$residuals else NULL,
                       table = .arredondar(tab_diag)),
    info = sprintf("GΓ-ARMA(%d,%d), ligação %s | %d raios ajustados, modelo da linha %d | logLik = %.1f",
                   p, q, link, nrow(tab), tab$linha[esc], mod$logLik),
    warnings = c(
      if (conv_ruim > 0) sprintf("%d de %d raios sem convergência do otimizador.", conv_ruim, nrow(tab)),
      if (q > 0) "q > 0: o detector vetorizado (gg_anomaly) só suporta q = 0."
    )
  )
}


# ============================================================
# 5. DETECÇÃO
# ============================================================

# ------------------------------------------------------------
# 5.1 GΓ-ARMA: calibra os limiares na referência e aplica no teste
#     (requer a versão de gg_anomaly() com o argumento `limits`)
# ------------------------------------------------------------
detect_ggamma_roi <- function(model, roi_ref, Y,
                              alpha = 0.01, k_smooth = 5, min_frac = 0.5) {

  if (model$q > 0) {
    stop("A detecção vetorizada do GΓ-ARMA só suporta q = 0. Reajuste o modelo com q = 0.")
  }
  if (model$p > 3) {
    stop("A detecção do GΓ-ARMA (janela 7×7) suporta p ≤ 3. Reajuste o modelo com p ≤ 3.")
  }

  # 1) limiares: quantis do escore na própria região de referência
  cal <- gg_anomaly(roi_ref, model,
                    ref = matrix(TRUE, nrow(roi_ref), ncol(roi_ref)),
                    window = 7, alpha = alpha, score = "quantile",
                    k_smooth = k_smooth, min_frac = min_frac)
  lim <- cal$limits
  fa_ref <- 100 * mean(cal$region[is.finite(cal$score)])
  rm(cal)

  # 2) mesmos limiares na área de teste
  res <- gg_anomaly(Y, model, limits = lim, window = 7, alpha = alpha,
                    score = "quantile", k_smooth = k_smooth, min_frac = min_frac)

  validos <- sum(is.finite(res$score))
  mask    <- res$region
  bright  <- mask & !is.na(res$score) & res$score > 0
  dark    <- mask & !is.na(res$score) & res$score <= 0

  list(
    mask = mask, bright = bright, dark = dark, has_sign = TRUE,
    n_anom = sum(mask),
    pct = 100 * sum(mask) / max(validos, 1),
    limits = lim,
    info = sprintf("GΓ-ARMA | limiares do escore: [%.2f; %.2f] | falsos alarmes na referência (região): %.2f%% | brilhantes: %s, escuros: %s",
                   lim[1], lim[2], fa_ref,
                   format(sum(bright), big.mark = ".", decimal.mark = ","), format(sum(dark), big.mark = ".", decimal.mark = ","))
  )
}


# ------------------------------------------------------------
# 5.2 2D-RARMA: rarma_detect() reajusta o modelo nas 4 rotações da
#     referência (o ajuste da aba Modelagem não é reaproveitado)
# ------------------------------------------------------------
detect_rarma_roi <- function(roi_ref, Y, p, q, threshold = 3) {

  det <- rarma_detect(Y = Y, roi = roi_ref, p = p, q = q,
                      threshold = threshold, rotacoes = 0:3,
                      calibrar_mad = FALSE)

  list(
    mask = det$mask, bright = det$mask, dark = NULL, has_sign = FALSE,
    n_anom = det$n_detectados,
    pct = 100 * det$proporcao_detectada,
    limits = c(-threshold, threshold),
    info = sprintf("2D-RARMA(%d,%d) | |resíduo quantílico| ≥ %.2f, união das 4 direções",
                   p, q, threshold)
  )
}


# ------------------------------------------------------------
# 5.3 Pré-visualização leve do resultado (para o renderPlot)
# ------------------------------------------------------------
.bloques <- function(M, f) {
  if (f == 1) return(M)
  nr <- (nrow(M) %/% f) * f
  nc <- (ncol(M) %/% f) * f
  M  <- M[seq_len(nr), seq_len(nc), drop = FALSE]
  A  <- rowsum(M, rep(seq_len(nr / f), each = f)) / f
  t(rowsum(t(A), rep(seq_len(nc / f), each = f))) / f
}

# Reduz a imagem (em escala log) e as máscaras para no máximo ~max_dim pixels.
# Um bloco é marcado quando pelo menos `min_cover` dos seus pixels foram sinalizados.
make_preview <- function(Y, bright, dark = NULL, max_dim = 1000, min_cover = 0.25) {

  f   <- max(1L, ceiling(max(dim(Y)) / max_dim))
  img <- .bloques(log(Y), f)

  lim <- quantile(img, c(0.02, 0.98), na.rm = TRUE)
  rng <- max(lim[2] - lim[1], 1e-9)
  img <- (pmin(pmax(img, lim[1]), lim[2]) - lim[1]) / rng
  img[!is.finite(img)] <- 0

  list(
    img    = img,
    bright = .bloques(bright * 1, f) >= min_cover,
    dark   = if (is.null(dark)) NULL else .bloques(dark * 1, f) >= min_cover,
    f      = f
  )
}

# Desenha o mapa com eixos em pixels do arquivo (origem no canto superior esquerdo)
draw_detection <- function(det) {

  pv <- det$preview
  nr <- nrow(pv$img); nc <- ncol(pv$img); f <- pv$f
  x0 <- det$box$xmin - 1
  y0 <- det$box$ymin - 1

  col <- matrix(gray(pv$img), nr, nc)
  col[pv$bright] <- "#EF4444"
  if (!is.null(pv$dark)) col[pv$dark] <- "#2563EB"

  op <- par(mar = c(4, 4, 3, 1)); on.exit(par(op))
  plot(NA, xlim = c(x0, x0 + nc * f), ylim = c(y0 + nr * f, y0), asp = 1,
       xaxs = "i", yaxs = "i", xlab = "Coluna", ylab = "Linha",
       main = "Área de teste • regiões discrepantes")
  rasterImage(as.raster(col), x0, y0 + nr * f, x0 + nc * f, y0,
              interpolate = FALSE)

  if (isTRUE(det$has_sign)) {
    legend("topright", c("Mais brilhante que o esperado", "Mais escuro que o esperado"),
           fill = c("#EF4444", "#2563EB"), bg = "white", cex = .85)
  } else {
    legend("topright", "Discrepante", fill = "#EF4444", bg = "white", cex = .85)
  }
}
