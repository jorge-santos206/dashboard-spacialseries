# ============================================================
# Deteccao de anomalias em imagens SAR com GGamma-ARMA
# Estrategia: residuos da previsao de 1 passo do pixel central
#
# Requer: ggamma_arma_SAR.R (ajuste, dispersao, link) no mesmo diretorio.
# Nao depende de pacotes alem do R base.
#
# IDEIA
# 1) Ajusta-se o GGamma-AR(p) a "raios" (linhas) de uma regiao de
#    REFERENCIA, isto e, uma area que voce considera normal.
# 2) Para cada pixel, preve-se seu valor a partir dos vizinhos
#    anteriores na sequencia espacial (por linhas e por colunas),
#    como na filtragem do artigo.
# 3) Calcula-se o residuo: Pearson padronizado e/ou residuo quantilico
#    (PIT da FDA condicional GGamma, Eq. 6, transformado por qnorm).
# 4) Limiares sao calibrados na regiao de referencia (quantis
#    empiricos), controlando a taxa de falsos alarmes.
# 5) Consolidacao espacial: um pixel so vira anomalia "de regiao" se
#    uma fracao minima da vizinhanca tambem foi sinalizada
#    (reduz falsos alarmes por speckle).
#
# NOTA IMPORTANTE: o modelo e 1D. A "2D" vem de percorrer janelas
# por linhas/colunas (nao ha vizinhanca bidimensional na recursao).
# Para AR(p) com q = 0 e p <= (janela-1)/2, a previsao do pixel
# central depende apenas dos p vizinhos imediatos na linha (ou coluna);
# por isso o calculo e feito de forma vetorizada na imagem inteira,
# equivalente a percorrer cada janela.
# ============================================================

if (!exists("ggamma_fit")) source("ggamma_arma_SAR.R")


# ------------------------------------------------------------
# 1. Auxiliares vetorizados (toleram NA)
# ------------------------------------------------------------

gg_link_na <- function(x, link) {
  switch(link,
         log = log(x),
         sqrt = sqrt(x),
         boxcox = 2 * (sqrt(x) - 1))
}

gg_inv_na <- function(eta, link) {
  switch(link,
         log = exp(pmin(eta, 700)),
         sqrt = ifelse(eta > 0, eta^2, NA_real_),
         boxcox = ifelse(eta > -2, (1 + eta / 2)^2, NA_real_))
}

# S[i, j] = Y[i - di, j - dj]  (NA fora da imagem)
gg_shift <- function(Y, di = 0, dj = 0) {
  nr <- nrow(Y); nc <- ncol(Y)
  S <- matrix(NA_real_, nr, nc)
  ri <- seq_len(nr) - di
  cj <- seq_len(nc) - dj
  okr <- ri >= 1 & ri <= nr
  okc <- cj >= 1 & cj <= nc
  S[which(okr), which(okc)] <- Y[ri[okr], cj[okc], drop = FALSE]
  S
}

# soma em janela k x k via somas acumuladas (k impar)
gg_box_sum <- function(A, k) {
  h <- (k - 1) / 2
  soma_linhas <- function(M) {
    nr <- nrow(M)
    P <- rbind(matrix(0, h, ncol(M)), M, matrix(0, h, ncol(M)))
    C <- rbind(0, apply(P, 2, cumsum))
    C[seq_len(nr) + 2 * h + 1, , drop = FALSE] - C[seq_len(nr), , drop = FALSE]
  }
  t(soma_linhas(t(soma_linhas(A))))
}

gg_box_mean <- function(M, k) {
  ok <- is.finite(M)
  M0 <- M; M0[!ok] <- 0
  gg_box_sum(M0, k) / pmax(gg_box_sum(ok * 1, k), 1)
}


# ------------------------------------------------------------
# 2. Ajuste em raios da regiao de referencia
# ------------------------------------------------------------

# Ajusta o GGamma-AR(p) a varias linhas da regiao de referencia e
# devolve os modelos + tabela de parametros (para checar estabilidade).
gg_fit_rays <- function(Y, rows, cols, p = 1, q = 0,
                        link = "sqrt", nu_sign = 1) {
  modelos <- lapply(rows, function(i) {
    z <- as.numeric(Y[i, cols])
    z <- z[is.finite(z) & z > 0]
    tryCatch(
      ggamma_fit(z, p = p, q = q, link = link, nu_sign = nu_sign,
                 hessian = FALSE),
      error = function(e) NULL
    )
  })
  names(modelos) <- rows
  ok <- !vapply(modelos, is.null, logical(1))

  tab <- do.call(rbind, lapply(names(modelos)[ok], function(r) {
    m <- modelos[[r]]
    data.frame(linha = as.integer(r), L = m$L, nu = m$nu,
               alpha = m$alpha,
               phi1 = if (p > 0) m$phi[1] else NA_real_,
               logLik = m$logLik, conv = m$convergence)
  }))

  list(models = modelos[ok], table = tab)
}


# ------------------------------------------------------------
# 3. Escores (residuos) a partir da media condicional
# ------------------------------------------------------------

gg_scores <- function(Y, mu, model) {
  L <- model$L; nu <- model$nu
  disp <- ggamma_dispersion(L, nu)
  if (!is.finite(disp)) stop("Dispersao indefinida: verifique L e nu.")

  # Pearson padronizado: (z - mu) / (mu * sqrt(phi))
  pearson <- (Y - mu) / (mu * sqrt(disp))

  # Residuo quantilico: W = (c z / mu)^nu ~ Gamma(L, 1) sob o modelo
  cc <- exp(lgamma(L + 1 / nu) - lgamma(L))
  W <- (cc * Y / mu)^nu
  u <- if (nu > 0) pgamma(W, shape = L) else
    pgamma(W, shape = L, lower.tail = FALSE)
  u <- pmin(pmax(u, 1e-12), 1 - 1e-12)
  qres <- qnorm(u)

  dim(pearson) <- dim(Y)
  dim(qres) <- dim(Y)
  list(pearson = pearson, quantile = qres)
}


# ------------------------------------------------------------
# 4. Deteccao
# ------------------------------------------------------------

# Y        : matriz da imagem (intensidade OU amplitude, positiva)
# model    : objeto de ggamma_fit (AR(p), q = 0)
# ref      : matriz logica (TRUE = pixel de referencia/normal) para
#            calibrar limiares; se NULL usa limites teoricos N(0,1)
#            (aproximados, apenas para escore quantilico)
# alpha    : taxa de falsos alarmes por pixel na referencia
# score    : "quantile" (recomendado: robusto a assimetria do speckle)
#            ou "pearson"
# k_smooth, min_frac : consolidacao espacial
# limits   : c(inferior, superior) pre-calibrados; se informado, ignora ref/alpha
gg_anomaly <- function(Y, model, ref = NULL, window = 7, alpha = 0.01,
                       score = c("quantile", "pearson"),
                       directions = c("row", "col"),
                       k_smooth = 5, min_frac = 0.5, limits = NULL) {
  score <- match.arg(score)

  if (!is.matrix(Y) || !is.numeric(Y)) stop("Y deve ser matriz numerica.")
  if (model$q > 0) {
    stop("Versao vetorizada suporta apenas q = 0 (AR(p)), como o AR(1) ",
         "escolhido por AIC no artigo.")
  }
  h <- (window - 1) / 2
  if (window < 3 || window %% 2 == 0) stop("window deve ser impar >= 3.")
  if (model$p > h) stop("p deve ser <= (window - 1)/2.")

  Y[!is.finite(Y) | Y <= 0] <- NA_real_   # no-data / bordas zeradas

  S <- list(); MU <- list()
  for (d in directions) {
    eta <- matrix(model$alpha, nrow(Y), ncol(Y))
    for (k in seq_len(model$p)) {
      lag <- if (d == "row") gg_shift(Y, 0, k) else gg_shift(Y, k, 0)
      eta <- eta + model$phi[k] * gg_link_na(lag, model$link)
    }
    mu <- gg_inv_na(eta, model$link)
    MU[[d]] <- mu
    S[[d]] <- gg_scores(Y, mu, model)[[score]]
  }

  comb <- Reduce(`+`, S) / length(S)   # media entre direcoes

  # bordas: sem janela completa
  borda <- matrix(TRUE, nrow(Y), ncol(Y))
  borda[seq.int(h + 1, nrow(Y) - h), seq.int(h + 1, ncol(Y) - h)] <- FALSE
  comb[borda] <- NA_real_

  # limiares
  # limits: c(inferior, superior) ja calibrados (p. ex. na referencia);
  # tem prioridade sobre ref.
  if (!is.null(limits)) {
    if (length(limits) != 2 || any(!is.finite(limits))) {
      stop("limits deve ser c(inferior, superior), valores finitos.")
    }
    lim <- sort(as.numeric(limits))
  } else if (!is.null(ref)) {
    if (!identical(dim(ref), dim(Y))) stop("ref deve ter a dim. de Y.")
    v <- comb[ref & is.finite(comb)]
    if (length(v) < 1000) warning("Poucos pixels de referencia validos.")
    lim <- unname(quantile(v, c(alpha / 2, 1 - alpha / 2)))
  } else {
    if (score == "pearson") stop("Pearson exige ref para calibrar limiares.")
    warning("Sem ref: usando limites N(0,1) (aproximados; speckle ",
            "correlacionado e media de direcoes alteram a variancia).")
    lim <- qnorm(c(alpha / 2, 1 - alpha / 2))
  }

  pos <- !is.na(comb) & comb > lim[2]   # mais brilhante que o esperado
  neg <- !is.na(comb) & comb < lim[1]   # mais escuro que o esperado
  pixel <- pos | neg

  frac <- gg_box_mean(ifelse(is.na(comb), NA_real_, pixel * 1), k_smooth)
  regiao <- !is.na(comb) & frac >= min_frac

  list(score = comb, mu = MU, limits = lim, pixel = pixel,
       positive = pos, negative = neg, region = regiao,
       frac_flagged = frac, settings = list(
         window = window, alpha = alpha, score = score,
         directions = directions, k_smooth = k_smooth,
         min_frac = min_frac))
}


# ------------------------------------------------------------
# 5. Avaliacao com mascara conhecida (opcional)
# ------------------------------------------------------------

gg_auc <- function(score, truth) {
  ok <- is.finite(score) & !is.na(truth)
  s <- score[ok]; y <- as.logical(truth[ok])
  n1 <- sum(y); n0 <- sum(!y)
  r <- rank(s)
  (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

gg_evaluate <- function(res, truth, use = c("region", "pixel")) {
  use <- match.arg(use)
  pred <- res[[use]]
  ok <- is.finite(res$score) & !is.na(truth)
  tp <- sum(pred[ok] & truth[ok]);  fp <- sum(pred[ok] & !truth[ok])
  fn <- sum(!pred[ok] & truth[ok]); tn <- sum(!pred[ok] & !truth[ok])
  prec <- tp / (tp + fp); rec <- tp / (tp + fn)
  list(
    confusion = matrix(c(tn, fn, fp, tp), 2,
                       dimnames = list(pred = c("normal", "anomalia"),
                                       real = c("normal", "anomalia"))),
    precision = prec, recall = rec,
    F1 = 2 * prec * rec / (prec + rec),
    accuracy = (tp + tn) / sum(ok),
    AUC_abs_score = gg_auc(abs(res$score), truth)
  )
}


# ------------------------------------------------------------
# 6. Visualizacao
# ------------------------------------------------------------

gg_img <- function(M, main = "", ...) {
  image(t(M[nrow(M):1, , drop = FALSE]), axes = FALSE, main = main, ...)
}

gg_plot_anomaly <- function(Y, res) {
  oldpar <- par(no.readonly = TRUE); on.exit(par(oldpar))
  par(mfrow = c(2, 2), mar = c(1, 1, 2, 1))
  gg_img(log(Y), "Imagem (log)", col = gray.colors(256))
  s <- res$score
  lim <- max(abs(quantile(s, c(0.001, 0.999), na.rm = TRUE)))
  gg_img(pmax(pmin(s, lim), -lim), "Escore (residuo medio)",
         col = hcl.colors(256, "Blue-Red 3"), zlim = c(-lim, lim))
  gg_img(res$pixel * 1, "Anomalias por pixel", col = c("white", "red"))
  gg_img(res$region * 1, "Anomalias consolidadas", col = c("white", "red"))
}


# ============================================================
# EXEMPLO DE USO (Sentinel-1 GRDH VV, ROI do estagio)
# ============================================================
#
# source("ggamma_arma_anomalias.R")
#
# # imagem: matriz da ROI (ex.: linhas 3000-4999, colunas 14000-15999)
# # Se usar DN (amplitude) sem calibrar, tudo bem: o modelo aceita
# # amplitude ou intensidade; so nao misture. Zeros = no-data viram NA.
#
# # 1) Regiao de referencia (ex.: floresta intacta que voce conhece)
# ref <- matrix(FALSE, nrow(imagem), ncol(imagem))
# ref[100:400, 100:900] <- TRUE
#
# # 2) Ajuste em varios raios da referencia e checagem de estabilidade
# ajustes <- gg_fit_rays(imagem, rows = seq(120, 380, by = 40),
#                        cols = 100:900, p = 1, q = 0,
#                        link = "sqrt", nu_sign = 1)
# ajustes$table                 # L, nu, alpha, phi devem ser estaveis
# modelo <- ajustes$models[[3]] # ou o raio mais representativo
# ggamma_diagnostics(modelo)$ljung_box
#
# # 3) Deteccao
# res <- gg_anomaly(imagem, modelo, ref = ref, window = 7,
#                   alpha = 0.01, score = "quantile",
#                   directions = c("row", "col"),
#                   k_smooth = 5, min_frac = 0.5)
# gg_plot_anomaly(imagem, res)
#
# # 4) Com mascara conhecida (TRUE = anomalia/mudanca real)
# # gg_evaluate(res, verdade, use = "region")
#
# # Dica: compare score = "pearson" vs "quantile" e varie alpha,
# # k_smooth e min_frac para ver o compromisso falso alarme x deteccao.
