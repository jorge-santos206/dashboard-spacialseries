# ============================================================
# GGamma-ARMA para dados SAR
# Implementacao baseada em:
# da Silva, W. B. F., Almeida-Junior, P. M. & Nascimento, A. D. C. (2023).
# Generalized gamma ARMA process for synthetic aperture radar
# amplitude and intensity data. Environmetrics, 34, e2816.
#
# Escopo:
# - GGamma-ARMA condicional, sem covariaveis (intercepto);
# - estimacao por maxima verossimilhanca condicional;
# - links log, sqrt e Box-Cox(lambda = 1/2);
# - residuos de Pearson e diagnosticos;
# - filtragem espacial em janelas, seguindo as sequencias por linhas
#   e colunas descritas no artigo.
#
# Observacao:
# O artigo nao propoe um detector de anomalias por limiar. A aplicacao
# espacial apresentada e de modelagem/filtragem por previsao do pixel
# central de uma janela. Nao interpretar automaticamente os residuos
# como uma mascara de anomalias sem uma etapa adicional de calibracao.
# ============================================================


# ------------------------------------------------------------
# 1. Funcoes de ligacao
# ------------------------------------------------------------

ggamma_link <- function(mu, link = c("sqrt", "log", "boxcox")) {
  link <- match.arg(link)

  if (any(!is.finite(mu)) || any(mu <= 0)) {
    stop("A media mu deve ser positiva e finita.")
  }

  switch(
    link,
    log = log(mu),
    sqrt = sqrt(mu),
    boxcox = 2 * (sqrt(mu) - 1)
  )
}


ggamma_link_inv <- function(eta, link = c("sqrt", "log", "boxcox")) {
  link <- match.arg(link)

  switch(
    link,
    log = exp(pmin(eta, 700)),
    sqrt = eta^2,
    boxcox = (1 + eta / 2)^2
  )
}


ggamma_valid_eta <- function(eta, link) {
  if (any(!is.finite(eta))) return(FALSE)

  if (link == "sqrt" && any(eta <= 0)) return(FALSE)
  if (link == "boxcox" && any(eta <= -2)) return(FALSE)

  TRUE
}


# ------------------------------------------------------------
# 2. Parametrizacao e recursao do GGamma-ARMA
# ------------------------------------------------------------

ggamma_unpack <- function(par, p, q, nu_sign = 1) {
  L <- exp(par[1])

  # Para nu_sign = 1: nu > 0.
  # Para nu_sign = -1: nu < -2/L, garantindo a existencia
  # do segundo momento usado nos residuos de Pearson.
  if (nu_sign == 1) {
    nu <- exp(par[2])
  } else {
    nu <- -2 / L - exp(par[2])
  }

  pos <- 3
  alpha <- par[pos]
  pos <- pos + 1

  phi <- if (p > 0) par[pos:(pos + p - 1)] else numeric(0)
  pos <- pos + p

  theta <- if (q > 0) par[pos:(pos + q - 1)] else numeric(0)

  list(L = L, nu = nu, alpha = alpha, phi = phi, theta = theta)
}


ggamma_recursion <- function(z, pars, link = "sqrt") {
  n <- length(z)
  p <- length(pars$phi)
  q <- length(pars$theta)
  m <- max(p, q)

  eta <- rep(NA_real_, n)
  mu <- rep(NA_real_, n)
  eps <- rep(0, n)

  gz <- ggamma_link(z, link)

  for (t in seq_len(n)) {
    valor <- pars$alpha

    if (p > 0) {
      for (i in seq_len(p)) {
        if (t - i >= 1) {
          valor <- valor + pars$phi[i] * gz[t - i]
        }
      }
    }

    if (q > 0) {
      for (j in seq_len(q)) {
        if (t - j >= 1) {
          valor <- valor + pars$theta[j] * eps[t - j]
        }
      }
    }

    eta[t] <- valor

    if (!ggamma_valid_eta(valor, link)) {
      return(list(eta = eta, mu = mu, eps = eps, valid = FALSE))
    }

    mu[t] <- ggamma_link_inv(valor, link)

    if (!is.finite(mu[t]) || mu[t] <= 0) {
      return(list(eta = eta, mu = mu, eps = eps, valid = FALSE))
    }

    eps[t] <- gz[t] - eta[t]
  }

  list(eta = eta, mu = mu, eps = eps, valid = TRUE, m = m)
}


# ------------------------------------------------------------
# 3. Log-verossimilhanca condicional GGamma
#    Densidade condicional da Equacao (5) do artigo.
# ------------------------------------------------------------

ggamma_loglik <- function(z, mu, L, nu, p, q) {
  if (any(!is.finite(z)) || any(z <= 0) ||
      any(!is.finite(mu)) || any(mu <= 0) ||
      !is.finite(L) || L <= 0 ||
      !is.finite(nu) || nu == 0) {
    return(-Inf)
  }

  # Argumento da funcao Gamma precisa ser positivo.
  a <- L + 1 / nu
  if (!is.finite(a) || a <= 0) return(-Inf)

  m <- max(p, q)
  if (length(z) <= m) return(-Inf)

  idx <- seq.int(m + 1, length(z))
  log_A <- lgamma(a) - lgamma(L) - log(mu[idx])

  # log f(z_t | F_{t-1}; nu, L, mu_t)
  termo <- log(abs(nu)) - lgamma(L) +
    L * nu * log_A +
    (L * nu - 1) * log(z[idx]) -
    exp(pmin(nu * (log_A + log(z[idx])), 700))

  if (any(!is.finite(termo))) return(-Inf)

  sum(termo)
}


ggamma_nll <- function(par, z, p, q, link, nu_sign) {
  pars <- tryCatch(
    ggamma_unpack(par, p, q, nu_sign),
    error = function(e) NULL
  )

  if (is.null(pars) || !is.finite(pars$L) ||
      !is.finite(pars$nu) || pars$L <= 0 ||
      pars$nu == 0) {
    return(1e100)
  }

  # O segundo momento e necessario para a variancia/residuo
  # de Pearson descrito no artigo.
  if (pars$L + 2 / pars$nu <= 0) return(1e100)

  rec <- tryCatch(
    ggamma_recursion(z, pars, link),
    error = function(e) NULL
  )

  if (is.null(rec) || !isTRUE(rec$valid)) return(1e100)

  ll <- ggamma_loglik(
    z = z, mu = rec$mu, L = pars$L, nu = pars$nu,
    p = p, q = q
  )

  if (!is.finite(ll)) return(1e100)

  -ll
}


# ------------------------------------------------------------
# 4. Valores iniciais
# ------------------------------------------------------------

ggamma_start <- function(z, p, q, link, nu_sign) {
  gz <- ggamma_link(z, link)
  n <- length(z)
  m <- max(p, q)

  phi0 <- rep(0, p)
  alpha0 <- mean(gz)

  if (p > 0 && n > p + 5) {
    dados <- data.frame(y = gz[(p + 1):n])

    for (i in seq_len(p)) {
      dados[[paste0("lag", i)]] <- gz[(p + 1 - i):(n - i)]
    }

    ajuste <- tryCatch(
      lm(y ~ ., data = dados),
      error = function(e) NULL
    )

    if (!is.null(ajuste)) {
      co <- coef(ajuste)
      if (is.finite(co[1])) alpha0 <- unname(co[1])

      for (i in seq_len(p)) {
        nome <- paste0("lag", i)
        if (nome %in% names(co) && is.finite(co[nome])) {
          phi0[i] <- co[nome]
        }
      }
    }
  }

  theta0 <- rep(0, q)

  L0 <- 4
  nu0 <- if (nu_sign == 1) 0.5 else -2 / L0 - 0.5

  c(
    log(L0),
    if (nu_sign == 1) log(nu0) else log(abs(nu0 + 2 / L0)),
    alpha0,
    phi0,
    theta0
  )
}


# ------------------------------------------------------------
# 5. Ajuste do modelo GGamma-ARMA(p,q)
# ------------------------------------------------------------

ggamma_fit <- function(z, p = 1, q = 0,
                       link = c("sqrt", "log", "boxcox"),
                       nu_sign = 1,
                       control = list(maxit = 3000),
                       hessian = TRUE) {

  link <- match.arg(link)

  if (!is.numeric(z) || is.matrix(z) || is.array(z)) {
    stop("z deve ser um vetor numerico.")
  }

  z <- as.numeric(z)

  if (any(!is.finite(z)) || any(z <= 0)) {
    stop("Todos os valores da serie devem ser positivos e finitos.")
  }

  if (length(p) != 1 || p < 0 || p != as.integer(p) ||
      length(q) != 1 || q < 0 || q != as.integer(q)) {
    stop("p e q devem ser inteiros nao negativos.")
  }

  p <- as.integer(p)
  q <- as.integer(q)

  if (length(z) <= max(p, q) + 5) {
    stop("Serie muito curta para a ordem escolhida.")
  }

  if (!nu_sign %in% c(-1, 1)) {
    stop("nu_sign deve ser 1 (nu positivo) ou -1 (nu negativo).")
  }

  inicio <- ggamma_start(z, p, q, link, nu_sign)

  # O artigo utiliza Nelder-Mead para maximizar a
  # verossimilhanca condicional. L e nu sao parametrizados
  # em escala log para respeitar as restricoes do modelo.
  ajuste <- optim(
    par = inicio,
    fn = ggamma_nll,
    z = z,
    p = p,
    q = q,
    link = link,
    nu_sign = nu_sign,
    method = "Nelder-Mead",
    control = control,
    hessian = hessian
  )

  pars <- ggamma_unpack(ajuste$par, p, q, nu_sign)
  rec <- ggamma_recursion(z, pars, link)

  if (!isTRUE(rec$valid)) {
    stop("O ajuste terminou com uma recursao invalida.")
  }

  saida <- list(
    coefficients = pars,
    L = pars$L,
    nu = pars$nu,
    alpha = pars$alpha,
    phi = pars$phi,
    theta = pars$theta,
    p = p,
    q = q,
    link = link,
    fitted = rec$mu,
    eta = rec$eta,
    epsilon = rec$eps,
    logLik = -ajuste$value,
    convergence = ajuste$convergence,
    message = ajuste$message,
    hessian = if (hessian) ajuste$hessian else NULL,
    optim = ajuste,
    data = z
  )

  class(saida) <- "ggamma_arma"
  saida
}


# ------------------------------------------------------------
# 6. Metodos de resumo e residuos
# ------------------------------------------------------------

print.ggamma_arma <- function(x, ...) {
  cat("Modelo GGamma-ARMA(", x$p, ",", x$q, ")\n", sep = "")
  cat("Link:", x$link, "\n")
  cat("L estimado:", signif(x$L, 6), "\n")
  cat("nu estimado:", signif(x$nu, 6), "\n")
  cat("alpha estimado:", signif(x$alpha, 6), "\n")

  if (x$p > 0) {
    cat("phi:", paste(signif(x$phi, 5), collapse = ", "), "\n")
  }

  if (x$q > 0) {
    cat("theta:", paste(signif(x$theta, 5), collapse = ", "), "\n")
  }

  cat("Log-verossimilhanca:", signif(x$logLik, 7), "\n")
  cat("Codigo de convergencia do optim:", x$convergence, "\n")
  invisible(x)
}


ggamma_dispersion <- function(L, nu) {
  if (L + 2 / nu <= 0 || L + 1 / nu <= 0) {
    return(NA_real_)
  }

  exp(lgamma(L) + lgamma(L + 2 / nu) -
        2 * lgamma(L + 1 / nu)) - 1
}


ggamma_residuals <- function(object,
                             type = c("pearson", "standardized", "response"),
                             na_initial = TRUE) {
  type <- match.arg(type)

  z <- object$data
  mu <- object$fitted

  # V(mu) = mu^2; residuo de Pearson conforme ao artigo.
  r <- (z - mu) / mu

  if (type == "response") {
    r <- z - mu
  }

  if (type == "standardized") {
    phi <- ggamma_dispersion(object$L, object$nu)
    r <- r / sqrt(phi)
  }

  if (na_initial && max(object$p, object$q) > 0) {
    r[seq_len(max(object$p, object$q))] <- NA_real_
  }

  r
}


ggamma_diagnostics <- function(object, lag.max = 20) {
  r <- ggamma_residuals(object, type = "standardized")
  r <- r[is.finite(r)]

  if (length(r) <= lag.max + 1) {
    stop("Serie insuficiente para o lag.max solicitado.")
  }

  acf_obj <- acf(r, lag.max = lag.max, plot = FALSE)
  lb <- Box.test(r, lag = lag.max, type = "Ljung-Box",
                 fitdf = object$p + object$q)

  list(
    residuals = r,
    acf = acf_obj,
    ljung_box = lb,
    dispersion = ggamma_dispersion(object$L, object$nu)
  )
}


# ------------------------------------------------------------
# 7. Previsao condicional de um ponto a partir do passado
# ------------------------------------------------------------

ggamma_predict_one <- function(history, object) {
  history <- as.numeric(history)

  if (any(!is.finite(history)) || any(history <= 0)) {
    stop("A historia deve conter valores positivos e finitos.")
  }

  p <- object$p
  q <- object$q
  pars <- object$coefficients
  link <- object$link

  if (length(history) < max(p, q)) {
    stop("Historia menor que a ordem do modelo.")
  }

  # Reconstruir os residuos condicionais da historia.
  rec <- ggamma_recursion(history, pars, link)

  if (!isTRUE(rec$valid)) {
    return(NA_real_)
  }

  t <- length(history) + 1
  eta <- pars$alpha

  if (p > 0) {
    for (i in seq_len(p)) {
      eta <- eta + pars$phi[i] *
        ggamma_link(history[t - i], link)
    }
  }

  if (q > 0) {
    for (j in seq_len(q)) {
      eta <- eta + pars$theta[j] *
        rec$epsilon[t - j]
    }
  }

  if (!ggamma_valid_eta(eta, link)) return(NA_real_)

  ggamma_link_inv(eta, link)
}


# ------------------------------------------------------------
# 8. Extrair sequencias espaciais de uma janela
# ------------------------------------------------------------

ggamma_window_series <- function(w, direction = c("row", "col")) {
  direction <- match.arg(direction)

  if (!is.matrix(w) || nrow(w) != ncol(w)) {
    stop("A janela deve ser uma matriz quadrada.")
  }

  if (direction == "row") {
    # Percurso sequencial por linhas.
    return(as.vector(t(w)))
  }

  # Percurso sequencial por colunas.
  as.vector(w)
}


# ------------------------------------------------------------
# 9. Filtragem SAR por janelas espaciais
#    O modelo deve ser ajustado previamente a uma serie/ray
#    representativa, como no procedimento do artigo.
# ------------------------------------------------------------

ggamma_filter_image <- function(Y, model,
                                window = 7,
                                directions = c("row", "col"),
                                progress = TRUE) {

  if (!is.matrix(Y) || !is.numeric(Y)) {
    stop("Y deve ser uma matriz numerica.")
  }

  if (any(!is.finite(Y)) || any(Y <= 0)) {
    stop("A imagem deve conter valores positivos e finitos.")
  }

  if (window < 3 || window %% 2 == 0) {
    stop("window deve ser um inteiro impar maior ou igual a 3.")
  }

  if (length(directions) == 0 ||
      any(!directions %in% c("row", "col"))) {
    stop("directions deve conter 'row' e/ou 'col'.")
  }

  nr <- nrow(Y)
  nc <- ncol(Y)
  h <- (window - 1) / 2
  # Centro geometrico da sequencia: 13 para 5x5 e 25 para 7x7.
  centro <- (window^2 + 1) / 2

  saidas <- list()
  for (d in directions) {
    saidas[[d]] <- matrix(NA_real_, nr, nc)
  }

  total <- (nr - 2 * h) * (nc - 2 * h)
  contador <- 0L

  for (i in seq.int(h + 1, nr - h)) {
    for (j in seq.int(h + 1, nc - h)) {
      janela <- Y[
        (i - h):(i + h),
        (j - h):(j + h),
        drop = FALSE
      ]

      for (d in directions) {
        serie <- ggamma_window_series(janela, d)

        # O pixel central e previsto usando somente os valores
        # anteriores na sequencia espacial.
        historia <- serie[seq_len(centro - 1)]

        if (length(historia) >= max(model$p, model$q)) {
          prev <- ggamma_predict_one(historia, model)
          saidas[[d]][i, j] <- prev
        }
      }

      contador <- contador + 1L

      if (progress && contador %% 10000L == 0L) {
        cat(
          "\rJanelas processadas:",
          contador, "/", total
        )
      }
    }
  }

  if (progress) cat("\n")

  if (all(c("row", "col") %in% names(saidas))) {
    saidas$mean <- (saidas$row + saidas$col) / 2
  }

  list(
    filtered = saidas,
    window = window,
    center_position = centro,
    directions = directions,
    model = model
  )
}


# ------------------------------------------------------------
# 10. Plot dos residuos e comparacao da serie ajustada
# ------------------------------------------------------------

ggamma_plot_diagnostics <- function(object, lag.max = 20) {
  oldpar <- par(no.readonly = TRUE)
  on.exit(par(oldpar))

  r <- ggamma_residuals(object, type = "standardized")
  r_ok <- r[is.finite(r)]

  par(mfrow = c(2, 2))

  plot(
    object$data, type = "l",
    main = "Serie observada",
    xlab = "Posicao", ylab = "Valor"
  )

  lines(object$fitted, col = "red", lwd = 1.2)
  legend("topright", c("Observado", "Media condicional"),
         col = c("black", "red"), lty = 1, bty = "n")

  plot(
    r, type = "l",
    main = "Residuos de Pearson padronizados",
    xlab = "Posicao", ylab = "Residuo"
  )
  abline(h = 0, lty = 2)

  acf(r_ok, lag.max = lag.max,
      main = "ACF dos residuos padronizados")

  qqnorm(r_ok, main = "QQ-plot dos residuos")
  qqline(r_ok, col = "red", lwd = 2)

  invisible(NULL)
}


# ============================================================
# 11. EXEMPLO DE USO
# ============================================================

# A) Ajustar o modelo a uma sequencia espacial positiva.
#
# O artigo usa estimativas de MQO como valores iniciais para os
# parametros da parte sistematica e menciona estimadores fechados
# de Li et al. (2011) para L e nu. Nesta implementacao, a parte
# sistematica recebe valores iniciais por regressao auxiliar e
# L=4, nu=0.5 sao valores iniciais numericos. A verossimilhanca
# condicional e entao otimizada por Nelder-Mead.
#
# Exemplo: uma linha/raio representativo extraido da imagem.
#
# raio <- as.numeric(imagem[linha, col_ini:col_fim])
#
# modelo_gg <- ggamma_fit(
#   z = raio,
#   p = 1,
#   q = 0,
#   link = "sqrt",
#   nu_sign = 1
# )
#
# print(modelo_gg)
#
# B) Diagnosticos.
#
# diagnosticos <- ggamma_diagnostics(modelo_gg, lag.max = 20)
# diagnosticos$ljung_box
# ggamma_plot_diagnostics(modelo_gg)
#
# C) Filtragem da imagem usando janelas 7 x 7, percorridas
#    por linhas e colunas, conforme a aplicacao do artigo.
#
# filtragem <- ggamma_filter_image(
#   Y = imagem,
#   model = modelo_gg,
#   window = 7,
#   directions = c("row", "col")
# )
#
# imagem_linha <- filtragem$filtered$row
# imagem_coluna <- filtragem$filtered$col
# imagem_media <- filtragem$filtered$mean
#
# image(imagem_media, col = gray.colors(256),
#       main = "Imagem SAR filtrada - GGamma-ARMA")
#
# D) Se os dados forem amplitude, use a amplitude diretamente.
#    Se forem intensidade, use a intensidade diretamente.
#    Nao aplique sqrt automaticamente: o artigo permite modelar
#    amplitude e intensidade como observacoes positivas distintas.
