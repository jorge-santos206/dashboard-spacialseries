# ============================================================
# 2-D RARMA(p, q) para imagens SAR (amplitude)
# Baseado em Palm, Bayer e Cintra (2022),
# Computational Statistics & Data Analysis 171, 107453
#
# Convenção do artigo: phi(i,j) multiplica g(y[n-i, m-j]),
# com i = defasagem nas LINHAS (n) e j = nas COLUNAS (m).
#   phi_1_0 = pixel de cima        phi_0_1 = pixel da esquerda
#   phi_1_1 = pixel da diagonal    (idem para theta, com o erro e)
#
# Link: logaritmo.  Estimação: máxima verossimilhança condicional
# (BFGS).  Para q = 0 usa gradiente analítico e informação de
# Fisher analítica (4 X'X); para q > 0 usa gradiente numérico e
# a Hessiana numérica no ótimo.
#
# Conteúdo:
#   1. Utilitários e validação
#   2. Ajuste, inferência (EP, IC, Wald) e seleção (AIC/SIC)
#   3. Resíduos quantílicos e medidas de qualidade (MSE, MAPE)
#   4. Detecção em quatro direções + morfologia (Algoritmo 1)
#   5. Simulação e Monte Carlo (Tabelas 1 e 2 do artigo)
# ============================================================


# ------------------------------------------------------------
# 1. Utilitários
# ------------------------------------------------------------

validar_imagem <- function(Y) {
  
  if (!is.matrix(Y)) stop("A imagem deve ser uma matriz.")
  if (!is.numeric(Y)) stop("A matriz deve conter amplitudes numéricas reais.")
  if (nrow(Y) < 3 || ncol(Y) < 3) {
    stop("A imagem deve ter pelo menos 3 linhas e 3 colunas.")
  }
  if (any(!is.finite(Y))) stop("A imagem contém valores NA, Inf ou -Inf.")
  if (any(Y <= 0)) {
    stop("As amplitudes devem ser estritamente positivas. ",
         "Verifique os pixels iguais a zero.")
  }
  invisible(TRUE)
}

# Pares (i, j) em {0..o}^2 menos (0,0), na ordem do artigo:
# (0,1), (0,2), ..., (1,0), (1,1), ...
lags_2d <- function(o) {
  if (o == 0) return(data.frame(i = integer(0), j = integer(0)))
  g <- expand.grid(j = 0:o, i = 0:o)
  g <- g[!(g$i == 0 & g$j == 0), c("i", "j")]
  rownames(g) <- NULL
  g
}

nomes_parametros <- function(p, q) {
  Lp <- lags_2d(p)
  Lq <- lags_2d(q)
  c("beta",
    sprintf("phi_%d_%d", Lp$i, Lp$j),
    sprintf("theta_%d_%d", Lq$i, Lq$j))
}

# Matriz de planejamento autorregressiva (coluna de 1s + defasagens)
# para os pixels da região condicional (linhas e colunas > w)
desenho_ar <- function(M, p, w) {
  nr <- nrow(M)
  nc <- ncol(M)
  L  <- lags_2d(p)
  cols <- lapply(seq_len(nrow(L)), function(k) {
    as.vector(M[(w + 1 - L$i[k]):(nr - L$i[k]),
                (w + 1 - L$j[k]):(nc - L$j[k])])
  })
  cbind(rep(1, (nr - w) * (nc - w)), do.call(cbind, cols))
}


# ------------------------------------------------------------
# 2. Preditor linear: eta = beta + AR + MA
# ------------------------------------------------------------
#
# Devolve eta na região condicional (linhas e colunas > w).
# A parte MA é uma recursão: e[n,m] = log y[n,m] - eta[n,m].
# Todo pixel (a - k, b - l) com k + l >= 1 está em uma antidiagonal
# anterior, então a recursão é calculada por antidiagonais
# (vetorizada), sem laço pixel a pixel.

rarma_preditor <- function(par, logY, p, q) {
  
  nr <- nrow(logY)
  nc <- ncol(logY)
  w  <- max(p, q)
  A  <- nr - w
  B  <- nc - w
  
  Lp <- lags_2d(p)
  Lq <- lags_2d(q)
  np <- nrow(Lp)
  nq <- nrow(Lq)
  
  beta  <- par[1]
  phi   <- par[seq_len(np) + 1]
  theta <- par[seq_len(nq) + 1 + np]
  
  ar <- matrix(beta, A, B)
  for (k in seq_len(np)) {
    ar <- ar + phi[k] *
      logY[(w + 1 - Lp$i[k]):(nr - Lp$i[k]),
           (w + 1 - Lp$j[k]):(nc - Lp$j[k]), drop = FALSE]
  }
  
  if (nq == 0) return(list(eta = ar, e = NULL))
  
  Lr  <- logY[(w + 1):nr, (w + 1):nc, drop = FALSE]
  E   <- matrix(0, A + q, B + q)      # borda com e = 0 (observações preliminares)
  eta <- matrix(NA_real_, A, B)
  
  for (d in 2:(A + B)) {
    a  <- max(1, d - B):min(A, d - 1)
    b  <- d - a
    ma <- 0
    for (k in seq_len(nq)) {
      ma <- ma + theta[k] *
        E[cbind(a + q - Lq$i[k], b + q - Lq$j[k])]
    }
    et <- ar[cbind(a, b)] + ma
    eta[cbind(a, b)]   <- et
    E[cbind(a + q, b + q)] <- Lr[cbind(a, b)] - et
  }
  
  list(eta = eta, e = E[(q + 1):(A + q), (q + 1):(B + q), drop = FALSE])
}


# ------------------------------------------------------------
# 3. Ajuste do 2-D RARMA(p, q)
# ------------------------------------------------------------

rarma_fit <- function(roi, p = 1, q = 0) {
  
  validar_imagem(roi)
  
  w  <- max(p, q)
  nr <- nrow(roi)
  nc <- ncol(roi)
  
  if (nr < w + 3 || nc < w + 3) {
    stop("A ROI é pequena demais para essa ordem do modelo.")
  }
  
  logY <- log(roi)
  Yreg <- roi[(w + 1):nr, (w + 1):nc, drop = FALSE]
  Lr   <- logY[(w + 1):nr, (w + 1):nc, drop = FALSE]
  yv   <- as.vector(Yreg)
  lyv  <- as.vector(Lr)
  
  X    <- desenho_ar(logY, p, w)
  nq   <- (q + 1)^2 - 1
  K    <- ncol(X) + nq
  nomes <- nomes_parametros(p, q)
  
  # Valores iniciais: MQO de log(y) nas defasagens; theta = 0
  ini <- lm.fit(X, lyv)$coefficients
  if (any(!is.finite(ini))) {
    stop("Não foi possível obter valores iniciais estáveis. ",
         "Verifique a região de referência.")
  }
  par0 <- c(ini, rep(0, nq))
  
  if (q == 0) {
    
    # Caminho rápido (modelo puramente autorregressivo)
    nll <- function(par) {
      eta <- drop(X %*% par)
      if (any(!is.finite(eta)) || any(abs(eta) > 30)) return(1e100)
      -sum(log(pi / 2) + lyv - 2 * eta - pi * yv^2 / (4 * exp(2 * eta)))
    }
    
    # Escore: dl/deta = -2 + pi y^2 / (2 mu^2)
    gr <- function(par) {
      eta <- drop(X %*% par)
      if (any(!is.finite(eta)) || any(abs(eta) > 30)) return(rep(0, K))
      u <- -2 + pi * yv^2 / (2 * exp(2 * eta))
      -drop(crossprod(X, u))
    }
    
  } else {
    
    nll <- function(par) {
      eta <- as.vector(rarma_preditor(par, logY, p, q)$eta)
      if (any(!is.finite(eta)) || any(abs(eta) > 30)) return(1e100)
      -sum(log(pi / 2) + lyv - 2 * eta - pi * yv^2 / (4 * exp(2 * eta)))
    }
    gr <- NULL
  }
  
  aj <- optim(par0, nll, gr, method = "BFGS",
              control = list(maxit = 2000, reltol = 1e-10))
  
  if (aj$convergence != 0 || !is.finite(aj$value) || aj$value >= 1e99) {
    warning("O otimizador não confirmou convergência. ",
            "Verifique o ajuste antes de interpretar os resultados.")
  }
  
  # Matriz de covariância assintótica
  V <- if (q == 0) {
    solve(4 * crossprod(X))                      # Fisher: 4 X'X
  } else {
    tryCatch(solve(optimHess(aj$par, nll)),
             error = function(e) matrix(NA_real_, K, K))
  }
  dimnames(V) <- list(nomes, nomes)
  
  coef <- aj$par
  names(coef) <- nomes
  ll <- -aj$value
  
  structure(
    list(coefficients = coef,
         se     = sqrt(pmax(diag(V), 0)),
         vcov   = V,
         logLik = ll,
         AIC    = -2 * ll + 2 * K,
         SIC    = -2 * ll + K * log(nr * nc),   # SIC com N x M, como no artigo
         convergence = aj$convergence,
         p = p, q = q, w = w,
         dimensoes_roi = c(nr, nc),
         n_pixels_condicionais = length(yv)),
    class = "rarma"
  )
}

# Tabela de estimativas, erros-padrão e IC assintótico
rarma_tabela <- function(fit, alpha = 0.05) {
  z <- qnorm(1 - alpha / 2)
  b <- fit$coefficients
  data.frame(estimativa = b, ep = fit$se,
             IC_inf = b - z * fit$se, IC_sup = b + z * fit$se)
}

# Teste de Wald de significância global: H0: (phi, theta) = 0
rarma_wald <- function(fit) {
  K <- length(fit$coefficients)
  if (K < 2) stop("O modelo não tem parâmetros AR/MA.")
  idx <- 2:K
  g  <- fit$coefficients[idx]
  TW <- drop(t(g) %*% solve(fit$vcov[idx, idx, drop = FALSE]) %*% g)
  list(estatistica = TW, gl = length(idx),
       p_valor = pchisq(TW, df = length(idx), lower.tail = FALSE))
}


# ------------------------------------------------------------
# 4. Resíduos quantílicos e medidas de qualidade
# ------------------------------------------------------------

rarma_mu <- function(Y, fit) {
  validar_imagem(Y)
  eta <- rarma_preditor(fit$coefficients, log(Y), fit$p, fit$q)$eta
  if (any(!is.finite(eta)) || any(abs(eta) > 30)) {
    warning("Preditores fora da faixa estável; valores limitados a [-30, 30].")
    eta <- pmin(pmax(eta, -30), 30)
  }
  exp(eta)
}

# Resíduos r = Phi^-1(F(y | S)), definidos nos pixels com vizinhança
# completa (as w primeiras linhas e colunas ficam NA)
rarma_residuals <- function(Y, fit) {
  
  if (!inherits(fit, "rarma")) stop("O objeto fit não foi produzido por rarma_fit().")
  
  nr <- nrow(Y)
  nc <- ncol(Y)
  w  <- fit$w
  
  mu <- rarma_mu(Y, fit)
  y  <- Y[(w + 1):nr, (w + 1):nc, drop = FALSE]
  
  F <- -expm1(-pi * y^2 / (4 * mu^2))
  F <- pmin(pmax(F, 1e-12), 1 - 1e-12)
  
  R <- matrix(NA_real_, nr, nc)
  R[(w + 1):nr, (w + 1):nc] <- qnorm(F)
  R
}

# MSE e MAPE entre a imagem e a imagem ajustada (média condicional)
rarma_medidas <- function(Y, fit) {
  w  <- fit$w
  mu <- rarma_mu(Y, fit)
  y  <- Y[(w + 1):nrow(Y), (w + 1):ncol(Y), drop = FALSE]
  c(MSE = mean((y - mu)^2), MAPE = mean(abs(y - mu) / y))
}

# Comparação: AR gaussiano 2-D de ordem p (equivalente ao ARMA com q = 0)
# ajustado por MQO em `roi` e avaliado em `Y`
ar_gauss_medidas <- function(roi, Y = roi, p = 1) {
  X  <- desenho_ar(roi, p, p)
  y0 <- as.vector(roi[(p + 1):nrow(roi), (p + 1):ncol(roi)])
  b  <- lm.fit(X, y0)$coefficients
  
  mu <- drop(desenho_ar(Y, p, p) %*% b)
  y  <- as.vector(Y[(p + 1):nrow(Y), (p + 1):ncol(Y)])
  c(MSE = mean((y - mu)^2), MAPE = mean(abs(y - mu) / y))
}


# ------------------------------------------------------------
# 5. Seleção de modelo (Box-Jenkins: AIC/SIC, MSE, MAPE)
# ------------------------------------------------------------
#
# Ajusta cada (p, q) em janelas N x N que partem do canto (l1, c1)
# de Y. Compare AIC/SIC entre ordens para o MESMO N; entre tamanhos
# use MSE e MAPE. Ordens altas com q > 0 e N = 80 são lentas.

selecionar_modelo <- function(Y, l1 = 1, c1 = 1,
                              tamanhos = c(10, 20, 40, 80),
                              ordens = expand.grid(p = 0:2, q = 0:2)) {
  
  ordens <- ordens[!(ordens$p == 0 & ordens$q == 0), , drop = FALSE]
  res <- list()
  
  for (N in tamanhos) {
    
    roi <- Y[l1:(l1 + N - 1), c1:(c1 + N - 1)]
    
    for (k in seq_len(nrow(ordens))) {
      
      p <- ordens$p[k]
      q <- ordens$q[k]
      
      fit <- tryCatch(suppressWarnings(rarma_fit(roi, p, q)),
                      error = function(e) NULL)
      if (is.null(fit)) next
      
      m <- rarma_medidas(roi, fit)
      
      res[[length(res) + 1]] <- data.frame(
        N = N, p = p, q = q,
        parametros = length(fit$coefficients),
        logLik = fit$logLik, AIC = fit$AIC, SIC = fit$SIC,
        MSE = unname(m["MSE"]), MAPE = unname(m["MAPE"]),
        convergiu = fit$convergence == 0
      )
    }
  }
  
  do.call(rbind, res)
}


# ------------------------------------------------------------
# 6. Detecção de anomalias (Algoritmo 1 do artigo)
# ------------------------------------------------------------

# Rotação de 90 graus no sentido anti-horário, k vezes
rot90 <- function(x, k = 1) {
  for (i in seq_len(k %% 4)) x <- t(x)[ncol(x):1, , drop = FALSE]
  x
}

# Morfologia binária com elemento estruturante quadrado k x k (k ímpar).
# Fora da imagem, a máscara é tratada como FALSE na dilatação
# (e, por dualidade, como TRUE na erosão).
dilatar <- function(m, k) {
  
  r <- (k - 1) %/% 2
  if (r == 0) return(m)
  
  ao_longo_das_linhas <- function(x, r) {
    nr  <- nrow(x)
    out <- x
    for (s in seq_len(min(r, nr - 1))) {
      out[(1 + s):nr, ] <- out[(1 + s):nr, ] | x[1:(nr - s), ]
      out[1:(nr - s), ] <- out[1:(nr - s), ] | x[(1 + s):nr, ]
    }
    out
  }
  
  t(ao_longo_das_linhas(t(ao_longo_das_linhas(m, r)), r))
}

erodir <- function(m, k) !dilatar(!m, k)

# passos: lista de list(op = "abertura"|"fechamento"|"dilatacao"|"erosao", k = tamanho)
# Padrão do experimento CARABAS II: abertura 3x3 e depois dilatação 7x7
pos_processar <- function(m,
                          passos = list(list(op = "abertura", k = 3),
                                        list(op = "dilatacao", k = 7))) {
  for (s in passos) {
    m <- switch(s$op,
                abertura   = dilatar(erodir(m, s$k), s$k),
                fechamento = erodir(dilatar(m, s$k), s$k),
                dilatacao  = dilatar(m, s$k),
                erosao     = erodir(m, s$k),
                stop("Operação morfológica desconhecida: ", s$op))
  }
  m
}

# Y: imagem inteira a ser testada;  roi: região de referência (homogênea)
# rotacoes = 0:3 usa as quatro direções (NO, SO, SE, NE) e une as máscaras.
# calibrar_mad = TRUE é uma EXTENSÃO (não está no artigo): padroniza os
# resíduos por mediana e MAD calculados na ROI de referência.
rarma_detect <- function(Y, roi, p = 1, q = 0, threshold = 3,
                         rotacoes = 0:3, calibrar_mad = FALSE,
                         pos = NULL) {
  
  validar_imagem(Y)
  
  mascaras <- list()
  fits     <- list()
  
  for (k in rotacoes) {
    
    roi_k <- rot90(roi, k)
    fit_k <- rarma_fit(roi_k, p, q)
    R_k   <- rarma_residuals(rot90(Y, k), fit_k)
    
    if (calibrar_mad) {
      r_ref <- rarma_residuals(roi_k, fit_k)
      r_ref <- r_ref[!is.na(r_ref)]
      R_k   <- (R_k - median(r_ref)) / mad(r_ref)
    }
    
    m_k <- !is.na(R_k) & abs(R_k) >= threshold
    nome <- as.character(k)
    mascaras[[nome]] <- rot90(m_k, (4 - k) %% 4)   # volta à orientação original
    fits[[nome]]     <- fit_k
    
    rm(R_k, m_k)
    gc(verbose = FALSE)
  }
  
  bruta <- Reduce(`|`, mascaras)
  final <- if (is.null(pos)) bruta else pos_processar(bruta, pos)
  
  list(mask = final, mask_bruta = bruta, mascaras = mascaras, fits = fits,
       threshold = threshold,
       n_detectados = sum(final),
       proporcao_detectada = mean(final))
}


# ------------------------------------------------------------
# 7. Simulação e Monte Carlo (Tabelas 1 e 2 do artigo)
# ------------------------------------------------------------

# Rayleigh (parametrização por média) por inversão da CDF
# y = 2 mu sqrt(-log(1 - u) / pi)
simular_rarma <- function(N, M, beta, phi = numeric(0), theta = numeric(0),
                          burn = 30) {
  
  p <- round(sqrt(length(phi) + 1) - 1)
  q <- round(sqrt(length(theta) + 1) - 1)
  w <- max(p, q)
  
  Lp <- lags_2d(p)
  Lq <- lags_2d(q)
  
  NN <- N + burn
  MM <- M + burn
  mu0 <- exp(beta / max(1 - sum(phi), 0.1))
  
  rayl <- function(mu) 2 * mu * sqrt(-log(1 - runif(1)) / pi)
  
  Y <- matrix(NA_real_, NN, MM)
  E <- matrix(0, NN, MM)
  
  for (n in seq_len(NN)) {
    for (m in seq_len(MM)) {
      
      if (n <= w || m <= w) {
        Y[n, m] <- rayl(mu0)
        next
      }
      
      eta <- beta
      for (k in seq_len(nrow(Lp))) {
        eta <- eta + phi[k] * log(Y[n - Lp$i[k], m - Lp$j[k]])
      }
      for (k in seq_len(nrow(Lq))) {
        eta <- eta + theta[k] * E[n - Lq$i[k], m - Lq$j[k]]
      }
      
      Y[n, m] <- rayl(exp(eta))
      E[n, m] <- log(Y[n, m]) - eta
    }
  }
  
  Y[(burn + 1):NN, (burn + 1):MM]
}

# Média, viés relativo (%), EQM e taxa de cobertura dos IC (CR)
monte_carlo <- function(N, R = 1000, beta, phi = numeric(0),
                        theta = numeric(0), alpha = 0.05) {
  
  p <- round(sqrt(length(phi) + 1) - 1)
  q <- round(sqrt(length(theta) + 1) - 1)
  
  ver   <- c(beta, phi, theta)
  nomes <- nomes_parametros(p, q)
  z     <- qnorm(1 - alpha / 2)
  
  est <- matrix(NA_real_, R, length(ver))
  cob <- matrix(NA_real_, R, length(ver))
  
  for (r in seq_len(R)) {
    fit <- tryCatch(
      suppressWarnings(rarma_fit(simular_rarma(N, N, beta, phi, theta), p, q)),
      error = function(e) NULL)
    if (is.null(fit)) next
    est[r, ] <- fit$coefficients
    cob[r, ] <- as.numeric(abs(fit$coefficients - ver) <= z * fit$se)
  }
  
  ok    <- complete.cases(est)
  media <- colMeans(est[ok, , drop = FALSE])
  
  data.frame(
    parametro  = nomes,
    verdadeiro = ver,
    media      = media,
    VR_pct     = 100 * (media - ver) / ver,
    EQM        = colMeans(sweep(est[ok, , drop = FALSE], 2, ver)^2),
    CR         = colMeans(cob[ok, , drop = FALSE], na.rm = TRUE),
    row.names  = NULL
  )
}