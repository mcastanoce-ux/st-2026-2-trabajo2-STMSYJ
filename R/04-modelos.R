# 04-modelos.R
# Estimación y selección (sección 6): ajustar_modelo(), criterios(), estimación
# propia por mínimos cuadrados condicionales con optim() y contraste con auto.arima().
#
# Convención de signos. stats::arima() escribe la parte MA con signo más,
#   W_t = mu + ... + a_t + ma1 a_{t-1} + ... ,
# mientras que el curso escribe theta(B) = 1 - theta1 B - ... - thetaq B^q.
# Por eso theta_j (curso) = -ma_j (R). Las tablas de este archivo reportan los
# coeficientes en la notación del curso.

# ---------------------------------------------------------------------------
# Ajuste de un modelo (contrato fijo del enunciado)
# ---------------------------------------------------------------------------

# z: serie en escala original; orden = c(p, d, q); lambda: Box y Cox;
# constante: TRUE/FALSE; tendencia = TRUE para recta + ARMA (d = 0);
# metodo: "ML" (verosimilitud exacta) o "CSS" (condicional).
# Con d >= 1 se estima el ARMA sobre W_t = (1 - B)^d g(Z_t), porque
# arima(z, order = c(p, d, q)) ignora la constante cuando d >= 1.
ajustar_modelo <- function(z, orden, lambda, constante, tendencia = FALSE, metodo = "ML") {
  metodo <- match.arg(metodo, c("ML", "CSS"))
  p <- orden[1]; d <- orden[2]; q <- orden[3]
  g <- boxcox_tr(z, lambda)
  if (tendencia) {
    if (d != 0) stop("La recta + ARMA se ajusta con d = 0")
    w <- g
    xreg <- cbind(tendencia = seq_along(g))
    fit <- stats::arima(w, order = c(p, 0, q), xreg = xreg, include.mean = TRUE,
                        method = metodo, optim.control = list(maxit = 1000))
  } else {
    w <- diferenciar(g, d)
    fit <- stats::arima(w, order = c(p, 0, q), include.mean = constante,
                        method = metodo, optim.control = list(maxit = 1000))
  }
  V <- fit$var.coef
  est_R <- fit$coef
  ee <- sqrt(diag(V))
  nombres_R <- names(est_R)
  # traducción a la notación del curso
  signo <- ifelse(grepl("^ma", nombres_R), -1, 1)
  nombres_curso <- nombres_R
  nombres_curso <- sub("^ar", "phi", nombres_curso)
  nombres_curso <- sub("^ma", "theta", nombres_curso)
  nombres_curso <- sub("^intercept$", "mu", nombres_curso)
  nombres_curso <- sub("^tendencia$", "beta1", nombres_curso)
  if (tendencia) nombres_curso[nombres_curso == "mu"] <- "beta0"
  est <- signo * est_R
  z975 <- stats::qnorm(0.975)
  coefs <- data.frame(parametro = nombres_curso, parametro_R = nombres_R,
                      estimado = unname(est), ee = unname(ee),
                      ic_inf = unname(est - z975 * ee), ic_sup = unname(est + z975 * ee),
                      t = unname(est / ee),
                      valor_p = unname(2 * stats::pnorm(-abs(est / ee))),
                      stringsAsFactors = FALSE)
  # matriz de covarianzas en la notación del curso (cambia el signo de las filas/columnas MA)
  D <- diag(signo, length(signo))
  V_curso <- D %*% V %*% D
  dimnames(V_curso) <- list(nombres_curso, nombres_curso)
  phi <- if (p > 0) unname(est_R[paste0("ar", 1:p)]) else numeric(0)
  theta <- if (q > 0) -unname(est_R[paste0("ma", 1:q)]) else numeric(0)
  # constante theta0 = mu * phi(1), con error estándar por el método delta
  theta0 <- NULL
  if (constante && !tendencia) {
    mu <- unname(est_R["intercept"])
    phi1 <- 1 - sum(phi)
    grad <- setNames(numeric(length(est_R)), nombres_R)
    if (p > 0) grad[paste0("ar", 1:p)] <- -mu
    grad["intercept"] <- phi1
    theta0 <- list(estimado = mu * phi1, ee = sqrt(drop(t(grad) %*% V %*% grad)))
  }
  list(modelo = fit, orden = orden, lambda = lambda, constante = constante,
       tendencia = tendencia, metodo = metodo,
       coeficientes = coefs, phi = phi, theta = theta, theta0 = theta0,
       sigma2 = fit$sigma2, vcov = V_curso, vcov_R = V,
       residuos = as.numeric(stats::residuals(fit)),
       loglik = fit$loglik, n = length(w), w = w, g = g,
       etiqueta = etiqueta_modelo(orden, constante, tendencia))
}

etiqueta_modelo <- function(orden, constante, tendencia = FALSE) {
  sprintf("ARIMA(%d,%d,%d)%s", orden[1], orden[2], orden[3],
          if (tendencia) " recta + ARMA" else if (constante) " con constante" else " sin constante")
}

# Ecuación del modelo estimado en la notación del curso, en LaTeX:
# phi(B)(1 - B)^d g(Z_t) = theta0 + theta(B) a_t.
ecuacion_modelo <- function(aj, nombre_g = "g(Z_t)", digitos = 4) {
  fmt <- function(x) formatC(abs(x), format = "f", digits = digitos, decimal.mark = ",")
  poli <- function(coef) {
    if (length(coef) == 0) return("")
    terminos <- vapply(seq_along(coef), function(j) {
      sprintf("%s %s B%s", if (coef[j] >= 0) "-" else "+", fmt(coef[j]),
              if (j > 1) paste0("^{", j, "}") else "")
    }, character(1))
    paste0("(1 ", paste(terminos, collapse = " "), ")")
  }
  d <- aj$orden[2]
  dif <- if (d == 0) "" else if (d == 1) "(1 - B)" else paste0("(1 - B)^{", d, "}")
  if (aj$tendencia) {
    b <- aj$coeficientes
    return(sprintf("%s = %s + %s\\,t + W_t,\\qquad %sW_t = %sa_t", nombre_g,
                   fmt(b$estimado[b$parametro == "beta0"]), fmt(b$estimado[b$parametro == "beta1"]),
                   poli(aj$phi), poli(aj$theta)))
  }
  izq <- paste0(poli(aj$phi), dif, nombre_g)
  cte <- if (!is.null(aj$theta0)) paste0(formatC(aj$theta0$estimado, format = "f", digits = digitos,
                                                 decimal.mark = ","), " + ") else ""
  der <- if (length(aj$theta) > 0) paste0(poli(aj$theta), "a_t") else "a_t"
  sprintf("%s = %s%s", izq, cte, der)
}

# ---------------------------------------------------------------------------
# Residuos condicionales con la recursión que arranca en un t fijo
# ---------------------------------------------------------------------------

# W_t - mu = sum phi_i (W_{t-i} - mu) + a_t - sum theta_j a_{t-j}  (notación del curso)
# a_t = 0 para t < inicio. Devuelve a_inicio, ..., a_n.
residuos_condicionales <- function(w, phi, theta, mu = 0, inicio = length(phi) + 1) {
  n <- length(w); p <- length(phi); q <- length(theta)
  if (inicio <= p) stop("La recursión necesita inicio > p")
  x <- w - mu
  a <- numeric(n)
  for (t in inicio:n) {
    ar <- if (p > 0) sum(phi * x[t - (1:p)]) else 0
    ma <- 0
    if (q > 0) {
      j <- 1:q
      ok <- (t - j) >= inicio
      ma <- sum(theta[ok] * a[t - j[ok]])
    }
    a[t] <- x[t] - ar + ma
  }
  a[inicio:n]
}

# ---------------------------------------------------------------------------
# AIC y SBC con la regla del curso (sección 6c)
# ---------------------------------------------------------------------------

# ajustes: lista de salidas de ajustar_modelo() con el mismo d y la misma
# especificación determinista. Todos los candidatos usan la misma muestra de N
# residuos: la recursión de cada uno arranca en t = pmax + 1, el t que exige el
# candidato con mayor p. sigma2 = S*/N, AIC = N ln sigma2 + 2M, SBC = N ln sigma2 + M ln N,
# con M = número de parámetros sin contar sigma2 (p + q + constante).
criterios <- function(ajustes) {
  d <- vapply(ajustes, function(a) a$orden[2], numeric(1))
  cte <- vapply(ajustes, function(a) a$constante, logical(1))
  if (length(unique(d)) > 1) stop("Todos los candidatos deben tener el mismo número de diferencias")
  if (length(unique(cte)) > 1) stop("Todos los candidatos deben tener la misma especificación determinista")
  pmax <- max(vapply(ajustes, function(a) a$orden[1], numeric(1)))
  inicio <- pmax + 1
  do.call(rbind, lapply(ajustes, function(a) {
    mu <- if (a$constante) unname(a$modelo$coef["intercept"]) else 0
    e <- residuos_condicionales(a$w, a$phi, a$theta, mu, inicio)
    N <- length(e); S <- sum(e^2); s2 <- S / N
    M <- a$orden[1] + a$orden[3] + as.integer(a$constante)
    data.frame(modelo = a$etiqueta, p = a$orden[1], q = a$orden[3], M = M,
               inicio = inicio, N = N, S = S, sigma2 = s2,
               AIC = N * log(s2) + 2 * M, SBC = N * log(s2) + M * log(N),
               AIC_R = stats::AIC(a$modelo), BIC_R = stats::BIC(a$modelo),
               loglik = a$loglik, stringsAsFactors = FALSE)
  }))
}

ajustar_candidatos <- function(z, ordenes, lambda, constante, metodo = "ML") {
  lapply(ordenes, function(o) ajustar_modelo(z, o, lambda, constante, metodo = metodo))
}

# ---------------------------------------------------------------------------
# ML exacta frente a condicional (sección 6b)
# ---------------------------------------------------------------------------

comparar_metodos <- function(z, orden, lambda, constante) {
  ml  <- ajustar_modelo(z, orden, lambda, constante, metodo = "ML")
  css <- ajustar_modelo(z, orden, lambda, constante, metodo = "CSS")
  a <- ml$coeficientes; b <- css$coeficientes
  tab <- data.frame(parametro = a$parametro,
                    ML = a$estimado, ee_ML = a$ee,
                    CSS = b$estimado, ee_CSS = b$ee,
                    diferencia = b$estimado - a$estimado,
                    diferencia_en_ee = (b$estimado - a$estimado) / a$ee,
                    stringsAsFactors = FALSE)
  tab <- rbind(tab, data.frame(parametro = "sigma2", ML = ml$sigma2, ee_ML = NA,
                               CSS = css$sigma2, ee_CSS = NA,
                               diferencia = css$sigma2 - ml$sigma2, diferencia_en_ee = NA))
  list(tabla = tab, ml = ml, css = css, n = ml$n)
}

# ---------------------------------------------------------------------------
# Pieza propia: mínimos cuadrados condicionales con optim() (bono)
# ---------------------------------------------------------------------------

# Minimiza S(beta) = sum_{t = p+1}^{n} a_t^2 con a_t = 0 para t <= p, igual que
# arima(..., method = "CSS"), cuya función objetivo es 0.5 log(S / n_usadas).
css_propia <- function(w, p, q, constante) {
  n <- length(w)
  inicio <- p + 1
  S <- function(par) {
    phi <- if (p > 0) par[1:p] else numeric(0)
    theta <- if (q > 0) par[p + (1:q)] else numeric(0)
    mu <- if (constante) par[p + q + 1] else 0
    sum(residuos_condicionales(w, phi, theta, mu, inicio)^2)
  }
  inicial <- c(rep(0, p + q), if (constante) mean(w))
  if (length(inicial) == 0) {
    e <- residuos_condicionales(w, numeric(0), numeric(0), 0, inicio)
    return(list(coef = numeric(0), sigma2 = sum(e^2) / length(e), n_usadas = length(e), S = sum(e^2)))
  }
  op <- stats::optim(inicial, S, method = "BFGS",
                     control = list(maxit = 2000, reltol = 1e-14))
  nombres <- c(if (p > 0) paste0("phi", 1:p), if (q > 0) paste0("theta", 1:q), if (constante) "mu")
  coef <- setNames(op$par, nombres)
  n_usadas <- n - p
  list(coef = coef, S = op$value, sigma2 = op$value / n_usadas, n_usadas = n_usadas,
       convergencia = op$convergence)
}

verificar_css <- function(z, orden, lambda, constante) {
  w <- diferenciar(boxcox_tr(z, lambda), orden[2])
  propia <- css_propia(w, orden[1], orden[3], constante)
  r <- ajustar_modelo(z, orden, lambda, constante, metodo = "CSS")
  ref <- setNames(r$coeficientes$estimado, r$coeficientes$parametro)[names(propia$coef)]
  data.frame(parametro = c(names(propia$coef), "sigma2"),
             propia = c(unname(propia$coef), propia$sigma2),
             arima_CSS = c(unname(ref), r$sigma2),
             diferencia = c(unname(propia$coef) - unname(ref), propia$sigma2 - r$sigma2),
             stringsAsFactors = FALSE)
}

# ---------------------------------------------------------------------------
# Selección automática como contraste (sección 6d)
# ---------------------------------------------------------------------------

# auto.arima() decide d con una prueba de raíz unitaria (KPSS por defecto, con
# H0: estacionariedad) y compara órdenes con el AICc por defecto. Se corre sobre
# g(Z_t), sin estacionalidad y con búsqueda completa.
contraste_auto <- function(z, lambda, ic = "aicc", test = "kpss") {
  g <- boxcox_tr(z, lambda)
  fit <- forecast::auto.arima(g, d = NA, max.p = 5, max.q = 5, seasonal = FALSE,
                              ic = ic, test = test, stepwise = FALSE,
                              approximation = FALSE, allowdrift = TRUE, allowmean = TRUE)
  ord <- forecast::arimaorder(fit)
  list(modelo = fit, orden = unname(ord[c("p", "d", "q")]),
       deriva = "drift" %in% names(fit$coef) || "intercept" %in% names(fit$coef),
       etiqueta = sprintf("ARIMA(%d,%d,%d)%s", ord["p"], ord["d"], ord["q"],
                          if ("drift" %in% names(fit$coef) || "intercept" %in% names(fit$coef)) " con constante" else " sin constante"),
       ndiffs_kpss = forecast::ndiffs(g, test = "kpss"),
       ndiffs_adf = forecast::ndiffs(g, test = "adf"),
       argumentos = sprintf("auto.arima(g, d = NA, max.p = 5, max.q = 5, seasonal = FALSE, ic = \"%s\", test = \"%s\", stepwise = FALSE, approximation = FALSE, allowdrift = TRUE)", ic, test))
}