# 05-validacion.R
# Validación del modelo (sección 7): raices_modelo(), ljung_box(), sobreajuste(),
# prueba t del último coeficiente, correlaciones de los estimadores, normalidad
# de los residuos y el ciclo completo con todos los candidatos.
# Recibe salidas de ajustar_modelo() (R/04-modelos.R), en la notación del curso.

# ---------------------------------------------------------------------------
# 7a. Raíces de phi(B) y theta(B)
# ---------------------------------------------------------------------------

# phi(B) = 1 - phi1 B - ... - phip B^p ; theta(B) = 1 - theta1 B - ... - thetaq B^q.
# Estacionario/invertible si todas las raíces tienen módulo > 1.
raices_modelo <- function(aj) {
  una <- function(coef, nombre) {
    if (length(coef) == 0) return(NULL)
    r <- polyroot(c(1, -coef))
    data.frame(polinomio = nombre, raiz_real = Re(r), raiz_imag = Im(r),
               modulo = Mod(r), fuera_del_circulo = Mod(r) > 1,
               stringsAsFactors = FALSE)
  }
  out <- rbind(una(aj$phi, "phi(B)"), una(aj$theta, "theta(B)"))
  if (is.null(out)) out <- data.frame(polinomio = character(0), raiz_real = numeric(0),
                                      raiz_imag = numeric(0), modulo = numeric(0),
                                      fuera_del_circulo = logical(0))
  out
}

# ---------------------------------------------------------------------------
# 7b. Prueba t del último coeficiente de cada parte y correlaciones
# ---------------------------------------------------------------------------

# H0: coeficiente = 0. t = estimado / ee, aproximadamente N(0, 1) bajo H0
# (teoría asintótica de máxima verosimilitud); se reporta también t de Student
# con n - k grados de libertad, k = número de parámetros de la media.
prueba_ultimo_coef <- function(aj, nivel = 0.05) {
  p <- aj$orden[1]; q <- aj$orden[3]
  objetivo <- c(if (p > 0) paste0("phi", p), if (q > 0) paste0("theta", q))
  if (length(objetivo) == 0) return(NULL)
  b <- aj$coeficientes
  k <- nrow(b); n <- aj$n
  do.call(rbind, lapply(objetivo, function(nm) {
    f <- b[b$parametro == nm, ]
    data.frame(parametro = nm, estimado = f$estimado, ee = f$ee, t = f$t,
               vc_normal = stats::qnorm(1 - nivel / 2),
               valor_p_normal = 2 * stats::pnorm(-abs(f$t)),
               gl_t = n - k, vc_t = stats::qt(1 - nivel / 2, n - k),
               valor_p_t = 2 * stats::pt(-abs(f$t), n - k),
               rechaza = abs(f$t) > stats::qnorm(1 - nivel / 2),
               stringsAsFactors = FALSE)
  }))
}

correlaciones_estimadores <- function(aj) {
  if (nrow(aj$vcov) == 0) return(NULL)
  stats::cov2cor(aj$vcov)
}

# ---------------------------------------------------------------------------
# 7c. Prueba de Ljung y Box (pieza propia, con verificación)
# ---------------------------------------------------------------------------

# Q = n (n + 2) sum_{k=1}^{m} r_k^2 / (n - k) ~ chi2(m - p - q) bajo H0: ruido blanco.
ljung_box <- function(e, m, p = 0, q = 0, nivel = 0.05) {
  n <- length(e)
  r <- vapply(1:m, function(k) acf_k(e, k), numeric(1))
  Q <- n * (n + 2) * sum(r^2 / (n - (1:m)))
  gl <- m - p - q
  if (gl < 1) stop("m debe ser mayor que p + q")
  vc <- stats::qchisq(1 - nivel, gl)
  data.frame(m = m, n = n, Q = Q, gl = gl, vc = vc,
             valor_p = stats::pchisq(Q, gl, lower.tail = FALSE), rechaza = Q > vc)
}

verificar_ljung_box <- function(e, m, p = 0, q = 0) {
  propia <- ljung_box(e, m, p, q)
  ref <- stats::Box.test(e, lag = m, type = "Ljung-Box", fitdf = p + q)
  data.frame(m = m, gl = propia$gl, Q_propia = propia$Q, Q_Box.test = unname(ref$statistic),
             p_propia = propia$valor_p, p_Box.test = ref$p.value,
             diferencia_Q = propia$Q - unname(ref$statistic))
}

# Ljung-Box para varios m, para ver que la decisión no depende de un m particular.
ljung_box_varios <- function(e, ms, p = 0, q = 0) {
  do.call(rbind, lapply(ms[ms > p + q], function(m) ljung_box(e, m, p, q)))
}

# ---------------------------------------------------------------------------
# 7d. Normalidad de los residuos
# ---------------------------------------------------------------------------

# Asimetría y curtosis con momentos muestrales; JB = n/6 [A^2 + (K - 3)^2 / 4] ~ chi2(2).
normalidad <- function(e, nivel = 0.05) {
  n <- length(e); x <- e - mean(e)
  m2 <- mean(x^2)
  A <- mean(x^3) / m2^1.5
  K <- mean(x^4) / m2^2
  JB <- n / 6 * (A^2 + (K - 3)^2 / 4)
  ref <- tseries::jarque.bera.test(e)
  data.frame(n = n, asimetria = A, curtosis = K, exceso_curtosis = K - 3,
             JB = JB, gl = 2, vc = stats::qchisq(1 - nivel, 2),
             valor_p = stats::pchisq(JB, 2, lower.tail = FALSE),
             JB_tseries = unname(ref$statistic), rechaza = JB > stats::qchisq(1 - nivel, 2))
}

# ---------------------------------------------------------------------------
# 7e. Sobreajuste
# ---------------------------------------------------------------------------

# Ajusta el modelo con un AR más y, por separado, con un MA más, y prueba el
# coeficiente nuevo (el último de la parte ampliada).
sobreajuste <- function(z, aj) {
  o <- aj$orden
  extras <- list(c(o[1] + 1, o[2], o[3]), c(o[1], o[2], o[3] + 1))
  partes <- c("AR", "MA")
  do.call(rbind, lapply(1:2, function(i) {
    oe <- extras[[i]]
    a <- ajustar_modelo(z, oe, aj$lambda, aj$constante, aj$tendencia, metodo = "ML")
    nm <- if (partes[i] == "AR") paste0("phi", oe[1]) else paste0("theta", oe[3])
    f <- a$coeficientes[a$coeficientes$parametro == nm, ]
    data.frame(ampliacion = paste0("+1 ", partes[i]), modelo = a$etiqueta,
               coef_nuevo = nm, estimado = f$estimado, ee = f$ee, t = f$t,
               valor_p = f$valor_p, rechaza = abs(f$t) > stats::qnorm(0.975),
               AIC_R = stats::AIC(a$modelo), BIC_R = stats::BIC(a$modelo),
               AIC_R_elegido = stats::AIC(aj$modelo), BIC_R_elegido = stats::BIC(aj$modelo),
               stringsAsFactors = FALSE)
  }))
}

# ---------------------------------------------------------------------------
# 7f. El ciclo completo: todos los candidatos pasan por los chequeos
# ---------------------------------------------------------------------------

resumen_validacion <- function(ajustes, m) {
  do.call(rbind, lapply(ajustes, function(a) {
    p <- a$orden[1]; q <- a$orden[3]
    rr <- raices_modelo(a)
    ut <- prueba_ultimo_coef(a)
    lb <- ljung_box(a$residuos, m, p, q)
    nm <- normalidad(a$residuos)
    mod_min <- function(pol) {
      x <- rr$modulo[rr$polinomio == pol]
      if (length(x) == 0) NA_real_ else min(x)
    }
    data.frame(modelo = a$etiqueta,
               min_mod_phi = mod_min("phi(B)"), min_mod_theta = mod_min("theta(B)"),
               p_ultimo_AR = if (!is.null(ut) && p > 0) ut$valor_p_normal[ut$parametro == paste0("phi", p)] else NA_real_,
               p_ultimo_MA = if (!is.null(ut) && q > 0) ut$valor_p_normal[ut$parametro == paste0("theta", q)] else NA_real_,
               Q_LB = lb$Q, gl_LB = lb$gl, p_LB = lb$valor_p,
               JB = nm$JB, p_JB = nm$valor_p, stringsAsFactors = FALSE)
  }))
}

# ---------------------------------------------------------------------------
# Gráficos de residuos
# ---------------------------------------------------------------------------

# Residuos en el tiempo (arriba) y su ACF y PACF con bandas (abajo).
# Con qq = TRUE agrega el gráfico cuantil-cuantil como cuarto panel.
graficar_residuos <- function(aj, fechas, meta, m, qq = FALSE) {
  e <- aj$residuos
  f <- fechas[(length(fechas) - length(e) + 1):length(fechas)]
  fm <- funciones_muestrales(e, m)
  if (qq) graphics::layout(matrix(1:4, 2, byrow = TRUE)) else graphics::layout(matrix(c(1, 1, 2, 3), 2, byrow = TRUE))
  op <- graphics::par(mar = c(4.5, 4.5, 3, 1), oma = c(2, 0, 0, 0))
  on.exit({ graphics::par(op); graphics::layout(1) })
  graphics::plot(f, e, type = "l", col = "#1f4e79", xlab = "Fecha", ylab = expression(hat(a)[t]),
                 main = sprintf("Residuos de %s", aj$etiqueta), cex.main = 0.9)
  graphics::abline(h = 0, col = "grey50")
  graphics::abline(h = c(-2, 2) * sqrt(aj$sigma2), lty = 2, col = "#c0392b")
  yl <- range(c(-0.3, 0.3, fm$r, fm$phi_kk))
  graphics::plot(fm$k, fm$r, type = "h", lwd = 2, ylim = yl, xlab = "Rezago k",
                 ylab = expression(r[k]), main = "ACF de los residuos", cex.main = 0.9)
  graphics::abline(h = 0)
  graphics::abline(h = c(-1, 1) * fm$banda_rb[1], lty = 2, col = "#c0392b")
  graphics::plot(fm$k, fm$phi_kk, type = "h", lwd = 2, ylim = yl, xlab = "Rezago k",
                 ylab = expression(hat(phi)[kk]), main = "PACF de los residuos", cex.main = 0.9)
  graphics::abline(h = 0)
  graphics::abline(h = c(-1, 1) * fm$banda_rb[1], lty = 2, col = "#c0392b")
  if (qq) graficar_qq_panel(e)
  graphics::mtext(sprintf("Serie %d: n = %d residuos; bandas ±1,96/√n en ACF y PACF; ±2σ̂ en el gráfico en el tiempo.",
                          meta$serie, length(e)),
                  side = 1, outer = TRUE, line = 0.5, cex = 0.75, adj = 0)
}

graficar_qq_panel <- function(e) {
  stats::qqnorm(e, main = "Gráfico cuantil-cuantil normal", cex.main = 0.9,
                pch = 19, cex = 0.6, col = "#1f4e79",
                xlab = "Cuantiles teóricos", ylab = "Cuantiles muestrales")
  stats::qqline(e, col = "#c0392b", lwd = 2)
}

# Gráfico cuantil-cuantil (izquierda) e histograma con la densidad normal (derecha).
graficar_normalidad <- function(aj, meta) {
  e <- aj$residuos
  op <- graphics::par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1), oma = c(2, 0, 0, 0))
  on.exit(graphics::par(op))
  graficar_qq_panel(e)
  s <- stats::sd(e)
  h <- graphics::hist(e, breaks = "FD", plot = FALSE)
  xs <- seq(min(e), max(e), length.out = 200)
  graphics::hist(e, breaks = "FD", freq = FALSE, col = "grey85", border = "white",
                 ylim = c(0, max(h$density, stats::dnorm(0, 0, s)) * 1.05),
                 main = "Histograma de los residuos", cex.main = 0.9,
                 xlab = expression(hat(a)[t]), ylab = "Densidad")
  graphics::lines(xs, stats::dnorm(xs, mean(e), s), col = "#c0392b", lwd = 2)
  graphics::mtext(sprintf("Serie %d, %s: n = %d residuos; curva roja: densidad normal con la media y la DE de los residuos.",
                          meta$serie, aj$etiqueta, length(e)),
                  side = 1, outer = TRUE, line = 0.5, cex = 0.75, adj = 0)
}