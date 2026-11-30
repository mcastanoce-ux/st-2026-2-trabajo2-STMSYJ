# [st-2026-2-trabajo2-STMSYJ](https://github.com/mcastanoce-ux/st-2026-2-trabajo2-STMSYJ) · Equipo STMSYJ

Trabajo 2 de Series de Tiempo (Estadística, UNAL Medellín, 2026-2): escala, orden de integración, identificación, estimación y validación de modelos ARIMA para las tres series de Minera Cerro Bermejo.

## Integrantes y lo que hizo cada una

| Integrante | Usuario de GitHub | Lo que hizo |
|---|---|---|
| Mariana Castaño Celis | `mcastanoce-ux` | Estructura del repositorio y carpetas; lectura y ficha de las series (sección 2); escala y perfil de λ con su verificación (sección 3); `R/00-lectura.R` y `R/01-transformacion.R`. |
| Sarah Catalina Criollo García | `Sarah-Cr1ollo` | Orden de integración con la ADF propia y su verificación (sección 4); identificación con ACF, PACF y EACF propia y su verificación (sección 5); `R/02-integracion.R` y `R/03-identificacion.R`. |
| Sofía Cadavid Rueda | `Sofia-Cadavid-Rueda` | Estimación y selección (sección 6) y validación (sección 7), con la CSS propia y la Ljung-Box propia y sus verificaciones; `R/04-modelos.R`, `R/05-validacion.R`; organización del informe por pestañas; diapositivas; este README. |

## Qué contiene el repositorio

| Archivo | Contenido | Autor |
|---|---|---|
| `README.md` | Este documento | Sofía Cadavid |
| `.gitignore` | Excluye `.Rhistory`, `.RData`, `.Rproj.user` y archivos temporales | Mariana Castaño |
| `datos/STMSYJ-serie-1.csv`, `-2.csv`, `-3.csv` | Las tres series, tal como se entregaron | Profesor (sin modificar) |
| `R/00-lectura.R` | `metadatos_series()`, `leer_serie()`, `ficha_serie()` | Mariana Castaño |
| `R/01-transformacion.R` | `boxcox_tr()`, `boxcox_inv()`, `sd_nivel()`, `loglik_ar1_exacta()`, `perfil_lambda()`, `elegir_lambda()`, `verificar_perfil()`, gráficos de la sección 3 | Mariana Castaño |
| `R/02-integracion.R` | `diferenciar()`, `tabla_diferencias()`, `adf_propia()`, `prueba_df()`, `estrategia_df()`, `verificar_adf()`, `prueba_media_sw()`, `elegir_K()` | Sarah Criollo y Mariana Castaño |
| `R/03-identificacion.R` | `elegir_m()`, `funciones_muestrales()`, `graficar_acf_pacf()`, `eacf_propia()`, `verificar_eacf()`, `vertices_eacf()` | Sarah Criollo y Mariana Castaño |
| `R/04-modelos.R` | `ajustar_modelo()` (contrato del enunciado), `ecuacion_modelo()`, `criterios()`, `comparar_metodos()`, `css_propia()`, `verificar_css()`, `contraste_auto()` | Sofía Cadavid |
| `R/05-validacion.R` | `raices_modelo()`, `prueba_ultimo_coef()`, `correlaciones_estimadores()`, `ljung_box()`, `verificar_ljung_box()`, `normalidad()`, `sobreajuste()`, `resumen_validacion()`, gráficos de residuos | Sofía Cadavid |
| `analisis/correr-todo.R` | Carga `R/` y corre las tres series en orden; guarda las figuras en `figs/` y `sesion-info.txt` | Sarah Criollo, Mariana Castaño y Sofía Cadavid |
| `informe/informe.qmd`, `informe/informe.html` | Informe y su versión renderizada | Las tres |
| `exposicion/STMSYJ.pdf` | Las siete diapositivas de la sección 8 | Sofía Cadavid |
| `figs/` | Figuras `serieN-*.png`, se generan al correr `correr-todo.R` | Generado por el código |
| `sesion-info.txt` | Salida de `sessionInfo()` de la máquina en la que se cerró la entrega | Generado por el código |

No se reutilizaron funciones del Trabajo 1 ni de las tareas.

## Cómo se corre

**Paquetes** (R 4.3.2 o posterior). Las versiones exactas con las que se cerró la entrega están en `sesion-info.txt`.

```r
install.packages(c("urca", "TSA", "forecast", "tseries", "knitr", "rmarkdown"))
```

| Paquete | Versión | Para qué |
|---|---|---|
| `urca` | 1.3-4 | Valores críticos y valor p de Dickey y Fuller; verificación de la ADF propia |
| `TSA` | 1.3.1 | Verificación de la EACF propia |
| `forecast` | ver `sesion-info.txt` | `auto.arima()` y `ndiffs()` como contraste (sección 6.4) |
| `tseries` | ver `sesion-info.txt` | Verificación de Jarque y Bera |
| `knitr`, `rmarkdown` | 1.52, 2.32 | Renderizar el informe (con Quarto) |

**Comandos**, desde la raíz del repositorio:

```r
source("analisis/correr-todo.R", encoding = "UTF-8")   # corre las tres series y llena figs/
```

```bash
quarto render informe/informe.qmd                       # genera informe/informe.html
```

**Tiempo de ejecución observado:** unos 20 segundos para `correr-todo.R` (el script imprime el tiempo al final) y menos de un minuto para renderizar el informe.

## Resumen de resultados

AIC y SBC con la regla del curso sobre una muestra común de N residuos (sección 6.3); valor p de Ljung y Box con m − p − q grados de libertad (sección 7.3).

| Serie | λ | Diferencias | Constante | Modelo elegido | σ̂²ₐ | AIC | SBC | Valor p Ljung–Box |
|---|---|---|---|---|---|---|---|---|
| 1. Estéril acumulado (Mt) | 1 | 2 | no | ARIMA(0,2,1) | 0,001424 | −607,15 | −604,62 | 0,871 (m = 23) |
| 2. Precio de la acción (COP) | 0 (ln) | 1 | sí | ARIMA(0,1,0) | 0,000856 | −1395,90 | −1392,62 | 0,192 (m = 24) |
| 3. Costo de extracción (USD/t) | 1 | 1 | sí | ARIMA(3,1,0) | 0,2338 | −192,68 | −180,91 | 0,853 (m = 24) |

## Tabla de herramientas

Funciones de paquete que intervienen en una decisión del análisis. Las funciones de R base (`optim()`, `optimize()`, `uniroot()`, `lm()`, `polyroot()`, `qr()`) solo se usan dentro de las implementaciones propias.

| Función | Qué calcula | Argumentos que fijó el equipo | Valores por defecto que afectan el resultado | Alternativa descartada | Cómo se verificó |
|---|---|---|---|---|---|
| `stats::arima()` | Estimación de cada ARMA por máxima verosimilitud exacta (y CSS en 6.2) | Se ajusta sobre $W_t$ con `order = c(p, 0, q)`, `include.mean = constante`, `method = "ML"` o `"CSS"`, `optim.control = list(maxit = 1000)` | `transform.pars = TRUE` (fuerza estacionariedad); en CSS, `n.cond = p` | `arima(z, order = c(p, d, q))`, porque con d ≥ 1 ignora la constante | La CSS propia con `optim()` reproduce `method = "CSS"` (sección 6.2); el perfil propio reproduce su log-verosimilitud (sección 3.2) |
| `stats::acf()`, `stats::pacf()` | ACF y PACF muestrales de $W_t$ y de los residuos | `lag.max = m`, con $m = \min(\lfloor n/4\rfloor, 24)$; `plot = FALSE` | `demean = TRUE` | — | `acf_k()` propia da el mismo $r_k$ |
| `urca::ur.df()` | Valores críticos de Dickey y Fuller para la especificación y el tamaño de muestra | `type` (`"trend"`, `"drift"`, `"none"`) y `lags = p` elegidos por el equipo, `selectlags = "Fixed"` | — | `selectlags = "BIC"`: nunca prueba p = 0 y reestima en la muestra común | Mismo $\hat\gamma$ y $\hat\tau$ que la ADF propia (sección 4.2) |
| `urca::punitroot()` | Valor p aproximado de MacKinnon (1996) | `statistic = "t"`, `trend` según la especificación, `N = n_ef` | — | Valor p de una t de Student | Coherente con la decisión por valor crítico en todas las pruebas |
| `TSA::eacf()` | Tabla EACF de referencia | `ar.max = 7`, `ma.max = 13` | Umbral $2/\sqrt{n-k-q-1}$ | — | Solo se usa para verificar la EACF propia: mismos valores y símbolos (sección 5.1) |
| `stats::Box.test()` | Ljung y Box de referencia | `type = "Ljung-Box"`, `lag = m`, `fitdf = p + q` | `fitdf = 0` si no se fija | `type = "Box-Pierce"` | Solo se usa para verificar la Ljung-Box propia: mismo Q (sección 7.3) |
| `tseries::jarque.bera.test()` | Jarque y Bera de referencia | Residuos del modelo elegido | — | Shapiro-Wilk | Mismo JB que el cálculo propio (sección 7.4) |
| `stats::AIC()`, `stats::BIC()` | AIC y SBC sobre la verosimilitud exacta en el sobreajuste | Objeto de `arima()` | Cuentan σ² como parámetro | Para comparar candidatos se usó la regla del curso (`criterios()`) | Ordenan los candidatos igual que la regla del curso |
| `forecast::auto.arima()` | Selección automática, **solo como contraste** después de la identificación propia | `d = NA`, `max.p = 5`, `max.q = 5`, `seasonal = FALSE`, `ic = "aicc"`, `test = "kpss"`, `stepwise = FALSE`, `approximation = FALSE`, `allowdrift = TRUE` | `max.order = 5` (p + q ≤ 5); KPSS para decidir d | Búsqueda por pasos (`stepwise = TRUE`) | Llega al mismo modelo en las tres series (sección 6.4) |
| `forecast::ndiffs()` | Número de diferencias según KPSS y ADF | `test = "kpss"` y `test = "adf"` | `alpha = 0.05` | — | Coincide con el d de la estrategia secuencial de Dickey y Fuller |

## Implementación propia

Piezas que el equipo presenta para el bono, escritas en R base, cada una con su bloque de verificación en el informe.

| Pieza propia | Archivo | Verificación (contraste) | Dónde está la verificación |
|---|---|---|---|
| Regresión de Dickey y Fuller aumentada con selección de rezagos | `R/02-integracion.R`: `adf_propia()` | `urca::ur.df()` con la misma especificación y los mismos rezagos | Informe, sección 4.2, pestaña «Verificación» |
| Perfil de log-verosimilitud de λ con el jacobiano | `R/01-transformacion.R`: `loglik_ar1_exacta()`, `perfil_lambda()` | Log-verosimilitud de `arima()` más el jacobiano en λ = 0; 0,5; 1 | Informe, sección 3.2, pestaña «Verificación» |
| Estimación por mínimos cuadrados condicionales con `optim()` | `R/04-modelos.R`: `css_propia()`, `verificar_css()` | `arima(..., method = "CSS")` en todos los candidatos | Informe, sección 6.2, pestaña «Verificación» |
| Tabla EACF a partir de regresiones iteradas | `R/03-identificacion.R`: `eacf_propia()`, `verificar_eacf()` | `TSA::eacf()` | Informe, sección 5.1, pestaña «Verificación» |
| Prueba de Ljung y Box con m − p − q grados de libertad | `R/05-validacion.R`: `ljung_box()`, `verificar_ljung_box()` | `Box.test(..., type = "Ljung-Box", fitdf = p + q)` con el mismo m | Informe, sección 7.3, pestaña «Verificación» |

## Declaración de uso de IA

Se usó Claude (Anthropic) como asistente durante el trabajo.

- **Lo que se pidió:** contextualizar el enunciado y revisar los resultados de las secciones 2 a 5; escribir el código de `R/04-modelos.R` y `R/05-validacion.R` y las llamadas correspondientes en `analisis/correr-todo.R`; los bloques de código del informe para las secciones 6 y 7; reorganizar la presentación del informe en pestañas por serie.
- **Lo que se verificó por cuenta propia:** se corrió `correr-todo.R` y se renderizó el informe en la máquina de una integrante; se compararon los resultados con los cálculos de las secciones previas; se revisó que los signos de los coeficientes MA estuvieran en la notación del curso, que cada prueba tuviera sus seis elementos y que las verificaciones propias coincidieran con las funciones de paquete; las lecturas de las secciones 6.1 a 7.3 las escribió el equipo, y las de 7.4 a 7.6 se revisaron contra las tablas del informe.