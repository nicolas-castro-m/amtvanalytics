# =====================================================================
# Análisis de Componentes Principales (PCA)
# =====================================================================

# --- Utilidades internas ---------------------------------------------

# Acepta un objeto de prcomp() o el resultado de pca_realized() y
# devuelve siempre el objeto prcomp.
.obtener_prcomp <- function(pca_obj) {
  if (inherits(pca_obj, "prcomp")) {
    return(pca_obj)
  }
  if (is.list(pca_obj) && inherits(pca_obj$prcomp_obj, "prcomp")) {
    return(pca_obj$prcomp_obj)
  }
  stop("`pca_obj` debe ser un objeto de prcomp() o el resultado de pca_realized().",
       call. = FALSE)
}

# Coordenadas de las variables: autovector x desviación estándar del
# componente. Con datos estandarizados equivalen a la correlación entre
# cada variable y cada componente.
.coord_variables <- function(pca) {
  sweep(pca$rotation, 2, pca$sdev[seq_len(ncol(pca$rotation))], "*")
}

.validar_componente <- function(k, pca, nombre) {
  if (length(k) != 1 || is.na(k) || k < 1 || k > ncol(pca$rotation) || k != round(k)) {
    stop(sprintf("`%s` debe ser un n\u00famero entero entre 1 y %d.", nombre, ncol(pca$rotation)),
         call. = FALSE)
  }
  as.integer(k)
}


# --- Funciones exportadas --------------------------------------------

#' Realiza un Análisis de Componentes Principales (PCA)
#'
#' Ejecuta [stats::prcomp()] sobre las variables numéricas de `datos`,
#' centrando siempre y estandarizando si `escala = TRUE`.
#'
#' Las filas con valores faltantes se eliminan con un aviso. Si
#' `escala = TRUE`, las columnas con varianza cero no se pueden
#' estandarizar y la función se detiene indicando cuáles son.
#'
#' @param datos Data frame o matriz con variables numéricas.
#' @param escala Lógico: si `TRUE`, estandariza las variables (PCA sobre
#'   la matriz de correlación).
#' @param n_comp Número de componentes principales a conservar en
#'   `componentes` y `var_exp`. Si es `NULL`, se conservan todos.
#' @return Una lista con:
#'   \item{prcomp_obj}{Objeto original de [stats::prcomp()].}
#'   \item{componentes}{Matriz con las coordenadas de las observaciones en los componentes conservados.}
#'   \item{var_exp}{Proporción de varianza explicada por cada componente conservado.}
#'   \item{var_acum}{Proporción de varianza explicada acumulada.}
#' @examples
#' res <- pca_realized(iris[, 1:4], n_comp = 2)
#' res$var_exp
#' @export
pca_realized <- function(datos, escala = TRUE, n_comp = NULL) {
  if (!is.data.frame(datos) && !is.matrix(datos)) {
    stop("`datos` debe ser un data frame o una matriz.", call. = FALSE)
  }
  datos <- as.data.frame(datos)

  if (ncol(datos) < 2) {
    stop("Se necesitan al menos dos variables para realizar PCA.", call. = FALSE)
  }
  if (!all(vapply(datos, is.numeric, logical(1)))) {
    stop("Las variables deben ser num\u00e9ricas para realizar PCA.", call. = FALSE)
  }

  completas <- stats::complete.cases(datos)
  if (!all(completas)) {
    warning(sprintf("Se eliminaron %d filas con valores faltantes.", sum(!completas)),
            call. = FALSE)
    datos <- datos[completas, , drop = FALSE]
  }
  if (nrow(datos) < 2) {
    stop("Se necesitan al menos dos observaciones completas para realizar PCA.",
         call. = FALSE)
  }

  if (isTRUE(escala)) {
    constantes <- names(datos)[vapply(datos, function(x) stats::var(x) == 0, logical(1))]
    if (length(constantes) > 0) {
      stop("No se pueden estandarizar variables con varianza cero: ",
           paste(constantes, collapse = ", "), call. = FALSE)
    }
  }

  pca <- stats::prcomp(datos, center = TRUE, scale. = escala)
  total <- ncol(pca$x)

  if (is.null(n_comp)) {
    n_comp <- total
  } else {
    if (length(n_comp) != 1 || is.na(n_comp) || n_comp < 1 || n_comp != round(n_comp)) {
      stop("`n_comp` debe ser un n\u00famero entero mayor o igual a 1.", call. = FALSE)
    }
    n_comp <- min(as.integer(n_comp), total)
  }

  var_exp <- pca$sdev^2 / sum(pca$sdev^2)
  names(var_exp) <- colnames(pca$x)

  list(
    prcomp_obj = pca,
    componentes = pca$x[, seq_len(n_comp), drop = FALSE],
    var_exp = var_exp[seq_len(n_comp)],
    var_acum = cumsum(var_exp)[seq_len(n_comp)]
  )
}

#' Obtiene las cargas del PCA (autovectores)
#'
#' Devuelve la matriz `rotation` de [stats::prcomp()]: el peso de cada
#' variable en la combinación lineal que define cada componente.
#'
#' @param pca_obj Objeto de [stats::prcomp()] o resultado de [pca_realized()].
#' @return Matriz de cargas (variables en filas, componentes en columnas).
#' @examples
#' cargas_pca(prcomp(iris[, 1:4], scale. = TRUE))
#' @export
cargas_pca <- function(pca_obj) {
  .obtener_prcomp(pca_obj)$rotation
}

#' Contribución absoluta de las variables a los componentes principales
#'
#' Porcentaje de la varianza de cada componente que aporta cada
#' variable: `100 * carga^2`. Cada columna suma 100. Es la misma medida
#' que `contrib` en FactoMineR y factoextra.
#'
#' @param pca_obj Objeto de [stats::prcomp()] o resultado de [pca_realized()].
#' @return Matriz de contribuciones en porcentaje (variables en filas,
#'   componentes en columnas).
#' @examples
#' contrib_pca(prcomp(iris[, 1:4], scale. = TRUE))
#' @export
contrib_pca <- function(pca_obj) {
  pca <- .obtener_prcomp(pca_obj)
  100 * pca$rotation^2
}

#' Contribución relativa (coseno cuadrado) de las variables
#'
#' Calidad de representación de cada variable en cada componente: la
#' proporción de la varianza de la variable que recoge ese componente.
#' Cada fila suma 1 sobre todos los componentes. Con datos estandarizados
#' es la correlación al cuadrado entre la variable y el componente, la
#' misma medida que `cos2` en FactoMineR y factoextra.
#'
#' @param pca_obj Objeto de [stats::prcomp()] o resultado de [pca_realized()].
#' @return Matriz de cosenos cuadrados (variables en filas, componentes
#'   en columnas), con valores entre 0 y 1.
#' @examples
#' cos2_pca(prcomp(iris[, 1:4], scale. = TRUE))
#' @export
cos2_pca <- function(pca_obj) {
  pca <- .obtener_prcomp(pca_obj)
  coord2 <- .coord_variables(pca)^2
  sweep(coord2, 1, rowSums(coord2), "/")
}

#' Gráfico de las cargas del PCA
#'
#' Dibuja cada variable como una flecha desde el origen según su
#' coordenada en dos componentes. Con datos estandarizados, las flechas
#' quedan dentro del círculo de correlaciones, que también se dibuja.
#'
#' @param pca_obj Objeto de [stats::prcomp()] o resultado de [pca_realized()].
#' @param comp_x Componente del eje X (por defecto 1).
#' @param comp_y Componente del eje Y (por defecto 2).
#' @return Un objeto `ggplot`.
#' @examples
#' graficar_cargas_pca(prcomp(iris[, 1:4], scale. = TRUE))
#' @importFrom rlang .data
#' @export
graficar_cargas_pca <- function(pca_obj, comp_x = 1, comp_y = 2) {
  pca <- .obtener_prcomp(pca_obj)
  if (ncol(pca$rotation) < 2) {
    stop("El PCA debe tener al menos dos componentes para graficar.", call. = FALSE)
  }
  comp_x <- .validar_componente(comp_x, pca, "comp_x")
  comp_y <- .validar_componente(comp_y, pca, "comp_y")

  coord <- .coord_variables(pca)
  df <- data.frame(
    variable = rownames(coord),
    x = coord[, comp_x],
    y = coord[, comp_y],
    stringsAsFactors = FALSE
  )

  var_exp <- 100 * pca$sdev^2 / sum(pca$sdev^2)
  estandarizado <- !isFALSE(pca$scale)

  g <- ggplot2::ggplot(df, ggplot2::aes(x = .data$x, y = .data$y))

  if (estandarizado) {
    angulo <- seq(0, 2 * pi, length.out = 200)
    circulo <- data.frame(x = cos(angulo), y = sin(angulo))
    g <- g + ggplot2::geom_path(data = circulo, ggplot2::aes(x = .data$x, y = .data$y),
                                color = "gray70")
  }

  g +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "gray60") +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "gray60") +
    ggplot2::geom_segment(ggplot2::aes(x = 0, y = 0, xend = .data$x, yend = .data$y),
                          arrow = grid::arrow(length = grid::unit(0.2, "cm")),
                          color = "steelblue") +
    ggplot2::geom_text(ggplot2::aes(label = .data$variable),
                       vjust = ifelse(df$y >= 0, -0.6, 1.4), size = 4) +
    ggplot2::coord_equal() +
    ggplot2::labs(
      title = "Cargas de las variables",
      x = sprintf("Componente %d (%.1f%%)", comp_x, var_exp[comp_x]),
      y = sprintf("Componente %d (%.1f%%)", comp_y, var_exp[comp_y])
    ) +
    ggplot2::theme_minimal()
}

#' Gráfico de sedimentación (scree plot)
#'
#' Barras con la proporción de varianza explicada por cada componente y
#' una línea con la varianza acumulada.
#'
#' @param pca_obj Objeto de [stats::prcomp()] o resultado de [pca_realized()].
#' @param n_comp Número de componentes a mostrar. Si es `NULL`, todos.
#' @return Un objeto `ggplot`.
#' @examples
#' graficar_scree_pca(prcomp(iris[, 1:4], scale. = TRUE))
#' @importFrom rlang .data
#' @export
graficar_scree_pca <- function(pca_obj, n_comp = NULL) {
  pca <- .obtener_prcomp(pca_obj)
  var_exp <- pca$sdev^2 / sum(pca$sdev^2)
  k <- if (is.null(n_comp)) length(var_exp) else min(as.integer(n_comp), length(var_exp))

  df <- data.frame(
    componente = seq_len(k),
    varianza = var_exp[seq_len(k)],
    acumulada = cumsum(var_exp)[seq_len(k)]
  )

  ggplot2::ggplot(df, ggplot2::aes(x = .data$componente)) +
    ggplot2::geom_col(ggplot2::aes(y = .data$varianza), fill = "skyblue") +
    ggplot2::geom_line(ggplot2::aes(y = .data$acumulada), color = "red", linewidth = 1) +
    ggplot2::geom_point(ggplot2::aes(y = .data$acumulada), color = "red", size = 3) +
    ggplot2::scale_x_continuous(breaks = df$componente) +
    ggplot2::scale_y_continuous(labels = function(v) paste0(round(100 * v), "%"),
                                limits = c(0, 1)) +
    ggplot2::labs(
      title = "Varianza explicada por componente",
      subtitle = "Barras: por componente. L\u00ednea: acumulada.",
      x = "Componente principal",
      y = "Varianza explicada"
    ) +
    ggplot2::theme_minimal()
}

#' Análisis completo de Componentes Principales (PCA)
#'
#' Ejecuta [pca_realized()] y calcula cargas, contribuciones y cosenos
#' cuadrados. Los gráficos se devuelven en la lista y, si
#' `graficar = TRUE`, también se muestran.
#'
#' @param datos Data frame o matriz con variables numéricas.
#' @param escala Lógico: si `TRUE`, estandariza las variables.
#' @param n_comp Número de componentes a conservar (opcional).
#' @param graficar Lógico: si `TRUE`, muestra el gráfico de cargas y el
#'   de sedimentación.
#' @return Una lista con:
#'   \item{resumen}{Tabla de importancia de los componentes conservados (desviación estándar, proporción y proporción acumulada).}
#'   \item{componentes}{Coordenadas de las observaciones.}
#'   \item{var_exp}{Proporción de varianza explicada.}
#'   \item{var_acum}{Proporción acumulada.}
#'   \item{cargas}{Resultado de [cargas_pca()].}
#'   \item{contribucion_absoluta}{Resultado de [contrib_pca()], en porcentaje.}
#'   \item{contribucion_relativa}{Resultado de [cos2_pca()].}
#'   \item{graficos}{Lista con `cargas` y `scree` (objetos `ggplot`).}
#'   \item{prcomp_obj}{Objeto original de [stats::prcomp()].}
#' @examples
#' res <- analisis_pca_completo(iris[, 1:4], n_comp = 2, graficar = FALSE)
#' res$resumen
#' @export
analisis_pca_completo <- function(datos, escala = TRUE, n_comp = NULL, graficar = TRUE) {
  res <- pca_realized(datos, escala = escala, n_comp = n_comp)
  pca <- res$prcomp_obj
  k <- ncol(res$componentes)

  importancia <- summary(pca)$importance[, seq_len(k), drop = FALSE]

  graficos <- list(scree = graficar_scree_pca(pca, n_comp = k))
  if (ncol(pca$rotation) >= 2) {
    graficos$cargas <- graficar_cargas_pca(pca)
  }

  if (isTRUE(graficar)) {
    for (g in graficos) print(g)
  }

  invisible(list(
    resumen = importancia,
    componentes = res$componentes,
    var_exp = res$var_exp,
    var_acum = res$var_acum,
    cargas = cargas_pca(pca),
    contribucion_absoluta = contrib_pca(pca),
    contribucion_relativa = cos2_pca(pca),
    graficos = graficos,
    prcomp_obj = pca
  ))
}
