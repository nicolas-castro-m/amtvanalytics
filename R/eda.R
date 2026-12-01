# =====================================================================
# Análisis exploratorio de datos (EDA)
# =====================================================================

# --- Utilidades internas ---------------------------------------------

.validar_df <- function(data, nombre = "data") {
  if (is.matrix(data)) data <- as.data.frame(data)
  if (!is.data.frame(data)) {
    stop(sprintf("`%s` debe ser un data frame.", nombre), call. = FALSE)
  }
  if (nrow(data) == 0) {
    stop(sprintf("`%s` no tiene filas.", nombre), call. = FALSE)
  }
  data
}

.columnas_numericas <- function(data) {
  data[vapply(data, is.numeric, logical(1))]
}

.columnas_categoricas <- function(data) {
  data[vapply(data, function(x) is.factor(x) || is.character(x) || is.logical(x),
              logical(1))]
}

# Ancho de clase de Freedman-Diaconis; si el rango intercuartílico es 0,
# se usa la regla de Sturges.
.ancho_clase <- function(x) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < 2) return(1)
  rango <- diff(range(x))
  if (rango == 0) return(1)
  ancho <- 2 * stats::IQR(x) / n^(1 / 3)
  if (ancho <= 0) ancho <- rango / grDevices::nclass.Sturges(x)
  ancho
}

# Muestra determinista de hasta `max_n` valores (sin alterar la semilla
# aleatoria del usuario).
.submuestra <- function(x, max_n = 5000) {
  if (length(x) <= max_n) return(x)
  x[unique(round(seq(1, length(x), length.out = max_n)))]
}


# --- Funciones exportadas --------------------------------------------

#' Histogramas de las variables numéricas
#'
#' Crea un histograma por cada variable numérica. El ancho de las clases
#' se calcula para cada variable con la regla de Freedman-Diaconis, así
#' que funciona igual con valores pequeños o grandes.
#'
#' @param data Data frame a analizar.
#' @param bins Número fijo de clases para todos los histogramas. Si es
#'   `NULL` (por defecto), se calcula el ancho para cada variable.
#' @return Lista nombrada de objetos `ggplot`, uno por variable numérica.
#'   Lista vacía si no hay variables numéricas.
#' @examples
#' graficos <- generar_histogramas(iris)
#' graficos$Sepal.Length
#' @importFrom rlang .data
#' @export
generar_histogramas <- function(data, bins = NULL) {
  data <- .validar_df(data)
  numericas <- .columnas_numericas(data)

  if (ncol(numericas) == 0) {
    message("No hay variables num\u00e9ricas para graficar.")
    return(list())
  }

  graficos <- lapply(names(numericas), function(var) {
    valores <- numericas[[var]]
    capa <- if (is.null(bins)) {
      ggplot2::geom_histogram(binwidth = .ancho_clase(valores), fill = "steelblue",
                              alpha = 0.8, color = "white", na.rm = TRUE)
    } else {
      ggplot2::geom_histogram(bins = bins, fill = "steelblue",
                              alpha = 0.8, color = "white", na.rm = TRUE)
    }
    ggplot2::ggplot(numericas, ggplot2::aes(x = .data[[var]])) +
      capa +
      ggplot2::labs(title = paste("Histograma de", var), x = var, y = "Frecuencia") +
      ggplot2::theme_minimal()
  })
  names(graficos) <- names(numericas)
  graficos
}

#' Gráficos de barras de las variables categóricas
#'
#' Crea un gráfico de barras por cada variable de tipo factor, texto o
#' lógica, con la frecuencia de cada categoría.
#'
#' @param data Data frame a analizar.
#' @return Lista nombrada de objetos `ggplot`. Lista vacía si no hay
#'   variables categóricas.
#' @examples
#' generar_barras(iris)$Species
#' @importFrom rlang .data
#' @export
generar_barras <- function(data) {
  data <- .validar_df(data)
  categoricas <- .columnas_categoricas(data)

  if (ncol(categoricas) == 0) {
    return(list())
  }

  graficos <- lapply(names(categoricas), function(var) {
    ggplot2::ggplot(categoricas, ggplot2::aes(x = .data[[var]])) +
      ggplot2::geom_bar(fill = "steelblue") +
      ggplot2::labs(title = paste("Distribuci\u00f3n de", var), x = var, y = "Frecuencia") +
      ggplot2::theme_minimal()
  })
  names(graficos) <- names(categoricas)
  graficos
}

#' Análisis exploratorio del conjunto de datos
#'
#' Muestra la estructura del conjunto de datos, un resumen estadístico de
#' las variables numéricas, los valores faltantes por variable y, si
#' `graficar = TRUE`, histogramas de las numéricas y barras de las
#' categóricas.
#'
#' @param datos Data frame a analizar.
#' @param graficar Lógico: si `TRUE`, muestra los gráficos.
#' @return De forma invisible, una lista con:
#'   \item{resumen}{Resumen de las variables numéricas (`summary()`), o `NULL` si no hay.}
#'   \item{faltantes}{Número de valores faltantes por variable.}
#'   \item{histogramas}{Resultado de [generar_histogramas()].}
#'   \item{barras}{Resultado de [generar_barras()].}
#' @examples
#' res <- eda_analysis(iris, graficar = FALSE)
#' res$faltantes
#' @export
eda_analysis <- function(datos, graficar = TRUE) {
  datos <- .validar_df(datos, "datos")
  numericas <- .columnas_numericas(datos)

  cat("\nEstructura del conjunto de datos:\n")
  utils::str(datos)

  resumen <- NULL
  if (ncol(numericas) > 0) {
    cat("\nResumen estad\u00edstico de las variables num\u00e9ricas:\n")
    resumen <- summary(numericas)
    print(resumen)
  } else {
    cat("\nNo hay variables num\u00e9ricas.\n")
  }

  cat("\nValores faltantes por variable:\n")
  faltantes <- colSums(is.na(datos))
  print(faltantes)

  histogramas <- generar_histogramas(datos)
  barras <- generar_barras(datos)

  if (isTRUE(graficar)) {
    for (g in c(histogramas, barras)) print(g)
  }

  invisible(list(
    resumen = resumen,
    faltantes = faltantes,
    histogramas = histogramas,
    barras = barras
  ))
}

#' Matriz de correlación entre variables numéricas
#'
#' Calcula y grafica la matriz de correlación. Si no se indica `metodo`,
#' se elige así:
#' * **Pearson** si todas las variables pasan la prueba de normalidad de
#'   Shapiro-Wilk (p > 0.05). Con más de 5000 datos se usa una muestra de
#'   5000, que es el máximo que admite la prueba.
#' * **Kendall** si alguna variable no es normal y tiene valores repetidos
#'   (empates), y hay como máximo `max_kendall` filas.
#' * **Spearman** en los demás casos.
#'
#' Los valores faltantes se manejan por pares de variables. Las variables
#' constantes se excluyen con un aviso, porque su correlación no está
#' definida.
#'
#' @param data Data frame a analizar.
#' @param metodo `"pearson"`, `"kendall"` o `"spearman"`. Si es `NULL`, se
#'   elige automáticamente.
#' @param graficar Lógico: si `TRUE`, dibuja la matriz con
#'   [corrplot::corrplot()].
#' @param max_kendall Máximo de filas para elegir Kendall automáticamente.
#'   Kendall es lento con muchos datos; por encima de este valor se usa
#'   Spearman, que también maneja empates.
#' @return De forma invisible, una lista con `metodo` (el método usado) y
#'   `matriz` (la matriz de correlación).
#' @examples
#' res <- matriz_correlacion(iris, graficar = FALSE)
#' res$metodo
#' @export
matriz_correlacion <- function(data, metodo = NULL, graficar = TRUE, max_kendall = 2000) {
  data <- .validar_df(data)
  numericas <- .columnas_numericas(data)

  constantes <- vapply(numericas, function(x) {
    x <- x[!is.na(x)]
    length(unique(x)) < 2
  }, logical(1))
  if (any(constantes)) {
    warning("Se excluyen variables constantes o sin datos: ",
            paste(names(numericas)[constantes], collapse = ", "), call. = FALSE)
    numericas <- numericas[!constantes]
  }
  if (ncol(numericas) < 2) {
    stop("Se necesitan al menos dos variables num\u00e9ricas no constantes.", call. = FALSE)
  }

  if (is.null(metodo)) {
    normal <- vapply(numericas, function(x) {
      x <- .submuestra(x[!is.na(x)])
      if (length(x) < 3) return(FALSE)
      stats::shapiro.test(x)$p.value > 0.05
    }, logical(1))

    empates <- vapply(numericas, function(x) anyDuplicated(x[!is.na(x)]) > 0, logical(1))

    metodo <- if (all(normal)) {
      "pearson"
    } else if (any(empates) && nrow(numericas) <= max_kendall) {
      "kendall"
    } else {
      "spearman"
    }
  } else {
    metodo <- match.arg(metodo, c("pearson", "kendall", "spearman"))
  }

  matriz <- stats::cor(numericas, method = metodo, use = "pairwise.complete.obs")

  message("M\u00e9todo de correlaci\u00f3n: ", metodo)
  if (isTRUE(graficar)) {
    corrplot::corrplot(matriz, method = "color", addCoef.col = "black",
                       tl.col = "black", na.label = "NA")
  }

  invisible(list(metodo = metodo, matriz = matriz))
}

#' Análisis exploratorio completo
#'
#' Ejecuta [eda_analysis()] y [matriz_correlacion()]. La matriz de
#' correlación se omite, con un mensaje, si hay menos de dos variables
#' numéricas no constantes.
#'
#' @param data Data frame a analizar.
#' @param graficar Lógico: si `TRUE`, muestra los gráficos.
#' @return De forma invisible, una lista con `eda` (resultado de
#'   [eda_analysis()]) y `correlacion` (resultado de
#'   [matriz_correlacion()], o `NULL`).
#' @examples
#' res <- total_eda(iris, graficar = FALSE)
#' @export
total_eda <- function(data, graficar = TRUE) {
  cat("\n--- An\u00e1lisis exploratorio ---\n")
  eda <- eda_analysis(data, graficar = graficar)

  correlacion <- tryCatch(
    matriz_correlacion(data, graficar = graficar),
    error = function(e) {
      message("No se calcul\u00f3 la matriz de correlaci\u00f3n: ", conditionMessage(e))
      NULL
    }
  )

  invisible(list(eda = eda, correlacion = correlacion))
}
