% Generated from the roxygen comments in R/eda.R: regenerate with devtools::document()
% Please edit documentation in R/eda.R
\name{eda_analysis}
\alias{eda_analysis}
\title{Análisis exploratorio del conjunto de datos}
\usage{
eda_analysis(datos, graficar = TRUE)
}
\arguments{
\item{datos}{Data frame a analizar.}

\item{graficar}{Lógico: si \code{TRUE}, muestra los gráficos.}
}
\value{
De forma invisible, una lista con:
\describe{
\item{resumen}{Resumen de las variables numéricas (\code{summary()}), o \code{NULL} si no hay.}
\item{faltantes}{Número de valores faltantes por variable.}
\item{histogramas}{Resultado de \code{\link[=generar_histogramas]{generar_histogramas()}}.}
\item{barras}{Resultado de \code{\link[=generar_barras]{generar_barras()}}.}
}
}
\description{
Muestra la estructura del conjunto de datos, un resumen estadístico de
las variables numéricas, los valores faltantes por variable y, si
\code{graficar = TRUE}, histogramas de las numéricas y barras de las
categóricas.
}
\examples{
res <- eda_analysis(iris, graficar = FALSE)
res$faltantes
}
