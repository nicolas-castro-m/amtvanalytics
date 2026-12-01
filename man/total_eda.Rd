% Generated from the roxygen comments in R/eda.R: regenerate with devtools::document()
% Please edit documentation in R/eda.R
\name{total_eda}
\alias{total_eda}
\title{Análisis exploratorio completo}
\usage{
total_eda(data, graficar = TRUE)
}
\arguments{
\item{data}{Data frame a analizar.}

\item{graficar}{Lógico: si \code{TRUE}, muestra los gráficos.}
}
\value{
De forma invisible, una lista con \code{eda} (resultado de \code{\link[=eda_analysis]{eda_analysis()}}) y \code{correlacion} (resultado de \code{\link[=matriz_correlacion]{matriz_correlacion()}}, o \code{NULL}).
}
\description{
Ejecuta \code{\link[=eda_analysis]{eda_analysis()}} y \code{\link[=matriz_correlacion]{matriz_correlacion()}}. La matriz de
correlación se omite, con un mensaje, si hay menos de dos variables
numéricas no constantes.
}
\examples{
res <- total_eda(iris, graficar = FALSE)
}
