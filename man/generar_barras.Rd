% Generated from the roxygen comments in R/eda.R: regenerate with devtools::document()
% Please edit documentation in R/eda.R
\name{generar_barras}
\alias{generar_barras}
\title{Gráficos de barras de las variables categóricas}
\usage{
generar_barras(data)
}
\arguments{
\item{data}{Data frame a analizar.}
}
\value{
Lista nombrada de objetos \code{ggplot}. Lista vacía si no hay variables categóricas.
}
\description{
Crea un gráfico de barras por cada variable de tipo factor, texto o
lógica, con la frecuencia de cada categoría.
}
\examples{
generar_barras(iris)$Species
}
