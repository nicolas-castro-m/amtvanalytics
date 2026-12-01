% Generated from the roxygen comments in R/eda.R: regenerate with devtools::document()
% Please edit documentation in R/eda.R
\name{generar_histogramas}
\alias{generar_histogramas}
\title{Histogramas de las variables numéricas}
\usage{
generar_histogramas(data, bins = NULL)
}
\arguments{
\item{data}{Data frame a analizar.}

\item{bins}{Número fijo de clases para todos los histogramas. Si es \code{NULL} (por defecto), se calcula el ancho para cada variable.}
}
\value{
Lista nombrada de objetos \code{ggplot}, uno por variable numérica. Lista vacía si no hay variables numéricas.
}
\description{
Crea un histograma por cada variable numérica. El ancho de las clases
se calcula para cada variable con la regla de Freedman-Diaconis, así
que funciona igual con valores pequeños o grandes.
}
\examples{
graficos <- generar_histogramas(iris)
graficos$Sepal.Length
}
