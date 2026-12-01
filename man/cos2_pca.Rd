% Generated from the roxygen comments in R/pca.R: regenerate with devtools::document()
% Please edit documentation in R/pca.R
\name{cos2_pca}
\alias{cos2_pca}
\title{Contribución relativa (coseno cuadrado) de las variables}
\usage{
cos2_pca(pca_obj)
}
\arguments{
\item{pca_obj}{Objeto de \code{\link[stats:prcomp]{stats::prcomp()}} o resultado de \code{\link[=pca_realized]{pca_realized()}}.}
}
\value{
Matriz de cosenos cuadrados (variables en filas, componentes en columnas), con valores entre 0 y 1.
}
\description{
Calidad de representación de cada variable en cada componente: la
proporción de la varianza de la variable que recoge ese componente.
Cada fila suma 1 sobre todos los componentes. Con datos estandarizados
es la correlación al cuadrado entre la variable y el componente, la
misma medida que \code{cos2} en FactoMineR y factoextra.
}
\examples{
cos2_pca(prcomp(iris[, 1:4], scale. = TRUE))
}
