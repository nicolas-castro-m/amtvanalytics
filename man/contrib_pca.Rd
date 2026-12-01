% Generated from the roxygen comments in R/pca.R: regenerate with devtools::document()
% Please edit documentation in R/pca.R
\name{contrib_pca}
\alias{contrib_pca}
\title{Contribución absoluta de las variables a los componentes principales}
\usage{
contrib_pca(pca_obj)
}
\arguments{
\item{pca_obj}{Objeto de \code{\link[stats:prcomp]{stats::prcomp()}} o resultado de \code{\link[=pca_realized]{pca_realized()}}.}
}
\value{
Matriz de contribuciones en porcentaje (variables en filas, componentes en columnas).
}
\description{
Porcentaje de la varianza de cada componente que aporta cada
variable: \code{100 * carga^2}. Cada columna suma 100. Es la misma medida
que \code{contrib} en FactoMineR y factoextra.
}
\examples{
contrib_pca(prcomp(iris[, 1:4], scale. = TRUE))
}
