% Generated from the roxygen comments in R/pca.R: regenerate with devtools::document()
% Please edit documentation in R/pca.R
\name{cargas_pca}
\alias{cargas_pca}
\title{Obtiene las cargas del PCA (autovectores)}
\usage{
cargas_pca(pca_obj)
}
\arguments{
\item{pca_obj}{Objeto de \code{\link[stats:prcomp]{stats::prcomp()}} o resultado de \code{\link[=pca_realized]{pca_realized()}}.}
}
\value{
Matriz de cargas (variables en filas, componentes en columnas).
}
\description{
Devuelve la matriz \code{rotation} de \code{\link[stats:prcomp]{stats::prcomp()}}: el peso de cada
variable en la combinación lineal que define cada componente.
}
\examples{
cargas_pca(prcomp(iris[, 1:4], scale. = TRUE))
}
