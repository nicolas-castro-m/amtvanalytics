% Generated from the roxygen comments in R/pca.R: regenerate with devtools::document()
% Please edit documentation in R/pca.R
\name{graficar_scree_pca}
\alias{graficar_scree_pca}
\title{Gráfico de sedimentación (scree plot)}
\usage{
graficar_scree_pca(pca_obj, n_comp = NULL)
}
\arguments{
\item{pca_obj}{Objeto de \code{\link[stats:prcomp]{stats::prcomp()}} o resultado de \code{\link[=pca_realized]{pca_realized()}}.}

\item{n_comp}{Número de componentes a mostrar. Si es \code{NULL}, todos.}
}
\value{
Un objeto \code{ggplot}.
}
\description{
Barras con la proporción de varianza explicada por cada componente y
una línea con la varianza acumulada.
}
\examples{
graficar_scree_pca(prcomp(iris[, 1:4], scale. = TRUE))
}
