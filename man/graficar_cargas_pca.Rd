% Generated from the roxygen comments in R/pca.R: regenerate with devtools::document()
% Please edit documentation in R/pca.R
\name{graficar_cargas_pca}
\alias{graficar_cargas_pca}
\title{Gráfico de las cargas del PCA}
\usage{
graficar_cargas_pca(pca_obj, comp_x = 1, comp_y = 2)
}
\arguments{
\item{pca_obj}{Objeto de \code{\link[stats:prcomp]{stats::prcomp()}} o resultado de \code{\link[=pca_realized]{pca_realized()}}.}

\item{comp_x}{Componente del eje X (por defecto 1).}

\item{comp_y}{Componente del eje Y (por defecto 2).}
}
\value{
Un objeto \code{ggplot}.
}
\description{
Dibuja cada variable como una flecha desde el origen según su
coordenada en dos componentes. Con datos estandarizados, las flechas
quedan dentro del círculo de correlaciones, que también se dibuja.
}
\examples{
graficar_cargas_pca(prcomp(iris[, 1:4], scale. = TRUE))
}
