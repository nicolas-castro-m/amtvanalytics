% Generated from the roxygen comments in R/pca.R: regenerate with devtools::document()
% Please edit documentation in R/pca.R
\name{pca_realized}
\alias{pca_realized}
\title{Realiza un Análisis de Componentes Principales (PCA)}
\usage{
pca_realized(datos, escala = TRUE, n_comp = NULL)
}
\arguments{
\item{datos}{Data frame o matriz con variables numéricas.}

\item{escala}{Lógico: si \code{TRUE}, estandariza las variables (PCA sobre la matriz de correlación).}

\item{n_comp}{Número de componentes principales a conservar en \code{componentes} y \code{var_exp}. Si es \code{NULL}, se conservan todos.}
}
\value{
Una lista con:
\describe{
\item{prcomp_obj}{Objeto original de \code{\link[stats:prcomp]{stats::prcomp()}}.}
\item{componentes}{Matriz con las coordenadas de las observaciones en los componentes conservados.}
\item{var_exp}{Proporción de varianza explicada por cada componente conservado.}
\item{var_acum}{Proporción de varianza explicada acumulada.}
}
}
\description{
Ejecuta \code{\link[stats:prcomp]{stats::prcomp()}} sobre las variables numéricas de \code{datos},
centrando siempre y estandarizando si \code{escala = TRUE}.
}
\details{
Las filas con valores faltantes se eliminan con un aviso. Si
\code{escala = TRUE}, las columnas con varianza cero no se pueden
estandarizar y la función se detiene indicando cuáles son.
}
\examples{
res <- pca_realized(iris[, 1:4], n_comp = 2)
res$var_exp
}
