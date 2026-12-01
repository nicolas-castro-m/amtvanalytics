% Generated from the roxygen comments in R/pca.R: regenerate with devtools::document()
% Please edit documentation in R/pca.R
\name{analisis_pca_completo}
\alias{analisis_pca_completo}
\title{Análisis completo de Componentes Principales (PCA)}
\usage{
analisis_pca_completo(datos, escala = TRUE, n_comp = NULL, graficar = TRUE)
}
\arguments{
\item{datos}{Data frame o matriz con variables numéricas.}

\item{escala}{Lógico: si \code{TRUE}, estandariza las variables.}

\item{n_comp}{Número de componentes a conservar (opcional).}

\item{graficar}{Lógico: si \code{TRUE}, muestra el gráfico de cargas y el de sedimentación.}
}
\value{
Una lista con:
\describe{
\item{resumen}{Tabla de importancia de los componentes conservados (desviación estándar, proporción y proporción acumulada).}
\item{componentes}{Coordenadas de las observaciones.}
\item{var_exp}{Proporción de varianza explicada.}
\item{var_acum}{Proporción acumulada.}
\item{cargas}{Resultado de \code{\link[=cargas_pca]{cargas_pca()}}.}
\item{contribucion_absoluta}{Resultado de \code{\link[=contrib_pca]{contrib_pca()}}, en porcentaje.}
\item{contribucion_relativa}{Resultado de \code{\link[=cos2_pca]{cos2_pca()}}.}
\item{graficos}{Lista con \code{cargas} y \code{scree} (objetos \code{ggplot}).}
\item{prcomp_obj}{Objeto original de \code{\link[stats:prcomp]{stats::prcomp()}}.}
}
}
\description{
Ejecuta \code{\link[=pca_realized]{pca_realized()}} y calcula cargas, contribuciones y cosenos
cuadrados. Los gráficos se devuelven en la lista y, si
\code{graficar = TRUE}, también se muestran.
}
\examples{
res <- analisis_pca_completo(iris[, 1:4], n_comp = 2, graficar = FALSE)
res$resumen
}
