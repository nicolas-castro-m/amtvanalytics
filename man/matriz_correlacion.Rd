% Generated from the roxygen comments in R/eda.R: regenerate with devtools::document()
% Please edit documentation in R/eda.R
\name{matriz_correlacion}
\alias{matriz_correlacion}
\title{Matriz de correlación entre variables numéricas}
\usage{
matriz_correlacion(data, metodo = NULL, graficar = TRUE, max_kendall = 2000)
}
\arguments{
\item{data}{Data frame a analizar.}

\item{metodo}{\code{"pearson"}, \code{"kendall"} o \code{"spearman"}. Si es \code{NULL}, se elige automáticamente.}

\item{graficar}{Lógico: si \code{TRUE}, dibuja la matriz con \code{\link[corrplot:corrplot]{corrplot::corrplot()}}.}

\item{max_kendall}{Máximo de filas para elegir Kendall automáticamente. Kendall es lento con muchos datos; por encima de este valor se usa Spearman, que también maneja empates.}
}
\value{
De forma invisible, una lista con \code{metodo} (el método usado) y \code{matriz} (la matriz de correlación).
}
\description{
Calcula y grafica la matriz de correlación. Si no se indica \code{metodo},
se elige así:
\itemize{
\item \strong{Pearson} si todas las variables pasan la prueba de normalidad de Shapiro-Wilk (p > 0.05). Con más de 5000 datos se usa una muestra de 5000, que es el máximo que admite la prueba.
\item \strong{Kendall} si alguna variable no es normal y tiene valores repetidos (empates), y hay como máximo \code{max_kendall} filas.
\item \strong{Spearman} en los demás casos.
}
}
\details{
Los valores faltantes se manejan por pares de variables. Las variables
constantes se excluyen con un aviso, porque su correlación no está
definida.
}
\examples{
res <- matriz_correlacion(iris, graficar = FALSE)
res$metodo
}
