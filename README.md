# amtvanalytics

Paquete de R para el **análisis exploratorio de datos (EDA)** y el **análisis de componentes principales (PCA)**, con resultados en tablas y gráficos `ggplot2`.

## Instalación

```r
install.packages("remotes")
remotes::install_github("nicolas-castro-m/amtvanalytics")
```

`install_github` instala también las dependencias del paquete (`ggplot2`, `corrplot` y `rlang`). Para instalar además `testthat` y poder correr las pruebas:

```r
remotes::install_github("nicolas-castro-m/amtvanalytics", dependencies = TRUE)
```

## Uso rápido

```r
library(amtvanalytics)

# Análisis exploratorio: estructura, resumen, faltantes, histogramas,
# barras y matriz de correlación
total_eda(iris)

# PCA completo: devuelve tablas y gráficos
pca <- analisis_pca_completo(iris[, 1:4], n_comp = 2)
pca$resumen                 # varianza explicada
pca$contribucion_absoluta   # % de cada variable en cada componente
pca$contribucion_relativa   # cos2: calidad de representación
pca$graficos$cargas         # gráfico de cargas
```

## Funciones

| Función | Qué hace |
| --- | --- |
| `pca_realized()` | Ejecuta el PCA (`prcomp`) con validaciones y devuelve componentes y varianza explicada |
| `cargas_pca()` | Cargas (autovectores) de cada variable |
| `contrib_pca()` | Contribución absoluta en % (cada componente suma 100) |
| `cos2_pca()` | Coseno cuadrado: calidad de representación (cada variable suma 1) |
| `graficar_cargas_pca()` | Flechas de las variables sobre dos componentes, con círculo de correlaciones |
| `graficar_scree_pca()` | Varianza explicada por componente y acumulada |
| `analisis_pca_completo()` | Todo lo anterior en una sola llamada |
| `eda_analysis()` | Estructura, resumen, faltantes y gráficos |
| `generar_histogramas()` | Un histograma por variable numérica, con ancho de clase automático |
| `generar_barras()` | Un gráfico de barras por variable categórica |
| `matriz_correlacion()` | Matriz de correlación con elección automática de Pearson, Kendall o Spearman |
| `total_eda()` | Análisis exploratorio completo |

Las funciones de PCA aceptan tanto un objeto de `prcomp()` como el resultado de `pca_realized()`.
