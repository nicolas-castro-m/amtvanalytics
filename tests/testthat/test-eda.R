test_that("generar_histogramas crea un grafico por variable numerica", {
  g <- generar_histogramas(iris)
  expect_named(g, names(iris)[1:4])
  expect_s3_class(g[[1]], "ggplot")
  expect_message(expect_length(generar_histogramas(data.frame(a = letters)), 0))
})

test_that("generar_barras incluye factores, texto y logicos", {
  df <- data.frame(f = factor(c("a", "b")), t = c("x", "y"), l = c(TRUE, FALSE), n = 1:2)
  expect_named(generar_barras(df), c("f", "t", "l"))
})

test_that("eda_analysis funciona con variables categoricas y faltantes", {
  df <- iris
  df[1, 1] <- NA
  res <- NULL
  expect_output(res <- eda_analysis(df, graficar = FALSE), "faltantes")
  expect_equal(unname(res$faltantes["Sepal.Length"]), 1)
  expect_named(res$barras, "Species")
})

test_that("matriz_correlacion elige el metodo y maneja faltantes", {
  set.seed(1)
  normal <- data.frame(a = rnorm(200), b = rnorm(200))
  expect_equal(matriz_correlacion(normal, graficar = FALSE)$metodo, "pearson")

  con_empates <- data.frame(a = rep(1:10, 20), b = rexp(200))
  expect_equal(matriz_correlacion(con_empates, graficar = FALSE)$metodo, "kendall")

  sin_empates <- data.frame(a = rexp(200), b = rexp(200))
  expect_equal(matriz_correlacion(sin_empates, graficar = FALSE)$metodo, "spearman")

  df <- iris[, 1:4]
  df[1:5, 1] <- NA
  res <- matriz_correlacion(df, metodo = "pearson", graficar = FALSE)
  expect_false(anyNA(res$matriz))
})

test_that("matriz_correlacion excluye columnas constantes", {
  df <- data.frame(a = rnorm(50), b = rnorm(50), k = 3)
  expect_warning(res <- matriz_correlacion(df, graficar = FALSE), "k")
  expect_equal(colnames(res$matriz), c("a", "b"))
})

test_that("total_eda no falla sin variables numericas suficientes", {
  df <- data.frame(a = 1:5, s = letters[1:5])
  expect_message(res <- total_eda(df, graficar = FALSE), "correlaci")
  expect_null(res$correlacion)
})
