datos <- iris[, 1:4]

test_that("pca_realized devuelve componentes y varianza coherentes", {
  res <- pca_realized(datos, n_comp = 2)
  expect_s3_class(res$prcomp_obj, "prcomp")
  expect_equal(dim(res$componentes), c(150L, 2L))
  expect_length(res$var_exp, 2)
  expect_equal(unname(res$var_acum), cumsum(unname(res$var_exp)))
  expect_lte(sum(res$var_exp), 1)
})

test_that("pca_realized valida la entrada", {
  expect_error(pca_realized(iris), "num")
  expect_error(pca_realized(datos[, 1, drop = FALSE]), "dos variables")
  expect_error(pca_realized(cbind(datos, k = 1)), "varianza cero")
  expect_error(pca_realized(datos, n_comp = 0), "n_comp")
  con_na <- datos
  con_na[1, 1] <- NA
  expect_warning(res <- pca_realized(con_na), "1 filas")
  expect_equal(nrow(res$componentes), 149L)
})

test_that("contrib_pca: cada componente suma 100", {
  ctr <- contrib_pca(prcomp(datos, scale. = TRUE))
  expect_equal(unname(colSums(ctr)), rep(100, 4))
})

test_that("cos2_pca: cada variable suma 1 y coincide con la correlacion al cuadrado", {
  pca <- prcomp(datos, scale. = TRUE)
  c2 <- cos2_pca(pca)
  expect_equal(unname(rowSums(c2)), rep(1, 4))
  esperado <- cor(scale(datos), pca$x)^2
  expect_equal(unname(c2), unname(esperado), tolerance = 1e-8)
})

test_that("las funciones aceptan el resultado de pca_realized", {
  res <- pca_realized(datos)
  expect_equal(cargas_pca(res), res$prcomp_obj$rotation)
  expect_equal(contrib_pca(res), contrib_pca(res$prcomp_obj))
})

test_that("los graficos son objetos ggplot", {
  pca <- prcomp(datos, scale. = TRUE)
  expect_s3_class(graficar_cargas_pca(pca, 1, 3), "ggplot")
  expect_s3_class(graficar_scree_pca(pca), "ggplot")
  expect_error(graficar_cargas_pca(pca, 1, 9), "comp_y")
})

test_that("analisis_pca_completo devuelve todas las piezas", {
  res <- analisis_pca_completo(datos, n_comp = 2, graficar = FALSE)
  expect_named(res, c("resumen", "componentes", "var_exp", "var_acum", "cargas",
                      "contribucion_absoluta", "contribucion_relativa",
                      "graficos", "prcomp_obj"))
  expect_equal(ncol(res$resumen), 2L)
  expect_s3_class(res$graficos$cargas, "ggplot")
})
