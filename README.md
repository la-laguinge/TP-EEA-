# TP-EEA-
# Topología del S&P 500 y Desacople del Sector Energético con Graphical LASSO

Trabajo Final — Enfoque Estadístico del Aprendizaje (EEA 2026)  
Especialización / Maestría en Explotación de Datos y Descubrimiento del Conocimiento (FCEN – UBA)

## Integrantes y contacto
- Luis María Laguinge
- [Integrante 2]
- [Integrante 3 — si aplica]
- Contacto: [correo_electronico@ejemplo.com]

## Hipótesis de investigación
- **H₁ (Desacople modular):** frente a shocks exógenos en el precio del crudo, el sector *Energy* del S&P 500 reduce sus vínculos condicionales con el resto del mercado y forma un módulo cohesionado internamente.
- **H₂ (Especificidad por régimen):** en crisis sistémicas no petroleras el estrés se propaga transversalmente absorbiendo al sector dentro del núcleo del mercado; en calma mantiene una integración periférica moderada.

## Estructura del repositorio y orden de ejecución en R
1. `00_descargar_precios_limpios.R`: usa `sp500_companies.csv` (Kaggle) y descarga precios ajustados diarios limpios (2010–2024) + WTI (`CL=F`) y S&P 500 (`^GSPC`) vía `quantmod`.
2. `03_simulacion_glasso_lambda.R`: simulación modular sintética (`p = 60`, 4 módulos) + validación Monte Carlo comparando Pearson, GLASSO+EBIC y GLASSO+StARS.
3. `04_aplicacion_sp500_glasso.R`: estimación en panel fijo balanceado (`p = 118`, `n = 126` días hábiles en 6 ventanas), tests de permutación (1.000 réplicas), mapa de contagio sectorial, análisis de robustez y red interactiva (`visNetwork`).
4. `resultados_parte3_simulacion/` y `resultados_parte4_sp500/`: tablas CSV, gráficos PNG y visualización interactiva HTML.

## Paquetes de R utilizados
`dplyr`, `tidyr`, `readr`, `quantmod`, `huge`, `igraph`, `ggplot2`, `viridis`, `visNetwork` (opcional).

## Referencias
- Foygel, R., & Drton, M. (2010). *Extended Bayesian information criteria for Gaussian graphical models*. NeurIPS, 23, 604–612.
- Friedman, J., Hastie, T., & Tibshirani, R. (2008). *Sparse inverse covariance estimation with the graphical lasso*. Biostatistics, 9(3), 432–441.
- Liu, H., Lafferty, J., & Wasserman, L. (2009). *The nonparanormal: Semiparametric estimation of high dimensional undirected graphs*. JMLR, 10(80), 2295–2328.
- Liu, H., Roeder, K., & Wasserman, L. (2010). *Stability approach to regularization selection (StARS) for high dimensional graphical models*. NeurIPS, 23, 1432–1440.
- Zhao, T., Liu, H., Roeder, K., Lafferty, J., & Wasserman, L. (2012). *The huge package for high-dimensional undirected graph estimation in R*. JMLR, 13(37), 1059–1062.
- Fuentes de datos: S&P 500 Stocks (Kaggle, catálogo GICS) y Yahoo Finance (`quantmod`).
