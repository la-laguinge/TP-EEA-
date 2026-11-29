# TP-EEA-
# Topología del S&P 500 y Desacople del Sector Energético con Graphical LASSO

Trabajo Final — Enfoque Estadístico del Aprendizaje (EEA 2026)  
Especialización / Maestría en Explotación de Datos y Descubrimiento del Conocimiento (FCEN – UBA)

## Integrantes y contacto
- Luis María Laguinge
- Mario Enrique Freites Moreno
- Marcos Trigueros

## Hipótesis de investigación
- **H₁ (Desacople modular):** frente a shocks exógenos en el precio del crudo, el sector *Energy* del S&P 500 reduce sus vínculos condicionales con el resto del mercado y forma un módulo cohesionado internamente.
- **H₂ (Especificidad por régimen):** en crisis sistémicas no petroleras el estrés se propaga transversalmente absorbiendo al sector dentro del núcleo del mercado; en calma mantiene una integración periférica moderada.

## Estructura del repositorio y orden de ejecución en R
1. **Datos de entrada necesarios** (en la raíz del proyecto):
   - `sp500_companies.csv`: catálogo de tickers, sectores GICS y capitalización (dataset S&P 500 Stocks de Kaggle).
   - `sp500_stocks_clean.csv`: precios diarios ajustados (`Adj Close`, 2010–2024) descargados vía Yahoo Finance (`quantmod`) para subsanar los valores faltantes del CSV original de Kaggle (donde 17 de 22 empresas de *Energy* no tenían precios).
   - `macro_wti_sp500.csv`: series diarias de referencia del futuro de crudo WTI (`CL=F`) y del índice S&P 500 (`^GSPC`).

2. **`EEA Parte 1.R`** — *Validación de diseño empírico, horizontes y selección de λ*
   - Construye el panel fijo balanceado (todas las acciones de *Energy* + Top 10 por capitalización de cada otro sector GICS con cobertura 2011–2024).
   - Evalúa 8 ventanas candidatas en dos horizontes (`n = 126` vs. `n = 252` días hábiles), comparando **EBIC** ($\gamma = 0{,}5$), **StARS** ($\beta = 0{,}05$) y corte a densidad controlada (~5%), además de un mapa preliminar de puentes sectoriales.
   - **Salidas:** carpeta `validacion_parte1_final/` (2 CSV y 3 gráficos PNG).

3. **`EEA Parte 3.R`** — *Simulación controlada y elección de λ (EBIC vs. StARS)*
   - Genera un mercado sintético modular conocido mediante `huge.generator(graph = "cluster")` (`p = 60`, 4 módulos disjuntos de 15 activos).
   - Compara recuperación de aristas (Precisión, Recall y F1-Score) entre Correlación de Pearson, GLASSO + EBIC ($\gamma = 0{,}50$ y $0{,}25$) y GLASSO + StARS ($\beta = 0{,}05$), e incluye validación Monte Carlo (15 réplicas) para $n = 180 > p$ y $n = 60 = p$.
   - **Salidas:** carpeta `resultados_parte3_simulacion/` (2 CSV y 4 gráficos PNG).

4. **`EEA Parte 4.R`** — *Aplicación empírica definitiva en el S&P 500 (2011–2024)*
   - Estima redes condicionales con transformación No-Paranormal (`huge.npn`) y GLASSO (`nlambda = 50`) sobre el panel fijo balanceado (`p = 118`: 18 *Energy* + 100 del resto) en 6 ventanas cronológicas de exactos `n = 126` días hábiles (`2011 Deuda Europea`, `2014 Caída Crudo`, `2017 Calma`, `2020 COVID-19`, `2022 Shock Ucrania`, `2024 Calma Reciente`).
   - Compara GLASSO + StARS, GLASSO a densidad ~5% y Pearson a igual densidad; calcula modularidad GICS, centralidad de intermediación (*betweenness*) relativa, tests de permutación (1.000 réplicas), mapa de contagio hacia los otros 10 sectores GICS, curva de robustez por densidad y una visualización interactiva en HTML.
   - **Salidas:** carpeta `resultados_parte4_sp500/` (4 CSV, 6 gráficos PNG y `red_interactiva_2022.html`).
## Paquetes de R utilizados
`dplyr`, `tidyr`, `readr`, `quantmod`, `huge`, `igraph`, `ggplot2`, `viridis`, `visNetwork` (opcional).

## Referencias
- Foygel, R., & Drton, M. (2010). *Extended Bayesian information criteria for Gaussian graphical models*. NeurIPS, 23, 604–612.
- Friedman, J., Hastie, T., & Tibshirani, R. (2008). *Sparse inverse covariance estimation with the graphical lasso*. Biostatistics, 9(3), 432–441.
- Liu, H., Lafferty, J., & Wasserman, L. (2009). *The nonparanormal: Semiparametric estimation of high dimensional undirected graphs*. JMLR, 10(80), 2295–2328.
- Liu, H., Roeder, K., & Wasserman, L. (2010). *Stability approach to regularization selection (StARS) for high dimensional graphical models*. NeurIPS, 23, 1432–1440.
- Zhao, T., Liu, H., Roeder, K., Lafferty, J., & Wasserman, L. (2012). *The huge package for high-dimensional undirected graph estimation in R*. JMLR, 13(37), 1059–1062.
- Fuentes de datos: S&P 500 Stocks (Kaggle, catálogo GICS) y Yahoo Finance (`quantmod`).
