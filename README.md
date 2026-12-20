# Topología del S&P 500 y Desacople del Sector Energético con Graphical LASSO

Trabajo Final — Enfoque Estadístico del Aprendizaje (EEA 2026)  
Especialización / Maestría en Explotación de Datos y Descubrimiento del Conocimiento (FCEN – UBA)

## Integrantes y contacto
- Luis María Laguinge
- Mario Enrique Freites Moreno
- Marcos Trigueros


## Videos
1. Introducción, hipótesis y datos — COMPLETAR_LINK_YOUTUBE
2. Graphical LASSO: teoría y elección de λ — COMPLETAR_LINK_YOUTUBE
3. Simulación controlada (EBIC vs. StARS) — COMPLETAR_LINK_YOUTUBE
4. Aplicación en R al S&P 500 — COMPLETAR_LINK_YOUTUBE
5. Resultados, contraste de hipótesis y conclusiones — COMPLETAR_LINK_YOUTUBE

## Hipótesis de investigación
- **H₁ (Desacople modular):** frente a shocks exógenos en el precio del crudo, el sector *Energy* del S&P 500 reduce sus vínculos condicionales con el resto del mercado y forma un módulo cohesionado internamente.
- **H₂ (Especificidad por régimen):** en crisis sistémicas no petroleras el estrés se propaga transversalmente absorbiendo al sector dentro del núcleo del mercado; en calma mantiene una integración periférica moderada.

## Resultados principales
- **H₁ se confirma con claridad en el shock al alza de 2022:** el 99% de las aristas de Energy son internas y queda una sola arista hacia el resto del mercado. En la caída de 2014 el módulo también se forma (72% de aristas internas), pero mantiene puentes con *Basic Materials* e *Industrials*.
- **H₂ se confirma parcialmente.** En la crisis no petrolera de 2011, Energy se integra al núcleo del mercado (solo 29% de aristas internas, con puentes hacia *Industrials*, *Basic Materials* y *Financial Services*). En cambio, en los períodos de calma (2017 y 2024) Energy **no** muestra una integración moderada: está casi tan aislado como en 2022 (97% y 86% de aristas internas).
- **Lectura conjunta:** Energy funciona como un módulo estructural del mercado; lo que distingue a las crisis sistémicas no petroleras es que lo integran.
- El orden de los regímenes se mantiene para densidades de red entre 2% y 10% (curva de robustez), y a igual densidad GLASSO y Pearson dan resultados muy similares.
- Valores de GLASSO a densidad ~5%, tomados de `resultados_parte4_sp500/parte4_metricas_finales.csv`.

## Estructura del repositorio y orden de ejecución en R
> Ejecutar cada script desde la carpeta raíz del proyecto. La numeración sigue los videos: la Parte 2 no tiene script porque corresponde al desarrollo teórico de Graphical LASSO (video 2).

0. **`EEA Parte 0 - Descarga de datos.R`**: *descarga de precios*
   - Baja de Yahoo Finance (`quantmod`) los precios ajustados diarios 2010–2024 de las 118 acciones del panel y las series del crudo WTI (`CL=F`) y del índice S&P 500 (`^GSPC`).
   - **Salidas:** `sp500_stocks_clean.csv` (`Date`, `Symbol`, `Adj Close`) y `macro_wti_sp500.csv` (`Date`, `Symbol`, `Close`), en la raíz.
   - Se usó Yahoo Finance porque el CSV de precios del dataset de Kaggle tenía muchos faltantes (17 de las 22 empresas de *Energy* no tenían precios). Solo se bajan las 118 acciones del panel para que el archivo pese poco: las Partes 1 y 4 vuelven a seleccionar exactamente ese panel.
   - Yahoo Finance recalcula los precios ajustados de forma retroactiva (dividendos, splits), así que una descarga nueva puede dar métricas levemente distintas a las publicadas en las carpetas de resultados, que son las que se presentan en los videos.

1. **`sp500_companies.csv`** (incluido): catálogo de tickers, sectores GICS y capitalización (dataset *S&P 500 Stocks* de Kaggle).

2. **`EEA Parte 1.R`**: *validación del diseño empírico, del horizonte y de la selección de λ*
   - Construye el panel fijo balanceado: todas las acciones de *Energy* + las 10 de mayor capitalización de cada otro sector GICS, con cobertura completa 2011–2024 (`p = 118`).
   - Evalúa 8 ventanas candidatas en dos horizontes (`n = 126` vs. `n = 252` días hábiles) y compara **EBIC** (γ = 0,5), **StARS** (β = 0,05) y corte a densidad controlada (~5%).
   - **Salidas:** `validacion_parte1_final/` (2 CSV y 3 PNG).

3. **`EEA Parte 3.R`**: *simulación controlada y elección de λ (EBIC vs. StARS)*
   - Genera un mercado sintético modular con `huge.generator(graph = "cluster")` (`p = 60`, 4 módulos de 15 activos).
   - Compara la recuperación de aristas (precisión, recall y F1) entre correlación de Pearson, GLASSO + EBIC (γ = 0,50 y 0,25) y GLASSO + StARS (β = 0,05), con validación Monte Carlo (15 réplicas) para `n = 180 > p` y `n = 60 = p`.
   - No necesita datos externos.
   - **Salidas:** `resultados_parte3_simulacion/` (2 CSV y 4 PNG).

4. **`EEA Parte 4.R`**: *aplicación empírica en el S&P 500 (2011–2024)*
   - Transformación no-paranormal (`huge.npn`) + GLASSO (`nlambda = 50`) en 6 ventanas de `n = 126` días hábiles: 2011 Deuda Europea, 2014 Caída del Crudo, 2017 Calma, 2020 COVID-19, 2022 Shock Ucrania y 2024 Calma Reciente.
   - Compara GLASSO + StARS, GLASSO a densidad ~5% y Pearson a igual densidad. Calcula proporción de aristas internas de *Energy*, ratio de aislamiento, modularidad GICS, *betweenness* relativa, test de permutación (1.000 réplicas), puentes hacia los otros 10 sectores y curva de robustez por densidad.
   - El test de permutación hace 1.000 réplicas por ventana y método, por lo que la ejecución completa puede tardar varios minutos.
   - **Salidas:** `resultados_parte4_sp500/` (4 CSV, 6 PNG y `red_interactiva_2022.html`, una red interactiva de 2022 que se abre en cualquier navegador).

## Paquetes de R utilizados
`dplyr`, `tidyr`, `readr`, `quantmod`, `huge`, `igraph`, `ggplot2`, `viridis`, `visNetwork` (opcional, para la red interactiva).

```r
install.packages(c("dplyr", "tidyr", "readr", "quantmod", "huge", "igraph", "ggplot2", "viridis", "visNetwork"))
```

## Referencias
- Foygel, R., & Drton, M. (2010). *Extended Bayesian information criteria for Gaussian graphical models*. NeurIPS, 23, 604–612.
- Friedman, J., Hastie, T., & Tibshirani, R. (2008). *Sparse inverse covariance estimation with the graphical lasso*. Biostatistics, 9(3), 432–441.
- Liu, H., Lafferty, J., & Wasserman, L. (2009). *The nonparanormal: Semiparametric estimation of high dimensional undirected graphs*. JMLR, 10(80), 2295–2328.
- Liu, H., Roeder, K., & Wasserman, L. (2010). *Stability approach to regularization selection (StARS) for high dimensional graphical models*. NeurIPS, 23, 1432–1440.
- Zhao, T., Liu, H., Roeder, K., Lafferty, J., & Wasserman, L. (2012). *The huge package for high-dimensional undirected graph estimation in R*. JMLR, 13(37), 1059–1062.
- Fuentes de datos: *S&P 500 Stocks* (Kaggle, catálogo GICS) y Yahoo Finance (`quantmod`).
