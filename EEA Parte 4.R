# ==============================================================================
# PARTE 4: APLICACION EMPIRICA DEFINITIVA - GLASSO EN EL S&P 500 (2011-2024)
# Entradas: sp500_stocks_clean.csv, sp500_companies.csv, macro_wti_sp500.csv
# Salidas:  resultados_parte4_sp500/ (4 CSVs + 6 graficos + HTML interactivo opcional)
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(huge)
  library(igraph)
  library(ggplot2)
  library(viridis)
})

# ------------------------------------------------------------------------------
# 1. CONFIGURACION GLOBAL
# ------------------------------------------------------------------------------
RUTA_STOCKS       <- "sp500_stocks_clean.csv"
RUTA_COMPANIES    <- "sp500_companies.csv"
RUTA_MACRO        <- "macro_wti_sp500.csv"
CARPETA_SALIDA    <- "resultados_parte4_sp500"

K_POR_SECTOR      <- 10     # Todas las de Energy + Top 10 por cada otro sector (p ~ 120)
N_DIAS_VENTANA    <- 126    # Exactamente 126 retornos diarios (~6 meses) por ventana
NLAMBDA           <- 50     # Grilla fina para curvas de robustez y StARS
LAMBDA_MIN_RATIO  <- 0.20
DENSIDAD_OBJETIVO <- 0.05   # 5% (~350 aristas en p ~ 120) para comparacion controlada
STARS_REP         <- 15     # Submuestras para StARS
STARS_THRESH      <- 0.05   # Umbral de inestabilidad beta = 0.05
N_PERM_TEST       <- 1000   # Permutaciones para test de significancia de aislamiento

dir.create(CARPETA_SALIDA, showWarnings = FALSE, recursive = TRUE)

log_msg <- function(...) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), paste0(...)))
  flush.console()
}

# ------------------------------------------------------------------------------
# 2. CARGA Y ARMADO DEL PANEL FIJO BALANCEADO (2011-2024)
# ------------------------------------------------------------------------------
log_msg("Cargando precios limpios y construyendo panel fijo balanceado...")
stocks_raw    <- read_csv(RUTA_STOCKS, show_col_types = FALSE)
companies_raw <- read_csv(RUTA_COMPANIES, show_col_types = FALSE)

col_precio <- intersect(c("Adj Close", "Adj.Close", "adj_close", "Close", "close"), names(stocks_raw))[1]
col_sector <- intersect(c("Sector", "GICS Sector", "sector"), names(companies_raw))[1]
col_size   <- intersect(c("Marketcap", "Weight", "marketcap"), names(companies_raw))[1]

if (is.na(col_precio) || is.na(col_sector)) {
  stop("No se encontraron columnas de precio o sector en los CSV.")
}

stocks <- stocks_raw %>%
  transmute(
    Date   = as.Date(Date),
    Symbol = as.character(Symbol),
    Price  = as.numeric(.data[[col_precio]])
  ) %>%
  filter(!is.na(Date), !is.na(Price), Price > 0) %>%
  distinct(Date, Symbol, .keep_all = TRUE)

companies <- companies_raw %>%
  transmute(
    Symbol = as.character(Symbol),
    Sector = as.character(.data[[col_sector]]),
    Size   = if (!is.na(col_size)) as.numeric(.data[[col_size]]) else 1
  ) %>%
  filter(!is.na(Symbol), !is.na(Sector)) %>%
  distinct(Symbol, .keep_all = TRUE)

# Exigir cobertura practicamente completa entre 2011-07-01 y el final de la serie
fechas_ref <- sort(unique(stocks$Date[stocks$Date >= as.Date("2011-07-01")]))
n_ref      <- length(fechas_ref)

tickers_completos <- stocks %>%
  filter(Date >= as.Date("2011-07-01")) %>%
  group_by(Symbol) %>%
  summarise(n_dias = n(), .groups = "drop") %>%
  filter(n_dias >= floor(0.995 * n_ref))

companies_ok <- companies %>% semi_join(tickers_completos, by = "Symbol")

sel_energy <- companies_ok %>% filter(tolower(Sector) == "energy")
sel_otros  <- companies_ok %>%
  filter(tolower(Sector) != "energy") %>%
  group_by(Sector) %>%
  slice_max(order_by = Size, n = K_POR_SECTOR, with_ties = FALSE) %>%
  ungroup()

panel_companies <- bind_rows(sel_energy, sel_otros)
stocks_panel    <- stocks %>% semi_join(panel_companies, by = "Symbol")
fechas_disp     <- sort(unique(stocks_panel$Date))

log_msg(sprintf("Panel fijo listo: p = %d acciones (%d Energy + %d de otros %d sectores)",
                nrow(panel_companies), nrow(sel_energy), nrow(sel_otros),
                n_distinct(sel_otros$Sector)))

# ------------------------------------------------------------------------------
# 3. DEFINICION DE LAS 6 VENTANAS DEFINITIVAS (ORDEN CRONOLOGICO)
# ------------------------------------------------------------------------------
ventanas <- tibble::tribble(
  ~id,                 ~etiqueta,                  ~fecha_inicio, ~regimen,
  "01_Euro_2011",      "2011: Deuda Europea",      "2011-07-01",  "Crisis No Petrolera",
  "02_OilCrash_2014",  "2014: Caida Crudo",        "2014-09-02",  "Shock Petrolero (↓)",
  "03_Calma_2017",     "2017: Calma",              "2017-01-03",  "Calma",
  "04_COVID_2020",     "2020: COVID-19",           "2020-02-03",  "Sistemico Mixto",
  "05_OilSpike_2022",  "2022: Shock Ucrania",      "2022-01-03",  "Shock Petrolero (↑)",
  "06_Calma_2024",     "2024: Calma Reciente",     "2024-01-02",  "Calma"
) %>%
  mutate(fecha_inicio = as.Date(fecha_inicio))

# ------------------------------------------------------------------------------
# 4. FUNCIONES DE METRICAS TOPOLOGICAS, PERMUTACION Y PUENTES SECTORIALES
# ------------------------------------------------------------------------------
calcular_metricas_completas <- function(adj_mat, sectores_vec, n_perm = 0) {
  A <- as.matrix(adj_mat)
  A <- (A != 0) * 1
  diag(A) <- 0
  
  p     <- nrow(A)
  idx_E <- which(tolower(sectores_vec) == "energy")
  idx_R <- which(tolower(sectores_vec) != "energy")
  n_E   <- length(idx_E)
  n_R   <- length(idx_R)
  
  aristas_tot <- sum(A) / 2
  dens_global <- aristas_tot / (p * (p - 1) / 2)
  aristas_EE  <- sum(A[idx_E, idx_E]) / 2
  aristas_ER  <- sum(A[idx_E, idx_R])
  
  D_in  <- aristas_EE / (n_E * (n_E - 1) / 2)
  D_out <- aristas_ER / (n_E * n_R)
  
  prop_int <- if ((aristas_EE + aristas_ER) > 0) aristas_EE / (aristas_EE + aristas_ER) else NA_real_
  ratio    <- if (!is.na(D_out) && D_out > 0) D_in / D_out else if (D_in > 0) Inf else NA_real_
  
  g <- graph_from_adjacency_matrix(A, mode = "undirected", diag = FALSE)
  mod_gics <- if (aristas_tot > 0) modularity(g, as.integer(factor(sectores_vec))) else NA_real_
  
  # Centralidad de intermediacion (betweenness) relativa: Energy vs Resto
  btw      <- betweenness(g, normalized = TRUE)
  btw_E    <- mean(btw[idx_E])
  btw_R    <- mean(btw[idx_R])
  btw_rel  <- if (btw_R > 0) btw_E / btw_R else NA_real_
  
  # Grado medio interno vs externo de Energy
  deg_E_in  <- mean(rowSums(A[idx_E, idx_E, drop = FALSE]))
  deg_E_out <- mean(rowSums(A[idx_E, idx_R, drop = FALSE]))
  
  # Test de permutacion nulo (permuta etiquetas de Energy preservando el grafo)
  z_aislam  <- NA_real_
  p_val_ais <- NA_real_
  if (n_perm > 0 && !is.na(prop_int) && aristas_tot > 0) {
    null_props <- numeric(n_perm)
    for (b in seq_len(n_perm)) {
      perm_E <- sample.int(p, n_E)
      ee_b   <- sum(A[perm_E, perm_E]) / 2
      tot_b  <- sum(A[perm_E, ]) - ee_b  # aristas EE + ER
      null_props[b] <- if (tot_b > 0) ee_b / tot_b else 0
    }
    sd_null   <- sd(null_props)
    z_aislam  <- if (!is.na(sd_null) && sd_null > 0) (prop_int - mean(null_props)) / sd_null else NA_real_
    p_val_ais <- (sum(null_props >= prop_int) + 1) / (n_perm + 1)
  }
  
  tibble(
    aristas_tot     = aristas_tot,
    dens_global     = dens_global,
    aristas_EE      = aristas_EE,
    aristas_ER      = aristas_ER,
    D_in            = D_in,
    D_out           = D_out,
    prop_internas_E = prop_int,
    ratio_aislam    = ratio,
    deg_E_in        = deg_E_in,
    deg_E_out       = deg_E_out,
    mod_gics        = mod_gics,
    btw_E           = btw_E,
    btw_R           = btw_R,
    btw_E_rel       = btw_rel,
    z_aislam_perm   = z_aislam,
    p_val_perm      = p_val_ais
  )
}

calcular_puentes_sector <- function(adj_mat, sectores_vec) {
  A <- (as.matrix(adj_mat) != 0) * 1
  diag(A) <- 0
  idx_E <- which(tolower(sectores_vec) == "energy")
  otros <- sort(unique(sectores_vec[tolower(sectores_vec) != "energy"]))
  
  bind_rows(lapply(otros, function(sec) {
    idx_S    <- which(sectores_vec == sec)
    aristas  <- sum(A[idx_E, idx_S, drop = FALSE])
    posibles <- length(idx_E) * length(idx_S)
    tibble(
      sector_destino = sec,
      aristas_ES     = aristas,
      densidad_ES    = if (posibles > 0) aristas / posibles else NA_real_
    )
  }))
}

# ------------------------------------------------------------------------------
# 5. LOOP PRINCIPAL DE ESTIMACION SOBRE LAS 6 VENTANAS
# ------------------------------------------------------------------------------
res_metricas <- list()
res_puentes  <- list()
res_robustez <- list()
grafos_store <- list()
fechas_store <- list()

t_all <- Sys.time()
set.seed(2026)

log_msg("Iniciando estimacion de GLASSO (StARS + Densidad 5% + Pearson + Permutaciones)...")
cat(strrep("-", 84), "\n"); flush.console()

for (i in seq_len(nrow(ventanas))) {
  t0 <- Sys.time()
  v  <- ventanas[i, ]
  
  idx_ini <- which(fechas_disp >= v$fecha_inicio)[1]
  if (idx_ini + N_DIAS_VENTANA > length(fechas_disp)) {
    idx_ini <- length(fechas_disp) - N_DIAS_VENTANA
  }
  fechas_v <- fechas_disp[idx_ini:(idx_ini + N_DIAS_VENTANA)]
  f_ini    <- min(fechas_v)
  f_fin    <- max(fechas_v)
  
  fechas_store[[v$id]] <- tibble(
    id = v$id, etiqueta = v$etiqueta, regimen = v$regimen, f_ini = f_ini, f_fin = f_fin
  )
  
  log_msg(sprintf("[%d/%d] %-18s (%s -> %s) | %s",
                  i, nrow(ventanas), v$id, f_ini, f_fin, v$regimen))
  
  # Matriz de precios -> log-retornos diarios
  mat_precios <- stocks_panel %>%
    filter(Date %in% fechas_v) %>%
    select(Date, Symbol, Price) %>%
    pivot_wider(names_from = Symbol, values_from = Price) %>%
    arrange(Date)
  
  mat_num <- as.matrix(mat_precios[, -1, drop = FALSE])
  mat_num <- mat_num[, colSums(is.na(mat_num)) == 0, drop = FALSE]
  ret_mat <- diff(log(mat_num))
  ret_mat <- ret_mat[, apply(ret_mat, 2, sd) > 1e-8, drop = FALSE]
  
  sectores_vec <- panel_companies$Sector[match(colnames(ret_mat), panel_companies$Symbol)]
  tickers_vec  <- colnames(ret_mat)
  n_obs <- nrow(ret_mat)
  p_var <- ncol(ret_mat)
  n_E   <- sum(tolower(sectores_vec) == "energy")
  
  # Transformacion No-Paranormal (corrige colas pesadas)
  X_npn <- huge.npn(ret_mat, npn.func = "truncation", verbose = FALSE)
  
  # Ajuste GLASSO en grilla
  fit <- huge(
    X_npn,
    method           = "glasso",
    nlambda          = NLAMBDA,
    lambda.min.ratio = LAMBDA_MIN_RATIO,
    verbose          = FALSE
  )
  
  # Metodo 1: GLASSO + StARS (seleccion automatica)
  sel_stars <- huge.select(fit, criterion = "stars",
                           stars.thresh = STARS_THRESH,
                           rep.num      = STARS_REP,
                           verbose      = FALSE)
  adj_stars <- as.matrix(sel_stars$refit)
  
  # Metodo 2: GLASSO a densidad fija (~5%)
  idx_dens <- which.min(abs(fit$sparsity - DENSIDAD_OBJETIVO))
  adj_dens <- as.matrix(fit$path[[idx_dens]])
  k_aristas_ref <- sum(adj_dens[upper.tri(adj_dens)] != 0)
  
  # Metodo 3: Baseline Correlacion de Pearson (exactamente misma densidad que GLASSO 5%)
  R_pear   <- abs(cor(ret_mat))
  diag(R_pear) <- 0
  vals_r   <- sort(R_pear[upper.tri(R_pear)], decreasing = TRUE)
  umbral_r <- vals_r[max(1, k_aristas_ref)]
  adj_pear <- (R_pear >= umbral_r) * 1
  diag(adj_pear) <- 0
  
  # Calcular metricas (con test de permutacion en los 3 metodos)
  m_stars <- calcular_metricas_completas(adj_stars, sectores_vec, n_perm = N_PERM_TEST) %>%
    mutate(metodo = "GLASSO + StARS", lambda = sel_stars$opt.lambda)
  m_dens  <- calcular_metricas_completas(adj_dens,  sectores_vec, n_perm = N_PERM_TEST) %>%
    mutate(metodo = "GLASSO (Densidad ~5%)", lambda = fit$lambda[idx_dens])
  m_pear  <- calcular_metricas_completas(adj_pear,  sectores_vec, n_perm = N_PERM_TEST) %>%
    mutate(metodo = "Pearson (Densidad ~5%)", lambda = NA_real_)
  
  res_metricas[[v$id]] <- bind_rows(m_stars, m_dens, m_pear) %>%
    mutate(id = v$id, etiqueta = v$etiqueta, regimen = v$regimen,
           f_ini = f_ini, f_fin = f_fin, n = n_obs, p = p_var, n_E = n_E, .before = 1)
  
  # Puentes sectoriales (GLASSO 5% y StARS)
  res_puentes[[v$id]] <- bind_rows(
    calcular_puentes_sector(adj_dens,  sectores_vec) %>% mutate(metodo = "GLASSO (Densidad ~5%)"),
    calcular_puentes_sector(adj_stars, sectores_vec) %>% mutate(metodo = "GLASSO + StARS")
  ) %>%
    mutate(id = v$id, etiqueta = v$etiqueta, regimen = v$regimen, .before = 1)
  
  # Curva de robustez a lo largo de la grilla de densidades (1.5% a 12%)
  idx_rango <- which(fit$sparsity >= 0.015 & fit$sparsity <= 0.12)
  res_robustez[[v$id]] <- bind_rows(lapply(idx_rango, function(k) {
    calcular_metricas_completas(fit$path[[k]], sectores_vec, n_perm = 0) %>%
      transmute(
        id              = v$id,
        etiqueta        = v$etiqueta,
        regimen         = v$regimen,
        lambda          = fit$lambda[k],
        dens_global     = dens_global,
        prop_internas_E = prop_internas_E,
        mod_gics        = mod_gics
      )
  }))
  
  # Guardar grafos para visualizacion
  grafos_store[[v$id]] <- list(
    adj_dens  = adj_dens,
    adj_stars = adj_stars,
    sectores  = sectores_vec,
    tickers   = tickers_vec,
    etiqueta  = v$etiqueta,
    regimen   = v$regimen,
    m_dens    = m_dens,
    m_stars   = m_stars
  )
  
  dt <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  log_msg(sprintf("      OK en %.1fs | p=%d (E=%d) | GLASSO 5%%: Int=%.1f%% (E-E=%d, E-R=%d, z=%.1f) | StARS (dens=%.1f%%): Int=%.1f%%",
                  dt, p_var, n_E,
                  m_dens$prop_internas_E * 100, m_dens$aristas_EE, m_dens$aristas_ER, m_dens$z_aislam_perm,
                  m_stars$dens_global * 100,
                  ifelse(is.na(m_stars$prop_internas_E), 0, m_stars$prop_internas_E * 100)))
}

cat(strrep("-", 84), "\n")
log_msg(sprintf("Estimacion completa en %.1f segundos!", as.numeric(difftime(Sys.time(), t_all, units = "secs"))))

df_met   <- bind_rows(res_metricas)
df_puen  <- bind_rows(res_puentes)
df_rob   <- bind_rows(res_robustez)
df_fech  <- bind_rows(fechas_store)

write_csv(df_met,  file.path(CARPETA_SALIDA, "parte4_metricas_finales.csv"))
write_csv(df_puen, file.path(CARPETA_SALIDA, "parte4_puentes_sectoriales.csv"))
write_csv(df_rob,  file.path(CARPETA_SALIDA, "parte4_curva_robustez.csv"))
write_csv(panel_companies, file.path(CARPETA_SALIDA, "parte4_panel_acciones.csv"))

# Imprimir tabla resumen clave en consola
cat("\n=== RESUMEN FINAL PARTE 4 (GLASSO DENSIDAD ~5% vs StARS) ===\n")
df_met %>%
  filter(metodo != "Pearson (Densidad ~5%)") %>%
  select(metodo, id, regimen, dens_global, aristas_EE, aristas_ER, prop_internas_E, ratio_aislam, mod_gics, btw_E_rel, z_aislam_perm) %>%
  mutate(across(c(dens_global, prop_internas_E), ~ round(.x * 100, 1)),
         across(c(ratio_aislam, mod_gics, btw_E_rel, z_aislam_perm), ~ round(.x, 2))) %>%
  print(n = 20, width = 160)

# ------------------------------------------------------------------------------
# 6. GRAFICOS DE NIVEL PUBLICACION (PALETA ACCESIBLE VIRIDIS / OKABE-ITO)
# ------------------------------------------------------------------------------
log_msg("Generando los 6 graficos finales en: ", CARPETA_SALIDA)

paleta_reg <- c(
  "Calma"               = "#440154",
  "Crisis No Petrolera" = "#31688E",
  "Sistemico Mixto"     = "#35B779",
  "Shock Petrolero (↓)" = "#FDE725",
  "Shock Petrolero (↑)" = "#E66101"
)

# Ajuste de contraste para etiqueta sobre amarillo en barras si hiciera falta
paleta_reg_bar <- c(
  "Calma"               = "#440154",
  "Crisis No Petrolera" = "#31688E",
  "Sistemico Mixto"     = "#35B779",
  "Shock Petrolero (↓)" = "#D99B26",
  "Shock Petrolero (↑)" = "#D94801"
)

# --- GRAFICO 1: Contexto Macro (WTI y S&P 500 con las 6 ventanas sombreadas) ---
if (file.exists(RUTA_MACRO)) {
  macro_df <- read_csv(RUTA_MACRO, show_col_types = FALSE) %>%
    mutate(
      Date = as.Date(Date),
      Serie = ifelse(Symbol == "CL=F", "Crudo WTI (USD / barril)", "Indice S&P 500 (puntos)")
    ) %>%
    filter(Date >= as.Date("2011-01-01"), !is.na(Close))
  
  p1 <- ggplot(macro_df, aes(x = Date, y = Close)) +
    geom_rect(data = df_fech,
              aes(xmin = f_ini, xmax = f_fin, ymin = -Inf, ymax = Inf, fill = regimen),
              inherit.aes = FALSE, alpha = 0.25) +
    geom_line(color = "#1E293B", linewidth = 0.55) +
    facet_wrap(~ Serie, ncol = 1, scales = "free_y") +
    scale_fill_manual(values = paleta_reg_bar) +
    labs(
      title    = "Contexto Macroeconomico (2011-2024): Ventanas de Estudio sobre WTI y S&P 500",
      subtitle = "Cada banda sombreada abarca exactamente n = 126 dias habiles (~6 meses)",
      x = NULL, y = NULL, fill = "Regimen"
    ) +
    theme_minimal(base_size = 11) +
    theme(legend.position = "bottom")
  
  ggsave(file.path(CARPETA_SALIDA, "01_contexto_macro_wti_sp500.png"), p1, width = 12, height = 6.5, dpi = 160)
} else {
  log_msg("AVISO: No se encontro ", RUTA_MACRO, ". Se omite Grafico 1.")
}

# --- GRAFICO 2: GLASSO vs Pearson a igual densidad (~5%) ---
df_p2 <- df_met %>%
  filter(metodo %in% c("GLASSO (Densidad ~5%)", "Pearson (Densidad ~5%)")) %>%
  mutate(etiqueta = factor(etiqueta, levels = ventanas$etiqueta)) %>%
  select(etiqueta, regimen, metodo, prop_internas_E, mod_gics) %>%
  pivot_longer(c(prop_internas_E, mod_gics), names_to = "indicador", values_to = "valor") %>%
  mutate(
    valor     = ifelse(indicador == "prop_internas_E", valor * 100, valor),
    indicador = ifelse(indicador == "prop_internas_E",
                       "% Aristas Internas de Energy", "Modularidad Sectorial GICS")
  )

p2 <- ggplot(df_p2, aes(x = etiqueta, y = valor, fill = metodo)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.65) +
  facet_wrap(~ indicador, scales = "free_y", ncol = 1) +
  scale_fill_manual(values = c("GLASSO (Densidad ~5%)" = "#31688E", "Pearson (Densidad ~5%)" = "#94A3B8")) +
  labs(
    title    = "GLASSO vs Pearson a Igual Densidad (~5%)",
    subtitle = "A igual cantidad de aristas, ambos metodos ordenan los regimenes de forma muy similar;\nla ventaja de GLASSO es que cada arista se interpreta como dependencia condicional (directa)",
    x = NULL, y = NULL, fill = "Metodo"
  ) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1),
        legend.position = "bottom",
        plot.margin = margin(5, 10, 5, 42))
ggsave(file.path(CARPETA_SALIDA, "02_glasso_vs_pearson_sp500.png"), p2, width = 11, height = 7, dpi = 160)

# --- GRAFICO 3: Panel multi-metrica por regimen (GLASSO 5% y StARS) ---
df_p3 <- df_met %>%
  filter(metodo %in% c("GLASSO (Densidad ~5%)", "GLASSO + StARS")) %>%
  mutate(etiqueta = factor(etiqueta, levels = ventanas$etiqueta)) %>%
  transmute(
    etiqueta, regimen, metodo,
    `1. % Conexiones Internas Energy`    = prop_internas_E * 100,
    `2. Modularidad Sectorial (GICS)`    = mod_gics,
    `3. Betweenness Relativa (E / Resto)` = btw_E_rel,
    `4. Z-Score Aislamiento (Permut.)`   = z_aislam_perm
  ) %>%
  pivot_longer(-c(etiqueta, regimen, metodo), names_to = "metrica", values_to = "valor")

p3 <- ggplot(df_p3, aes(x = etiqueta, y = valor, fill = regimen, alpha = metodo)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.68) +
  facet_wrap(~ metrica, scales = "free_y", ncol = 2) +
  scale_fill_manual(values = paleta_reg_bar) +
  scale_alpha_manual(values = c("GLASSO (Densidad ~5%)" = 0.95, "GLASSO + StARS" = 0.55)) +
  labs(
    title    = "Evidencia Topologica Completa por Regimen (Panel Fijo p ~ 120, n = 126)",
    subtitle = "Barras solida = GLASSO Densidad 5% | Barra semitransparente = GLASSO + StARS (b = 0.05)",
    x = NULL, y = NULL, fill = "Regimen", alpha = "Criterio"
  ) +
  theme_minimal(base_size = 10.5) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "bottom")

ggsave(file.path(CARPETA_SALIDA, "03_metricas_topologicas_regimen.png"), p3, width = 12.5, height = 7.8, dpi = 160)

# --- GRAFICO 4: Heatmap de puentes sectoriales (hacia donde se conecta Energy) ---
df_p4 <- df_puen %>%
  filter(metodo == "GLASSO (Densidad ~5%)") %>%
  mutate(etiqueta = factor(etiqueta, levels = ventanas$etiqueta))

p4 <- ggplot(df_p4, aes(x = etiqueta, y = sector_destino, fill = densidad_ES * 100)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = ifelse(aristas_ES > 0, aristas_ES, "0")),
            color = ifelse(df_p4$densidad_ES * 100 > max(df_p4$densidad_ES * 100, na.rm = TRUE) * 0.55, "black", "white"),
            size = 3.4, fontface = "bold") +
  scale_fill_viridis_c(option = "viridis", name = "Densidad E-Sector (%)") +
  labs(
    title    = "Mapa de Contagio: Puentes Condicionales entre Energy y Otros Sectores",
    subtitle = "GLASSO a densidad ~5% | El numero indica la cantidad exacta de aristas puente E-Sector",
    x = NULL, y = "Sector GICS conectado a Energy"
  ) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))

ggsave(file.path(CARPETA_SALIDA, "04_puentes_sectoriales_heatmap.png"), p4, width = 11, height = 6.2, dpi = 160)

# --- GRAFICO 5: Panel 2x3 de redes finales (GLASSO 5%) con tickers clave de Energy ---
png(file.path(CARPETA_SALIDA, "05_redes_finales_6_ventanas.png"), width = 1650, height = 1120, res = 150)
par(mfrow = c(2, 3), mar = c(1.2, 1.0, 3.6, 1.0))

tickers_destacar <- c("XOM", "CVX", "COP", "SLB", "EOG", "OXY")
set.seed(42)

for (nm in ventanas$id) {
  obj <- grafos_store[[nm]]
  g   <- graph_from_adjacency_matrix(obj$adj_dens, mode = "undirected", diag = FALSE)
  es_e <- tolower(obj$sectores) == "energy"
  
  mantener <- (degree(g) > 0) | es_e
  g_sub    <- induced_subgraph(g, which(mantener))
  es_e_sub <- es_e[mantener]
  tk_sub   <- obj$tickers[mantener]
  
  V(g_sub)$color       <- ifelse(es_e_sub, "#D94801", "#CBD5E1")
  V(g_sub)$frame.color <- ifelse(es_e_sub, "#7F2704", "#94A3B8")
  V(g_sub)$size        <- ifelse(es_e_sub, 6.2, 3.0)
  
  lbl <- ifelse(tk_sub %in% tickers_destacar, tk_sub, NA)
  
  el <- as_edgelist(g_sub, names = FALSE)
  if (nrow(el) > 0) {
    e_col <- ifelse(es_e_sub[el[,1]] & es_e_sub[el[,2]], "#E66101",
                    ifelse(es_e_sub[el[,1]] | es_e_sub[el[,2]], "#440154", "#CBD5E1"))
    e_lwd <- ifelse(es_e_sub[el[,1]] | es_e_sub[el[,2]], 1.4, 0.45)
  } else {
    e_col <- "#CBD5E1"; e_lwd <- 0.45
  }
  
  lay <- layout_with_fr(g_sub)
  plot(
    g_sub,
    layout             = lay,
    vertex.label       = NA,
    vertex.label.cex   = 0.65,
    vertex.label.color = "#111827",
    vertex.label.dist  = 0.4,
    edge.color         = e_col,
    edge.width         = e_lwd,
    main               = sprintf("%s\n[%s] Int: %.0f%% | E-E: %d | E-R: %d | z=%.1f",
                                 obj$etiqueta, obj$regimen,
                                 obj$m_dens$prop_internas_E * 100,
                                 obj$m_dens$aristas_EE,
                                 obj$m_dens$aristas_ER,
                                 obj$m_dens$z_aislam_perm),
    cex.main           = 0.92
  )
}
dev.off()

# --- GRAFICO 6: Curva de robustez (Aislamiento de Energy vs Densidad Global 2%-10%) ---
df_p6 <- df_rob %>%
  mutate(etiqueta = factor(etiqueta, levels = ventanas$etiqueta))

p6 <- ggplot(df_p6, aes(x = dens_global * 100, y = prop_internas_E * 100,
                        color = etiqueta, linetype = regimen)) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 1.8) +
  geom_vline(xintercept = DENSIDAD_OBJETIVO * 100, linetype = "dashed", color = "grey40") +
  scale_color_viridis_d(option = "turbo", end = 0.92) +
  scale_x_continuous(limits = c(1.5, 11)) +
  scale_y_continuous(limits = c(0, 102)) +
  labs(
    title    = "Analisis de Robustez: Aislamiento de Energy a lo largo de Distintas Densidades",
    subtitle = "Verifica que el ranking entre regimenes se mantiene estable sin depender de un unico lambda",
    x = "Densidad global de la red (%)",
    y = "% de conexiones internas de Energy",
    color = "Ventana", linetype = "Regimen"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "right")

ggsave(file.path(CARPETA_SALIDA, "06_robustez_curva_densidades.png"), p6, width = 11.5, height = 5.8, dpi = 160)

# --- BONUS OPCIONAL: Red interactiva HTML de 2022 si visNetwork esta instalado ---
if (requireNamespace("visNetwork", quietly = TRUE)) {
  log_msg("visNetwork detectado: generando red interactiva HTML de 2022...")
  obj22 <- grafos_store[["05_OilSpike_2022"]]
  g22   <- graph_from_adjacency_matrix(obj22$adj_dens, mode = "undirected", diag = FALSE)
  nodes_df <- tibble(
    id    = seq_along(obj22$tickers),
    label = obj22$tickers,
    group = obj22$sectores,
    title = paste0("<b>", obj22$tickers, "</b><br>Sector: ", obj22$sectores),
    value = ifelse(tolower(obj22$sectores) == "energy", 18, 8)
  )
  el22 <- as_edgelist(g22, names = FALSE)
  edges_df <- tibble(from = el22[, 1], to = el22[, 2])
  vis <- visNetwork::visNetwork(nodes_df, edges_df,
                                main = "S&P 500 — Shock Petrolero 2022 (GLASSO Densidad ~5%)") %>%
    visNetwork::visOptions(highlightNearest = TRUE, selectedBy = "group") %>%
    visNetwork::visPhysics(stabilization = TRUE)
  visNetwork::visSave(vis, file = file.path(CARPETA_SALIDA, "red_interactiva_2022.html"))
}

log_msg("PARTE 4 COMPLETA! Revisa CSVs y graficos en: ", normalizePath(CARPETA_SALIDA))