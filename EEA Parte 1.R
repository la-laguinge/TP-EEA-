# ==============================================================================
# VALIDACION FINAL PARTE 1: PANEL BALANCEADO (p ~ 120), EBIC vs StARS,
# HORIZONTE n=126 vs n=252 Y MAPA DE PUENTES SECTORIALES DE ENERGY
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
# 1. CONFIGURACION
# ------------------------------------------------------------------------------
RUTA_STOCKS       <- "sp500_stocks_clean.csv"
RUTA_COMPANIES    <- "sp500_companies.csv"
CARPETA_SALIDA    <- "validacion_parte1_final"

K_POR_SECTOR      <- 10            # Top 10 por sector + TODAS las de Energy (p ~ 120)
HORIZONTES_N      <- c(126, 252)   # Compara 6 meses vs 1 ano
NLAMBDA           <- 20            # Grilla equilibrada para velocidad + precision
LAMBDA_MIN_RATIO  <- 0.25
DENSIDAD_OBJETIVO <- 0.05          # 5% (~350 aristas en p ~ 120)
STARS_REP         <- 15            # Submuestras para StARS (rapido y estable)
STARS_THRESH      <- 0.05          # Umbral de inestabilidad beta = 0.05

dir.create(CARPETA_SALIDA, showWarnings = FALSE, recursive = TRUE)

log_msg <- function(...) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), paste0(...)))
  flush.console()
}

# ------------------------------------------------------------------------------
# 2. CARGA Y CONSTRUCCION DE PANEL FIJO BALANCEADO (2011-2024)
# ------------------------------------------------------------------------------
log_msg("Cargando datos limpios y armando panel balanceado 2011-2024...")
stocks_raw    <- read_csv(RUTA_STOCKS, show_col_types = FALSE)
companies_raw <- read_csv(RUTA_COMPANIES, show_col_types = FALSE)

col_precio <- intersect(c("Adj Close", "Adj.Close", "adj_close", "Close", "close"), names(stocks_raw))[1]
col_sector <- intersect(c("Sector", "GICS Sector", "sector"), names(companies_raw))[1]
col_size   <- intersect(c("Marketcap", "Weight", "marketcap"), names(companies_raw))[1]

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

# Exigir cobertura completa desde 2011-07-01 hasta 2024-12-20 para que p sea fijo
fechas_ref <- sort(unique(stocks$Date[stocks$Date >= as.Date("2011-07-01")]))
n_ref      <- length(fechas_ref)

cobertura <- stocks %>%
  filter(Date >= as.Date("2011-07-01")) %>%
  group_by(Symbol) %>%
  summarise(n_dias = n(), .groups = "drop") %>%
  filter(n_dias >= floor(0.995 * n_ref))

companies_full <- companies %>%
  semi_join(cobertura, by = "Symbol")

sel_energy <- companies_full %>% filter(tolower(Sector) == "energy")
sel_otros  <- companies_full %>%
  filter(tolower(Sector) != "energy") %>%
  group_by(Sector) %>%
  slice_max(order_by = Size, n = K_POR_SECTOR, with_ties = FALSE) %>%
  ungroup()

panel_companies <- bind_rows(sel_energy, sel_otros)
stocks_panel    <- stocks %>% semi_join(panel_companies, by = "Symbol")
fechas_disp     <- sort(unique(stocks_panel$Date))

log_msg(sprintf("Panel fijo listo: p = %d tickers (%d Energy + %d de otros %d sectores)",
                nrow(panel_companies), nrow(sel_energy), nrow(sel_otros),
                n_distinct(sel_otros$Sector)))

# ------------------------------------------------------------------------------
# 3. VENTANAS DEPURADAS (REEMPLAZA SVB 2023 POR SELL-OFF FED/TRADE 2018)
# ------------------------------------------------------------------------------
ventanas <- tibble::tribble(
  ~id,                   ~fecha_inicio, ~regimen,
  "01_Calma_2017",       "2017-01-03",  "Calma",
  "02_Calma_2024",       "2024-01-02",  "Calma",
  "03_OilCrash_2014",    "2014-09-02",  "Shock Petrolero",
  "04_OilBottom_2015",   "2015-10-01",  "Shock Petrolero",
  "05_OilSpike_2022",    "2022-01-03",  "Shock Petrolero",
  "06_NoOil_Euro2011",   "2011-07-01",  "Crisis No Petrolera",
  "07_NoOil_Fed2018",    "2018-09-04",  "Crisis No Petrolera",
  "08_Mixto_COVID2020",  "2020-02-03",  "Sistemico Mixto"
) %>%
  mutate(fecha_inicio = as.Date(fecha_inicio))

# ------------------------------------------------------------------------------
# 4. FUNCIONES DE METRICAS Y PUENTES SECTORIALES
# ------------------------------------------------------------------------------
calcular_metricas <- function(adj_mat, sectores_vec) {
  diag(adj_mat) <- 0
  p     <- nrow(adj_mat)
  idx_E <- which(tolower(sectores_vec) == "energy")
  idx_R <- which(tolower(sectores_vec) != "energy")
  n_E   <- length(idx_E)
  n_R   <- length(idx_R)
  
  aristas_tot <- sum(adj_mat) / 2
  dens_global <- aristas_tot / (p * (p - 1) / 2)
  aristas_EE  <- sum(adj_mat[idx_E, idx_E]) / 2
  aristas_ER  <- sum(adj_mat[idx_E, idx_R])
  
  D_in  <- aristas_EE / (n_E * (n_E - 1) / 2)
  D_out <- aristas_ER / (n_E * n_R)
  
  prop_int <- if ((aristas_EE + aristas_ER) > 0) aristas_EE / (aristas_EE + aristas_ER) else NA_real_
  ratio    <- if (!is.na(D_out) && D_out > 0) D_in / D_out else if (D_in > 0) Inf else NA_real_
  
  g <- graph_from_adjacency_matrix(adj_mat, mode = "undirected", diag = FALSE)
  mod_gics <- if (aristas_tot > 0) modularity(g, as.integer(factor(sectores_vec))) else NA_real_
  
  tibble(
    aristas_tot     = aristas_tot,
    dens_global     = dens_global,
    aristas_EE      = aristas_EE,
    aristas_ER      = aristas_ER,
    D_in            = D_in,
    D_out           = D_out,
    prop_internas_E = prop_int,
    ratio_aislam    = ratio,
    mod_gics        = mod_gics
  )
}

calcular_puentes_sector <- function(adj_mat, sectores_vec) {
  diag(adj_mat) <- 0
  idx_E  <- which(tolower(sectores_vec) == "energy")
  otros  <- sort(unique(sectores_vec[tolower(sectores_vec) != "energy"]))
  bind_rows(lapply(otros, function(sec) {
    idx_S    <- which(sectores_vec == sec)
    aristas  <- sum(adj_mat[idx_E, idx_S, drop = FALSE])
    posibles <- length(idx_E) * length(idx_S)
    tibble(
      sector_destino = sec,
      aristas_ES     = aristas,
      densidad_ES    = if (posibles > 0) aristas / posibles else NA_real_
    )
  }))
}

# ------------------------------------------------------------------------------
# 5. LOOP PRINCIPAL: n = 126 y n = 252 | EBIC + StARS + Densidad 5%
# ------------------------------------------------------------------------------
res_metricas <- list()
res_curvas   <- list()
res_puentes  <- list()
t_all        <- Sys.time()
total_corr   <- length(HORIZONTES_N) * nrow(ventanas)
paso         <- 0

set.seed(123)
log_msg("Corriendo ", total_corr, " ajustes (8 ventanas x 2 horizontes) con EBIC + StARS...")
cat(strrep("-", 82), "\n"); flush.console()

for (N_DIAS in HORIZONTES_N) {
  for (i in seq_len(nrow(ventanas))) {
    paso <- paso + 1
    t0   <- Sys.time()
    v    <- ventanas[i, ]
    
    idx_ini <- which(fechas_disp >= v$fecha_inicio)[1]
    # Si es 2024 con 252 dias y faltan pocos dias al final del CSV, retrocede lo minimo
    if (!is.na(idx_ini) && (idx_ini + N_DIAS > length(fechas_disp))) {
      idx_ini <- length(fechas_disp) - N_DIAS
    }
    fechas_v <- fechas_disp[idx_ini:(idx_ini + N_DIAS)]
    f_ini    <- min(fechas_v)
    f_fin    <- max(fechas_v)
    
    log_msg(sprintf("[%2d/%2d] n=%d | %-18s (%s -> %s) ...",
                    paso, total_corr, N_DIAS, v$id, f_ini, f_fin))
    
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
    n_obs <- nrow(ret_mat)
    p_var <- ncol(ret_mat)
    n_E   <- sum(tolower(sectores_vec) == "energy")
    
    X_npn <- huge.npn(ret_mat, npn.func = "truncation", verbose = FALSE)
    
    fit <- huge(
      X_npn,
      method           = "glasso",
      nlambda          = NLAMBDA,
      lambda.min.ratio = LAMBDA_MIN_RATIO,
      verbose          = FALSE
    )
    
    # 1) EBIC (gamma = 0.5)
    sel_ebic  <- huge.select(fit, criterion = "ebic", ebic.gamma = 0.5, verbose = FALSE)
    adj_ebic  <- as.matrix(sel_ebic$refit)
    
    # 2) StARS (estabilidad por submuestreo)
    sel_stars <- huge.select(fit, criterion = "stars",
                             stars.thresh = STARS_THRESH,
                             rep.num      = STARS_REP,
                             verbose      = FALSE)
    adj_stars <- as.matrix(sel_stars$refit)
    
    # 3) Densidad controlada (~5%)
    idx_dens  <- which.min(abs(fit$sparsity - DENSIDAD_OBJETIVO))
    adj_dens  <- as.matrix(fit$path[[idx_dens]])
    
    m_ebic  <- calcular_metricas(adj_ebic,  sectores_vec) %>% mutate(criterio = "EBIC (g=0.5)", lambda = sel_ebic$opt.lambda)
    m_stars <- calcular_metricas(adj_stars, sectores_vec) %>% mutate(criterio = "StARS (b=0.05)", lambda = sel_stars$opt.lambda)
    m_dens  <- calcular_metricas(adj_dens,  sectores_vec) %>% mutate(criterio = sprintf("Densidad ~%.0f%%", DENSIDAD_OBJETIVO*100),
                                                                     lambda = fit$lambda[idx_dens])
    
    clave <- paste0("n", N_DIAS, "_", v$id)
    
    res_metricas[[clave]] <- bind_rows(m_ebic, m_stars, m_dens) %>%
      mutate(horizonte = paste0("n = ", N_DIAS), id = v$id, regimen = v$regimen,
             f_ini = f_ini, f_fin = f_fin, n = n_obs, p = p_var, n_E = n_E, .before = 1)
    
    res_curvas[[clave]] <- tibble(
      horizonte = paste0("n = ", N_DIAS),
      id        = v$id,
      regimen   = v$regimen,
      lambda    = fit$lambda,
      sparsity  = fit$sparsity,
      lam_ebic  = sel_ebic$opt.lambda,
      lam_stars = sel_stars$opt.lambda
    )
    
    # Desglose de puentes externos por sector (para StARS y Densidad 5%)
    p_stars <- calcular_puentes_sector(adj_stars, sectores_vec) %>% mutate(criterio = "StARS (b=0.05)")
    p_dens  <- calcular_puentes_sector(adj_dens,  sectores_vec) %>% mutate(criterio = sprintf("Densidad ~%.0f%%", DENSIDAD_OBJETIVO*100))
    
    res_puentes[[clave]] <- bind_rows(p_stars, p_dens) %>%
      mutate(horizonte = paste0("n = ", N_DIAS), id = v$id, regimen = v$regimen, .before = 1)
    
    dt <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    log_msg(sprintf("        OK en %.1fs | p=%d (E=%d) | Dens -> EBIC: %.2f%% | StARS: %.2f%% (Int E: %.0f%%, E-R: %d) | 5%% (Int E: %.0f%%, E-R: %d)",
                    dt, p_var, n_E,
                    m_ebic$dens_global*100, m_stars$dens_global*100,
                    ifelse(is.na(m_stars$prop_internas_E), 0, m_stars$prop_internas_E*100), m_stars$aristas_ER,
                    ifelse(is.na(m_dens$prop_internas_E), 0, m_dens$prop_internas_E*100), m_dens$aristas_ER))
  }
}

cat(strrep("-", 82), "\n")
log_msg(sprintf("Listo en %.1f segundos totales!", as.numeric(difftime(Sys.time(), t_all, units = "secs"))))

df_met     <- bind_rows(res_metricas)
df_curvas  <- bind_rows(res_curvas)
df_puentes <- bind_rows(res_puentes)

write_csv(df_met,     file.path(CARPETA_SALIDA, "validacion_metricas_p120.csv"))
write_csv(df_puentes, file.path(CARPETA_SALIDA, "puentes_energy_por_sector.csv"))

# Resumen rapido en consola para StARS
cat("\n=== RESUMEN StARS (n=126 vs n=252) ===\n")
df_met %>%
  filter(grepl("StARS", criterio)) %>%
  select(horizonte, id, regimen, dens_global, aristas_EE, aristas_ER, prop_internas_E, ratio_aislam, mod_gics) %>%
  mutate(across(c(dens_global, prop_internas_E), ~ round(.x * 100, 1)),
         across(c(ratio_aislam, mod_gics), ~ round(.x, 2))) %>%
  print(n = 30, width = 140)

# ------------------------------------------------------------------------------
# 6. GRAFICOS DE VALIDACION (PALETA VIRIDIS / ACCESIBLE)
# ------------------------------------------------------------------------------
paleta_reg <- c(
  "Calma"               = "#440154",
  "Crisis No Petrolera" = "#31688E",
  "Sistemico Mixto"     = "#35B779",
  "Shock Petrolero"     = "#E66101"
)

# --- GRAFICO 1: Curva lambda vs densidad (n=126 vs n=252) + EBIC vs StARS ---
p1 <- ggplot(df_curvas, aes(x = lambda, y = sparsity * 100, color = horizonte)) +
  geom_line(linewidth = 0.9) +
  geom_vline(aes(xintercept = lam_ebic,  color = horizonte), linetype = "dotted", linewidth = 0.8) +
  geom_vline(aes(xintercept = lam_stars, color = horizonte), linetype = "solid",  linewidth = 0.7, alpha = 0.75) +
  facet_wrap(~ id, ncol = 4, scales = "free_x") +
  scale_color_manual(values = c("n = 126" = "#3B528B", "n = 252" = "#E66101")) +
  labs(
    title    = "Estabilidad de GLASSO con Panel Balanceado (p ~ 120): n = 126 vs n = 252",
    subtitle = "Linea vertical solida = StARS (b=0.05) | Linea punteada = EBIC (g=0.5)",
    x        = "Parametro de penalizacion (lambda)",
    y        = "Densidad de la red (%)",
    color    = "Horizonte"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")

ggsave(file.path(CARPETA_SALIDA, "01_curvas_ebic_stars_n126_vs_n252.png"), p1, width = 13, height = 6.5, dpi = 150)

# --- GRAFICO 2: Aislamiento de Energy por criterio y horizonte ---
df_p2 <- df_met %>%
  filter(!grepl("EBIC", criterio)) %>%
  mutate(id = factor(id, levels = ventanas$id))

p2 <- ggplot(df_p2, aes(x = id, y = prop_internas_E * 100, fill = regimen)) +
  geom_col(width = 0.72) +
  geom_text(aes(label = sprintf("%.0f%%", prop_internas_E * 100)), vjust = -0.35, size = 2.9) +
  facet_grid(horizonte ~ criterio) +
  scale_fill_manual(values = paleta_reg) +
  scale_y_continuous(limits = c(0, 112)) +
  labs(
    title    = "Aislamiento de Energy (% de aristas internas) segun Criterio y Horizonte",
    subtitle = "Panel fijo balanceado (p ~ 120) | Comparacion entre seleccion automatica StARS y Densidad fija ~5%",
    x        = NULL,
    y        = "% de conexiones internas (E-E / Total E)",
    fill     = "Regimen"
  ) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "bottom")

ggsave(file.path(CARPETA_SALIDA, "02_aislamiento_energy_stars_vs_dens5.png"), p2, width = 13, height = 7.5, dpi = 150)

# --- GRAFICO 3: Heatmap de puentes externos de Energy por sector destino ---
df_p3 <- df_puentes %>%
  filter(grepl("Densidad", criterio)) %>%
  mutate(id = factor(id, levels = ventanas$id))

p3 <- ggplot(df_p3, aes(x = id, y = sector_destino, fill = densidad_ES * 100)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = ifelse(aristas_ES > 0, aristas_ES, "")), color = "white", size = 3.1, fontface = "bold") +
  facet_wrap(~ horizonte, ncol = 1) +
  scale_fill_viridis_c(option = "viridis", direction = 1, name = "Densidad E-Sector (%)") +
  labs(
    title    = "Hacia que sectores se conecta Energy en cada regimen? (Densidad global ~5%)",
    subtitle = "Color = densidad de conexiones entre Energy y cada sector | Numero = cantidad de aristas puente",
    x        = NULL,
    y        = "Sector GICS destino"
  ) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))

ggsave(file.path(CARPETA_SALIDA, "03_puentes_sectoriales_energy.png"), p3, width = 11.5, height = 8.5, dpi = 150)

log_msg("Archivos guardados en: ", normalizePath(CARPETA_SALIDA))