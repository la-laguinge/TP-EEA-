# ==============================================================================
# PARTE 3: SIMULACION CONTROLADA DE GLASSO Y SELECCION DE LAMBDA (EBIC vs StARS)
# Escenario: Red modular sintetica (4 sectores de 15 nodos, p = 60)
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

CARPETA_SIM <- "resultados_parte3_simulacion"
dir.create(CARPETA_SIM, showWarnings = FALSE, recursive = TRUE)

log_msg <- function(...) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), paste0(...)))
  flush.console()
}

# ------------------------------------------------------------------------------
# 1. FUNCION DE EVALUACION DE RECUPERACION DE ARISTAS (PRECISION, RECALL, F1)
# ------------------------------------------------------------------------------
eval_grafo <- function(adj_est, adj_true) {
  A_est  <- as.matrix(adj_est)
  A_true <- as.matrix(adj_true)
  idx    <- upper.tri(A_true)
  
  y_est  <- as.integer(A_est[idx] != 0)
  y_true <- as.integer(A_true[idx] != 0)
  
  TP <- sum(y_est == 1 & y_true == 1)
  FP <- sum(y_est == 1 & y_true == 0)
  FN <- sum(y_est == 0 & y_true == 1)
  
  prec <- if ((TP + FP) > 0) TP / (TP + FP) else 0
  rec  <- if ((TP + FN) > 0) TP / (TP + FN) else 0
  f1   <- if ((prec + rec) > 0) 2 * prec * rec / (prec + rec) else 0
  
  tibble(
    TP = TP, FP = FP, FN = FN,
    aristas_est = TP + FP,
    densidad    = mean(y_est),
    precision   = prec,
    recall      = rec,
    f1          = f1
  )
}

# Helper para convertir matriz simetrica en data.frame largo para ggplot
mat_a_df <- function(M, nombre_panel) {
  M <- as.matrix(M)
  diag(M) <- 0
  p <- nrow(M)
  expand.grid(i = seq_len(p), j = seq_len(p)) %>%
    mutate(valor = as.numeric(M), panel = nombre_panel)
}

# ------------------------------------------------------------------------------
# 2. DEMOSTRACION UNICA DETALLADA (p = 60, n = 180, 4 MODULOS DE 15 ACTIVOS)
# ------------------------------------------------------------------------------
set.seed(2026)
P_NODOS   <- 60
N_DEMO    <- 180
G_MODULOS <- 4
modulos   <- rep(paste0("Modulo ", 1:G_MODULOS), each = P_NODOS / G_MODULOS)

log_msg("Generando red sintetica modular (p=", P_NODOS, ", n=", N_DEMO, ", ", G_MODULOS, " modulos)...")
sim <- huge.generator(
  n       = N_DEMO,
  d       = P_NODOS,
  graph   = "cluster",
  g       = G_MODULOS,
  prob    = 0.35,
  v       = 0.3,
  u       = 0.1,
  verbose = FALSE
)

A_true <- as.matrix(sim$theta)
X_sim  <- sim$data
aristas_reales <- sum(A_true[upper.tri(A_true)])
log_msg(sprintf("Grafo verdadero creado: %d aristas reales (densidad = %.2f%%)",
                aristas_reales, mean(A_true[upper.tri(A_true)]) * 100))

# Ajuste GLASSO sobre una grilla fina de 30 lambdas
fit <- huge(X_sim, method = "glasso", nlambda = 30, lambda.min.ratio = 0.12, verbose = FALSE)

# Seleccion de lambda por EBIC (0.5 y 0.25) y StARS (beta = 0.05)
log_msg("Evaluando criterios EBIC y StARS sobre la demostracion...")
sel_ebic05  <- huge.select(fit, criterion = "ebic",  ebic.gamma = 0.50, verbose = FALSE)
sel_ebic025 <- huge.select(fit, criterion = "ebic",  ebic.gamma = 0.25, verbose = FALSE)
sel_stars   <- huge.select(fit, criterion = "stars", stars.thresh = 0.05, rep.num = 20, verbose = FALSE)

# Comparacion ingenua: Correlacion de Pearson con umbral |r| > 0.20 (tipico en literatura)
R_pearson    <- cor(X_sim)
A_pearson_20 <- (abs(R_pearson) > 0.20) * 1
diag(A_pearson_20) <- 0

# Comparacion justa: Correlacion de Pearson recortada a la MISMA cantidad de aristas que StARS
k_stars <- sum(as.matrix(sel_stars$refit)[upper.tri(A_true)])
vals_r  <- abs(R_pearson[upper.tri(R_pearson)])
umbral_eq <- sort(vals_r, decreasing = TRUE)[max(1, k_stars)]
A_pearson_eq <- (abs(R_pearson) >= umbral_eq) * 1
diag(A_pearson_eq) <- 0

# Tabla de desempeno de la demo
res_demo <- bind_rows(
  eval_grafo(A_pearson_20,      A_true) %>% mutate(metodo = "Pearson (|r| > 0.20)"),
  eval_grafo(A_pearson_eq,      A_true) %>% mutate(metodo = "Pearson (misma densidad StARS)"),
  eval_grafo(sel_ebic05$refit,  A_true) %>% mutate(metodo = "GLASSO + EBIC (g = 0.50)"),
  eval_grafo(sel_ebic025$refit, A_true) %>% mutate(metodo = "GLASSO + EBIC (g = 0.25)"),
  eval_grafo(sel_stars$refit,   A_true) %>% mutate(metodo = "GLASSO + StARS (b = 0.05)")
) %>%
  select(metodo, aristas_est, TP, FP, FN, precision, recall, f1)

cat("\n=== RESULTADOS DEMOSTRACION (p = 60, n = 180, aristas reales =", aristas_reales, ") ===\n")
print(res_demo %>% mutate(across(c(precision, recall, f1), ~ round(.x, 3))), n = 10)
write_csv(res_demo, file.path(CARPETA_SIM, "demo_recuperacion_aristas.csv"))

# --- GRAFICO 1: 4 Matrices comparadas (Verdadera vs Pearson vs EBIC vs StARS) ---
df_mats <- bind_rows(
  mat_a_df(A_true,           "1. Grafo Verdadero (4 modulos)"),
  mat_a_df(A_pearson_20,     "2. Correlacion Pearson (|r| > 0.20)"),
  mat_a_df(sel_ebic05$refit, "3. GLASSO + EBIC (g = 0.50)"),
  mat_a_df(sel_stars$refit,  "4. GLASSO + StARS (b = 0.05)")
) %>%
  mutate(panel = factor(panel, levels = unique(panel)))

p1 <- ggplot(df_mats, aes(x = j, y = i, fill = factor(valor))) +
  geom_tile() +
  scale_y_reverse() +
  scale_fill_manual(values = c("0" = "#F8FAFC", "1" = "#31688E"),
                    labels = c("0" = "Sin arista", "1" = "Arista"), name = NULL) +
  facet_wrap(~ panel, ncol = 2) +
  coord_equal() +
  labs(
    title    = "Recuperacion de Estructura Modular: Pearson vs. GLASSO (p = 60, n = 180)",
    subtitle = "Pearson introduce multiples falsos positivos fuera de bloque; GLASSO recupera los 4 bloques reales",
    x = "Activo (ordenado por modulo)", y = "Activo (ordenado por modulo)"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom", panel.grid = element_blank())

ggsave(file.path(CARPETA_SIM, "01_sim_matrices_comparacion.png"), p1, width = 9.5, height = 9, dpi = 150)

# --- GRAFICO 2: Curva de Precision, Recall y F1 a lo largo de lambda ---
curva_eval <- bind_rows(lapply(seq_along(fit$lambda), function(k) {
  eval_grafo(fit$path[[k]], A_true) %>%
    mutate(lambda = fit$lambda[k])
}))

curva_long <- curva_eval %>%
  select(lambda, precision, recall, f1) %>%
  pivot_longer(-lambda, names_to = "metrica", values_to = "valor") %>%
  mutate(metrica = factor(metrica, levels = c("precision", "recall", "f1"),
                          labels = c("Precision", "Recall", "F1-Score")))

lam_opt_teorico <- curva_eval$lambda[which.max(curva_eval$f1)]

p2 <- ggplot(curva_long, aes(x = lambda, y = valor, color = metrica)) +
  geom_line(linewidth = 1.1) +
  geom_vline(xintercept = lam_opt_teorico,    linetype = "dashed", color = "grey30", linewidth = 0.7) +
  geom_vline(xintercept = sel_ebic05$opt.lambda, linetype = "dotted", color = "#440154", linewidth = 0.9) +
  geom_vline(xintercept = sel_stars$opt.lambda,  linetype = "solid",  color = "#E66101", linewidth = 0.9) +
  annotate("text", x = sel_ebic05$opt.lambda, y = 0.12, label = "EBIC (0.5)", angle = 90, vjust = -0.5, size = 3.3, color = "#440154") +
  annotate("text", x = sel_stars$opt.lambda,  y = 0.12, label = "StARS (0.05)", angle = 90, vjust = -0.5, size = 3.3, color = "#E66101") +
  annotate("text", x = lam_opt_teorico,       y = 0.95, label = "Optimo F1", angle = 90, vjust = 1.3, size = 3.2, color = "grey30") +
  scale_color_viridis_d(option = "viridis", end = 0.85) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(
    title    = "Trade-off Precision / Recall segun Lambda y Seleccion Automatica",
    subtitle = "Linea gris = optimo oraculo (F1 max) | Violeta = EBIC (conservador) | Naranja = StARS (equilibrado)",
    x = "Parametro de penalizacion (lambda)", y = "Metrica de recuperacion", color = "Metrica"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")

ggsave(file.path(CARPETA_SIM, "02_sim_curva_metricas_lambda.png"), p2, width = 10.5, height = 5.8, dpi = 150)

# --- GRAFICO 3: Grafo Real vs Recuperado por GLASSO + StARS ---
png(file.path(CARPETA_SIM, "03_sim_grafos_modulos.png"), width = 1200, height = 600, res = 140)
par(mfrow = c(1, 2), mar = c(1, 1, 3, 1))

pal_mod <- viridis(G_MODULOS, option = "viridis", end = 0.9)
col_nodos <- pal_mod[as.integer(factor(modulos))]

g_true  <- graph_from_adjacency_matrix(A_true, mode = "undirected", diag = FALSE)
g_stars <- graph_from_adjacency_matrix(as.matrix(sel_stars$refit), mode = "undirected", diag = FALSE)

set.seed(42)
lay_fijo <- layout_with_fr(g_true)

plot(g_true, layout = lay_fijo, vertex.color = col_nodos, vertex.size = 7,
     vertex.label = NA, edge.color = "grey65", edge.width = 0.9,
     main = sprintf("Grafo Verdadero (4 modulos)\n%d aristas reales", ecount(g_true)))

# En el grafo estimado: verde = arista correcta (TP), rojo = falso positivo (FP)
el_est <- as_edgelist(g_stars, names = FALSE)
e_col  <- ifelse(A_true[el_est] == 1, "#35B779", "#DC2626")

plot(g_stars, layout = lay_fijo, vertex.color = col_nodos, vertex.size = 7,
     vertex.label = NA, edge.color = e_col, edge.width = 0.9,
     main = sprintf("Recuperado por GLASSO + StARS\nF1 = %.2f (Verde = TP, Rojo = FP)",
                    res_demo$f1[res_demo$metodo == "GLASSO + StARS (b = 0.05)"]))
dev.off()

# ------------------------------------------------------------------------------
# 3. MONTE CARLO RAPIDO: n = 180 (n > p) vs n = 60 (alta dimension, n = p)
# ------------------------------------------------------------------------------
N_REPLICAS <- 15
ESCENARIOS_N <- c(180, 60)
mc_lista <- list()
t_mc <- Sys.time()

log_msg("Iniciando Monte Carlo (", N_REPLICAS, " replicas x ", length(ESCENARIOS_N), " tamanos muestrales)...")

for (n_esc in ESCENARIOS_N) {
  for (rep_i in seq_len(N_REPLICAS)) {
    sim_r <- huge.generator(n = n_esc, d = P_NODOS, graph = "cluster",
                            g = G_MODULOS, prob = 0.35, v = 0.3, u = 0.1, verbose = FALSE)
    At <- as.matrix(sim_r$theta)
    Xr <- sim_r$data
    
    fit_r <- huge(Xr, method = "glasso", nlambda = 20, lambda.min.ratio = 0.15, verbose = FALSE)
    e05   <- huge.select(fit_r, criterion = "ebic",  ebic.gamma = 0.50, verbose = FALSE)
    e025  <- huge.select(fit_r, criterion = "ebic",  ebic.gamma = 0.25, verbose = FALSE)
    st    <- huge.select(fit_r, criterion = "stars", stars.thresh = 0.05, rep.num = 15, verbose = FALSE)
    
    # Pearson |r| > 0.25 como baseline simple
    Ap <- (abs(cor(Xr)) > 0.25) * 1
    diag(Ap) <- 0
    
    mc_lista[[paste0(n_esc, "_", rep_i)]] <- bind_rows(
      eval_grafo(Ap,         At) %>% mutate(metodo = "Pearson (|r|>0.25)"),
      eval_grafo(e05$refit,  At) %>% mutate(metodo = "EBIC (g=0.50)"),
      eval_grafo(e025$refit, At) %>% mutate(metodo = "EBIC (g=0.25)"),
      eval_grafo(st$refit,   At) %>% mutate(metodo = "StARS (b=0.05)")
    ) %>%
      mutate(escenario = ifelse(n_esc > P_NODOS,
                                sprintf("n = %d > p = %d (Bien condicionado)", n_esc, P_NODOS),
                                sprintf("n = %d = p = %d (Alta dimension)", n_esc, P_NODOS)),
             replica = rep_i)
  }
  log_msg(sprintf("  Escenario n = %d completado (%d replicas).", n_esc, N_REPLICAS))
}

df_mc <- bind_rows(mc_lista)
write_csv(df_mc, file.path(CARPETA_SIM, "montecarlo_f1_ebic_stars.csv"))

log_msg(sprintf("Monte Carlo terminado en %.1f segundos.", as.numeric(difftime(Sys.time(), t_mc, units = "secs"))))

cat("\n=== RESUMEN MONTE CARLO (PROMEDIO DE 15 REPLICAS) ===\n")
df_mc %>%
  group_by(escenario, metodo) %>%
  summarise(
    Precision = round(mean(precision), 3),
    Recall    = round(mean(recall), 3),
    F1_medio  = round(mean(f1), 3),
    F1_sd     = round(sd(f1), 3),
    .groups   = "drop"
  ) %>%
  print(n = 20)

# --- GRAFICO 4: Boxplot Monte Carlo F1-score ---
p4 <- ggplot(df_mc, aes(x = metodo, y = f1, fill = metodo)) +
  geom_boxplot(alpha = 0.85, outlier.alpha = 0.6) +
  facet_wrap(~ escenario) +
  scale_fill_viridis_d(option = "viridis", end = 0.9) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(
    title    = "Validacion Monte Carlo (15 replicas): Recuperacion de Aristas (F1-Score)",
    subtitle = "En alta dimension (n = p), EBIC estricto pierde sensibilidad mientras StARS mantiene mejor equilibrio",
    x = NULL, y = "F1-Score de recuperacion del grafo"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 20, hjust = 1))

ggsave(file.path(CARPETA_SIM, "04_sim_montecarlo_f1.png"), p4, width = 11, height = 5.5, dpi = 150)

log_msg("Simulacion completa! Revisa los 4 graficos en: ", normalizePath(CARPETA_SIM))