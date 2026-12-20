# ==============================================================================
# PARTE 0: DESCARGA DE DATOS DESDE YAHOO FINANCE (quantmod)
# Genera en la raiz del proyecto:
#   - sp500_stocks_clean.csv : precios ajustados diarios (Date, Symbol, Adj Close)
#                              de las 118 acciones del panel, 2010-2024
#   - macro_wti_sp500.csv    : cierres diarios del crudo WTI (CL=F) y del
#                              indice S&P 500 (^GSPC) (Date, Symbol, Close)
# Se descargan solo las 118 acciones del panel (listadas en
# resultados_parte4_sp500/parte4_panel_acciones.csv) para que el archivo pese
# poco. Las Partes 1 y 4 vuelven a seleccionar exactamente ese mismo panel.
# Nota: Yahoo Finance recalcula los precios ajustados de forma retroactiva
# (dividendos, splits), asi que una descarga nueva puede dar metricas
# levemente distintas a las publicadas en resultados_parte4_sp500/.
# Ejecutar desde la carpeta raiz del proyecto. Tarda unos minutos.
# ==============================================================================

suppressPackageStartupMessages({
  library(quantmod)
  library(dplyr)
  library(readr)
})

FECHA_DESDE <- "2010-01-01"
FECHA_HASTA <- "2025-01-01"   # quantmod excluye el ultimo dia: llega a 2024-12-31

panel <- read_csv("resultados_parte4_sp500/parte4_panel_acciones.csv", show_col_types = FALSE)
tickers <- unique(panel$Symbol)
cat("Acciones a descargar:", length(tickers), "\n")

descargar <- function(simbolo, tipo = c("ajustado", "cierre")) {
  tipo <- match.arg(tipo)
  for (intento in 1:3) {
    x <- tryCatch(
      getSymbols(simbolo, src = "yahoo", from = FECHA_DESDE, to = FECHA_HASTA,
                 auto.assign = FALSE, warnings = FALSE),
      error = function(e) NULL
    )
    if (!is.null(x)) {
      valores <- if (tipo == "ajustado") Ad(x) else Cl(x)
      return(tibble(Date = as.Date(index(x)), Symbol = simbolo,
                    valor = as.numeric(valores)))
    }
    Sys.sleep(2 * intento)   # espera antes de reintentar (limite de Yahoo)
  }
  NULL
}

# --- 1. Precios ajustados de las 118 acciones ---
lista <- list()
fallidos <- character(0)
for (i in seq_along(tickers)) {
  s <- tickers[i]
  cat(sprintf("[%3d/%d] %s\n", i, length(tickers), s))
  d <- descargar(s, "ajustado")
  if (is.null(d)) fallidos <- c(fallidos, s) else lista[[s]] <- d
  Sys.sleep(0.5)
}

stocks <- bind_rows(lista) %>%
  filter(!is.na(valor)) %>%
  rename(`Adj Close` = valor) %>%
  arrange(Symbol, Date)

write_csv(stocks, "sp500_stocks_clean.csv")
cat("\nsp500_stocks_clean.csv:", nrow(stocks), "filas,",
    n_distinct(stocks$Symbol), "acciones\n")

if (length(fallidos) > 0) {
  cat("ATENCION: no se pudieron descargar:", paste(fallidos, collapse = ", "),
      "\nVolver a correr el script antes de usar los datos.\n")
}

# --- 2. Contexto macro: crudo WTI y S&P 500 ---
macro <- bind_rows(descargar("CL=F", "cierre"), descargar("^GSPC", "cierre")) %>%
  filter(!is.na(valor)) %>%
  rename(Close = valor) %>%
  arrange(Symbol, Date)

write_csv(macro, "macro_wti_sp500.csv")
cat("macro_wti_sp500.csv:", nrow(macro), "filas\n")
