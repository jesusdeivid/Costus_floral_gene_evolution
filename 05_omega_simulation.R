### ===============================================================
###  Fitting the asymptotic model for 22 species
###  Produces: individual charts, a single dashboard, tables, and a heatmap
### ===============================================================

library(tidyverse)
library(broom)
library(ggplot2)
library(patchwork)
library(viridis)

### ---------------------------------------------------------------
### Function: extract species name = last part after "_"
### ---------------------------------------------------------------

get_species_name <- function(filename) {
  base <- gsub(".tsv$", "", basename(filename))
  parts <- strsplit(base, "_")[[1]]
  tail(parts, 1)
}

### ---------------------------------------------------------------
### Function: asymptotic model fitting
### ---------------------------------------------------------------

fit_asym_model <- function(df) {
  
  df <- df %>%
    mutate(
      omega = as.numeric(omega),
      ds = as.numeric(ds)
    ) %>%
    filter(
      !is.na(omega), !is.na(ds),
      omega > 0, omega <= 3,
      ds > 0, ds <= 3
    )
  
  if (nrow(df) < 20) {
    return(list(ok = FALSE, message = "insufficient data"))
  }
  
  start_vals <- list(
    omega0 = min(df$omega, na.rm = TRUE),
    lambda = 0.01
  )
  
  mod <- try(
    nls(
      omega ~ 1 + (omega0 - 1) * exp(-lambda * ds),
      data = df,
      start = start_vals,
      algorithm = "port",
      lower = c(omega0 = 0, lambda = 0),
      upper = c(omega0 = 5, lambda = 5)
    ),
    silent = TRUE
  )
  
  if (inherits(mod, "try-error")) {
    return(list(ok = FALSE, message = "nls error"))
  }
  
  est <- coef(mod)
  omega0 <- est["omega0"]
  lambda <- est["lambda"]
  half_life <- log(2) / lambda
  AIC_mod <- AIC(mod)
  
  return(list(
    ok = TRUE,
    model = mod,
    data = df,
    omega0 = omega0,
    lambda = lambda,
    half_life = half_life,
    AIC = AIC_mod
  ))
}

### ---------------------------------------------------------------
### Input files
### ---------------------------------------------------------------

input_dir <- "./"     
output_dir <- "resultados_assintotico"
dir.create(output_dir, showWarnings = FALSE)

arquivos <- list.files(input_dir, pattern = "*.tsv$", full.names = TRUE)

### ---------------------------------------------------------------
### Main Loop 
### ---------------------------------------------------------------

resultados_lista <- list()
plots_lista <- list()

for (file in arquivos) {
  
  sp <- get_species_name(file)
  message("\n=== Running model to: ", sp, " ===")
  
  df <- read_tsv(file, show_col_types = FALSE)
  colnames(df) <- tolower(colnames(df))
  
  if (!("omega" %in% colnames(df)) || !("ds" %in% colnames(df))) {
    message("File lacks 'omega' or 'ds' columns. Skipping")
    next
  }
  
  res <- fit_asym_model(df)
  
  if (!res$ok) {
    message("Failed: ", res$message)
    next
  }
  
  ### Individual plot
  p <- ggplot(res$data, aes(x = ds, y = omega)) +
    geom_point(alpha = 0.30, color = "black") +
    stat_function(
      fun = function(x) 1 + (res$omega0 - 1) * exp(-res$lambda * x),
      linewidth = 1.2,
      color = "red"
    ) +
    labs(
      title = paste("Adjuste asymptotic –", sp),
      x = "dS",
      y = "ω (dN/dS)"
    ) +
    theme_bw(base_size = 11)
  
  ### save plot
  ggsave(
    file.path(output_dir, paste0(sp, "_adjuste.png")),
    p, width = 6, height = 5
  )
  
  ### save plot to panel
  plots_lista[[sp]] <- p
  
  ### save parameters
  resultados_lista[[sp]] <- tibble(
    especie = sp,
    omega0 = res$omega0,
    lambda = res$lambda,
    half_life = res$half_life,
    AIC = res$AIC
  )
}

### ---------------------------------------------------------------
### Final table
### ---------------------------------------------------------------

tabela_final <- bind_rows(resultados_lista)
write_tsv(tabela_final, file.path(output_dir, "asymptotic_final_parameters.tsv"))
print(tabela_final)

### ---------------------------------------------------------------
### Single panel with all species
### ---------------------------------------------------------------

painel <- wrap_plots(plots_lista, ncol = 4) +
  plot_annotation(
    title = "Asymptotic Model Fitting – 22 Species",
    theme = theme(plot.title = element_text(size = 18, face = "bold"))
  )

ggsave(
  file.path(output_dir, "panel_22_species.png"),
  painel, width = 22, height = 18
)

### ---------------------------------------------------------------
### Heatmap of λ
### ---------------------------------------------------------------

gg_heat <- ggplot(tabela_final, aes(x = especie, y = 1, fill = lambda)) +
  geom_tile() +
  scale_fill_viridis(option = "magma") +
  labs(
    title = "Heatmap – Rate (λ)",
    x = "Species",
    y = ""
  ) +
  theme_minimal(base_size = 12) +
  theme(axis.text.y = element_blank())

ggsave(
  file.path(output_dir, "heatmap_lambda.png"),
  gg_heat, width = 12, height = 3
)

message("\n\n=== Script completed successfully ===\n")
