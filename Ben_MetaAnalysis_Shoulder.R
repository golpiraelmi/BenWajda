library(tidyverse)
library(meta)
library(metafor)
library(readxl)
library(dplyr)
library(ggplot2)

# Set working directory
setwd('/Users/golpira/Python/University of Calgary/UofC-Git/Ben Wajda/')

# Create Results folder if not exists
if (!dir.exists("Results_Shoulder")) dir.create("Results_Shoulder")

# ------------------------------------------------------------------
# 1) Forest plots (fixed/random based on I² > 50%)
# ------------------------------------------------------------------
# all_sheets  <- excel_sheets('data/Final GLP1 Shoulder Data.xlsx') ####### OLD
all_sheets  <- excel_sheets('data/FINAL_NEW_GLP1_Shoulder_Data.xlsx') ####### NEW DEC 14, 2026


sheet_names <- setdiff(all_sheets, c("Stats Template","Overall Outcomes","Desired Outcomes","Raw Data","Overall Outcomes","Stats Mid Data"  ))



cat("Starting forest plot generation...\n")

for (sheet_name in sheet_names) {
  cat("\n=== Processing sheet:", sheet_name, "===\n")
  
  # data <- read_excel('data/Final GLP1 Shoulder Data.xlsx', sheet = sheet_name)  ##### NEW
  data <- read_excel('data/FINAL_NEW_GLP1_Shoulder_Data.xlsx', sheet = sheet_name)  ####### NEW DEC 14, 2026
  
  
 
  
  # data <-data %>%filter(StudyID != "Ranson 2025") %>%  # Exclude Ranson 2025
  #   na.omit()
  
  
  
  if (nrow(data) == 0) {
    cat("  No data after na.omit(). Skipping.\n")
    next
  }
  
  ## ---- Fixed-effect model to check heterogeneity ----
  m.fixed <- metabin(
    event.e = n_events_GLP_RA,   n.e = n_total_GLP_RA,
    event.c = n_events_Control, n.c = n_total_Control,
    studlab = `Study ID`, data = data,
    sm = "RR", method = "MH", MH.exact = FALSE,
    common = TRUE, random = FALSE,
    title = sheet_name, # subgroup = 
    incr = 0.5, method.incr = "only0", #allstudies = TRUE
  )
  
  I2   <- m.fixed$I2
  Tau2 <- m.fixed$tau^2
  
  ## ---- Choose model: Random if I² > 50% ----
  if (I2 > 0.50) {
    cat("  -> Using RANDOM-EFFECTS (I² =", round(I2*100, 1), "%, τ² =", round(Tau2, 4), ")\n")
    m.bin <- metabin(
      event.e = n_events_GLP_RA,   n.e = n_total_GLP_RA,
      event.c = n_events_Control, n.c = n_total_Control,
      studlab = `Study ID`, data = data,
      sm = "RR", method = "MH", MH.exact = FALSE,
      common = FALSE, random = TRUE,
      method.tau = "REML", method.ci = "knha",
      title = sheet_name,  #subgroup = 
      incr = 0.5, method.incr = "only0", #allstudies = TRUE
    )
  } else {
    cat("  -> Using FIXED-EFFECT (I² =", round(I2*100, 1), "%, τ² =", round(Tau2, 4), ")\n")
    m.bin <- m.fixed
  }
  
  ## ---- Save Forest Plot ----
  ###################### FOR SIZE OF PLOT
  n_studies <- nrow(data)
  
  base_height <- 500              # minimum height
  height_per_study <- 120          # pixels per study row
  plot_height <- base_height + (n_studies * height_per_study)
  ###################### 
  
  png(file = file.path("Results_Shoulder", paste0(sheet_name, "_Forest.png")),
      width = 2800, height = plot_height, res = 300)
  forest(m.bin,
         label.e = "GLP-1 RA", label.c = "Control",
         fontsize = 10,
         col.square = "black", col.diamond.common = "#F5EB27",
         col.diamond.random = "blue", layout = "RevMan5",
         print.tau2 = TRUE, print.I2 = TRUE)
  dev.off()
  
  cat("  Forest plot saved.\n")
}






# ------------------------------------------------------------------
# 2) Publication Bias: Egger's, Trim-and-Fill + Funnel Plot
# ------------------------------------------------------------------
cat("\nStarting publication bias analysis...\n")

for (sheet_name in sheet_names) {
  cat("\n======================================\n")
  cat("Publication Bias Analysis:", sheet_name, "\n")
  cat("======================================\n")
  
  # data <- read_excel('data/Final GLP1 Shoulder Data.xlsx', sheet = sheet_name) %>%
  data <- read_excel('data/FINAL_NEW_GLP1_Shoulder_Data.xlsx', sheet = sheet_name) %>% ####### NEW DEC 14, 2026
    na.omit()
  
  # data <-data %>%filter(StudyID != "Ranson 2025") # Exclude Ranson 2025
  
  if (nrow(data) == 0) {
    cat("  No data. Skipping.\n")
    next
  }
  
  ## ---- Overall Random-Effects Model (no subgroups) ----
  m.overall <- metabin(
    event.e = n_events_GLP_RA,   n.e = n_total_GLP_RA,
    event.c = n_events_Control, n.c = n_total_Control,
    studlab = `Study ID`, data = data,
    sm = "OR", method = "MH", MH.exact = FALSE,
    common = FALSE, random = TRUE,
    method.tau = "DL", method.ci = "knha",
    incr = 0.5, allstudies = TRUE
  )
  
  ## ---- Egger’s Test ------------------------------------------------
  cat("\nEgger's Test for Funnel Plot Asymmetry\n")
  cat("--------------------------------------\n")
  if (nrow(data) >= 7) {
    egger_test <- metabias(m.overall, k.min = 7, method.bias = "linreg")
    print(egger_test)
  } else {
    cat("  < 7 studies → Egger’s test skipped.\n")
  }
  
  ## ---- Trim-and-Fill + Funnel Plot ---------------------------------
  if (nrow(data) >= 3) {  # Need at least 3 for funnel
    cat("\nTrim-and-Fill Analysis\n")
    cat("--------------------------------------\n")
    tf <- trimfill(m.overall)
    print(tf)
    
    ## Extract observed studies
    n_obs <- nrow(data)
    obs_df <- data.frame(
      TE      = tf$TE[1:n_obs],
      seTE    = tf$seTE[1:n_obs],
      studlab = tf$studlab[1:n_obs],
      # Surgery = factor(data$Surgery),
      type    = "Observed"
    )
    
    ## Extract imputed studies (if any)
    if (tf$k0 > 0) {
      imp_df <- data.frame(
        TE      = tf$TE[(n_obs + 1):length(tf$TE)],
        seTE    = tf$seTE[(n_obs + 1):length(tf$seTE)],
        studlab = paste("Imputed", 1:tf$k0),
        # Surgery = NA,
        type    = "Imputed"
      )
      funnel_df <- rbind(obs_df, imp_df)
    } else {
      funnel_df <- obs_df
    }
    
    ## Pooled estimate
    pooled_log <- tf$TE.random
    
    ## ---- Build 95% pseudo-confidence funnel lines ----
    max_se <- max(funnel_df$seTE, na.rm = TRUE) * 1.2
    contour_se <- seq(0.01, max_se, length.out = 200)
    lower_ci <- pooled_log - 1.96 * contour_se
    upper_ci <- pooled_log + 1.96 * contour_se
    
    contour_lines <- rbind(
      data.frame(se = contour_se, bound = lower_ci, side = "lower"),
      data.frame(se = contour_se, bound = upper_ci, side = "upper")
    )
    
    ## ---- ggplot2 Funnel Plot 
    p <- ggplot() +
      
      # 95% pseudo-confidence contour
      geom_line(data = contour_lines, 
                aes(x = bound, y = se, group = side),
                color = "gray60", linetype = "dashed", linewidth = 0.7) +
      
      # Observed studies
      geom_point(data = subset(funnel_df, type == "Observed"),
                 aes(x = TE, y = seTE), #, color = "blue"
                 size = 2, alpha = 0.9) +
      
      # Study labels
      geom_text(data = subset(funnel_df, type == "Observed"),
                aes(x = TE, y = seTE, label = studlab),
                hjust = 1, nudge_x = -0.05, size = 2, color = "black", fontface = "plain") +
      
      # Imputed studies (red, if any)
      geom_point(data = subset(funnel_df, type == "Imputed"),
                 aes(x = TE, y = seTE), color = "red", size = 2, shape = 1) +
      
      # Pooled effect line
      geom_vline(xintercept = pooled_log, color = "black", size = 0.8) +
      
      # Scales
      scale_y_reverse(breaks = scales::pretty_breaks(n = 6),
                      limits = c(max_se, 0)) +
      scale_x_continuous(breaks = scales::pretty_breaks(n = 8)) +
      
      # Labels
      labs(
        x = "Log Odds Ratio (GLP-1 RA vs. Control)",
        y = "Standard Error",
        title = paste0("Funnel Plot – ", sheet_name),
        # color = "Surgery Type",
        caption = if(tf$k0 > 0) paste(tf$k0, "studies imputed (red circles)") else "No studies imputed"
      ) +
      
      # Theme
      theme_bw(base_size = 13) +
      theme(
        plot.title = element_text(face = "bold", hjust = 0.5),
        plot.caption = element_text(size = 10, color = "gray50"),
        legend.position = "bottom",
        panel.grid.minor = element_blank()
      ) +
      guides(color = guide_legend(override.aes = list(size = 4)))
    
     
    
    ## Save
    ggsave(filename = file.path("Results_Shoulder/Funnel_Plots", paste0(sheet_name, "_Funnel.png")),
           plot = p, width = 9, height = 7, dpi = 300)
    
    cat("  Funnel plot saved\n")
    
  } else {
    cat("  < 3 studies → Funnel plot skipped.\n")
  }
}


cat("\n=== ALL ANALYSES COMPLETED SUCCESSFULLY ===\n")
