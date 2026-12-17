library(tidyverse)
library(meta)
library(metafor)
library(readxl)
library(dplyr)
library(ggplot2)

# Set working directory
setwd('/Users/golpira/Python/University of Calgary/UofC-Git/Ben Wajda/')

# Create Results folder if it does not exist
output_dir <- "Results_Shoulder_SensitivityAnalysis"

if (!dir.exists(output_dir)) {dir.create(output_dir, recursive = TRUE)}

###################### ---- Save Forest Plot ---- #################################
# Automatically change the size of figures based on the number of studies
n_studies <- nrow(data)
base_height <- 500              # minimum height
height_per_study <- 120          # pixels per study row
plot_height <- base_height + (n_studies * height_per_study)

####################################################################################
# 90d Readmission
####################################################################################
sheet_name <- '90d Readmission'
data <- read_excel('data/FINAL_NEW_GLP1_Shoulder_Data.xlsx', sheet = sheet_name)  ####### NEW DEC 14, 2026
data <- data %>% filter(Dataset_Overlap == "No") 
  
m.bin <- metabin(
  event.e = n_events_GLP_RA,   n.e = n_total_GLP_RA,
  event.c = n_events_Control, n.c = n_total_Control,
  studlab = `Study ID`, data = data,
  sm = "RR", method = "MH", MH.exact = FALSE,
  common = FALSE, random = TRUE,
  title = sheet_name, # subgroup = 
  incr = 0.5, method.incr = "only0"
)



output_file <- file.path(output_dir, paste0(sheet_name, "_Forest(Sensitivity).png"))
png(filename = output_file, width = 2800, height = plot_height, res = 300)
forest(m.bin,
       label.e = "GLP-1 RA", label.c = "Control",
       fontsize = 10,
       col.square = "black", col.square.lines = "black", col.diamond.common = "#F5EB27",
       col.diamond.random = "blue",col.diamond.lines.random = 'blue', layout = "RevMan5",
       print.tau2 = TRUE, print.I2 = TRUE)
dev.off()

cat("Forest plot saved:", output_file, "\n")
####################################################################################
# 90d ED Utilization
####################################################################################
sheet_name <- '90d ED Utilization'
data <- read_excel('data/FINAL_NEW_GLP1_Shoulder_Data.xlsx', sheet = sheet_name)  ####### NEW DEC 14, 2026
data <- data %>% filter(Dataset_Overlap == "No") 

m.bin <- metabin(
  event.e = n_events_GLP_RA,   n.e = n_total_GLP_RA,
  event.c = n_events_Control, n.c = n_total_Control,
  studlab = `Study ID`, data = data,
  sm = "RR", method = "MH", MH.exact = FALSE,
  common = FALSE, random = TRUE,
  title = sheet_name, # subgroup = 
  incr = 0.5, method.incr = "only0"
)

output_file <- file.path(output_dir, paste0(sheet_name, "_Forest(Sensitivity).png"))
png(filename = output_file, width = 2800, height = plot_height, res = 300)
forest(m.bin,
       label.e = "GLP-1 RA", label.c = "Control",
       fontsize = 10,
       col.square = "black", col.square.lines = "black", col.diamond.common = "#F5EB27",
       col.diamond.random = "blue",col.diamond.lines.random = 'blue', layout = "RevMan5",
       print.tau2 = TRUE, print.I2 = TRUE)
dev.off()

cat("Forest plot saved:", output_file, "\n")

####################################################################################
# 90d Transfusion
####################################################################################
sheet_name <- '90d Transfusion'
data <- read_excel('data/FINAL_NEW_GLP1_Shoulder_Data.xlsx', sheet = sheet_name)  ####### NEW DEC 14, 2026
data <- data %>% filter(Dataset_Overlap == "No") 

m.bin <- metabin(
  event.e = n_events_GLP_RA,   n.e = n_total_GLP_RA,
  event.c = n_events_Control, n.c = n_total_Control,
  studlab = `Study ID`, data = data,
  sm = "RR", method = "MH", MH.exact = FALSE,
  common = FALSE, random = TRUE,
  title = sheet_name, # subgroup = 
  incr = 0.5, method.incr = "only0"
)

output_file <- file.path(output_dir, paste0(sheet_name, "_Forest(Sensitivity).png"))
png(filename = output_file, width = 2800, height = plot_height, res = 300)
forest(m.bin,
       label.e = "GLP-1 RA", label.c = "Control",
       fontsize = 10,
       col.square = "black", col.square.lines = "black", col.diamond.common = "#F5EB27",
       col.diamond.random = "blue",col.diamond.lines.random = 'blue', layout = "RevMan5",
       print.tau2 = TRUE, print.I2 = TRUE)
dev.off()

cat("Forest plot saved:", output_file, "\n")

####################################################################################
# 90d Skin-Soft Tissue Infection
####################################################################################
sheet_name <- '90d Skin-Soft Tissue Infection'
data <- read_excel('data/FINAL_NEW_GLP1_Shoulder_Data.xlsx', sheet = sheet_name)  ####### NEW DEC 14, 2026
data <- data %>% filter(Dataset_Overlap == "No") 

m.bin <- metabin(
  event.e = n_events_GLP_RA,   n.e = n_total_GLP_RA,
  event.c = n_events_Control, n.c = n_total_Control,
  studlab = `Study ID`, data = data,
  sm = "RR", method = "MH", MH.exact = FALSE,
  common = TRUE, random = FALSE,
  title = sheet_name, # subgroup = 
  incr = 0.5, method.incr = "only0"
)

output_file <- file.path(output_dir, paste0(sheet_name, "_Forest(Sensitivity).png"))
png(filename = output_file, width = 2800, height = plot_height, res = 300)
forest(m.bin,
       label.e = "GLP-1 RA", label.c = "Control",
       fontsize = 10,
       col.square = "black", col.square.lines = "black", col.diamond.common = "#F5EB27",
       col.diamond.random = "blue",col.diamond.lines.random = 'blue', layout = "RevMan5",
       print.tau2 = TRUE, print.I2 = TRUE)
dev.off()

cat("Forest plot saved:", output_file, "\n")

####################################################################################
# 90d Wound Complication-Dehisc
####################################################################################
sheet_name <- '90d Wound Complication-Dehisc'
data <- read_excel('data/FINAL_NEW_GLP1_Shoulder_Data.xlsx', sheet = sheet_name)  ####### NEW DEC 14, 2026
data <- data %>% filter(Dataset_Overlap == "No") 

m.bin <- metabin(
  event.e = n_events_GLP_RA,   n.e = n_total_GLP_RA,
  event.c = n_events_Control, n.c = n_total_Control,
  studlab = `Study ID`, data = data,
  sm = "RR", method = "MH", MH.exact = FALSE,
  common = TRUE, random = FALSE,
  title = sheet_name, # subgroup = 
  incr = 0.5, method.incr = "only0"
)

output_file <- file.path(output_dir, paste0(sheet_name, "_Forest(Sensitivity).png"))
png(filename = output_file, width = 2800, height = plot_height, res = 300)
forest(m.bin,
       label.e = "GLP-1 RA", label.c = "Control",
       fontsize = 10,
       col.square = "black", col.square.lines = "black", col.diamond.common = "#F5EB27",
       col.diamond.random = "blue",col.diamond.lines.random = 'blue', layout = "RevMan5",
       print.tau2 = TRUE, print.I2 = TRUE)
dev.off()

cat("Forest plot saved:", output_file, "\n")


####################################################################################
# 90d PJI
####################################################################################
sheet_name <- '90d PJI'
data <- read_excel('data/FINAL_NEW_GLP1_Shoulder_Data.xlsx', sheet = sheet_name)  ####### NEW DEC 14, 2026
data <- data %>% filter(Dataset_Overlap == "No") 

m.bin <- metabin(
  event.e = n_events_GLP_RA,   n.e = n_total_GLP_RA,
  event.c = n_events_Control, n.c = n_total_Control,
  studlab = `Study ID`, data = data,
  sm = "RR", method = "MH", MH.exact = FALSE,
  common = TRUE, random = FALSE,
  title = sheet_name, # subgroup = 
  incr = 0.5, method.incr = "only0"
)

output_file <- file.path(output_dir, paste0(sheet_name, "_Forest(Sensitivity).png"))
png(filename = output_file, width = 2800, height = plot_height, res = 300)
forest(m.bin,
       label.e = "GLP-1 RA", label.c = "Control",
       fontsize = 10,
       col.square = "black", col.square.lines = "black", col.diamond.common = "#F5EB27",
       col.diamond.random = "blue",col.diamond.lines.random = 'blue', layout = "RevMan5",
       print.tau2 = TRUE, print.I2 = TRUE)
dev.off()

cat("Forest plot saved:", output_file, "\n")

####################################################################################
# 90d Sepsis
####################################################################################
sheet_name <- '90d Sepsis'
data <- read_excel('data/FINAL_NEW_GLP1_Shoulder_Data.xlsx', sheet = sheet_name)  ####### NEW DEC 14, 2026
data <- data %>% filter(Dataset_Overlap == "No") 

m.bin <- metabin(
  event.e = n_events_GLP_RA,   n.e = n_total_GLP_RA,
  event.c = n_events_Control, n.c = n_total_Control,
  studlab = `Study ID`, data = data,
  sm = "RR", method = "MH", MH.exact = FALSE,
  common = TRUE, random = FALSE,
  title = sheet_name, # subgroup = 
  incr = 0.5, method.incr = "only0"
)

output_file <- file.path(output_dir, paste0(sheet_name, "_Forest(Sensitivity).png"))
png(filename = output_file, width = 2800, height = plot_height, res = 300)
forest(m.bin,
       label.e = "GLP-1 RA", label.c = "Control",
       fontsize = 10,
       col.square = "black", col.square.lines = "black", col.diamond.common = "#F5EB27",
       col.diamond.random = "blue",col.diamond.lines.random = 'blue', layout = "RevMan5",
       print.tau2 = TRUE, print.I2 = TRUE)
dev.off()

cat("Forest plot saved:", output_file, "\n")

####################################################################################
# 90d Pneumonia-Respiratory
####################################################################################
sheet_name <- '90d Pneumonia-Respiratory'
data <- read_excel('data/FINAL_NEW_GLP1_Shoulder_Data.xlsx', sheet = sheet_name)  ####### NEW DEC 14, 2026
data <- data %>% filter(Dataset_Overlap == "No") 

m.bin <- metabin(
  event.e = n_events_GLP_RA,   n.e = n_total_GLP_RA,
  event.c = n_events_Control, n.c = n_total_Control,
  studlab = `Study ID`, data = data,
  sm = "RR", method = "MH", MH.exact = FALSE,
  common = FALSE, random = TRUE,
  title = sheet_name, # subgroup = 
  incr = 0.5, method.incr = "only0"
)

output_file <- file.path(output_dir, paste0(sheet_name, "_Forest(Sensitivity).png"))
png(filename = output_file, width = 2800, height = plot_height, res = 300)
forest(m.bin,
       label.e = "GLP-1 RA", label.c = "Control",
       fontsize = 10,
       col.square = "black", col.square.lines = "black", col.diamond.common = "#F5EB27",
       col.diamond.random = "blue",col.diamond.lines.random = 'blue', layout = "RevMan5",
       print.tau2 = TRUE, print.I2 = TRUE)
dev.off()

cat("Forest plot saved:", output_file, "\n")

####################################################################################
# 90d UTI
####################################################################################
sheet_name <- '90d UTI'
data <- read_excel('data/FINAL_NEW_GLP1_Shoulder_Data.xlsx', sheet = sheet_name)  ####### NEW DEC 14, 2026
data <- data %>% filter(Dataset_Overlap == "No") 

m.bin <- metabin(
  event.e = n_events_GLP_RA,   n.e = n_total_GLP_RA,
  event.c = n_events_Control, n.c = n_total_Control,
  studlab = `Study ID`, data = data,
  sm = "RR", method = "MH", MH.exact = FALSE,
  common = FALSE, random = TRUE,
  title = sheet_name, # subgroup = 
  incr = 0.5, method.incr = "only0"
)

output_file <- file.path(output_dir, paste0(sheet_name, "_Forest(Sensitivity).png"))
png(filename = output_file, width = 2800, height = plot_height, res = 300)
forest(m.bin,
       label.e = "GLP-1 RA", label.c = "Control",
       fontsize = 10,
       col.square = "black", col.square.lines = "black", col.diamond.common = "#F5EB27",
       col.diamond.random = "blue",col.diamond.lines.random = 'blue', layout = "RevMan5",
       print.tau2 = TRUE, print.I2 = TRUE)
dev.off()

cat("Forest plot saved:", output_file, "\n")
####################################################################################
# 90d AKI-Renal Failure
####################################################################################
sheet_name <- '90d AKI-Renal Failure'
data <- read_excel('data/FINAL_NEW_GLP1_Shoulder_Data.xlsx', sheet = sheet_name)  ####### NEW DEC 14, 2026
data <- data %>% filter(Dataset_Overlap == "No") 

m.bin <- metabin(
  event.e = n_events_GLP_RA,   n.e = n_total_GLP_RA,
  event.c = n_events_Control, n.c = n_total_Control,
  studlab = `Study ID`, data = data,
  sm = "RR", method = "MH", MH.exact = FALSE,
  common = FALSE, random = TRUE,
  title = sheet_name, # subgroup = 
  incr = 0.5, method.incr = "only0"
)

output_file <- file.path(output_dir, paste0(sheet_name, "_Forest(Sensitivity).png"))
png(filename = output_file, width = 2800, height = plot_height, res = 300)
forest(m.bin,
       label.e = "GLP-1 RA", label.c = "Control",
       fontsize = 10,
       col.square = "black", col.square.lines = "black", col.diamond.common = "#F5EB27",
       col.diamond.random = "blue",col.diamond.lines.random = 'blue', layout = "RevMan5",
       print.tau2 = TRUE, print.I2 = TRUE)
dev.off()

cat("Forest plot saved:", output_file, "\n")

####################################################################################
# 90d DVT
####################################################################################
sheet_name <- '90d DVT'
data <- read_excel('data/FINAL_NEW_GLP1_Shoulder_Data.xlsx', sheet = sheet_name)  ####### NEW DEC 14, 2026
data <- data %>% filter(Dataset_Overlap == "No") 

m.bin <- metabin(
  event.e = n_events_GLP_RA,   n.e = n_total_GLP_RA,
  event.c = n_events_Control, n.c = n_total_Control,
  studlab = `Study ID`, data = data,
  sm = "RR", method = "MH", MH.exact = FALSE,
  common = TRUE, random = FALSE,
  title = sheet_name, # subgroup = 
  incr = 0.5, method.incr = "only0"
)

output_file <- file.path(output_dir, paste0(sheet_name, "_Forest(Sensitivity).png"))
png(filename = output_file, width = 2800, height = plot_height, res = 300)
forest(m.bin,
       label.e = "GLP-1 RA", label.c = "Control",
       fontsize = 10,
       col.square = "black", col.square.lines = "black", col.diamond.common = "#F5EB27",
       col.diamond.random = "blue",col.diamond.lines.random = 'blue', layout = "RevMan5",
       print.tau2 = TRUE, print.I2 = TRUE)
dev.off()

cat("Forest plot saved:", output_file, "\n")
####################################################################################
# 90d PE
####################################################################################
sheet_name <- '90d PE'
data <- read_excel('data/FINAL_NEW_GLP1_Shoulder_Data.xlsx', sheet = sheet_name)  ####### NEW DEC 14, 2026
data <- data %>% filter(Dataset_Overlap == "No") 

m.bin <- metabin(
  event.e = n_events_GLP_RA,   n.e = n_total_GLP_RA,
  event.c = n_events_Control, n.c = n_total_Control,
  studlab = `Study ID`, data = data,
  sm = "RR", method = "MH", MH.exact = FALSE,
  common = TRUE, random = FALSE,
  title = sheet_name, # subgroup = 
  incr = 0.5, method.incr = "only0"
)

output_file <- file.path(output_dir, paste0(sheet_name, "_Forest(Sensitivity).png"))
png(filename = output_file, width = 2800, height = plot_height, res = 300)
forest(m.bin,
       label.e = "GLP-1 RA", label.c = "Control",
       fontsize = 10,
       col.square = "black", col.square.lines = "black", col.diamond.common = "#F5EB27",
       col.diamond.random = "blue",col.diamond.lines.random = 'blue', layout = "RevMan5",
       print.tau2 = TRUE, print.I2 = TRUE)
dev.off()

cat("Forest plot saved:", output_file, "\n")

####################################################################################
# 90d Cardiac Arrest
####################################################################################
sheet_name <- '90d Cardiac Arrest'
data <- read_excel('data/FINAL_NEW_GLP1_Shoulder_Data.xlsx', sheet = sheet_name)  ####### NEW DEC 14, 2026
data <- data %>% filter(Dataset_Overlap == "No") 

m.bin <- metabin(
  event.e = n_events_GLP_RA,   n.e = n_total_GLP_RA,
  event.c = n_events_Control, n.c = n_total_Control,
  studlab = `Study ID`, data = data,
  sm = "RR", method = "MH", MH.exact = FALSE,
  common = FALSE, random = TRUE,
  title = sheet_name, # subgroup = 
  incr = 0.5, method.incr = "only0"
)

output_file <- file.path(output_dir, paste0(sheet_name, "_Forest(Sensitivity).png"))
png(filename = output_file, width = 2800, height = plot_height, res = 300)
forest(m.bin,
       label.e = "GLP-1 RA", label.c = "Control",
       fontsize = 10,
       col.square = "black", col.square.lines = "black", col.diamond.common = "#F5EB27",
       col.diamond.random = "blue",col.diamond.lines.random = 'blue', layout = "RevMan5",
       print.tau2 = TRUE, print.I2 = TRUE)
dev.off()

cat("Forest plot saved:", output_file, "\n")
####################################################################################
# 90d MI-Cardiac Event
####################################################################################
sheet_name <- '90d MI-Cardiac Event'
data <- read_excel('data/FINAL_NEW_GLP1_Shoulder_Data.xlsx', sheet = sheet_name)  ####### NEW DEC 14, 2026
data <- data %>% filter(Dataset_Overlap == "No") 

m.bin <- metabin(
  event.e = n_events_GLP_RA,   n.e = n_total_GLP_RA,
  event.c = n_events_Control, n.c = n_total_Control,
  studlab = `Study ID`, data = data,
  sm = "RR", method = "MH", MH.exact = FALSE,
  common = FALSE, random = TRUE,
  title = sheet_name, # subgroup = 
  incr = 0.5, method.incr = "only0"
)

output_file <- file.path(output_dir, paste0(sheet_name, "_Forest(Sensitivity).png"))
png(filename = output_file, width = 2800, height = plot_height, res = 300)
forest(m.bin,
       label.e = "GLP-1 RA", label.c = "Control",
       fontsize = 10,
       col.square = "black", col.square.lines = "black", col.diamond.common = "#F5EB27",
       col.diamond.random = "blue",col.diamond.lines.random = 'blue', layout = "RevMan5",
       print.tau2 = TRUE, print.I2 = TRUE)
dev.off()

cat("Forest plot saved:", output_file, "\n")

####################################################################################
# 90d CVA-Stroke
####################################################################################
sheet_name <- '90d CVA-Stroke'
data <- read_excel('data/FINAL_NEW_GLP1_Shoulder_Data.xlsx', sheet = sheet_name)  ####### NEW DEC 14, 2026
data <- data %>% filter(Dataset_Overlap == "No") 

m.bin <- metabin(
  event.e = n_events_GLP_RA,   n.e = n_total_GLP_RA,
  event.c = n_events_Control, n.c = n_total_Control,
  studlab = `Study ID`, data = data,
  sm = "RR", method = "MH", MH.exact = FALSE,
  common = FALSE, random = TRUE,
  title = sheet_name, # subgroup = 
  incr = 0.5, method.incr = "only0"
)

output_file <- file.path(output_dir, paste0(sheet_name, "_Forest(Sensitivity).png"))
png(filename = output_file, width = 2800, height = plot_height, res = 300)
forest(m.bin,
       label.e = "GLP-1 RA", label.c = "Control",
       fontsize = 10,
       col.square = "black", col.square.lines = "black", col.diamond.common = "#F5EB27",
       col.diamond.random = "blue",col.diamond.lines.random = 'blue', layout = "RevMan5",
       print.tau2 = TRUE, print.I2 = TRUE)
dev.off()

cat("Forest plot saved:", output_file, "\n")

####################################################################################
# 90d Prosthetic Jt Dislocation
####################################################################################
sheet_name <- '90d Prosthetic Jt Dislocation'
data <- read_excel('data/FINAL_NEW_GLP1_Shoulder_Data.xlsx', sheet = sheet_name)  ####### NEW DEC 14, 2026
data <- data %>% filter(Dataset_Overlap == "No") 

m.bin <- metabin(
  event.e = n_events_GLP_RA,   n.e = n_total_GLP_RA,
  event.c = n_events_Control, n.c = n_total_Control,
  studlab = `Study ID`, data = data,
  sm = "RR", method = "MH", MH.exact = FALSE,
  common = TRUE, random = FALSE,
  title = sheet_name, # subgroup = 
  incr = 0.5, method.incr = "only0"
)

output_file <- file.path(output_dir, paste0(sheet_name, "_Forest(Sensitivity).png"))
png(filename = output_file, width = 2800, height = plot_height, res = 300)
forest(m.bin,
       label.e = "GLP-1 RA", label.c = "Control",
       fontsize = 10,
       col.square = "black", col.square.lines = "black", col.diamond.common = "#F5EB27",
       col.diamond.random = "blue",col.diamond.lines.random = 'blue', layout = "RevMan5",
       print.tau2 = TRUE, print.I2 = TRUE)
dev.off()

cat("Forest plot saved:", output_file, "\n")

####################################################################################
# 90d Revision Surgery
####################################################################################
sheet_name <- '90d Revision Surgery'
data <- read_excel('data/FINAL_NEW_GLP1_Shoulder_Data.xlsx', sheet = sheet_name)  ####### NEW DEC 14, 2026
data <- data %>% filter(Dataset_Overlap == "No") 

m.bin <- metabin(
  event.e = n_events_GLP_RA,   n.e = n_total_GLP_RA,
  event.c = n_events_Control, n.c = n_total_Control,
  studlab = `Study ID`, data = data,
  sm = "RR", method = "MH", MH.exact = FALSE,
  common = TRUE, random = FALSE,
  title = sheet_name, # subgroup = 
  incr = 0.5, method.incr = "only0"
)

output_file <- file.path(output_dir, paste0(sheet_name, "_Forest(Sensitivity).png"))
png(filename = output_file, width = 2800, height = plot_height, res = 300)
forest(m.bin,
       label.e = "GLP-1 RA", label.c = "Control",
       fontsize = 10,
       col.square = "black", col.square.lines = "black", col.diamond.common = "#F5EB27",
       col.diamond.random = "blue",col.diamond.lines.random = 'blue', layout = "RevMan5",
       print.tau2 = TRUE, print.I2 = TRUE)
dev.off()

cat("Forest plot saved:", output_file, "\n")

####################################################################################
# 2yr PJI
####################################################################################
sheet_name <- '2yr PJI'
data <- read_excel('data/FINAL_NEW_GLP1_Shoulder_Data.xlsx', sheet = sheet_name)  ####### NEW DEC 14, 2026
data <- data %>% filter(Dataset_Overlap == "No") 

m.bin <- metabin(
  event.e = n_events_GLP_RA,   n.e = n_total_GLP_RA,
  event.c = n_events_Control, n.c = n_total_Control,
  studlab = `Study ID`, data = data,
  sm = "RR", method = "MH", MH.exact = FALSE,
  common = TRUE, random = FALSE,
  title = sheet_name, # subgroup = 
  incr = 0.5, method.incr = "only0"
)

output_file <- file.path(output_dir, paste0(sheet_name, "_Forest(Sensitivity).png"))
png(filename = output_file, width = 2800, height = plot_height, res = 300)
forest(m.bin,
       label.e = "GLP-1 RA", label.c = "Control",
       fontsize = 10,
       col.square = "black", col.square.lines = "black", col.diamond.common = "#F5EB27",
       col.diamond.random = "blue",col.diamond.lines.random = 'blue', layout = "RevMan5",
       print.tau2 = TRUE, print.I2 = TRUE)
dev.off()

cat("Forest plot saved:", output_file, "\n")

####################################################################################
# 2yr Periprosthetic Fracture
####################################################################################
sheet_name <- '2yr Periprosthetic Fracture'
data <- read_excel('data/FINAL_NEW_GLP1_Shoulder_Data.xlsx', sheet = sheet_name)  ####### NEW DEC 14, 2026
data <- data %>% filter(Dataset_Overlap == "No") 

m.bin <- metabin(
  event.e = n_events_GLP_RA,   n.e = n_total_GLP_RA,
  event.c = n_events_Control, n.c = n_total_Control,
  studlab = `Study ID`, data = data,
  sm = "RR", method = "MH", MH.exact = FALSE,
  common = TRUE, random = FALSE,
  title = sheet_name, # subgroup = 
  incr = 0.5, method.incr = "only0"
)

output_file <- file.path(output_dir, paste0(sheet_name, "_Forest(Sensitivity).png"))
png(filename = output_file, width = 2800, height = plot_height, res = 300)
forest(m.bin,
       label.e = "GLP-1 RA", label.c = "Control",
       fontsize = 10,
       col.square = "black", col.square.lines = "black", col.diamond.common = "#F5EB27",
       col.diamond.random = "blue",col.diamond.lines.random = 'blue', layout = "RevMan5",
       print.tau2 = TRUE, print.I2 = TRUE)
dev.off()

cat("Forest plot saved:", output_file, "\n")

####################################################################################
# 2yr Periprosthetic Dislocation
####################################################################################
sheet_name <- '2yr Periprosthetic Dislocation'
data <- read_excel('data/FINAL_NEW_GLP1_Shoulder_Data.xlsx', sheet = sheet_name)  ####### NEW DEC 14, 2026
data <- data %>% filter(Dataset_Overlap == "No") 

m.bin <- metabin(
  event.e = n_events_GLP_RA,   n.e = n_total_GLP_RA,
  event.c = n_events_Control, n.c = n_total_Control,
  studlab = `Study ID`, data = data,
  sm = "RR", method = "MH", MH.exact = FALSE,
  common = FALSE, random = TRUE,
  title = sheet_name, # subgroup = 
  incr = 0.5, method.incr = "only0"
)

output_file <- file.path(output_dir, paste0(sheet_name, "_Forest(Sensitivity).png"))
png(filename = output_file, width = 2800, height = plot_height, res = 300)
forest(m.bin,
       label.e = "GLP-1 RA", label.c = "Control",
       fontsize = 10,
       col.square = "black", col.square.lines = "black", col.diamond.common = "#F5EB27",
       col.diamond.random = "blue",col.diamond.lines.random = 'blue', layout = "RevMan5",
       print.tau2 = TRUE, print.I2 = TRUE)
dev.off()

cat("Forest plot saved:", output_file, "\n")

####################################################################################
# 2yr Aseptic-Mech Loosening
####################################################################################
sheet_name <- '2yr Aseptic-Mech Loosening'
data <- read_excel('data/FINAL_NEW_GLP1_Shoulder_Data.xlsx', sheet = sheet_name)  ####### NEW DEC 14, 2026
data <- data %>% filter(Dataset_Overlap == "No") 

m.bin <- metabin(
  event.e = n_events_GLP_RA,   n.e = n_total_GLP_RA,
  event.c = n_events_Control, n.c = n_total_Control,
  studlab = `Study ID`, data = data,
  sm = "RR", method = "MH", MH.exact = FALSE,
  common = TRUE, random = FALSE,
  title = sheet_name, # subgroup = 
  incr = 0.5, method.incr = "only0"
)

output_file <- file.path(output_dir, paste0(sheet_name, "_Forest(Sensitivity).png"))
png(filename = output_file, width = 2800, height = plot_height, res = 300)
forest(m.bin,
       label.e = "GLP-1 RA", label.c = "Control",
       fontsize = 10,
       col.square = "black", col.square.lines = "black", col.diamond.common = "#F5EB27",
       col.diamond.random = "blue",col.diamond.lines.random = 'blue', layout = "RevMan5",
       print.tau2 = TRUE, print.I2 = TRUE)
dev.off()

cat("Forest plot saved:", output_file, "\n")

####################################################################################
# 2yr All-Cause Revision
####################################################################################
sheet_name <- '2yr All-Cause Revision'
data <- read_excel('data/FINAL_NEW_GLP1_Shoulder_Data.xlsx', sheet = sheet_name)  ####### NEW DEC 14, 2026
data <- data %>% filter(Dataset_Overlap == "No") 

m.bin <- metabin(
  event.e = n_events_GLP_RA,   n.e = n_total_GLP_RA,
  event.c = n_events_Control, n.c = n_total_Control,
  studlab = `Study ID`, data = data,
  sm = "RR", method = "MH", MH.exact = FALSE,
  common = FALSE, random = TRUE,
  title = sheet_name, # subgroup = 
  incr = 0.5, method.incr = "only0"
)

output_file <- file.path(output_dir, paste0(sheet_name, "_Forest(Sensitivity).png"))
png(filename = output_file, width = 2800, height = plot_height, res = 300)
forest(m.bin,
       label.e = "GLP-1 RA", label.c = "Control",
       fontsize = 10,
       col.square = "black", col.square.lines = "black", col.diamond.common = "#F5EB27",
       col.diamond.random = "blue",col.diamond.lines.random = 'blue', layout = "RevMan5",
       print.tau2 = TRUE, print.I2 = TRUE)
dev.off()

cat("Forest plot saved:", output_file, "\n")


####################################################################################
# ALL OUTCOMES
####################################################################################

library(tidyverse)
library(meta)
library(metafor)
library(readxl)
library(dplyr)
library(ggplot2)

# Set working directory
setwd('/Users/golpira/Python/University of Calgary/UofC-Git/Ben Wajda/')

# Create Results folder if it does not exist
output_dir <- "Results_Shoulder_SensitivityAnalysis"

if (!dir.exists(output_dir)) {dir.create(output_dir, recursive = TRUE)}

###################### ---- Save Forest Plot ---- #################################
# Automatically change the size of figures based on the number of studies
n_studies <- nrow(data)
base_height <- 0             # minimum height
height_per_study <- 80         # pixels per study row
plot_height <- base_height + (n_studies * height_per_study)

####################################################################################


# Read Excel worksheet
data <- read_excel(
  "data/FINAL_NEW_GLP1_Shoulder_Data.xlsx",
  sheet = sheet_name
)

# Run meta-analysis
m.bin <- metabin(
  event.e = n_events_GLP_RA,
  n.e = n_total_GLP_RA,
  event.c = n_events_Control,
  n.c = n_total_Control,
  studlab = Outcome,
  data = data,
  sm = "RR",
  method = "MH",
  MH.exact = FALSE,
  common = FALSE,
  random = TRUE,
  title = sheet_name,
  subgroup = Group,
  incr = 0.5,
  method.incr = "only0"
)

# --------------------------------------------------
# Identify statistically significant individual rows
# --------------------------------------------------

# Significant AND favors GLP-1 RA
# RR < 1 means fewer events in the GLP-1 RA group

significant_GLPRA <- !is.na(m.bin$upper) &
  (m.bin$upper < 0)

# Assign colors
row_colors <- ifelse(significant_GLPRA, "red", "black")
square_colors <- ifelse(significant_GLPRA, "red", "black")
# --------------------------------------------------

output_file <- file.path(output_dir,paste0(sheet_name, "_Forest_OVERALLOUTCOMES.png"))
png(filename = output_file,width = 2500, height = plot_height,res = 300)

forest(
  m.bin,
  label.e = "GLP-1 RA",
  label.c = "Control",
  fontsize = 10,
  layout = "RevMan5",
  
  # Remove all pooled estimates
  overall = FALSE,
  common = FALSE,
  random = FALSE,
  subgroup = FALSE,
  common.subgroup = FALSE,
  random.subgroup = FALSE,
  
  # Keep individual outcomes
  study.results = TRUE,
  
  # Remove weights
  weight.study = 'same',
  
  # Display only selected columns
  leftcols = c("studlab", "event.e", "n.e",
               "event.c", "n.c"),
  rightcols = c("effect", "ci"),
  
  # Individual outcome colors
  col.study = row_colors,
  col.square = square_colors,
  col.square.lines = row_colors,
  
  # Remove heterogeneity statistics
  hetstat = FALSE,
  overall.hetstat = FALSE,
  subgroup.hetstat = FALSE
)

dev.off()

cat("Forest plot saved:", output_file, "\n")
cat("Number of significant individual outcomes:",sum(significant), "\n")
