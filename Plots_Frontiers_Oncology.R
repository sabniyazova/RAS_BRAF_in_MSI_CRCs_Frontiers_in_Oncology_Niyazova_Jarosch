# RAS_BRAF_in_MSI_CRCs_Frontiers_in_Oncology_Niyazova_Jarosch

install.packages("readxl")
install.packages("ggplot2", dependencies = TRUE)
install.packages("dplyr", dependencies = TRUE)
install.packages("tidyverse")
install.packages("survival")
install.packages("survminer")
install.packages("ggeffects")

library(ggplot2)
library(dplyr)
library(tidyverse)
library(readxl)
library(survival)
library(survminer)
library(ggeffects)
library(ggsurvfit)
library(readxl)

# Table S2 

# Fisher's Exact test template

data <- matrix(c(), nrow = x, byrow = TRUE)
dimnames(data) <- list(c("x", "y", "z"), c("I-II", "III", "IV")) 
print(data) 
fisher.test(data)

# Kruskal-Wallis test: age

data1 <- c(79, 86, 85, 60, 69, 69, 56, 61, 56, 40, 64, 83, 80, 80, 80, 79, 78, 82, 83, 59, 80, 66, 72, 69, 88, 76, 81, 86, 69, 78, 81, 72, 64, 77, 77, 74, 81, 57, 73, 70, 83, 73, 74, 54, 88, 61, 80, 73, 86, 77, 76, 70, 91, 84, 71, 83, 66, 77, 80, 84, 86, 88, 58, 68, 64, 74, 83, 84, 57, 43, 77, 51, 86, 82, 56, 54, 88, 89, 47, 79, 75, 58, 83, 73, 80, 76, 65, 81, 77, 69, 50, 66, 88, 69, 78, 78, 58, 60, 67, 63, 45, 70, 67, 50, 29, 68, 77, 85, 70, 51, 77, 67, 85, 59, 84, 59, 65, 78, 51, 83, 83, 89, 49, 72, 45, 73, 54, 82, 51, 55, 77, 54, 78, 86, 74, 47, 73, 73, 72, 62, 83, 78, 84, 72, 67, 65, 61, 56)
data2 <- c(70, 52, 65, 82, 59, 74, 87, 49, 42, 89, 65, 69, 70, 76, 63, 67, 84, 47, 84, 50, 87, 64, 78, 70, 55, 69, 79, 50, 68, 69, 82, 85, 84, 52, 47, 79, 85, 80, 17, 76, 73, 75, 78, 73, 39, 79, 76, 59, 69, 75, 75, 83, 75, 63, 83, 77, 79, 76, 49, 81, 73, 52, 40, 80, 52, 44, 59, 68, 38, 74)
data3 <- c(88, 79, 83, 73, 84, 41, 81, 76, 69, 38, 77, 72, 46, 47, 65, 57, 46, 81, 40, 40, 63, 64, 48, 49, 33)

kruskal.test(list(data1, data2, data3))

# Table S3 + Figure 1 Frequency Stack Plots KRAS/NRAS/BRAF in stage I-II, III, IV + Fisher's Exact test

df <- read_excel("Data_table_RAS_RAF_MSI_Frontiers.xlsx")

# BRAF Stack plot

create_mutation_barchart <- function(df, BRAFstatus, BRAF) {
  
  df <- df %>%
    mutate(
      status = case_when(
        grepl("BRAF-MUT", !!sym(BRAFstatus)) ~ paste0(BRAF, " mutation"),
        grepl("BRAF-WT", !!sym(BRAFstatus)) ~ paste0(BRAF, " wildtype"),
        TRUE ~ "MD"
      )
    )
  
  plot_data <- df %>%
    filter(status != "MD") %>%
    count(UICC, status) %>%
    group_by(UICC) %>%
    mutate(
      total = sum(n),
      percentage = n / total * 100
    ) %>%
    ungroup()
  
  color_values <- c("green", "blue")
  names(color_values) <- c(paste0(BRAF, " mutation"), paste0(BRAF, " wildtype"))
  
  # Plot
  p <- ggplot(plot_data, aes(x = UICC, y = percentage, fill = status)) +
    geom_col(position = "stack", color = "black", size = 0.3, width = 0.7) +
    scale_fill_manual(values = color_values) +
    labs(
      y = "Proportion (%)",
      x = NULL
    ) +
    theme_classic() +
    theme(
      axis.text.x = element_text(size = 14, face = "bold"),
      axis.text.y = element_text(size = 13),
      axis.title.y = element_text(size = 14, face = "bold"),
      legend.position = "right",
      legend.direction = "vertical",
      legend.title = element_blank(),
      legend.text = element_text(size = 14)
    )
  print("Absolute counts per UICC stage and status:")
  print(plot_data %>% select(UICC, status, n))
  
  return(list(plot = p, data = plot_data))
}

braf_result <- create_mutation_barchart(df, "BRAFstatus", "BRAF")
braf_result$plot        
braf_result$data         

ggsave("Figure1A.jpg", braf_result$plot, width = 7.08661, height = 5.49, dpi = 1200)

# Fisher's Exact BRAF

data <- matrix(c(76, 67, 38, 28, 7, 18), nrow = 3, byrow = TRUE)
dimnames(data) <- list(c("I-II", "III", "IV"), c("mut", "wt"))
print(data) 
fisher.test(data[c("III", "I-II"), ])
fisher.test(data[c("IV", "I-II"), ])

# KRAS Stack plot

create_mutation_barchart <- function(df, KRASstatus, KRAS) {
  
  df <- df %>%
    mutate(
      status = case_when(
        grepl("KRAS-MUT", !!sym(KRASstatus)) ~ paste0(KRAS, " mutation"),
        grepl("KRAS-WT", !!sym(KRASstatus)) ~ paste0(KRAS, " wildtype"),
        TRUE ~ "MD"
      )
    )
  
  plot_data <- df %>%
    filter(status != "MD") %>%
    count(UICC, status) %>%
    group_by(UICC) %>%
    mutate(
      total = sum(n),
      percentage = n / total * 100
    ) %>%
    ungroup()
  
  color_values <- c("green", "blue")
  names(color_values) <- c(paste0(KRAS, " mutation"), paste0(KRAS, " wildtype"))
  
  p <- ggplot(plot_data, aes(x = UICC, y = percentage, fill = status)) +
    geom_col(position = "stack", color = "black", size = 0.3, width = 0.7) +
    scale_fill_manual(values = color_values) +
    labs(
      y = "Proportion (%)",
      x = NULL
    ) +
    theme_classic() +
    theme(
      axis.text.x = element_text(size = 14, face = "bold"),
      axis.text.y = element_text(size = 13),
      axis.title.y = element_text(size = 14, face = "bold"),
      legend.position = "right",
      legend.direction = "vertical",
      legend.title = element_blank(),
      legend.text = element_text(size = 14)
    )
  
  print("Absolute counts per UICC stage and status:")
  print(plot_data %>% select(UICC, status, n))
  
  return(list(plot = p, data = plot_data))
}

kras_result <- create_mutation_barchart(df, "KRASstatus", "KRAS")
kras_result$plot        
kras_result$data         

ggsave("Figure1B.jpg", kras_result$plot, width = 7.08661, height = 5.49, dpi = 1200)

# Fisher's Exact KRAS

data <- matrix(c(27, 104, 12, 51, 9, 13), nrow = 3, byrow = TRUE)
dimnames(data) <- list(c("I-II", "III", "IV"), c("mut", "wt"))
print(data) 
fisher.test(data[c("III", "I-II"), ])
fisher.test(data[c("IV", "I-II"), ])


# NRAS Stack plot

create_mutation_barchart <- function(df, NRASstatus, NRAS) {
  
  df <- df %>%
    mutate(
      status = case_when(
        grepl("NRAS-MUT", !!sym(NRASstatus)) ~ paste0(NRAS, " mutation"),
        grepl("NRAS-WT", !!sym(NRASstatus)) ~ paste0(NRAS, " wildtype"),
        TRUE ~ "MD"
      )
    )
  
  plot_data <- df %>%
    filter(status != "MD") %>%
    count(UICC, status) %>%
    group_by(UICC) %>%
    mutate(
      total = sum(n),
      percentage = n / total * 100
    ) %>%
    ungroup()
  
  color_values <- c("green", "blue")
  names(color_values) <- c(paste0(NRAS, " mutation"), paste0(NRAS, " wildtype"))
  
  p <- ggplot(plot_data, aes(x = UICC, y = percentage, fill = status)) +
    geom_col(position = "stack", color = "black", size = 0.3, width = 0.7) +
    scale_fill_manual(values = color_values) +
    labs(
      y = "Proportion (%)",
      x = NULL
    ) +
    theme_classic() +
    theme(
      axis.text.x = element_text(size = 14, face = "bold"),
      axis.text.y = element_text(size = 13),
      axis.title.y = element_text(size = 14, face = "bold"),
      legend.position = "right",
      legend.direction = "vertical",
      legend.title = element_blank(),
      legend.text = element_text(size = 14)
    )
  
  print("Absolute counts per UICC and status:")
  print(plot_data %>% select(UICC, status, n))
  
  return(list(plot = p, data = plot_data))
}

nras_result <- create_mutation_barchart(df, "NRASstatus", "NRAS")
nras_result$plot    
nras_result$data        

ggsave("Figure1C.jpg", nras_result$plot, width = 7.08661, height = 5.49, dpi = 1200)

# Fisher's Exact NRAS

data <- matrix(c(2, 141, 2, 63, 0, 24), nrow = 3, byrow = TRUE)
dimnames(data) <- list(c("I-II", "III", "IV"), c("mut", "wt")) 
print(data) 
fisher.test(data[c("III", "I-II"), ])
fisher.test(data[c("IV", "I-II"), ])

# Table S4a + Figure 2 Survival Analysis Kaplan Meier Plot + Log-rank test

df <- read_excel("Data_table_RAS_RAF_MSI_Frontiers.xlsx")

# OS stage I-II vs. III vs. IV

df_os <- df[df$survival_time > 0 & !is.na(df$event),]
surv_obj <- Surv(time = df_os$survival_time, event = df_os$event)
survdiff(Surv(survival_time, event) ~ UICC, data = df_os)
survfit(Surv(survival_time, event) ~ UICC, data = df_os)
fit <- survfit2(Surv(survival_time, event) ~ UICC, data = df_os)

# OS log-rank I-II vs. III vs. IV 

log_rank_test <- survdiff(Surv(survival_time, event) ~ UICC, data = df_os)
p_value <- 1 - pchisq(log_rank_test$chisq, length(log_rank_test$n) - 1)
p_value_formatted <- ifelse(p_value < 0.001, "p < 0.001", paste("p =", round(p_value, 3)))
cat("Log-rank test p-value:", p_value_formatted, "\n")

# OS I-II vs. III vs. IV Kaplan Meier Plot

plot1 <- fit %>%
  ggsurvfit(linewidth = 0.8) +
  add_risktable(height = 0.25, fontsize = 5) +
  add_pvalue(
    location = "annotation",
    prepend_p = TRUE,
    pvalue_fun = function(x) {
      ifelse(x < 0.001, "<0.001", sprintf("%.2f", x))
    },
    size = 5,
    x = 170,
    y = 0.9
  ) +
  scale_color_manual(values = c("blue", "orange", "red")) +
  scale_fill_manual(values = c("blue", "orange", "red")) +
  coord_cartesian(ylim = c(0, 1)) +
  scale_y_continuous(
    breaks = seq(0, 1, 0.2),
    labels = function(x) format(x, nsmall = 1)
  ) +
  scale_ggsurvfit(
    x_scales = list(expand = expansion(mult = c(0.05, 0.08)), breaks = seq(0, 200, 50)),
    y_scales = list(breaks = seq(0, 1, 0.2),
                    labels = function(x) format(x, nsmall = 1))
  ) +
  labs(
    x = "Overall survival (months)",
    y = "Survival probability",
    color = NULL, fill = NULL
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.title.x = element_text(size = 18, face = "bold"),
    axis.title.y = element_text(size = 18, face = "bold"),
    axis.text.x = element_text(size = 18),
    axis.text.y = element_text(size = 18),
    legend.text = element_text(size = 18),
    legend.title = element_blank(),
    legend.position = "top",
    plot.margin = margin(t = 10, r = 60, b = 10, l = 10, unit = "pt")
  )

print(plot1)

ggsave("Figure2A.jpg", plot1, width = 7.08661, height = 5.13, dpi = 1200)

# PFS stage I-II vs. III vs. IV 

df_pfs <- df[df$pfsurvival_time > 0 & !is.na(df$pfevent),]
surv_obj <- Surv(time = df_pfs$pfsurvival_time, event = df_pfs$pfevent)
survdiff(Surv(pfsurvival_time, pfevent) ~ UICC, data = df_pfs)
survfit(Surv(pfsurvival_time, pfevent) ~ UICC, data = df_pfs)
fit <- survfit2(Surv(pfsurvival_time, pfevent) ~ UICC, data = df_pfs)

# PFS log-rank I-II vs. III vs. IV  

log_rank_test <- survdiff(Surv(pfsurvival_time, pfevent) ~ UICC, data = df_pfs)
p_value <- 1 - pchisq(log_rank_test$chisq, length(log_rank_test$n) - 1)
p_value_formatted <- ifelse(p_value < 0.001, "p < 0.001", paste("p =", round(p_value, 3)))
cat("Log-rank test p-value:", p_value_formatted, "\n")

# PFS Kaplan Meier Plot I-II vs. III vs. IV  

plot2 <- fit %>%
  ggsurvfit(linewidth = 0.8) +
  add_risktable(height = 0.25, fontsize = 5) +
  add_pvalue(
    location = "annotation",
    prepend_p = TRUE,
    pvalue_fun = function(x) {
      ifelse(x < 0.001, "<0.001", sprintf("%.2f", x))
    },
    size = 5,
    x = 100,
    y = 0.9
  ) +
  scale_color_manual(values = c("blue", "orange", "red")) +
  scale_fill_manual(values = c("blue", "orange", "red")) +
  coord_cartesian(ylim = c(0, 1)) +
  scale_ggsurvfit(
    x_scales = list(expand = expansion(mult = c(0.05, 0.08)), breaks = seq(0, 120, 30)),
    y_scales = list(breaks = seq(0, 1, 0.2),
                    labels = function(x) format(x, nsmall = 1))
  ) +
  labs(
    x = "Progression-free survival (months)",
    y = "Survival probability",
    color = NULL, fill = NULL
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.title.x = element_text(size = 18, face = "bold"),
    axis.title.y = element_text(size = 18, face = "bold"),
    axis.text.x = element_text(size = 18),
    axis.text.y = element_text(size = 18),
    legend.text = element_text(size = 18),
    legend.title = element_blank(),
    legend.position = "top",
    plot.margin = margin(t = 10, r = 60, b = 10, l = 10, unit = "pt")
  )

print(plot2)
ggsave("Figure2B.jpg", plot2, width = 7.08661, height = 5.13, dpi = 1200)

# OS BRAF-mut vs BRAF-wildtype 

df_os <- df[df$survival_time > 0 & !is.na(df$event)& df$BRAFstatus != "MD",]
surv_obj <- Surv(time = df_os$survival_time, event = df_os$event)
survdiff(Surv(survival_time, event) ~ BRAFstatus, data = df_os)
survfit(Surv(survival_time, event) ~ BRAFstatus, data = df_os)
fit <- survfit2(Surv(survival_time, event) ~ BRAFstatus, data = df_os)

# OS log-rank BRAF-mut vs BRAF-wildtype

log_rank_test <- survdiff(Surv(survival_time, event) ~ BRAFstatus, data = df_os)
p_value <- 1 - pchisq(log_rank_test$chisq, length(log_rank_test$n) - 1)
p_value_formatted <- ifelse(p_value < 0.001, "p < 0.001", paste("p =", round(p_value, 3)))
cat("Log-rank test p-value:", p_value_formatted, "\n")

# OS Kaplan Meier Plot BRAF-mut vs BRAF-wildtype

plot3 <- fit %>%
  ggsurvfit(linewidth = 0.8) +
  add_risktable(height = 0.25, fontsize = 5) +
  add_pvalue(
    location = "annotation",
    x = 170,     
    y = 0.9,    
    size = 5,
    pvalue_fun = function(x) sprintf("%.3f", x)
  ) +
  scale_color_manual(values = c("darkgreen", "blue")) +
  scale_fill_manual(values = c("darkgreen", "blue")) +
  coord_cartesian(ylim = c(0, 1)) +  # wichtig für Grenzen
  scale_ggsurvfit(
    x_scales = list(expand = expansion(mult = c(0.05, 0.08)), breaks = seq(0, 200, 50)),
    y_scales = list(breaks = seq(0, 1, 0.2),
                    labels = function(x) format(x, nsmall = 1))
  ) +
  labs(
    x = "Overall survival (months)",
    y = "Survival probability",
    color = NULL, fill = NULL
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.title.x = element_text(size = 18, face = "bold"),
    axis.title.y = element_text(size = 18, face = "bold"),
    axis.text.x = element_text(size = 18),
    axis.text.y = element_text(size = 18),
    legend.text = element_text(size = 18),
    legend.title = element_blank(),
    legend.position = "top",
    plot.margin = margin(t = 10, r = 40, b = 10, l = 10, unit = "pt")
  )

print(plot3)
ggsave("Figure2C.jpg", plot3, width = 7.08661, height = 5.13, dpi = 1200)

# PFS BRAF-mut vs BRAF-wildtype 

df <- read_excel("OS PFS RAS RAF.xlsx")
df_pfs <- df[df$pfsurvival_time > 0 & !is.na(df$pfevent)& df$BRAFstatus != "MD",]
survdiff(Surv(pfsurvival_time, pfevent) ~ BRAFstatus, data = df_pfs)
survfit(Surv(pfsurvival_time, pfevent) ~ BRAFstatus, data = df_pfs)
fit <- survfit2(Surv(pfsurvival_time, pfevent) ~ BRAFstatus, data = df_pfs)


# PFS log-rank BRAF-mut vs BRAF-wildtype 

log_rank_test <- survdiff(Surv(pfsurvival_time, pfevent) ~ BRAFstatus, data = df_pfs)
p_value <- 1 - pchisq(log_rank_test$chisq, length(log_rank_test$n) - 1)
p_value_formatted <- ifelse(p_value < 0.001, "p < 0.001", paste("p =", round(p_value, 3)))
cat("Log-rank test p-value:", p_value_formatted, "\n")

# PFS Kaplan Meier Plot BRAF-mut vs BRAF-wildtype 

plot4 <- fit %>%
  ggsurvfit(linewidth = 0.8) +
  add_risktable(height = 0.25, fontsize = 5) +
  add_pvalue(
    location = "annotation",
    x = 100,      
    y = 0.9,  
    size = 5,
    pvalue_fun = function(x) sprintf("%.2f", x)
  ) +
  scale_color_manual(values = c("darkgreen", "blue")) +
  scale_fill_manual(values = c("darkgreen", "blue")) +
  coord_cartesian(ylim = c(0, 1)) +  # wichtig für Grenzen
  scale_ggsurvfit(
    x_scales = list(expand = expansion(mult = c(0.05, 0.08)), breaks = seq(0, 120, 30)),
    y_scales = list(breaks = seq(0, 1, 0.2),
                    labels = function(x) format(x, nsmall = 1))
  ) +
  labs(
    x = "Progression-free survival (months)",
    y = "Survival probability",
    color = NULL, fill = NULL
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.title.x = element_text(size = 18, face = "bold"),
    axis.title.y = element_text(size = 18, face = "bold"),
    axis.text.x = element_text(size = 18),
    axis.text.y = element_text(size = 18),
    legend.text = element_text(size = 18),
    legend.title = element_blank(),
    legend.position = "top",
    plot.margin = margin(t = 10, r = 40, b = 10, l = 10, unit = "pt")
  )

print(plot4)
ggsave("Figure2D.jpg", plot4, width = 7.08661, height = 5.13, dpi = 1200)

# OS KRAS-mut vs KRAS-wildtype

df_os <- df[df$survival_time > 0 & !is.na(df$event)& df$KRASstatus != "MD",]
surv_obj <- Surv(time = df_os$survival_time, event = df_os$event)
survdiff(Surv(survival_time, event) ~ KRASstatus, data = df_os)
survfit(Surv(survival_time, event) ~ KRASstatus, data = df_os)
fit <- survfit2(Surv(survival_time, event) ~ KRASstatus, data = df_os)

# OS log-rank KRAS-mut vs KRAS-wildtype

log_rank_test <- survdiff(Surv(survival_time, event) ~ KRASstatus, data = df_os)
p_value <- 1 - pchisq(log_rank_test$chisq, length(log_rank_test$n) - 1)
p_value_formatted <- ifelse(p_value < 0.001, "p < 0.001", paste("p =", round(p_value, 3)))
cat("Log-rank test p-value:", p_value_formatted, "\n")

# OS Kaplan Meier Plot KRAS-mut vs KRAS-wildtype 

plot5 <- fit %>%
  ggsurvfit(linewidth = 0.8) +
  add_risktable(height = 0.25, fontsize = 5) +
  add_pvalue(
    location = "annotation",
    x = 170,     
    y = 0.9,     
    size = 5,
    pvalue_fun = function(x) sprintf("%.2f", x)
  ) +
  scale_color_manual(values = c("darkgreen", "blue")) +
  scale_fill_manual(values = c("darkgreen", "blue")) +
  coord_cartesian(ylim = c(0, 1)) +  # wichtig für Grenzen
  scale_ggsurvfit(
    x_scales = list(expand = expansion(mult = c(0.05, 0.08)), breaks = seq(0, 200, 50)),
    y_scales = list(breaks = seq(0, 1, 0.2),
                    labels = function(x) format(x, nsmall = 1))
  ) +
  labs(
    x = "Overall survival (months)",
    y = "Survival probability",
    color = NULL, fill = NULL
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.title.x = element_text(size = 18, face = "bold"),
    axis.title.y = element_text(size = 18, face = "bold"),
    axis.text.x = element_text(size = 18),
    axis.text.y = element_text(size = 18),
    legend.text = element_text(size = 18),
    legend.title = element_blank(),
    legend.position = "top",
    plot.margin = margin(t = 10, r = 40, b = 10, l = 10, unit = "pt")
  )

print(plot5)
ggsave("Figure2E.jpg", plot5, width = 7.08661, height = 5.13, dpi = 1200)

# PFS KRAS-mut vs. KRAS-wildtype 

df_pfs <- df[df$pfsurvival_time > 0 & !is.na(df$pfevent)& df$KRASstatus != "MD",]
survdiff(Surv(pfsurvival_time, pfevent) ~ KRASstatus, data = df_pfs)
survfit(Surv(pfsurvival_time, pfevent) ~ KRASstatus, data = df_pfs)
fit <- survfit2(Surv(pfsurvival_time, pfevent) ~ KRASstatus, data = df_pfs)

# PFS log rank KRAS-mut vs KRAS-wildtype

log_rank_test <- survdiff(Surv(pfsurvival_time, pfevent) ~ KRASstatus, data = df_pfs)
p_value <- 1 - pchisq(log_rank_test$chisq, length(log_rank_test$n) - 1)
p_value_formatted <- ifelse(p_value < 0.001, "p < 0.001", paste("p =", round(p_value, 3)))
cat("Log-rank test p-value:", p_value_formatted, "\n")

# PFS Kaplan Meier Plot KRAS-mut vs KRAS-wildtype 

plot6 <- fit %>%
  ggsurvfit(linewidth = 0.8) +
  add_risktable(height = 0.25, fontsize = 5) +
  add_pvalue(
    location = "annotation",
    x = 100,    
    y = 0.9,    
    size = 5,
    pvalue_fun = function(x) sprintf("%.2f", x)
  ) +
  scale_color_manual(values = c("darkgreen", "blue")) +
  scale_fill_manual(values = c("darkgreen", "blue")) +
  coord_cartesian(ylim = c(0, 1)) +  # wichtig für Grenzen
  scale_ggsurvfit(
    x_scales = list(expand = expansion(mult = c(0.05, 0.08)), breaks = seq(0, 120, 30)),
    y_scales = list(breaks = seq(0, 1, 0.2),
                    labels = function(x) format(x, nsmall = 1))
  ) +
  labs(
    x = "Progression-free survival (months)",
    y = "Survival probability",
    color = NULL, fill = NULL
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.title.x = element_text(size = 18, face = "bold"),
    axis.title.y = element_text(size = 18, face = "bold"),
    axis.text.x = element_text(size = 18),
    axis.text.y = element_text(size = 18),
    legend.text = element_text(size = 18),
    legend.title = element_blank(),
    legend.position = "top",
    plot.margin = margin(t = 10, r = 40, b = 10, l = 10, unit = "pt")
  )

print(plot6)
ggsave("Figure2F.jpg", plot6, width = 7.08661, height = 5.13, dpi = 1200)

# Table S4a Uni-/Multivariate Cox Regressions: BRAF/KRAS/NRAS-mutation with OS/PFS, adjusted, interaction term mut:stageIII/IV

df <- read_excel("Data_table_RAS_RAF_MSI_Frontiers.xlsx")

# Univariate Cox Regressions for stage/BRAF/KRAS + co-variates

# OS stage 

df_os <- df[df$survival_time > 0 & !is.na(df$event),]
df_os$UICC <- factor(df_os$UICC, levels = c("I-II", "III", "IV"))
df_os$Diagnosis_Age <- as.numeric(df_os$Diagnosis_Age)
df_os$Sex <- factor(df_os$Sex, levels = c("f", "m")) 
df_os$Adjuvant_therapy <- factor(df_os$Adjuvant_therapy, levels = c("NO", "YES")) 
df_os$Immunotherapy <- factor(df_os$Immunotherapy, levels = c("NO", "YES"))
df_os$BRAFstatus <- factor(df_os$BRAFstatus, levels = c("BRAF-WT", "BRAF-MUT"))
df_os$KRASstatus <- factor(df_os$KRASstatus, levels = c("KRAS-WT", "KRAS-MUT")) 

cox_stage_os <- coxph(Surv(survival_time, event) ~ UICC, data = df_os)
cox_age_os <- coxph(Surv(survival_time, event) ~ Diagnosis_Age, data = df_os)
cox_sex_os <- coxph(Surv(survival_time, event) ~ Sex, data = df_os)
cox_adjuvant_os <- coxph(Surv(survival_time, event) ~ Adjuvant_therapy, data = df_os)
cox_immuno_os <- coxph(Surv(survival_time, event) ~ Immunotherapy, data = df_os)
cox_BRAF_os <- coxph(Surv(survival_time, event) ~ BRAFstatus, data = df_os)
cox_KRAS_os <- coxph(Surv(survival_time, event) ~ KRASstatus, data = df_os)

summary(cox_stage_os)
summary(cox_age_os)
summary(cox_sex_os)
summary(cox_adjuvant_os)
summary(cox_immuno_os)
summary(cox_BRAF_os)
summary(cox_KRAS_os)

# PFS stage

df_pfs <- df[df$pfsurvival_time > 0 & !is.na(df$pfevent),]
df_pfs$UICC <- factor(df_pfs$UICC, levels = c("I-II", "III", "IV"))
df_pfs$Diagnosis_Age <- as.numeric(df_pfs$Diagnosis_Age)
df_pfs$Sex <- factor(df_pfs$Sex, levels = c("f", "m")) 
df_pfs$Adjuvant_therapy <- factor(df_pfs$Adjuvant_therapy, levels = c("NO", "YES")) 
df_pfs$Immunotherapy <- factor(df_pfs$Immunotherapy, levels = c("NO", "YES"))
df_pfs$BRAFstatus <- factor(df_pfs$BRAFstatus, levels = c("BRAF-WT", "BRAF-MUT"))
df_pfs$KRASstatus <- factor(df_pfs$KRASstatus, levels = c("KRAS-WT", "KRAS-MUT")) 

cox_stage_pfs <- coxph(Surv(pfsurvival_time, pfevent) ~ UICC, data = df_pfs)
cox_age_pfs <- coxph(Surv(pfsurvival_time, pfevent) ~ Diagnosis_Age, data = df_pfs)
cox_sex_pfs <- coxph(Surv(pfsurvival_time, pfevent) ~ Sex, data = df_pfs)
cox_adjuvant_pfs <- coxph(Surv(pfsurvival_time, pfevent) ~ Adjuvant_therapy, data = df_pfs)
cox_immuno_pfs <- coxph(Surv(pfsurvival_time, pfevent) ~ Immunotherapy, data = df_pfs)
cox_BRAF_pfs <- coxph(Surv(pfsurvival_time, pfevent) ~ BRAFstatus, data = df_pfs)
cox_KRAS_pfs <- coxph(Surv(pfsurvival_time, pfevent) ~ KRASstatus, data = df_pfs)

summary(cox_stage_pfs)
summary(cox_age_pfs)
summary(cox_sex_pfs)
summary(cox_adjuvant_pfs)
summary(cox_immuno_pfs)
summary(cox_BRAF_pfs)
summary(cox_KRAS_pfs)

# OS BRAF 

df_os <- df[df$survival_time > 0 & !is.na(df$event)& df$BRAFstatus != "MD",]
df_os$BRAFstatus <- factor(df_os$BRAFstatus, levels = c("BRAF-WT", "BRAF-MUT"))

df_os$UICC <- factor(df_os$UICC, levels = c("I-II", "III", "IV"))
df_os$Diagnosis_Age <- as.numeric(df_os$Diagnosis_Age)
df_os$Sex <- factor(df_os$Sex, levels = c("f", "m")) 
df_os$Adjuvant_therapy <- factor(df_os$Adjuvant_therapy, levels = c("NO", "YES")) 
df_os$Immunotherapy <- factor(df_os$Immunotherapy, levels = c("NO", "YES"))
df_os$KRASstatus <- factor(df_os$KRASstatus, levels = c("KRAS-WT", "KRAS-MUT")) 

cox_BRAF_os <- coxph(Surv(survival_time, event) ~ BRAFstatus, data = df_os)
cox_stage_os <- coxph(Surv(survival_time, event) ~ UICC, data = df_os)
cox_age_os <- coxph(Surv(survival_time, event) ~ Diagnosis_Age, data = df_os)
cox_sex_os <- coxph(Surv(survival_time, event) ~ Sex, data = df_os)
cox_adjuvant_os <- coxph(Surv(survival_time, event) ~ Adjuvant_therapy, data = df_os)
cox_immuno_os <- coxph(Surv(survival_time, event) ~ Immunotherapy, data = df_os)
cox_KRAS_os <- coxph(Surv(survival_time, event) ~ KRASstatus, data = df_os)

summary(cox_BRAF_os)
summary(cox_stage_os)
summary(cox_age_os)
summary(cox_sex_os)
summary(cox_adjuvant_os)
summary(cox_immuno_os)
summary(cox_KRAS_os)

# PFS BRAF 

df_pfs <- df[df$pfsurvival_time > 0 & !is.na(df$pfevent)& df$BRAFstatus != "MD",]
df_pfs$BRAFstatus <- factor(df_pfs$BRAFstatus, levels = c("BRAF-WT", "BRAF-MUT"))

df_pfs$UICC <- factor(df_pfs$UICC, levels = c("I-II", "III", "IV"))
df_pfs$Diagnosis_Age <- as.numeric(df_pfs$Diagnosis_Age)
df_pfs$Sex <- factor(df_pfs$Sex, levels = c("f", "m")) 
df_pfs$Adjuvant_therapy <- factor(df_pfs$Adjuvant_therapy, levels = c("NO", "YES")) 
df_pfs$Immunotherapy <- factor(df_pfs$Immunotherapy, levels = c("NO", "YES"))
df_pfs$KRASstatus <- factor(df_pfs$KRASstatus, levels = c("KRAS-WT", "KRAS-MUT")) 

cox_BRAF_pfs <- coxph(Surv(pfsurvival_time, pfevent) ~ BRAFstatus, data = df_pfs)
cox_stage_pfs <- coxph(Surv(pfsurvival_time, pfevent) ~ UICC, data = df_pfs)
cox_age_pfs <- coxph(Surv(pfsurvival_time, pfevent) ~ Diagnosis_Age, data = df_pfs)
cox_sex_pfs <- coxph(Surv(pfsurvival_time, pfevent) ~ Sex, data = df_pfs)
cox_adjuvant_pfs <- coxph(Surv(pfsurvival_time, pfevent) ~ Adjuvant_therapy, data = df_pfs)
cox_immuno_pfs <- coxph(Surv(pfsurvival_time, pfevent) ~ Immunotherapy, data = df_pfs)
cox_KRAS_pfs <- coxph(Surv(pfsurvival_time, pfevent) ~ KRASstatus, data = df_pfs)

summary(cox_BRAF_pfs)
summary(cox_stage_pfs)
summary(cox_age_pfs)
summary(cox_sex_pfs)
summary(cox_adjuvant_pfs)
summary(cox_immuno_pfs)
summary(cox_KRAS_pfs)

# OS KRAS 

df_os <- df[df$survival_time > 0 & !is.na(df$event)& df$KRASstatus != "MD",]
df_os$KRASstatus <- factor(df_os$KRASstatus, levels = c("KRAS-WT", "KRAS-MUT"))

df_os$UICC <- factor(df_os$UICC, levels = c("I-II", "III", "IV"))
df_os$Diagnosis_Age <- as.numeric(df_os$Diagnosis_Age)
df_os$Sex <- factor(df_os$Sex, levels = c("f", "m")) 
df_os$Adjuvant_therapy <- factor(df_os$Adjuvant_therapy, levels = c("NO", "YES")) 
df_os$Immunotherapy <- factor(df_os$Immunotherapy, levels = c("NO", "YES"))
df_os$BRAFstatus <- factor(df_os$BRAFstatus, levels = c("BRAF-WT", "BRAF-MUT")) 

cox_KRAS_os <- coxph(Surv(survival_time, event) ~ KRASstatus, data = df_os)
cox_stage_os <- coxph(Surv(survival_time, event) ~ UICC, data = df_os)
cox_age_os <- coxph(Surv(survival_time, event) ~ Diagnosis_Age, data = df_os)
cox_sex_os <- coxph(Surv(survival_time, event) ~ Sex, data = df_os)
cox_adjuvant_os <- coxph(Surv(survival_time, event) ~ Adjuvant_therapy, data = df_os)
cox_immuno_os <- coxph(Surv(survival_time, event) ~ Immunotherapy, data = df_os)
cox_BRAF_os <- coxph(Surv(survival_time, event) ~ BRAFstatus, data = df_os)

summary(cox_KRAS_os)
summary(cox_stage_os)
summary(cox_age_os)
summary(cox_sex_os)
summary(cox_adjuvant_os)
summary(cox_immuno_os)
summary(cox_BRAF_os)

# PFS KRAS 

df_pfs <- df[df$pfsurvival_time > 0 & !is.na(df$pfevent)& df$KRASstatus != "MD",]
df_pfs$KRASstatus <- factor(df_pfs$KRASstatus, levels = c("KRAS-WT", "KRAS-MUT"))

df_pfs$UICC <- factor(df_pfs$UICC, levels = c("I-II", "III", "IV"))
df_pfs$Diagnosis_Age <- as.numeric(df_pfs$Diagnosis_Age)
df_pfs$Sex <- factor(df_pfs$Sex, levels = c("f", "m")) 
df_pfs$Adjuvant_therapy <- factor(df_pfs$Adjuvant_therapy, levels = c("NO", "YES")) 
df_pfs$Immunotherapy <- factor(df_pfs$Immunotherapy, levels = c("NO", "YES"))
df_pfs$BRAFstatus <- factor(df_pfs$BRAFstatus, levels = c("BRAF-WT", "BRAF-MUT")) 

cox_KRAS_pfs <- coxph(Surv(pfsurvival_time, pfevent) ~ KRASstatus, data = df_pfs)
cox_stage_pfs <- coxph(Surv(pfsurvival_time, pfevent) ~ UICC, data = df_pfs)
cox_age_pfs <- coxph(Surv(pfsurvival_time, pfevent) ~ Diagnosis_Age, data = df_pfs)
cox_sex_pfs <- coxph(Surv(pfsurvival_time, pfevent) ~ Sex, data = df_pfs)
cox_adjuvant_pfs <- coxph(Surv(pfsurvival_time, pfevent) ~ Adjuvant_therapy, data = df_pfs)
cox_immuno_pfs <- coxph(Surv(pfsurvival_time, pfevent) ~ Immunotherapy, data = df_pfs)
cox_BRAF_pfs <- coxph(Surv(pfsurvival_time, pfevent) ~ BRAFstatus, data = df_pfs)

summary(cox_KRAS_pfs)
summary(cox_stage_pfs)
summary(cox_age_pfs)
summary(cox_sex_pfs)
summary(cox_adjuvant_pfs)
summary(cox_immuno_pfs)
summary(cox_BRAF_pfs)

# Multivariate Cox Regressions for stage/BRAF/KRAS adjusted for co-variates + interaction term

df <- read_excel("Data_table_RAS_RAF_MSI_Frontiers.xlsx")

# OS stage 

df_os <- df %>%
  mutate(across(c(Adjuvant_therapy, Immunotherapy, KRASstatus, BRAFstatus), ~ifelse(. == "MD", NA, .))) %>%
  drop_na(Adjuvant_therapy, Immunotherapy, KRASstatus, BRAFstatus)

df_os <- df_os %>%
  filter(survival_time > 0, !is.na(event))

df_os$Sex <- factor(df_os$Sex, levels = c("f", "m")) 
df_os$UICC <- factor(df_os$UICC, levels = c("I-II", "III", "IV"))
df_os$BRAFstatus <- factor(df_os$BRAFstatus, levels = c("BRAF-WT", "BRAF-MUT"))
df_os$KRASstatus <- factor(df_os$KRASstatus, levels = c("KRAS-WT", "KRAS-MUT")) 
df_os$Adjuvant_therapy <- factor(df_os$Adjuvant_therapy, levels = c("NO", "YES")) 
df_os$Immunotherapy <- factor(df_os$Immunotherapy, levels = c("NO", "YES"))
df_os$survival_time <- as.numeric(df_os$survival_time)
df_os$event <- as.numeric(df_os$event)
df_os$Diagnosis_Age <- as.numeric(df_os$Diagnosis_Age)

model <- coxph(
  Surv(survival_time, event) ~ UICC + Diagnosis_Age + Sex + BRAFstatus + KRASstatus + Adjuvant_therapy + Immunotherapy,
  data = df_os
)
summary(model)
table(model.frame(model)$UICC)


# PFS stage

df_pfs <- df %>%
  mutate(across(c(Adjuvant_therapy, Immunotherapy, KRASstatus, BRAFstatus), ~ifelse(. == "MD", NA, .))) %>%
  drop_na(Adjuvant_therapy, Immunotherapy, KRASstatus, BRAFstatus)

df_pfs <- df_pfs %>%
  filter(pfsurvival_time > 0, !is.na(pfevent))

df_pfs$Sex <- factor(df_pfs$Sex, levels = c("f", "m")) 
df_pfs$UICC <- factor(df_pfs$UICC, levels = c("I-II", "III", "IV"))
df_pfs$BRAFstatus <- factor(df_pfs$BRAFstatus, levels = c("BRAF-WT", "BRAF-MUT"))
df_pfs$KRASstatus <- factor(df_pfs$KRASstatus, levels = c("KRAS-WT", "KRAS-MUT")) 
df_pfs$Adjuvant_therapy <- factor(df_pfs$Adjuvant_therapy, levels = c("NO", "YES")) 
df_pfs$Immunotherapy <- factor(df_pfs$Immunotherapy, levels = c("NO", "YES"))
df_pfs$pfsurvival_time <- as.numeric(df_pfs$pfsurvival_time)
df_pfs$pfevent <- as.numeric(df_pfs$pfevent)
df_pfs$Diagnosis_Age <- as.numeric(df_pfs$Diagnosis_Age)

model <- coxph(
  Surv(pfsurvival_time, pfevent) ~ UICC + Diagnosis_Age + Sex + BRAFstatus + KRASstatus + Adjuvant_therapy + Immunotherapy,
  data = df_pfs
)
summary(model)
table(model.frame(model)$UICC)

# OS BRAF 

df_os <- df %>%
  mutate(across(c(Adjuvant_therapy, Immunotherapy, KRASstatus, BRAFstatus), ~ifelse(. == "MD", NA, .))) %>%
  drop_na(Adjuvant_therapy, Immunotherapy, KRASstatus, BRAFstatus)

df_os <- df_os %>%
  filter(survival_time > 0, !is.na(event))

df_os$Sex <- factor(df_os$Sex, levels = c("f", "m")) 
df_os$UICC <- factor(df_os$UICC, levels = c("I-II", "III", "IV"))
df_os$BRAFstatus <- factor(df_os$BRAFstatus, levels = c("BRAF-WT", "BRAF-MUT"))
df_os$KRASstatus <- factor(df_os$KRASstatus, levels = c("KRAS-WT", "KRAS-MUT")) 
df_os$Adjuvant_therapy <- factor(df_os$Adjuvant_therapy, levels = c("NO", "YES")) 
df_os$Immunotherapy <- factor(df_os$Immunotherapy, levels = c("NO", "YES"))
df_os$survival_time <- as.numeric(df_os$survival_time)
df_os$event <- as.numeric(df_os$event)
df_os$Diagnosis_Age <- as.numeric(df_os$Diagnosis_Age)

model <- coxph(
  Surv(survival_time, event) ~ BRAFstatus + Diagnosis_Age + Sex + KRASstatus + Adjuvant_therapy + Immunotherapy + UICC + BRAFstatus:UICC,
  data = df_os
)
summary(model)
table(model.frame(model)$BRAFstatus)

# PFS BRAF

df_pfs <- df %>%
  mutate(across(c(Adjuvant_therapy, Immunotherapy, KRASstatus, BRAFstatus), ~ifelse(. == "MD", NA, .))) %>%
  drop_na(Adjuvant_therapy, Immunotherapy, KRASstatus, BRAFstatus)

df_pfs <- df_pfs %>%
  filter(pfsurvival_time > 0, !is.na(pfevent))

df_pfs$Sex <- factor(df_pfs$Sex, levels = c("f", "m")) 
df_pfs$UICC <- factor(df_pfs$UICC, levels = c("I-II", "III", "IV"))
df_pfs$BRAFstatus <- factor(df_pfs$BRAFstatus, levels = c("BRAF-WT", "BRAF-MUT"))
df_pfs$KRASstatus <- factor(df_pfs$KRASstatus, levels = c("KRAS-WT", "KRAS-MUT")) 
df_pfs$Adjuvant_therapy <- factor(df_pfs$Adjuvant_therapy, levels = c("NO", "YES")) 
df_pfs$Immunotherapy <- factor(df_pfs$Immunotherapy, levels = c("NO", "YES"))
df_pfs$pfsurvival_time <- as.numeric(df_pfs$pfsurvival_time)
df_pfs$pfevent <- as.numeric(df_pfs$pfevent)
df_pfs$Diagnosis_Age <- as.numeric(df_pfs$Diagnosis_Age)

model <- coxph(
  Surv(pfsurvival_time, pfevent) ~ BRAFstatus  + UICC + Diagnosis_Age + Sex + Adjuvant_therapy + Immunotherapy + UICC + KRASstatus + BRAFstatus:UICC,
  data = df_pfs
)

summary(model)
table(model.frame(model)$BRAFstatus)

# OS KRAS

df_os <- df %>%
  mutate(across(c(Adjuvant_therapy, Immunotherapy, KRASstatus, BRAFstatus), ~ifelse(. == "MD", NA, .))) %>%
  drop_na(Adjuvant_therapy, Immunotherapy, KRASstatus, BRAFstatus)

df_os <- df_os %>%
  filter(survival_time > 0, !is.na(event))

df_os$Sex <- factor(df_os$Sex, levels = c("f", "m")) 
df_os$UICC <- factor(df_os$UICC, levels = c("I-II", "III", "IV"))
df_os$BRAFstatus <- factor(df_os$BRAFstatus, levels = c("BRAF-WT", "BRAF-MUT"))
df_os$KRASstatus <- factor(df_os$KRASstatus, levels = c("KRAS-WT", "KRAS-MUT")) 
df_os$Adjuvant_therapy <- factor(df_os$Adjuvant_therapy, levels = c("NO", "YES")) 
df_os$Immunotherapy <- factor(df_os$Immunotherapy, levels = c("NO", "YES"))
df_os$survival_time <- as.numeric(df_os$survival_time)
df_os$event <- as.numeric(df_os$event)
df_os$Diagnosis_Age <- as.numeric(df_os$Diagnosis_Age)

model <- coxph(
  Surv(survival_time, event) ~ KRASstatus + Diagnosis_Age + Sex + BRAFstatus + Adjuvant_therapy + Immunotherapy + UICC + KRASstatus:UICC,
  data = df_os
)
summary(model)
table(model.frame(model)$KRASstatus)

# PFS KRAS

df_pfs <- df %>%
  mutate(across(c(Adjuvant_therapy, Immunotherapy, KRASstatus, BRAFstatus), ~ifelse(. == "MD", NA, .))) %>%
  drop_na(Adjuvant_therapy, Immunotherapy, KRASstatus, BRAFstatus)

df_pfs <- df_pfs %>%
  filter(pfsurvival_time > 0, !is.na(pfevent))

df_pfs$Sex <- factor(df_pfs$Sex, levels = c("f", "m")) 
df_pfs$UICC <- factor(df_pfs$UICC, levels = c("I-II", "III", "IV"))
df_pfs$BRAFstatus <- factor(df_pfs$BRAFstatus, levels = c("BRAF-WT", "BRAF-MUT"))
df_pfs$KRASstatus <- factor(df_pfs$KRASstatus, levels = c("KRAS-WT", "KRAS-MUT")) 
df_pfs$Adjuvant_therapy <- factor(df_pfs$Adjuvant_therapy, levels = c("NO", "YES")) 
df_pfs$Immunotherapy <- factor(df_pfs$Immunotherapy, levels = c("NO", "YES"))
df_pfs$pfsurvival_time <- as.numeric(df_pfs$pfsurvival_time)
df_pfs$pfevent <- as.numeric(df_pfs$pfevent)
df_pfs$Diagnosis_Age <- as.numeric(df_pfs$Diagnosis_Age)

model <- coxph(
  Surv(pfsurvival_time, pfevent) ~ KRASstatus + Diagnosis_Age + Sex + BRAFstatus + Adjuvant_therapy + Immunotherapy + UICC + KRASstatus:UICC,
  data = df_pfs
)
summary(model)
table(model.frame(model)$KRASstatus)

# Table S4b + Figure 3 Kaplan Meier Plots stratified stratified by stage (III, IV, I-II) and mutation status (BRAF-mut/wt, KRAS-mut/-wt)

df <- read_excel("Data_table_RAS_RAF_MSI_Frontiers.xlsx")

# OS BRAF Kaplan Meier Plot + Log-rank test

df_os <- df[df$survival_time > 0 & !is.na(df$event) & df$BRAFstatus != "MD",]
survfit(Surv(survival_time, event) ~ BRAFstatus + UICC, data = df_os)
fit <- survfit2(Surv(survival_time, event) ~ UICC + BRAFstatus, data = df_os)

log_rank_test <- survdiff(Surv(survival_time, event) ~ BRAFstatus + UICC, data = df_os)
p_value <- 1 - pchisq(log_rank_test$chisq, length(log_rank_test$n) - 1)
p_value_formatted <- ifelse(p_value < 0.001, "p < 0.001", paste("p =", round(p_value, 3)))
cat("Log-rank test p-value:", p_value_formatted, "\n")

plot1 <- fit %>%
  ggsurvfit(linewidth = 0.8) +
  add_pvalue(
    location = "annotation",
    x = 170,    
    y = 0.9, 
    size = 5,
    pvalue_fun = function(x) {
      if (x < 0.001) {
        "<0.001"
      } else {
        paste0(sprintf("%.3f", x))
      }
    }
  ) +
  scale_color_manual(values = c("blue", "turquoise", "brown", "gold", "red", "darkorange")) +
  scale_fill_manual(values = c("blue", "turquoise", "brown", "gold", "red", "darkorange")) +
  coord_cartesian(ylim = c(0, 1)) +  # wichtig für Grenzen
  scale_ggsurvfit(
    x_scales = list(expand = expansion(mult = c(0.05, 0.08)), breaks = seq(0, 200, 50)),
    y_scales = list(breaks = seq(0, 1, 0.2),
                    labels = function(x) format(x, nsmall = 1))
  ) +
  labs(
    x = "Overall survival (months)",
    y = "Survival probability",
    color = NULL, fill = NULL
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.title.x = element_text(size = 18, face = "bold"),
    axis.title.y = element_text(size = 18, face = "bold"),
    axis.text.x = element_text(size = 18),
    axis.text.y = element_text(size = 18),
    legend.text = element_text(size = 12),
    legend.title = element_blank(),
    legend.position = "right",
    legend.direction = "vertical",
    plot.margin = margin(t = 10, r = 40, b = 10, l = 10, unit = "pt")
  )

print(plot1)
ggsave("Figure3A.jpg", plot1, width = 7.08661, height = 4, dpi = 1200)

# PFS BRAF Kaplan Meier Plot + Log-rank test

df_pfs <- df[df$pfsurvival_time > 0 & !is.na(df$pfevent) & df$BRAFstatus != "MD",]
survfit(Surv(pfsurvival_time, pfevent) ~ BRAFstatus + UICC, data = df_pfs)
fit <- survfit2(Surv(pfsurvival_time, pfevent) ~ UICC + BRAFstatus, data = df_pfs)

log_rank_test <- survdiff(Surv(pfsurvival_time, pfevent) ~ BRAFstatus + UICC, data = df_pfs)
p_value <- 1 - pchisq(log_rank_test$chisq, length(log_rank_test$n) - 1)
p_value_formatted <- ifelse(p_value < 0.001, "p < 0.001", paste("p =", round(p_value, 3)))
cat("Log-rank test p-value:", p_value_formatted, "\n")

plot2 <- fit %>%
  ggsurvfit(linewidth = 0.8) +
  add_pvalue(
    location = "annotation",
    x = 100,     
    y = 0.9,  
    size = 5,
    pvalue_fun = function(x) {
      if (x < 0.001) {
        "<0.001"
      } else {
        paste0(sprintf("%.3f", x))
      }
    }
  ) +
  scale_color_manual(values = c("blue", "turquoise", "brown", "gold", "red", "darkorange")) +
  scale_fill_manual(values = c("blue", "turquoise", "brown", "gold", "red", "darkorange")) +
  coord_cartesian(ylim = c(0, 1)) +  # wichtig für Grenzen
  scale_ggsurvfit(
    x_scales = list(expand = expansion(mult = c(0.05, 0.08)), breaks = seq(0, 120, 30)),
    y_scales = list(breaks = seq(0, 1, 0.2),
                    labels = function(x) format(x, nsmall = 1))
  ) +
  labs(
    x = "Progression-free survival (months)",
    y = "Survival probability",
    color = NULL, fill = NULL
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.title.x = element_text(size = 18, face = "bold"),
    axis.title.y = element_text(size = 18, face = "bold"),
    axis.text.x = element_text(size = 18),
    axis.text.y = element_text(size = 18),
    legend.text = element_text(size = 12),
    legend.title = element_blank(),
    legend.position = "right",
    legend.direction = "vertical",
    plot.margin = margin(t = 10, r = 40, b = 10, l = 10, unit = "pt")
  )

print(plot2)
ggsave("Figure3B.jpg", plot2, width = 7.08661, height = 4, dpi = 1200)

# OS KRAS Kaplan Meier Plot + Log-rank test

df_os <- df[df$survival_time > 0 & !is.na(df$event) & df$KRASstatus != "MD",]
survfit(Surv(survival_time, event) ~ KRASstatus + UICC, data = df_os)
fit <- survfit2(Surv(survival_time, event) ~ UICC + KRASstatus, data = df_os)

log_rank_test <- survdiff(Surv(survival_time, event) ~ KRASstatus + UICC, data = df_os)
p_value <- 1 - pchisq(log_rank_test$chisq, length(log_rank_test$n) - 1)
p_value_formatted <- ifelse(p_value < 0.001, "p < 0.001", paste("p =", round(p_value, 3)))
cat("Log-rank test p-value:", p_value_formatted, "\n")

plot3 <- fit %>%
  ggsurvfit(linewidth = 0.8) +
  add_pvalue(
    location = "annotation",
    x = 170,     
    y = 0.9,    
    size = 5,
    pvalue_fun = function(x) {
      if (x < 0.001) {
        "<0.001"
      } else {
        paste0(sprintf("%.2f", x))
      }
    }
  ) +
  scale_color_manual(values = c("blue", "turquoise", "brown", "gold", "red", "darkorange")) +
  scale_fill_manual(values = c("blue", "turquoise", "brown", "gold", "red", "darkorange")) +
  coord_cartesian(ylim = c(0, 1)) +  # wichtig für Grenzen
  scale_ggsurvfit(
    x_scales = list(expand = expansion(mult = c(0.05, 0.08)), breaks = seq(0, 200, 50)),
    y_scales = list(breaks = seq(0, 1, 0.2),
                    labels = function(x) format(x, nsmall = 1))
  ) +
  labs(
    x = "Overall survival (months)",
    y = "Survival probability",
    color = NULL, fill = NULL
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.title.x = element_text(size = 18, face = "bold"),
    axis.title.y = element_text(size = 18, face = "bold"),
    axis.text.x = element_text(size = 18),
    axis.text.y = element_text(size = 18),
    legend.text = element_text(size = 12),
    legend.title = element_blank(),
    legend.position = "right",
    legend.direction = "vertical",
    plot.margin = margin(t = 10, r = 40, b = 10, l = 10, unit = "pt")
  )

print(plot3)
ggsave("Figure3C.jpg", plot3, width = 7.08661, height = 4, dpi = 1200)

# PFS KRAS Kaplan Meier Plot + Log-rank test

df_pfs <- df[df$pfsurvival_time > 0 & !is.na(df$pfevent) & df$KRASstatus != "MD",]
survfit(Surv(pfsurvival_time, pfevent) ~ KRASstatus + UICC, data = df_pfs)
fit <- survfit2(Surv(pfsurvival_time, pfevent) ~ UICC + KRASstatus, data = df_pfs)

log_rank_test <- survdiff(Surv(pfsurvival_time, pfevent) ~ KRASstatus + UICC, data = df_pfs)
p_value <- 1 - pchisq(log_rank_test$chisq, length(log_rank_test$n) - 1)
p_value_formatted <- ifelse(p_value < 0.001, "p < 0.001", paste("p =", round(p_value, 3)))
cat("Log-rank test p-value:", p_value_formatted, "\n")

plot4 <- fit %>%
  ggsurvfit(linewidth = 0.8) +
  add_pvalue(
    location = "annotation",
    x = 100,   
    y = 0.9,     
    size = 5,
    pvalue_fun = function(x) {
      if (x < 0.001) {
        "<0.001"
      } else {
        paste0(sprintf("%.3f", x))
      }
    }
  ) +
  scale_color_manual(values = c("blue", "turquoise", "brown", "gold", "red", "darkorange")) +
  scale_fill_manual(values = c("blue", "turquoise", "brown", "gold", "red", "darkorange")) +
  coord_cartesian(ylim = c(0, 1)) +  # wichtig für Grenzen
  scale_ggsurvfit(
    x_scales = list(expand = expansion(mult = c(0.05, 0.08)), breaks = seq(0, 120, 30)),
    y_scales = list(breaks = seq(0, 1, 0.2),
                    labels = function(x) format(x, nsmall = 1))
  ) +
  labs(
    x = "Progression-free survival (months)",
    y = "Survival probability",
    color = NULL, fill = NULL
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.title.x = element_text(size = 18, face = "bold"),
    axis.title.y = element_text(size = 18, face = "bold"),
    axis.text.x = element_text(size = 18),
    axis.text.y = element_text(size = 18),
    legend.text = element_text(size = 12),
    legend.title = element_blank(),
    legend.position = "right",
    legend.direction = "vertical",
    plot.margin = margin(t = 10, r = 40, b = 10, l = 10, unit = "pt")
  )

print(plot4)
ggsave("Figure3D.jpg", plot4, width = 7.08661, height = 4, dpi = 1200)

# Table S5a + Figure 4 Frequency Stack Plots Mutation Subgroups in stage I-II, III, IV + Fisher's Exact test

df <- read_excel("Data_table_RAS_RAF_Mutation_subgroups_MSI_Frontiers.xlsx")

create_mutation_barchart <- function(df, Mutation_Subgroup, MutationSubgroup) {
  
  df <- df %>%
    mutate(
      status = case_when(
        grepl("BRAF-MUT/K/NRAS-WT", !!sym(Mutation_Subgroup)) ~ paste0("BRAF-MUT/K/NRAS-WT"),
        grepl("BRAF-WT/K/NRAS-MUT", !!sym(Mutation_Subgroup)) ~ paste0("BRAF-WT/K/NRAS-MUT"),
        grepl("BRAF-MUT/K/NRAS-MUT", !!sym(Mutation_Subgroup)) ~ paste0("BRAF-MUT/K/NRAS-MUT"),
        grepl("Triple-WT", !!sym(Mutation_Subgroup)) ~ paste0("Triple-WT"),
        TRUE ~ "MD"
      )
    )
  
  plot_data <- df %>%
    filter(status != "MD") %>%
    count(UICC, status) %>%
    group_by(UICC) %>%
    mutate(
      total = sum(n),
      percentage = n / total * 100
    ) %>%
    ungroup()
  
  color_values <- c("lightgreen", "lightblue", "violet", "orange")
  names(color_values) <- c(paste0("BRAF-MUT/K/NRAS-WT"), paste0("BRAF-WT/K/NRAS-MUT"), paste0("BRAF-MUT/K/NRAS-MUT"), paste0("Triple-WT"))
  
  p <- ggplot(plot_data, aes(x = UICC, y = percentage, fill = status)) +
    geom_col(position = "stack", color = "black", size = 0.3, width = 0.7) +
    scale_fill_manual(values = color_values) +
    labs(
      y = "Proportion (%)",
      x = NULL
    ) +
    theme_classic() +
    theme(
      axis.text.x = element_text(size = 14, face = "bold"),
      axis.text.y = element_text(size = 13),
      axis.title.y = element_text(size = 14, face = "bold"),
      legend.position = "right",
      legend.direction = "vertical",
      legend.title = element_blank(),
      legend.text = element_text(size = 14)
    )
  
  print("Absolute counts per UICC and status:")
  print(plot_data %>% select(UICC, status, n))
  
  return(list(plot = p, data = plot_data))
}

mutation_subgroup_result <- create_mutation_barchart(df, "Mutation_Subgroup", "MutationSubgroup")
mutation_subgroup_result$plot         
mutation_subgroup_result$data

ggsave("Figure4.jpg", mutation_subgroup_result$plot, width = 7.08661, height = 4, dpi = 1200)

# Fisher's Exact 

data <- matrix(c(5, 65, 24, 37, 2, 35, 12, 13, 0, 6, 9, 7), nrow = 3, byrow = TRUE)
dimnames(data) <- list(c("I-II", "III", "IV"), c("BRAF-MUT/K/NRAS-MUT", "BRAF-MUT/K/NRAS-WT", "BRAF-WT/K/NRAS-MUT", "Triple-WT")) 
print(data) 
fisher.test(data[c("III", "I-II"), ])
fisher.test(data[c("IV", "I-II"), ])

# Table S5b + Figure 5 Survival Analysis mutation subgroups Kaplan Meier Plots OS/PFS

df <- read_excel("Data_table_RAS_RAF_Mutation_subgroups_MSI_Frontiers.xlsx")

# OS mutation subgroups

df_os <- df[df$survival_time > 0 & !is.na(df$event),]
df_os$event <- as.numeric(df_os$event)
survfit(Surv(survival_time, event) ~ Mutation_Subgroup, data = df_os)
fit <- survfit2(Surv(survival_time, event) ~ Mutation_Subgroup, data = df_os)

# OS log-rank mutation subgroups

log_rank_test <- survdiff(Surv(survival_time, event) ~ Mutation_Subgroup, data = df_os)
p_value <- 1 - pchisq(log_rank_test$chisq, length(log_rank_test$n) - 1)
p_value_formatted <- ifelse(p_value < 0.001, "p < 0.001", paste("p =", round(p_value, 3)))
cat("Log-rank test p-value:", p_value_formatted, "\n")

# OS Kaplan Meier Plot mutation subgroups

plot1 <- fit %>%
  ggsurvfit(linewidth = 0.8) +
  add_pvalue(
    location = "annotation",
    x = 170,     
    y = 0.9,    
    size = 5,
    pvalue_fun = function(x) {
      if (x < 0.001) {
        "<0.001"
      } else {
        paste0(sprintf("%.2f", x))
      }
    }
  ) +
  scale_color_manual(values = c("lightgreen", "lightblue", "violet", "orange")) +
  scale_fill_manual(values = c("lightgreen", "lightblue", "violet", "orange")) +
  coord_cartesian(ylim = c(0, 1)) +  # wichtig für Grenzen
  scale_ggsurvfit(
    x_scales = list(expand = expansion(mult = c(0.05, 0.08)), breaks = seq(0, 200, 50)),
    y_scales = list(breaks = seq(0, 1, 0.2),
                    labels = function(x) format(x, nsmall = 1))
  ) +
  labs(
    x = "Overall survival (months)",
    y = "Survival probability",
    color = NULL, fill = NULL
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.title.x = element_text(size = 18, face = "bold"),
    axis.title.y = element_text(size = 18, face = "bold"),
    axis.text.x = element_text(size = 18),
    axis.text.y = element_text(size = 18),
    legend.text = element_text(size = 12),
    legend.title = element_blank(),
    legend.position = "right",
    legend.direction = "vertical",
    plot.margin = margin(t = 10, r = 40, b = 10, l = 10, unit = "pt")
  )

print(plot1)
ggsave("Figure5A.jpg", plot1, width = 7.08661, height = 4, dpi = 1200)

# PFS mutation subgroups

df_pfs <- df[df$pfsurvival_time > 0 & !is.na(df$pfevent),]
df_pfs$pfevent <- as.numeric(df_pfs$pfevent)
survfit(Surv(pfsurvival_time, pfevent) ~ Mutation_Subgroup, data = df_pfs)
fit <- survfit2(Surv(pfsurvival_time, pfevent) ~ Mutation_Subgroup, data = df_pfs)

# PFS log-rank mutation subgroups

log_rank_test <- survdiff(Surv(pfsurvival_time, pfevent) ~ Mutation_Subgroup, data = df_pfs)
p_value <- 1 - pchisq(log_rank_test$chisq, length(log_rank_test$n) - 1)
p_value_formatted <- ifelse(p_value < 0.001, "p < 0.001", paste("p =", round(p_value, 3)))
cat("Log-rank test p-value:", p_value_formatted, "\n")

# PFS Kaplan Meier Plot mutation subgroups

plot2 <- fit %>%
  ggsurvfit(linewidth = 0.8) +
  add_pvalue(
    location = "annotation",
    x = 100,      
    y = 0.9,    
    size = 5,
    pvalue_fun = function(x) sprintf("%.2f", x)
  ) +
  scale_color_manual(values = c("lightgreen", "lightblue", "violet", "orange")) +
  scale_fill_manual(values = c("lightgreen", "lightblue", "violet", "orange")) +
  coord_cartesian(ylim = c(0, 1)) +  # wichtig für Grenzen
  scale_ggsurvfit(
    x_scales = list(expand = expansion(mult = c(0.05, 0.08)), breaks = seq(0, 120, 30)),
    y_scales = list(breaks = seq(0, 1, 0.2),
                    labels = function(x) format(x, nsmall = 1))
  ) +
  labs(
    x = "Progression-free survival (months)",
    y = "Survival probability",
    color = NULL, fill = NULL
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.title.x = element_text(size = 18, face = "bold"),
    axis.title.y = element_text(size = 18, face = "bold"),
    axis.text.x = element_text(size = 18),
    axis.text.y = element_text(size = 18),
    legend.text = element_text(size = 12),
    legend.title = element_blank(),
    legend.position = "right",
    legend.direction = "vertical",
    plot.margin = margin(t = 10, r = 40, b = 10, l = 10, unit = "pt")
  )

print(plot2)
ggsave("Figure5B.jpg", plot2, width = 7.08661, height = 4, dpi = 1200)

# Table S5c Uni-/Multivariate Cox Regressions: Mutation subgroups with OS/PFS, adjusted, interaction term mut_subgroup:stageIII/IV

df <- read_excel("Data_table_RAS_RAF_Mutation_subgroups_MSI_Frontiers.xlsx")

# Univariate Cox Regressions for mutation subgroups

# OS mutation subgroup 

df$survival_time <- as.numeric(df$"survival_time")
df$event <- as.numeric(df$"event")
df_os <- df[df$survival_time > 0 & !is.na(df$event),]
df_os$Mutation_Subgroup <- factor(df_os$Mutation_Subgroup, levels = c("Triple-WT", "BRAF-MUT/K/NRAS-MUT", "BRAF-MUT/K/NRAS-WT", "BRAF-WT/K/NRAS-MUT"))
df_os$UICC <- factor(df_os$UICC, levels = c("I-II", "III", "IV"))
df_os$Diagnosis_Age <- as.numeric(df_os$Diagnosis_Age)
df_os$Sex <- factor(df_os$Sex, levels = c("f", "m")) 
df_os$Adjuvant_therapy <- factor(df_os$Adjuvant_therapy, levels = c("NO", "YES")) 
df_os$Immunotherapy <- factor(df_os$Immunotherapy, levels = c("NO", "YES"))

cox_mutation_subgroup_os <- coxph(Surv(survival_time, event) ~ Mutation_Subgroup, data = df_os)
cox_stage_os <- coxph(Surv(survival_time, event) ~ UICC, data = df_os)
cox_age_os <- coxph(Surv(survival_time, event) ~ Diagnosis_Age, data = df_os)
cox_sex_os <- coxph(Surv(survival_time, event) ~ Sex, data = df_os)
cox_adjuvant_os <- coxph(Surv(survival_time, event) ~ Adjuvant_therapy, data = df_os)
cox_immuno_os <- coxph(Surv(survival_time, event) ~ Immunotherapy, data = df_os)

summary(cox_mutation_subgroup_os)
summary(cox_stage_os)
summary(cox_age_os)
summary(cox_sex_os)
summary(cox_adjuvant_os)
summary(cox_immuno_os)

# PFS mutation subgroup 

df$pfsurvival_time <- as.numeric(df$"pfsurvival_time")
df$pfevent <- as.numeric(df$"pfevent")
df_pfs <- df[df$pfsurvival_time > 0 & !is.na(df$pfevent),]
df_pfs$Mutation_Subgroup <- factor(df_pfs$Mutation_Subgroup, levels = c("Triple-WT", "BRAF-MUT/K/NRAS-MUT", "BRAF-MUT/K/NRAS-WT", "BRAF-WT/K/NRAS-MUT"))
df_pfs$UICC <- factor(df_pfs$UICC, levels = c("I-II", "III", "IV"))
df_pfs$Diagnosis_Age <- as.numeric(df_pfs$Diagnosis_Age)
df_pfs$Sex <- factor(df_pfs$Sex, levels = c("f", "m")) 
df_pfs$Adjuvant_therapy <- factor(df_pfs$Adjuvant_therapy, levels = c("NO", "YES")) 
df_pfs$Immunotherapy <- factor(df_pfs$Immunotherapy, levels = c("NO", "YES"))

cox_mutation_subgroup_pfs <- coxph(Surv(pfsurvival_time, pfevent) ~ Mutation_Subgroup, data = df_pfs)
cox_stage_pfs <- coxph(Surv(pfsurvival_time, pfevent) ~ UICC, data = df_pfs)
cox_age_pfs <- coxph(Surv(pfsurvival_time, pfevent) ~ Diagnosis_Age, data = df_pfs)
cox_sex_pfs <- coxph(Surv(pfsurvival_time, pfevent) ~ Sex, data = df_pfs)
cox_adjuvant_pfs <- coxph(Surv(pfsurvival_time, pfevent) ~ Adjuvant_therapy, data = df_pfs)
cox_immuno_pfs <- coxph(Surv(pfsurvival_time, pfevent) ~ Immunotherapy, data = df_pfs)

summary(cox_mutation_subgroup_pfs)
summary(cox_stage_pfs)
summary(cox_age_pfs)
summary(cox_sex_pfs)
summary(cox_adjuvant_pfs)
summary(cox_immuno_pfs)

# Multivariate Cox Regressions for mutation subgroups adjusted for co-variates + interaction term

df <- read_excel("Data_table_RAS_RAF_Mutation_subgroups_MSI_Frontiers.xlsx") 

# OS mutation subgroups 

df_os <- df %>%
  mutate(across(c(Adjuvant_therapy, Immunotherapy), ~ifelse(. == "MD", NA, .))) %>%
  drop_na(Adjuvant_therapy, Immunotherapy)

df_os <- df[df$survival_time > 0 & !is.na(df$event),]

df_os$Sex <- factor(df_os$Sex, levels = c("f", "m")) 
df_os$UICC <- factor(df_os$UICC, levels = c("I-II", "III", "IV"))
df_os$Mutation_Subgroup <- factor(df_os$Mutation_Subgroup, levels = c("Triple-WT", "BRAF-MUT/K/NRAS-MUT", "BRAF-MUT/K/NRAS-WT", "BRAF-WT/K/NRAS-MUT"))
df_os$Adjuvant_therapy <- factor(df_os$Adjuvant_therapy, levels = c("NO", "YES")) 
df_os$Immunotherapy <- factor(df_os$Immunotherapy, levels = c("NO", "YES"))
df_os$survival_time <- as.numeric(df_os$survival_time)
df_os$event <- as.numeric(df_os$event)
df_os$Diagnosis_Age <- as.numeric(df_os$Diagnosis_Age)

model <- coxph(
  Surv(survival_time, event) ~ Mutation_Subgroup + Diagnosis_Age + Sex + Adjuvant_therapy + Immunotherapy + UICC + Mutation_Subgroup:UICC,
  data = df_os
)
summary(model)
table(model.frame(model)$Mutation_Subgroup)

# PFS mutation subgroups  

df_pfs <- df %>%
  mutate(across(c(Adjuvant_therapy, Immunotherapy), ~ifelse(. == "MD", NA, .))) %>%
  drop_na(Adjuvant_therapy, Immunotherapy)

df_pfs <- df[df$pfsurvival_time > 0 & !is.na(df$pfevent),]

df_pfs$Sex <- factor(df_pfs$Sex, levels = c("f", "m")) 
df_pfs$UICC <- factor(df_pfs$UICC, levels = c("I-II", "III", "IV"))
df_pfs$Mutation_Subgroup <- factor(df_pfs$Mutation_Subgroup, levels = c("Triple-WT", "BRAF-MUT/K/NRAS-MUT", "BRAF-MUT/K/NRAS-WT", "BRAF-WT/K/NRAS-MUT"))
df_pfs$Adjuvant_therapy <- factor(df_pfs$Adjuvant_therapy, levels = c("NO", "YES")) 
df_pfs$Immunotherapy <- factor(df_pfs$Immunotherapy, levels = c("NO", "YES"))
df_pfs$survival_time <- as.numeric(df_pfs$survival_time)
df_pfs$event <- as.numeric(df_pfs$event)
df_pfs$Diagnosis_Age <- as.numeric(df_pfs$Diagnosis_Age)

model <- coxph(
  Surv(pfsurvival_time, pfevent) ~ Mutation_Subgroup + Diagnosis_Age + Sex + Adjuvant_therapy + Immunotherapy + UICC + Mutation_Subgroup:UICC,
  data = df_pfs
)
summary(model)
table(model.frame(model)$Mutation_Subgroup)

# Table S6 + Supplementary Figures TCGA Data

# Table S6a Patient characteristics 

# Fisher's Exact test 

data <- matrix(c(), nrow = x, byrow = TRUE)
dimnames(data) <- list(c("x", "y", "z"), c("I-II", "III", "IV")) 
print(data) 
fisher.test(data)

# Kruskal-Wallis test: age

data1 <- c(71, 83, 69, 52, 79, 69, 58, 60, 74, 78, 69, 61, 83, 67, 81, 66, 77, 88, 90, 77, 90, 80, 67, 79, 68, 63, 63, 78, 89, 58, 73, 74, 84, 81, 84, 76, 80, 71, 84, 60, 81, 82, 75, 64, 50, 61, 45, 42, 67, 73, 84, 64, 60, 34, 39, 86, 90, 66, 82, 77, 59, 53, 57, 71)
data2 <- c(84, 48, 40, 53, 78, 43, 80, 66, 87, 75, 84, 58, 73, 47, 49, 80, 84, 78)
data3 <- c(37, 68, 71, 40)

kruskal.test(list(data1, data2, data3))

# Table S6b + Supplementary Figure 1 Frequency Stack Plots KRAS/NRAS/BRAF + Fisher's Exact test 

df <- read_excel("TCGA_data_RAS_RAF_MSI_Frontiers.xlsx")

# 1 BRAF Stack Plot

create_mutation_barchart <- function(df, BRAFstatus, BRAF) {
  
  df <- df %>%
    mutate(
      status = case_when(
        grepl("BRAF-MUT", !!sym(BRAFstatus)) ~ paste0(BRAF, " mutation"),
        grepl("BRAF-WT", !!sym(BRAFstatus)) ~ paste0(BRAF, " wildtype"),
        TRUE ~ "MD"
      )
    )
  
  plot_data <- df %>%
    filter(status != "MD") %>%
    count(UICC, status) %>%
    group_by(UICC) %>%
    mutate(
      total = sum(n),
      percentage = n / total * 100
    ) %>%
    ungroup() %>%
    mutate(UICC = factor(UICC, levels = c("I-II", "III", "IV")))
  
  color_values <- c("green", "blue")
  names(color_values) <- c(paste0(BRAF, " mutation"), paste0(BRAF, " wildtype"))
  
  p <- ggplot(plot_data, aes(x = UICC, y = percentage, fill = status)) +
    geom_col(position = "stack", color = "black", size = 0.3, width = 0.7) +
    scale_fill_manual(values = color_values) +
    labs(
      y = "Proportion (%)",
      x = NULL
    ) +
    theme_classic() +
    theme(
      axis.text.x = element_text(size = 14, face = "bold"),
      axis.text.y = element_text(size = 13),
      axis.title.y = element_text(size = 14, face = "bold"),
      legend.position = "right",
      legend.direction = "vertical",
      legend.title = element_blank(),
      legend.text = element_text(size = 14)
    )
  print("Absolute counts per Group and status:")
  print(plot_data %>% select(UICC, status, n))
  
  return(list(plot1 = p, data = plot_data))
}

braf_result <- create_mutation_barchart(df, "BRAFstatus", "BRAF")
braf_result$plot1     
braf_result$data      

ggsave("Supp_Figure_1A.jpg", braf_result$plot1, width = 7.08661, height = 5.49, dpi = 1200)

# BRAF Fisher's Exact test

data <- matrix(c(34, 30, 6, 12, 1, 3), nrow = 3, byrow = TRUE)
dimnames(data) <- list(c("I-II", "III", "IV"), c("mut", "wt")) 
print(data) 
fisher.test(data[c("III", "I-II"), ])
fisher.test(data[c("IV", "I-II"), ])

# KRAS Stack Plot 

create_mutation_barchart <- function(df, KRASstatus, KRAS) {
  
  df <- df %>%
    mutate(
      status = case_when(
        grepl("KRAS-MUT", !!sym(KRASstatus)) ~ paste0(KRAS, " mutation"),
        grepl("KRAS-WT", !!sym(KRASstatus)) ~ paste0(KRAS, " wildtype"),
        TRUE ~ "MD"
      )
    )
  
  plot_data <- df %>%
    filter(status != "MD") %>%
    count(UICC, status) %>%
    group_by(UICC) %>%
    mutate(
      total = sum(n),
      percentage = n / total * 100
    ) %>%
    ungroup()
  
  color_values <- c("green", "blue")
  names(color_values) <- c(paste0(KRAS, " mutation"), paste0(KRAS, " wildtype"))
  
  p <- ggplot(plot_data, aes(x = UICC, y = percentage, fill = status)) +
    geom_col(position = "stack", color = "black", size = 0.3, width = 0.7) +
    scale_fill_manual(values = color_values) +
    labs(
      y = "Proportion (%)",
      x = NULL
    ) +
    theme_classic() +
    theme(
      axis.text.x = element_text(size = 14, face = "bold"),
      axis.text.y = element_text(size = 13),
      axis.title.y = element_text(size = 14, face = "bold"),
      legend.position = "right",
      legend.direction = "vertical",
      legend.title = element_blank(),
      legend.text = element_text(size = 14)
    )
  
  print("Absolute counts per UICC stage and status:")
  print(plot_data %>% select(UICC, status, n))
  
  return(list(plot2 = p, data = plot_data))
}

kras_result <- create_mutation_barchart(df, "KRASstatus", "KRAS")
kras_result$plot2        
kras_result$data         

ggsave("Supp_Figure_1B.jpg", kras_result$plot2, width = 7.08661, height = 5.49, dpi = 1200)

# KRAS Fisher's Exact test

data <- matrix(c(23, 41, 6, 12, 2, 2), nrow = 3, byrow = TRUE)
dimnames(data) <- list(c("I-II", "III", "IV"), c("mut", "wt"))
print(data) 
fisher.test(data[c("III", "I-II"), ])
fisher.test(data[c("IV", "I-II"), ])

# NRAS Stack Plot 

create_mutation_barchart <- function(df, NRASstatus, NRAS) {
  
  df <- df %>%
    mutate(
      status = case_when(
        grepl("NRAS-MUT", !!sym(NRASstatus)) ~ paste0(NRAS, " mutation"),
        grepl("NRAS-WT", !!sym(NRASstatus)) ~ paste0(NRAS, " wildtype"),
        TRUE ~ "MD"
      )
    )
  
  plot_data <- df %>%
    filter(status != "MD") %>%
    count(UICC, status) %>%
    group_by(UICC) %>%
    mutate(
      total = sum(n),
      percentage = n / total * 100
    ) %>%
    ungroup()
  
  color_values <- c("green", "blue")
  names(color_values) <- c(paste0(NRAS, " mutation"), paste0(NRAS, " wildtype"))
  
  p <- ggplot(plot_data, aes(x = UICC, y = percentage, fill = status)) +
    geom_col(position = "stack", color = "black", size = 0.3, width = 0.7) +
    scale_fill_manual(values = color_values) +
    labs(
      y = "Proportion (%)",
      x = NULL
    ) +
    theme_classic() +
    theme(
      axis.text.x = element_text(size = 14, face = "bold"),
      axis.text.y = element_text(size = 13),
      axis.title.y = element_text(size = 14, face = "bold"),
      legend.position = "right",
      legend.direction = "vertical",
      legend.title = element_blank(),
      legend.text = element_text(size = 14)
    )
  
  print("Absolute counts per UICC stage and status:")
  print(plot_data %>% select(UICC, status, n))
  
  return(list(plot3 = p, data = plot_data))
}

nras_result <- create_mutation_barchart(df, "NRASstatus", "NRAS")
nras_result$plot3    
nras_result$data         

ggsave("Supp_Figure_1C.jpg", nras_result$plot3, width = 7.08661, height = 5.49, dpi = 1200)

# NRAS Fisher's Exact test

data <- matrix(c(3, 61, 1, 17, 0, 4), nrow = 3, byrow = TRUE)
dimnames(data) <- list(c("I-II", "III", "IV"), c("mut", "wt"))
print(data) 
fisher.test(data[c("III", "I-II"), ])
fisher.test(data[c("IV", "I-II"), ])

# Table S6c + Supplementary Figure 2 Overall and Progress-free survival Analysis for stage I-II vs. III vs. IV and mut/wildtype

df <- read_excel("TCGA_data_RAS_RAF_MSI_Frontiers.xlsx")

# OS stage I-II vs. III vs. IV

df_os <- df[df$survival_time > 0 & !is.na(df$event),]
df_os$event <- as.numeric(df_os$event)
df_os$survival_time <- as.numeric(df_os$survival_time)

surv_obj <- Surv(time = df_os$survival_time, event = df_os$event)
survdiff(Surv(survival_time, event) ~ UICC, data = df_os)
survfit(Surv(survival_time, event) ~ UICC, data = df_os)
fit <- survfit2(Surv(survival_time, event) ~ UICC, data = df_os)

# OS log-rank I-II vs. III vs. IV  

log_rank_test <- survdiff(Surv(survival_time, event) ~ UICC, data = df_os)
p_value <- 1 - pchisq(log_rank_test$chisq, length(log_rank_test$n) - 1)
p_value_formatted <- ifelse(p_value < 0.001, "p < 0.001", paste("p =", round(p_value, 3)))
cat("Log-rank test p-value:", p_value_formatted, "\n")

# OS Kaplan Meier Plot I-II vs. III vs. IV  

plot1 <- fit %>%
  ggsurvfit(linewidth = 0.8) +
  add_risktable(height = 0.25, fontsize = 5) +
  add_pvalue(
    location = "annotation",
    x = 130,      
    y = 0.9,     
    size = 5,
    pvalue_fun = function(x) {
      if (x < 0.001) {
        "p < 0.001"
      } else {
        paste0(sprintf("%.2f", x))
      }
    }
  ) +
  scale_color_manual(values = c("blue", "orange", "red")) +
  scale_fill_manual(values = c("blue", "orange", "red")) +
  coord_cartesian(ylim = c(0, 1)) +
  scale_y_continuous(
    breaks = seq(0, 1, 0.2),
    labels = function(x) format(x, nsmall = 1)
  ) +
  scale_ggsurvfit(
    x_scales = list(expand = expansion(mult = c(0.05, 0.08)), breaks = seq(0, 160, 30)),
    y_scales = list(breaks = seq(0, 1, 0.2),
                    labels = function(x) format(x, nsmall = 1))
  ) +
  labs(
    x = "Overall survival (months)",
    y = "Survival probability",
    color = NULL, fill = NULL
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.title.x = element_text(size = 18, face = "bold"),
    axis.title.y = element_text(size = 18, face = "bold"),
    axis.text.x = element_text(size = 18),
    axis.text.y = element_text(size = 18),
    legend.text = element_text(size = 18),
    legend.title = element_blank(),
    legend.position = "top",
    plot.margin = margin(t = 10, r = 60, b = 10, l = 10, unit = "pt")
  )

print(plot1)
ggsave("Supp_Figure_2A.jpg", plot1, width = 7.08661, height = 5.13, dpi = 1200)

# PFS stage I-II vs. III vs. IV

df_pfs <- df[df$pfsurvival_time > 0 & !is.na(df$pfevent),]
df_pfs$pfevent <- as.numeric(df_pfs$pfevent)
df_pfs$pfsurvival_time <- as.numeric(df_pfs$pfsurvival_time)
surv_obj <- Surv(time = df_pfs$pfsurvival_time, event = df_pfs$pfevent)
survdiff(Surv(pfsurvival_time, pfevent) ~ UICC, data = df_pfs)
survfit(Surv(pfsurvival_time, pfevent) ~ UICC, data = df_pfs)
fit <- survfit2(Surv(pfsurvival_time, pfevent) ~ UICC, data = df_pfs)

# PFS log-rank stage I-II vs. III vs. IV

log_rank_test <- survdiff(Surv(pfsurvival_time, pfevent) ~ UICC, data = df_pfs)
p_value <- 1 - pchisq(log_rank_test$chisq, length(log_rank_test$n) - 1)
p_value_formatted <- ifelse(p_value < 0.001, "p < 0.001", paste("p =", round(p_value, 3)))
cat("Log-rank test p-value:", p_value_formatted, "\n")

# PFS Kaplan Meier Plot stage I-II vs. III vs. IV

plot2 <- fit %>%
  ggsurvfit(linewidth = 0.8) +
  add_risktable(height = 0.25, fontsize = 5) +
  add_pvalue(
    location = "annotation",
    x = 130,     
    y = 0.9,    
    size = 5,
    pvalue_fun = function(x) {
      if (x < 0.001) {
        " < 0.001"
      } else {
        paste0(sprintf("%.2f", x))
      }
    }
  ) +
  scale_color_manual(values = c("blue", "orange", "red")) +
  scale_fill_manual(values = c("blue", "orange", "red")) +
  coord_cartesian(ylim = c(0, 1)) +
  scale_ggsurvfit(
    x_scales = list(expand = expansion(mult = c(0.05, 0.08)), breaks = seq(0, 120, 30)),
    y_scales = list(breaks = seq(0, 1, 0.2),
                    labels = function(x) format(x, nsmall = 1))
  ) +
  labs(
    x = "Progression-free survival (months)",
    y = "Survival probability",
    color = NULL, fill = NULL
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.title.x = element_text(size = 18, face = "bold"),
    axis.title.y = element_text(size = 18, face = "bold"),
    axis.text.x = element_text(size = 18),
    axis.text.y = element_text(size = 18),
    legend.text = element_text(size = 18),
    legend.title = element_blank(),
    legend.position = "top",
    plot.margin = margin(t = 10, r = 60, b = 10, l = 10, unit = "pt")
  )

print(plot2)
ggsave("Supp_Figure_2B.jpg", plot2, width = 7.08661, height = 5.13, dpi = 1200)

# OS BRAF-mut vs BRAF-wildtype 

df_os <- df[df$survival_time > 0 & !is.na(df$event)& df$BRAFstatus != "MD",]
df_os$event <- as.numeric(df_os$event)
df_os$survival_time <- as.numeric(df_os$survival_time)
surv_obj <- Surv(time = df_os$survival_time, event = df_os$event)
survdiff(Surv(survival_time, event) ~ BRAFstatus, data = df_os)
survfit(Surv(survival_time, event) ~ BRAFstatus, data = df_os)
fit <- survfit2(Surv(survival_time, event) ~ BRAFstatus, data = df_os)

# OS log-rank BRAF-mut vs BRAF-wildtype 

log_rank_test <- survdiff(Surv(survival_time, event) ~ BRAFstatus, data = df_os)
p_value <- 1 - pchisq(log_rank_test$chisq, length(log_rank_test$n) - 1)
p_value_formatted <- ifelse(p_value < 0.001, "p < 0.001", paste("p =", round(p_value, 3)))
cat("Log-rank test p-value:", p_value_formatted, "\n")

# OS Kaplan Meier Plot BRAF-mut vs BRAF-wildtype 

plot3 <- fit %>%
  ggsurvfit(linewidth = 0.8) +
  add_risktable(height = 0.25, fontsize = 5) +
  add_pvalue(
    location = "annotation",
    x = 130,    
    y = 0.9,  
    size = 5,
    pvalue_fun = function(x) {
      if (x < 0.001) {
        "p < 0.001"
      } else {
        paste0(sprintf("%.2f", x))
      }
    }
  ) +
  scale_color_manual(values = c("darkgreen", "blue")) +
  scale_fill_manual(values = c("darkgreen", "blue")) +
  coord_cartesian(ylim = c(0, 1)) +  
  scale_ggsurvfit(
    x_scales = list(expand = expansion(mult = c(0.05, 0.08)), breaks = seq(0, 160, 30)),
    y_scales = list(breaks = seq(0, 1, 0.2),
                    labels = function(x) format(x, nsmall = 1))
  ) +
  labs(
    x = "Overall survival (months)",
    y = "Survival probability",
    color = NULL, fill = NULL
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.title.x = element_text(size = 18, face = "bold"),
    axis.title.y = element_text(size = 18, face = "bold"),
    axis.text.x = element_text(size = 18),
    axis.text.y = element_text(size = 18),
    legend.text = element_text(size = 18),
    legend.title = element_blank(),
    legend.position = "top",
    plot.margin = margin(t = 10, r = 40, b = 10, l = 10, unit = "pt")
  )

print(plot3)
ggsave("Supp_Figure_2C.jpg", plot3, width = 7.08661, height = 5.13, dpi = 1200)

# PFS BRAF-mut vs BRAF-wildtype 

df_pfs <- df[df$pfsurvival_time > 0 & !is.na(df$pfevent)& df$BRAFstatus != "MD",]
df_pfs$pfevent <- as.numeric(df_pfs$pfevent)
df_pfs$pfsurvival_time <- as.numeric(df_pfs$pfsurvival_time)
survdiff(Surv(pfsurvival_time, pfevent) ~ BRAFstatus, data = df_pfs)
survfit(Surv(pfsurvival_time, pfevent) ~ BRAFstatus, data = df_pfs)
fit <- survfit2(Surv(pfsurvival_time, pfevent) ~ BRAFstatus, data = df_pfs)

# PFS log-rank BRAF-mut vs BRAF-wildtype 

log_rank_test <- survdiff(Surv(pfsurvival_time, pfevent) ~ BRAFstatus, data = df_pfs)
p_value <- 1 - pchisq(log_rank_test$chisq, length(log_rank_test$n) - 1)
p_value_formatted <- ifelse(p_value < 0.001, "p < 0.001", paste("p =", round(p_value, 3)))
cat("Log-rank test p-value:", p_value_formatted, "\n")

# PFS Kaplan Meier Plot BRAF-mut vs BRAF-wildtype 

plot4 <- fit %>%
  ggsurvfit(linewidth = 0.8) +
  add_risktable(height = 0.25, fontsize = 5) +
  add_pvalue(
    location = "annotation",
    x = 130,      
    y = 0.9,     
    size = 5,
    pvalue_fun = function(x) {
      if (x < 0.001) {
        "p < 0.001"
      } else {
        paste0(sprintf("%.2f", x))
      }
    }
  ) +
  scale_color_manual(values = c("darkgreen", "blue")) +
  scale_fill_manual(values = c("darkgreen", "blue")) +
  coord_cartesian(ylim = c(0, 1)) +  
  scale_ggsurvfit(
    x_scales = list(expand = expansion(mult = c(0.05, 0.08)), breaks = seq(0, 120, 30)),
    y_scales = list(breaks = seq(0, 1, 0.2),
                    labels = function(x) format(x, nsmall = 1))
  ) +
  labs(
    x = "Progression-free survival (months)",
    y = "Survival probability",
    color = NULL, fill = NULL
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.title.x = element_text(size = 18, face = "bold"),
    axis.title.y = element_text(size = 18, face = "bold"),
    axis.text.x = element_text(size = 18),
    axis.text.y = element_text(size = 18),
    legend.text = element_text(size = 18),
    legend.title = element_blank(),
    legend.position = "top",
    plot.margin = margin(t = 10, r = 40, b = 10, l = 10, unit = "pt")
  )

print(plot4)
ggsave("Supp_Figure_2D.jpg", plot4, width = 7.08661, height = 5.13, dpi = 1200)

# OS KRAS-mut vs KRAS-wildtype 

df_os <- df[df$survival_time > 0 & !is.na(df$event)& df$KRASstatus != "MD",]
df_os$event <- as.numeric(df_os$event)
df_os$survival_time <- as.numeric(df_os$survival_time)
surv_obj <- Surv(time = df_os$survival_time, event = df_os$event)
survdiff(Surv(survival_time, event) ~ KRASstatus, data = df_os)
survfit(Surv(survival_time, event) ~ KRASstatus, data = df_os)
fit <- survfit2(Surv(survival_time, event) ~ KRASstatus, data = df_os)

# OS log-rank KRAS-mut vs KRAS-wildtype 

log_rank_test <- survdiff(Surv(survival_time, event) ~ KRASstatus, data = df_os)
p_value <- 1 - pchisq(log_rank_test$chisq, length(log_rank_test$n) - 1)
p_value_formatted <- ifelse(p_value < 0.001, "p < 0.001", paste("p =", round(p_value, 3)))
cat("Log-rank test p-value:", p_value_formatted, "\n")

# OS Kaplan Meier Plot KRAS-mut vs KRAS-wildtype 

plot5 <- fit %>%
  ggsurvfit(linewidth = 0.8) +
  add_risktable(height = 0.25, fontsize = 5) +
  add_pvalue(
    location = "annotation",
    x = 130,      
    y = 0.9,     
    size = 5,
    pvalue_fun = function(x) {
      if (x < 0.001) {
        "p < 0.001"
      } else {
        paste0(sprintf("%.2f", x))
      }
    }
  ) +
  scale_color_manual(values = c("darkgreen", "blue")) +
  scale_fill_manual(values = c("darkgreen", "blue")) +
  coord_cartesian(ylim = c(0, 1)) +  
  scale_ggsurvfit(
    x_scales = list(expand = expansion(mult = c(0.05, 0.08)), breaks = seq(0, 160, 30)),
    y_scales = list(breaks = seq(0, 1, 0.2),
                    labels = function(x) format(x, nsmall = 1))
  ) +
  labs(
    x = "Overall survival (months)",
    y = "Survival probability",
    color = NULL, fill = NULL
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.title.x = element_text(size = 18, face = "bold"),
    axis.title.y = element_text(size = 18, face = "bold"),
    axis.text.x = element_text(size = 18),
    axis.text.y = element_text(size = 18),
    legend.text = element_text(size = 18),
    legend.title = element_blank(),
    legend.position = "top",
    plot.margin = margin(t = 10, r = 40, b = 10, l = 10, unit = "pt")
  )

print(plot5)
ggsave("Supp_Figure_2E.jpg", plot5, width = 7.08661, height = 5.13, dpi = 1200)

# PFS KRAS-mut vs KRAS-wildtype 

df_pfs <- df[df$pfsurvival_time > 0 & !is.na(df$pfevent)& df$KRASstatus != "MD",]
df_pfs$pfevent <- as.numeric(df_pfs$pfevent)
df_pfs$pfsurvival_time <- as.numeric(df_pfs$pfsurvival_time)
survdiff(Surv(pfsurvival_time, pfevent) ~ KRASstatus, data = df_pfs)
survfit(Surv(pfsurvival_time, pfevent) ~ KRASstatus, data = df_pfs)
fit <- survfit2(Surv(pfsurvival_time, pfevent) ~ KRASstatus, data = df_pfs)

# PFS log-rank KRAS-mut vs KRAS-wildtype 

log_rank_test <- survdiff(Surv(pfsurvival_time, pfevent) ~ KRASstatus, data = df_pfs)
p_value <- 1 - pchisq(log_rank_test$chisq, length(log_rank_test$n) - 1)
p_value_formatted <- ifelse(p_value < 0.001, "p < 0.001", paste("p =", round(p_value, 3)))
cat("Log-rank test p-value:", p_value_formatted, "\n")

# PFS Kaplan Meier Plot KRAS-mut vs KRAS-wildtype 

plot6 <- fit %>%
  ggsurvfit(linewidth = 0.8) +
  add_risktable(height = 0.25, fontsize = 5) +
  add_pvalue(
    location = "annotation",
    x = 130,      
    y = 0.9,     
    size = 5,
    pvalue_fun = function(x) {
      if (x < 0.001) {
        "p < 0.001"
      } else {
        paste0(sprintf("%.2f", x))
      }
    }
  ) +
  scale_color_manual(values = c("darkgreen", "blue")) +
  scale_fill_manual(values = c("darkgreen", "blue")) +
  coord_cartesian(ylim = c(0, 1)) +  
  scale_ggsurvfit(
    x_scales = list(expand = expansion(mult = c(0.05, 0.08)), breaks = seq(0, 120, 30)),
    y_scales = list(breaks = seq(0, 1, 0.2),
                    labels = function(x) format(x, nsmall = 1))
  ) +
  labs(
    x = "Progression-free survival (months)",
    y = "Survival probability",
    color = NULL, fill = NULL
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.title.x = element_text(size = 18, face = "bold"),
    axis.title.y = element_text(size = 18, face = "bold"),
    axis.text.x = element_text(size = 18),
    axis.text.y = element_text(size = 18),
    legend.text = element_text(size = 18),
    legend.title = element_blank(),
    legend.position = "top",
    plot.margin = margin(t = 10, r = 40, b = 10, l = 10, unit = "pt")
  )

print(plot6)
ggsave("Supp_Figure_2F.jpg", plot6, width = 7.08661, height = 5.13, dpi = 1200)

# Table S6c Uni-/Multivariate Cox Regressions: BRAF/KRAS-mutation with OS/PFS, adjusted, interaction term mut:stageIII/IV

setwd("C:\\Users\\Sabina Niyazova\\Documents\\Forschung\\RASRAF\\TCGA Data\\CBioPortal")

df <- read_excel("TCGA_data_RAS_RAF_MSI_Frontiers.xlsx")

# Univariate Cox Regressions for stage/BRAF/KRAS TCGA Data + co-variates

# OS stage 

df_os <- df[df$survival_time > 0 & !is.na(df$event),]
df_os$event <- as.numeric(df_os$event)
df_os$survival_time <- as.numeric(df_os$survival_time)
df_os$UICC <- factor(df_os$UICC, levels = c("I-II", "III", "IV"))
df_os$Diagnosis_Age <- as.numeric(df_os$Diagnosis_Age)
df_os$Sex <- factor(df_os$Sex, levels = c("Female", "Male")) 

cox_stage_os <- coxph(Surv(survival_time, event) ~ UICC, data = df_os)
cox_age_os <- coxph(Surv(survival_time, event) ~ Diagnosis_Age, data = df_os)
cox_sex_os <- coxph(Surv(survival_time, event) ~ Sex, data = df_os)

summary(cox_stage_os)
summary(cox_age_os)
summary(cox_sex_os)

# OS BRAF 

df_os <- df[df$survival_time > 0 & !is.na(df$event)& df$BRAFstatus != "MD",]
df_os$event <- as.numeric(df_os$event)
df_os$survival_time <- as.numeric(df_os$survival_time)
df_os$BRAFstatus <- factor(df_os$BRAFstatus, levels = c("BRAF-WT", "BRAF-MUT"))
cox_braf_os <- coxph(Surv(survival_time, event) ~ BRAFstatus, data = df_os)
summary(cox_braf_os)

# OS KRAS 

df_os <- df[df$survival_time > 0 & !is.na(df$event)& df$KRASstatus != "MD",]
df_os$event <- as.numeric(df_os$event)
df_os$survival_time <- as.numeric(df_os$survival_time)
df_os$KRASstatus <- factor(df_os$KRASstatus, levels = c("KRAS-WT", "KRAS-MUT"))
cox_kras_os <- coxph(Surv(survival_time, event) ~ KRASstatus, data = df_os)
summary(cox_kras_os)

# PFS stage 

df_pfs <- df[df$pfsurvival_time > 0 & !is.na(df$pfevent),]
df_pfs$pfevent <- as.numeric(df_pfs$pfevent)
df_pfs$pfsurvival_time <- as.numeric(df_pfs$pfsurvival_time)
df_pfs$UICC <- factor(df_pfs$UICC, levels = c("I-II", "III", "IV"))
df_pfs$Diagnosis_Age <- as.numeric(df_pfs$Diagnosis_Age)
df_pfs$Sex <- factor(df_pfs$Sex, levels = c("Female", "Male")) 

cox_stage_pfs <- coxph(Surv(pfsurvival_time, pfevent) ~ UICC, data = df_pfs)
cox_age_pfs <- coxph(Surv(pfsurvival_time, pfevent) ~ Diagnosis_Age, data = df_pfs)
cox_sex_pfs <- coxph(Surv(pfsurvival_time, pfevent) ~ Sex, data = df_pfs)

summary(cox_stage_pfs)
summary(cox_age_pfs)
summary(cox_sex_pfs)

# PFS BRAF 

df_pfs <- df[df$pfsurvival_time > 0 & !is.na(df$pfevent)& df$BRAFstatus != "MD",]
df_pfs$pfevent <- as.numeric(df_pfs$pfevent)
df_pfs$pfsurvival_time <- as.numeric(df_pfs$pfsurvival_time)
df_pfs$BRAFstatus <- factor(df_pfs$BRAFstatus, levels = c("BRAF-WT", "BRAF-MUT"))
cox_BRAF_pfs <- coxph(Surv(pfsurvival_time, pfevent) ~ BRAFstatus, data = df_pfs)
summary(cox_BRAF_pfs)

# PFS KRAS

df_pfs <- df[df$pfsurvival_time > 0 & !is.na(df$pfevent)& df$KRASstatus != "MD",]
df_pfs$pfevent <- as.numeric(df_pfs$pfevent)
df_pfs$pfsurvival_time <- as.numeric(df_pfs$pfsurvival_time)
df_pfs$KRASstatus <- factor(df_pfs$KRASstatus, levels = c("KRAS-WT", "KRAS-MUT"))
cox_KRAS_pfs <- coxph(Surv(pfsurvival_time, pfevent) ~ KRASstatus, data = df_pfs)
summary(cox_KRAS_pfs)

# Multivariate stage/BRAF/KRAS adjusted for co-variates + interaction term

# OS BRAF 

df <- read_excel("TCGA_data_RAS_RAF_MSI_Frontiers.xlsx")

df_os <- df_os %>%
  filter(survival_time > 0, !is.na(event))

df_os$Sex <- factor(df_os$Sex, levels = c("Female", "Male")) 
df_os$UICC <- factor(df_os$UICC, levels = c("I-II", "III", "IV"))
df_os$BRAFstatus <- factor(df_os$BRAFstatus, levels = c("BRAF-WT", "BRAF-MUT"))
df_os$KRASstatus <- factor(df_os$KRASstatus, levels = c("KRAS-WT", "KRAS-MUT")) 
df_os$survival_time <- as.numeric(df_os$survival_time)
df_os$event <- as.numeric(df_os$event)
df_os$Diagnosis_Age <- as.numeric(df_os$Diagnosis_Age)

model <- coxph(
  Surv(survival_time, event) ~ KRASstatus + UICC + Diagnosis_Age + Sex + BRAFstatus + KRASstatus:UICC,
  data = df_os
)
summary(model)
table(model.frame(model)$KRASstatus)

# KRAS OS

df <- read_excel("Combined clinical and mutation table.xlsx")

df_os <- df %>%
  mutate(across(c(KRASstatus, BRAFstatus), ~ifelse(. == "MD", NA, .))) %>%
  drop_na(KRASstatus, BRAFstatus)

df_os <- df[df$survival_time > 0 & !is.na(df$event),]

df_os$Sex <- factor(df_os$Sex, levels = c("Female", "Male")) 
df_os$UICC <- factor(df_os$UICC, levels = c("I-II", "III", "IV"))
df_os$BRAFstatus <- factor(df_os$BRAFstatus, levels = c("BRAF-WT", "BRAF-MUT"))
df_os$KRASstatus <- factor(df_os$KRASstatus, levels = c("KRAS-WT", "KRAS-MUT")) 
df_os$survival_time <- as.numeric(df_os$survival_time)
df_os$event <- as.numeric(df_os$event)
df_os$Diagnosis_Age <- as.numeric(df_os$Diagnosis_Age)

model <- coxph(
  Surv(survival_time, event) ~ KRASstatus + UICC + Diagnosis_Age + Sex + BRAFstatus + KRASstatus:UICC,
  data = df_os
)
summary(model)
table(model.frame(model)$KRASstatus)

# BRAF PFS

df <- read_excel("Combined clinical and mutation table.xlsx")

df_pfs <- df %>%
  mutate(across(c(KRASstatus, BRAFstatus), ~ifelse(. == "MD", NA, .))) %>%
  drop_na(KRASstatus, BRAFstatus)

df_pfs <- df[df$pfsurvival_time > 0 & !is.na(df$pfevent),]

df_pfs$Sex <- factor(df_pfs$Sex, levels = c("Female", "Male")) 
df_pfs$UICC <- factor(df_pfs$UICC, levels = c("I-II", "III", "IV"))
df_pfs$BRAFstatus <- factor(df_pfs$BRAFstatus, levels = c("BRAF-WT", "BRAF-MUT"))
df_pfs$KRASstatus <- factor(df_pfs$KRASstatus, levels = c("KRAS-WT", "KRAS-MUT")) 
df_pfs$pfsurvival_time <- as.numeric(df_pfs$pfsurvival_time)
df_pfs$pfevent <- as.numeric(df_pfs$pfevent)
df_pfs$Diagnosis_Age <- as.numeric(df_pfs$Diagnosis_Age)

model <- coxph(
  Surv(pfsurvival_time, pfevent) ~ BRAFstatus + UICC + Diagnosis_Age + Sex + KRASstatus + BRAFstatus:UICC,
  data = df_pfs
)
summary(model)
table(model.frame(model)$BRAFstatus)

# KRAS PFS

df <- read_excel("Combined clinical and mutation table.xlsx")

df_pfs <- df %>%
  mutate(across(c(KRASstatus, BRAFstatus), ~ifelse(. == "MD", NA, .))) %>%
  drop_na(KRASstatus, BRAFstatus)

df_pfs <- df[df$pfsurvival_time > 0 & !is.na(df$pfevent),]

df_pfs$Sex <- factor(df_pfs$Sex, levels = c("Female", "Male")) 
df_pfs$UICC <- factor(df_pfs$UICC, levels = c("I-II", "III", "IV"))
df_pfs$BRAFstatus <- factor(df_pfs$BRAFstatus, levels = c("BRAF-WT", "BRAF-MUT"))
df_pfs$KRASstatus <- factor(df_pfs$KRASstatus, levels = c("KRAS-WT", "KRAS-MUT")) 
df_pfs$pfsurvival_time <- as.numeric(df_pfs$pfsurvival_time)
df_pfs$pfevent <- as.numeric(df_pfs$pfevent)
df_pfs$Diagnosis_Age <- as.numeric(df_pfs$Diagnosis_Age)

model <- coxph(
  Surv(pfsurvival_time, pfevent) ~ KRASstatus + UICC + Diagnosis_Age + Sex + BRAFstatus + KRASstatus:UICC,
  data = df_pfs
)
summary(model)
table(model.frame(model)$KRASstatus)

# Table S7 NGS/qPCR data

data <- matrix(c(), nrow = x, byrow = TRUE)
dimnames(data) <- list(c("x", "y", "z"), c("NGS", "qPCR")) 
print(data) 
fisher.test(data)

# Table S8 Missingness analysis 

# Fisher's Exact test

data <- matrix(c(), nrow = x, byrow = TRUE)
dimnames(data) <- list(c("x", "y", "z"), c("available", "missing")) 
print(data) 
fisher.test(data)

# Wilcoxon rank-sum test: age PFS

data1 <- c(78, 77, 49, 61, 68, 78, 67, 47, 78, 44, 77, 45, 77, 78, 67, 84, 86, 72, 84, 65, 74, 68, 50, 83, 43, 69, 58, 77, 77, 63, 65, 29, 79, 49, 51, 80, 48, 54, 76, 69, 47, 54, 65, 59, 81, 80, 83, 66, 80, 57, 52, 55, 69, 83, 70, 65, 79, 62, 72, 69, 80, 78, 72, 40, 59, 81, 58, 88, 39, 54, 56, 84, 56, 70, 77, 51, 17, 54, 82, 65, 74, 73, 75, 46, 63, 79, 71, 83, 76, 77, 49, 67, 75, 72, 47, 83, 79, 73, 82, 55, 76, 89, 33, 69, 75, 68, 86, 74, 85, 64, 76, 69, 80, 64, 56, 64, 86, 46, 80, 77, 60, 69, 81, 73, 87, 84)
data2 <- c(74, 40, 81, 52, 45, 51, 83, 74, 78, 79, 63, 52, 63, 81, 86, 51, 76, 84, 50, 64, 70, 83, 88, 84, 50, 67, 73, 76, 70, 73, 73, 76, 41, 70, 69, 83, 73, 42, 77, 83, 88, 65, 66, 82, 61, 69, 61, 52, 78, 85, 38, 82, 40, 80, 79, 57, 68, 69, 70, 59, 47, 85, 77, 72, 84, 69, 59, 75, 77, 83, 89, 75, 70, 49, 80, 57, 79, 47, 72, 87, 78, 85, 73, 73, 40, 38, 86, 60, 64, 80, 82, 59, 86, 81, 74, 88, 91, 84, 88, 83, 88, 66, 78, 58, 50, 85, 59, 89, 73, 73, 67, 56, 79, 83, 84, 81, 76)
wilcox.test(data1, data2)

# Wilcoxon rank-sum test: age OS

data1 <- c(74, 49, 48, 65, 63, 40, 59, 40, 44, 81, 62, 52, 54, 52, 78, 54, 45, 51, 77, 83, 61, 74, 51, 65, 59, 73, 78, 75, 49, 68, 77, 79, 67, 63, 78, 29, 47, 51, 17, 69, 78, 65, 79, 52, 63, 81, 69, 68, 77, 86, 51, 45, 69, 77, 54, 56, 76, 84, 43, 50, 64, 70, 47, 78, 83, 67, 84, 88, 66, 84, 50, 71, 79, 55, 47, 86, 74, 67, 63, 73, 82, 76, 72, 70, 54, 73, 73, 76, 84, 41, 70, 69, 83, 73, 73, 57, 42, 77, 50, 69, 83, 88, 65, 65, 83, 72, 66, 82, 80, 58, 78, 56, 61, 77, 69, 83, 77, 61, 65, 80, 52, 76, 78, 85, 81, 80, 56, 38, 70, 82, 40, 46, 80, 49, 83, 55, 69, 46, 80, 70, 81, 72, 72, 58, 88, 39, 74, 79, 84, 57, 68, 69, 70, 59, 79, 47, 68, 83, 64, 76, 77, 85, 77, 67, 72, 75, 75, 83, 79, 82, 84, 76, 89, 69, 59, 33, 75, 86, 77, 74, 83, 85, 64, 89, 64, 75, 70, 76, 69, 80, 49, 80, 80, 86, 57, 77, 60, 69, 79, 47, 81, 73, 72, 87, 84)
data2 <- c(87, 78, 85, 73, 73, 40, 38, 86, 60, 64, 80, 82, 59, 86, 81, 74, 88, 91, 84, 88, 83, 88, 66, 78, 58, 50, 85, 59, 89, 73, 73, 67, 56, 79, 83, 84, 81, 76)
wilcox.test(data1, data2)
