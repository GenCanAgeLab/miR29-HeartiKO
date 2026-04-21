library(readxl)
library(tidyplots)
library(ggplot2)
library(dplyr)
library(forcats)

Seahorse_OCR <- read_excel("Data/Seahorse.xlsx",
                           sheet = "OCR")
Seahorse_norm <- read_excel("Data/Seahorse.xlsx",
                           sheet = "Normalization")
Seahorse_normMeasures <- read_excel("Data/Seahorse.xlsx",
                            sheet = "Measurements") |> 
  mutate(Genotype = fct_relevel(Genotype,"WT"))

Seahorse_qPCR <- read_excel("Data/Seahorse.xlsx",
                                    sheet = "qPCR") |> 
  mutate(Genotype = fct_relevel(Genotype,"WT"))


# Norm data ----

Seahorse_OCR_norm <- Seahorse_OCR |> 
  left_join(Seahorse_norm,
            by = join_by(Genotype,Replicate)) |> 
  mutate(NormOCR = OCR/CellNum*1000) |> 
  mutate(Genotype = fct_relevel(Genotype,"WT"))

measurements <- c("Basal_respiration","Max_respiration","ATP_prod")
yLabel <- c("Basal respiration\n  (pmol/min/1000 cells)","Max respiration\n  (pmol/min/1000 cells)",
            "ATP production\n  (pmol/min/1000 cells)")

pdf("Out/Seahorse_measurements.pdf")

mapply(function(var, yTitle){
  Seahorse_normMeasures |> 
    tidyplot(x = Genotype, y = !!rlang::sym(var), fill = Genotype) |> 
    add_boxplot() |> 
    add_data_points_beeswarm() |> 
    adjust_y_axis(limits = c(0,NA)) |>
    add_test_pvalue(hide_info = TRUE,
                    label.size = 11/ggplot2::.pt,
                    hide.ns = FALSE,
                    vjust = -0.1,
                    method = "wilcox_test") |>
    adjust_colors(new_color_scheme(c("#0072B2","#ff3b30"))) |> 
    adjust_y_axis_title(yTitle) |> 
    remove_x_axis_title() |> 
    remove_x_axis_labels() |> 
    remove_x_axis_ticks() |> 
    remove_legend() |> 
    adjust_font(fontsize = 14)
  },
  measurements,
  yLabel, 
  SIMPLIFY = FALSE)

dev.off()



Seahorse_OCR_norm |> 
  tidyplot(x = Time, y = NormOCR, fill = Genotype) |> 
  add_mean_dot() |> 
  add_mean_line() |> 
  add_sem_ribbon() |> 
  adjust_colors(new_color_scheme(c("#0072B2","#ff3b30"))) |> 
  adjust_y_axis_title("Normalized OCR (pmol/min/1000 cells)") |> 
  adjust_x_axis_title("Time (min)") |>
  remove_legend() |> 
  adjust_font(fontsize = 14) |> 
  save_plot("Out/Seahorse_OCR.pdf")

# qPCR ----

p <- Seahorse_qPCR |> 
  tidyplot(x = Gen, y = RQ, fill = Genotype) |> 
  add_mean_bar(dodge_width = 0.9) |> 
  adjust_colors(new_color_scheme(c("#0072B2","#ff3b30"))) |> 
  remove_legend() |> 
  adjust_y_axis_title("Relative miRNA levels") |> 
  remove_x_axis_title() |> 
  adjust_font(fontsize = 14) +
    geom_errorbar(
      data = Seahorse_qPCR,
      aes(
        x = Gen,
        ymin = RQ - SEM, # map to your calculated ymin
        ymax = RQ + SEM, # map to your calculated ymax
        group = Genotype   # Important for correct dodging if Genotype is also on x or used for grouping bars
      ),
      width = 0.2, # Adjust width of the error bar caps
      position = position_dodge(width = 0.9) # Ensure error bars align with dodged bars
    )


save_plot(p, "Out/Seahorse_qPCR.pdf")




