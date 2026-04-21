library(dplyr)
library(readxl)
library(tidyplots)

# Load file ----
heartWeight <- read_excel("Data/Heart weight.xlsx")

heartWeight <- heartWeight |> 
  mutate(Genotype = if_else(Genotype == "CRE/+","Heart-iKO","miR-29 floxed")) |> 
  mutate(Genotype = factor(Genotype, levels = c("miR-29 floxed","Heart-iKO")))

# Plot

heartWeight |> 
  tidyplot(x = Genotype, y = Weight, color = Genotype) |> 
  add_data_points_beeswarm() |>
  add_boxplot() |> 
  adjust_y_axis(limits = c(0,NA)) |> 
  add_test_asterisks(hide_info = TRUE,
                     label.size = 13/ggplot2::.pt,
                     hide.ns = FALSE,
                     vjust = -0.1,
                     method = "wilcox_test") |>
  adjust_colors(new_color_scheme(c("#0072B2","#ff3b30"))) |>
  adjust_y_axis_title("Heart weight (mg)") |>
  remove_legend() |> 
  remove_x_axis_title() |> 
  remove_x_axis_labels() |> 
  remove_x_axis_ticks() |> 
  adjust_font(fontsize = 13) |> 
  save_plot("Out/Heart_weight.pdf")
