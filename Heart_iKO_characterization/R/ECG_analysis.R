library(readxl)
library(dplyr)
library(tidyr)
library(tidyplots)
library(patchwork)

# Import ----

ECG_data <- read_excel("Data/ECG_data.xlsx",
                            sheet = "Data") |> 
  mutate(Genotype = if_else(Genotype == "FL/FL/CRE/+",
                            "Heart-iKO",
                            "miR-29fl/fl")) |>
  mutate(Genotype = factor(Genotype,
                           levels = c("miR-29fl/fl", "Heart-iKO"))) |> 
  pivot_longer(-c(ID, Genotype), names_to = "Variable", values_to = "Value")
  
# Plot ----

plotParam <- function(param, y_title) {
  ECG_data |> 
    filter(Variable == param) |> 
    tidyplot(x = Genotype, y = Value, color = Genotype) |>
    add_boxplot() |>
    add_data_points_beeswarm() |>
    adjust_y_axis(limits = c(0,NA)) |> 
    add_test_asterisks(hide_info = TRUE,
                       label.size = 13/ggplot2::.pt,
                       hide.ns = FALSE,
                       vjust = -0.1,
                       method = "wilcox_test") |>
    adjust_y_axis_title(y_title) |>
    remove_title() |> 
    remove_x_axis_title() |> 
    remove_x_axis_labels() |> 
    remove_x_axis_ticks() |> 
    adjust_font(fontsize = 15) |>
    adjust_colors(new_color_scheme(c("#0072B2","#ff3b30")))
}

params <- c("RR","QTc","QRS")

yTitles <- c("RR time (ms)",
             "QTc time (ms)",
             "QRS time (ms)")

ECGPlots <- mapply(plotParam,
                        params,
                        yTitles,
                        SIMPLIFY = FALSE)

wrap_plots(ECGPlots) |> 
  save_plot("Out/ECG_results.pdf")


