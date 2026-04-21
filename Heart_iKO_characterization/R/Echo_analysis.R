library(readxl)
library(dplyr)
library(tidyplots)
library(patchwork)

echo_data <- read_excel("Data/Echo_results.xlsx",
                        sheet = "Data") |> 
  mutate(Genotype = factor(Genotype,
                           levels = c("miR-29fl/fl", "Heart-iKO")))


plotParam <- function(param, y_title) {
  echo_data |> 
    tidyplot(x = Genotype, y = !!rlang::sym(param), color = Genotype) |>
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

params <- c("EF", "FS", "IVRT","MV E/A",
            "LVPW;d", "LVID;d", "IVS;d")

yTitles <- c("Ejection Fraction (%)",
             "Fractional shortening (%)",
             "IVRT",
             "E/A ratio",
             "LVPW (mm)",
             "LV diameter (mm)",
             "IVS (mm)")

echoPlots <- mapply(plotParam,
                       params,
                       yTitles,
                       SIMPLIFY = FALSE)

wrap_plots(echoPlots) |> 
  save_plot("Out/Echo_results.pdf")


