library(readxl)
library(dplyr)
library(tidyr)
library(tidyplots)
library(patchwork)
library(stringr)

oroData <- read_excel("Data/Oroboros_results.xlsx",
                      sheet = "Data")

oroData <- oroData |> 
  mutate(Genotype = if_else(Genotype == "WT",
                            "miR-29fl/fl",
                            "Heart-iKO")) |> 
  mutate(Genotype = factor(Genotype,
                           levels = c("miR-29fl/fl",
                                      "Heart-iKO")))

# Remove outliers

IQR <- oroData |>
  pivot_longer(-c(Genotype, Sample),
               names_to = "Variable",
               values_to = "Value") |> 
  select(-Sample) |> 
  group_by(Genotype, Variable) |> 
  reframe(
    IQR = IQR(Value),
    Q1 = quantile(Value, probs = 0.25),
    Q3 = quantile(Value, probs = 0.75))

filteredOroData <- oroData |>
  pivot_longer(-c(Genotype, Sample),
               names_to = "Variable",
               values_to = "Value") |> 
  left_join(IQR) |>
  mutate(
    isOutlier = Value > (Q3 + IQR) | Value < (Q1 - IQR)
  ) |>
  filter(!isOutlier)




plotData <- function(variable, ytitle) {
  oroData |> 
    tidyplot(x = Genotype, y = !!as.symbol(variable), color = Genotype) |> 
    add_data_points_beeswarm() |>
    add_boxplot() |> 
    add_test_asterisks(hide_info = TRUE,
                       label.size = 13/ggplot2::.pt,
                       hide.ns = FALSE,
                       vjust = -0.1,
                       method = "wilcox_test") |>
    adjust_y_axis_title(ytitle) |>
    remove_legend() |> 
    remove_x_axis_title() |> 
    remove_x_axis_labels() |> 
    remove_x_axis_ticks() |> 
    adjust_font(fontsize = 15)
}

plotDataFiltered <- function(variable, ytitle) {
  filteredOroData |> 
    filter(Variable == variable) |> 
    tidyplot(x = Genotype, y = Value, color = Genotype) |> 
    add_data_points_beeswarm() |>
    add_boxplot() |> 
    adjust_y_axis(limits = c(0,NA)) |> 
    add_test_asterisks(hide_info = TRUE,
                       label.size = 13/ggplot2::.pt,
                       hide.ns = FALSE,
                       vjust = -0.1,
                       method = "wilcox_test") |>
    adjust_colors(new_color_scheme(c("#0072B2","#ff3b30"))) |>
    adjust_y_axis_title(ytitle) |>
    remove_legend() |> 
    remove_x_axis_title() |> 
    remove_x_axis_labels() |> 
    remove_x_axis_ticks() |> 
    adjust_font(fontsize = 15)
}

variables <- c("Complex I", "Complex II",
               "ADP-stim coupling", "Complex IV")

yTitles <- c("ADP-stim. coupling","Complex I",
             "Complex II", "Complex IV")
yTitles <- paste(yTitles, "\n (nmol/min/mg prot.)")


# oroPlots <- mapply(plotData,
#                    variables,
#                     yTitles,
#                     SIMPLIFY = FALSE)

filteredOroPlots <- mapply(plotDataFiltered,
                   variables,
                   yTitles,
                   SIMPLIFY = FALSE)


# wrap_plots(oroPlots)

wrap_plots(filteredOroPlots) |> 
  save_plot("Out/Oroboros_noOutliers.pdf")
