library(readxl)
library(dplyr)
library(tidyr)
library(tidyplots)
library(patchwork)

# Import ----

pressure_data <- read_excel("Data/Pressures.xlsx",
                        sheet = "Dia4")
Order <- read_excel("Data/Pressures.xlsx",
                            sheet = "orden")

Design <- read_excel("Data/Echo_results.xlsx",
                          sheet = "Data") |> 
  mutate(ID = as.numeric(ID)) |> 
  select(ID,Genotype) |> 
  left_join(Order)

pressure_data <- pressure_data |> 
  left_join(Design)

# Transform ----

long_Pressures <- pressure_data |> 
  filter(Valid == "True" & `Outlier?` == "False") |> 
  select(ID, Genotype, Systolic, Diastolic, Pulse) |> 
  pivot_longer(-c(ID, Genotype), names_to = "Variable", values_to = "Value") |> 
  filter(Value > 0)

average_Pressures <- long_Pressures |> 
  group_by(ID, Genotype, Variable) |> 
  summarize(
    Mean = mean(Value, na.rm = TRUE)
  ) |> 
  mutate(Genotype = factor(Genotype,
                           levels = c("miR-29fl/fl", "Heart-iKO")))

# Plot ----

plotParam <- function(param, y_title) {
  average_Pressures |> 
    filter(Variable == param) |> 
    tidyplot(x = Genotype, y = Mean, color = Genotype) |>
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

params <- c("Diastolic","Systolic","Pulse")

yTitles <- c("Diastolic\npressure (mmHg)",
             "Systolic\npressure (mmHg)",
             "Cardiac rhythm (bpm)")

pressurePlots <- mapply(plotParam,
                    params,
                    yTitles,
                    SIMPLIFY = FALSE)

wrap_plots(pressurePlots) |> 
  save_plot("Out/Pressure_results.pdf")


