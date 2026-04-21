library(readr)
library(stringr)
library(dplyr)
library(ggplot2)
library(tidyr)
library(tidyplots)

# Load measurements ----

files <- list.files("Data/Histology/", pattern = ".tsv", full.names = TRUE)

files <- files[!str_detect(files,"TM_heart")] # Omit for now TM info

measurements <- read_tsv(files, id = "File") |> 
  mutate(
    Tissue = str_extract(File, "Heart|Lung"),
    Genotype = str_extract(Image,"CRE|WT"),
    ID = str_extract(Image,"(?<=HE_).+\\s")
  ) |> 
  mutate(Genotype = if_else(Genotype == "CRE", "Heart-iKO", "miR-29fl/fl")) |> 
  mutate(Genotype = factor(Genotype, levels = c("miR-29fl/fl","Heart-iKO"))) |> 
  mutate(RelTissue = Original_area / Filled_area * 100) |> 
  mutate(RelHoles = Filled_minus_original / Filled_area * 100) |> 
  mutate(pixArea = `Area µm^2` / Original_area) |> 
  mutate(Hole_area = Filled_minus_original * pixArea)
  

measurements_ind <- measurements |> 
  group_by(ID, Genotype, Tissue) |> 
  summarise(
    across(
      c(RelTissue, RelHoles,Hole_area),
      list(
        mean = ~ mean(.x, na.rm = TRUE),
        sd   = ~ sd(.x, na.rm = TRUE)
      ),
      .names = "{.col}_{.fn}"
    ),
    n = n(),
    .groups = "drop"
  )


# Heart measurements ----

measurements_ind |> 
  filter(Tissue == "Heart") |> 
  tidyplot(x = Genotype, y = RelTissue_mean, color = Genotype) |> 
  add_data_points_beeswarm() |>
  add_boxplot() |> 
  adjust_y_axis(limits = c(0,NA)) |> 
  add_test_asterisks(hide_info = TRUE,
                     label.size = 13/ggplot2::.pt,
                     hide.ns = FALSE,
                     vjust = -0.1,
                     method = "wilcox_test") |>
  adjust_colors(new_color_scheme(c("#0072B2","#ff3b30"))) |>
  adjust_y_axis_title("Tissue area\n(% of total heart area)") |>
  remove_legend() |> 
  remove_x_axis_title() |> 
  remove_x_axis_labels() |> 
  remove_x_axis_ticks() |> 
  adjust_font(fontsize = 13) |> 
  save_plot("Out/Histology/Heart_tissuePerc.pdf")

measurements_ind |> 
  filter(Tissue == "Heart") |> 
  mutate(Hole_area_mean = Hole_area_mean / 1e6) |> 
  tidyplot(x = Genotype, y = Hole_area_mean, color = Genotype) |> 
  add_data_points_beeswarm() |>
  add_boxplot() |> 
  adjust_y_axis(limits = c(0,NA)) |> 
  add_test_asterisks(hide_info = TRUE,
                     label.size = 13/ggplot2::.pt,
                     hide.ns = FALSE,
                     vjust = -0.1,
                     method = "wilcox_test") |>
  adjust_colors(new_color_scheme(c("#0072B2","#ff3b30"))) |>
  adjust_y_axis_title("Lumen area (mm2)") |>
  remove_legend() |> 
  remove_x_axis_title() |> 
  remove_x_axis_labels() |> 
  remove_x_axis_ticks() |> 
  adjust_font(fontsize = 13) |> 
  save_plot("Out/Histology/Heart_lumen.pdf")




# Lung measurements ----

measurements_ind |> 
  filter(Tissue == "Lung") |> 
  tidyplot(x = Genotype, y = RelTissue_mean, color = Genotype) |> 
  add_data_points_beeswarm() |>
  add_boxplot() |> 
  adjust_y_axis(limits = c(0,NA)) |> 
  add_test_pvalue(hide_info = TRUE,
                     label.size = 13/ggplot2::.pt,
                     hide.ns = FALSE,
                     vjust = -0.1,
                     method = "wilcox_test") |>
  adjust_colors(new_color_scheme(c("#0072B2","#ff3b30"))) |>
  adjust_y_axis_title("Tissue area\n(% of total lung area)") |>
  remove_legend() |> 
  remove_x_axis_title() |> 
  remove_x_axis_labels() |> 
  remove_x_axis_ticks() |> 
  adjust_font(fontsize = 13) |> 
  save_plot("Out/Histology/Lung_tissuePerc.pdf")



# Correlation ----

corr_data<- measurements_ind |> 
  select(Genotype,ID,Tissue,RelTissue_mean) |> 
  group_by(Genotype,ID, Tissue) |> 
  pivot_wider(
    names_from = Tissue,
    values_from = RelTissue_mean
  ) |> 
  drop_na()

corr_data |> 
  tidyplot(x = Heart, y = Lung, color = Genotype) |> 
  add_data_points()


# Trichrome analysis ----

TM_measurements <- read_tsv("Data/Histology/TM_heart_measurements.tsv") |> 
  mutate(
    Genotype = str_extract(Image,"CRE|WT"),
    ID = str_extract(Image,"(?<=TM_).+\\s")
  ) |> 
  mutate(Genotype = if_else(Genotype == "CRE", "Heart-iKO", "miR-29fl/fl")) |> 
  mutate(Genotype = factor(Genotype, levels = c("miR-29fl/fl","Heart-iKO"))) |> 
  mutate(RelColArea = `Collagen detection: Positive area µm^2` / `Area µm^2` * 100)

TM_measurements_ind <- TM_measurements |> 
  group_by(ID, Genotype) |> 
  summarise(
    across(
      RelColArea,
      list(
        mean = ~ mean(.x, na.rm = TRUE),
        median = ~ median(.x, na.rm = TRUE),
        sd   = ~ sd(.x, na.rm = TRUE)
      ),
      .names = "{.col}_{.fn}"
    ),
    n = n(),
    .groups = "drop"
  )

## Heart T measurements ----

TM_measurements_ind |> 
  tidyplot(x = Genotype, y = RelColArea_mean, color = Genotype) |> 
  add_data_points_beeswarm() |>
  add_boxplot() |> 
  adjust_y_axis(limits = c(0,NA)) |> 
  add_test_asterisks(hide_info = TRUE,
                     label.size = 13/ggplot2::.pt,
                     hide.ns = FALSE,
                     vjust = -0.1,
                     method = "wilcox_test") |>
  adjust_colors(new_color_scheme(c("#0072B2","#ff3b30"))) |>
  adjust_y_axis_title("Collagen staining\n(% of total area)") |>
  remove_legend() |> 
  remove_x_axis_title() |> 
  remove_x_axis_labels() |> 
  remove_x_axis_ticks() |> 
  adjust_font(fontsize = 13) |> 
  save_plot("Out/Histology/Heart_collagenPerc.pdf")




