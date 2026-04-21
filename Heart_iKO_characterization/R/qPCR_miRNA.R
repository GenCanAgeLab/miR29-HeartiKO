
library(readxl)
library(readr)
library(stringr)
library(tidyplots)
library(tidyr)
library(dplyr)

Bulk_expr <- read_excel("Data/qPCR/qPCR_bulk.xlsx",
                        sheet = "qPCR_bulk") |> 
  mutate(Genotype = case_when(
    Genotype == "WT + TX"~ "miR-29fl/fl + TX",
    Genotype == "Tg+"~ "Alb/CreTg+ miR-29fl/fl",
    Genotype == "cKO"~ "cKO",
  )) |> 
  mutate(Genotype = fct_relevel(Genotype, c("miR-29fl/fl + TX", "Alb/CreTg+ miR-29fl/fl", "cKO")))

Bulk_expr_raw <- read_excel("Data/qPCR/qPCR_bulk.xlsx",
                            sheet = "qPCR_bulk_raw") |> 
  mutate(Genotype = case_when(
    Sample %in% c("N20","N27") ~ "Alb/CreTg+ miR-29fl/fl",
    Sample %in% c("N41","N47") ~ "miR-29fl/fl + TX",
    Sample %in% c("N43","N48") ~ "cKO"
  )) |> 
  filter(Sample != "BLANCO") |> 
  group_by(Sample, Detector, Genotype) |> 
  summarize(
    avgCt = mean(Ct)
  ) |> 
  pivot_wider(
    names_from = Detector,
    values_from = avgCt
  ) |> 
  mutate(across(starts_with("miR"),~ .x - `18S`)) |> 
  select(-`18S`) |> 
  pivot_longer(cols = starts_with("miR"), names_to = "Detector", values_to = "dCt")

CM_expr <- read_excel("Data/qPCR/qPCR_CM.xlsx",
                      sheet = "qPCR_CM") |> 
  mutate(Genotype = case_when(
    Genotype == "WT"~ "miR-29fl/fl",
    Genotype == "cKO"~ "cKO",
  )) |> 
  mutate(Genotype = fct_relevel(Genotype, c("miR-29fl/fl", "cKO")))

CM_expr_raw <- read_excel("Data/qPCR/qPCR_bulk.xlsx",
                          sheet = "qPCR_CM_raw") |> 
  mutate(Genotype = str_extract(Sample, "WT|CRE")) |> 
  mutate(Genotype = case_when(
    Genotype == "WT"~ "miR-29fl/fl",
    Genotype == "CRE"~ "cKO",
  )) |> 
  filter(Sample != "BLANCO") |> 
  group_by(Sample, Detector, Genotype) |> 
  summarize(
    avgCt = mean(Ct)
  ) |> 
  pivot_wider(
    names_from = Detector,
    values_from = avgCt
  ) |> 
  mutate(across(starts_with("miR"),~ .x - `18S`)) |> 
  select(-`18S`) |> 
  pivot_longer(cols = starts_with("miR"), names_to = "Detector", values_to = "dCt")


# qPCR ----

p <- Bulk_expr |> 
  tidyplot(x = Gen, y = RQ, fill = Genotype) |> 
  ad_mean_bar(dodge_width = 0.9) |> 
  adjust_colors(new_color_scheme(c("#0072B2","#ff3b30"))) |> 
  adjust_y_axis_title("Relative miRNA levels") |> 
  remove_x_axis_title() |> 
  adjust_font(fontsize = 10) +
  geom_errorbar(
    data = Bulk_expr,
    aes(
      x = Gen,
      ymin = RQ - SEM,
      ymax = RQ + SEM,
      group = Genotype
    ),
    width = 0.2, # Adjust width of the error bar caps
    position = position_dodge(width = 0.9)
  )


save_plot(p, "Out/qPCR_bulk.pdf")

## Stats ----

Bulk_AOV <- aov(dCt ~ Detector * Genotype, data= Bulk_expr_raw)
summary(Bulk_AOV)
TukeyHSD(Bulk_AOV)$`Detector:Genotype` |> 
  as_tibble(rownames = "Comparison") |> 
  # filter(`p adj` < 0.05) |> 
  mutate(Comparison = str_replace_all(Comparison, "miR-29","miR29")) |> 
  separate_wider_delim(Comparison,delim = "-", names = c("Element1","Element2")) |> 
  separate_wider_delim(Element1,delim = ":", names = c("Element1_Gene","Element1_Genotype")) |> 
  separate_wider_delim(Element2,delim = ":", names = c("Element2_Gene","Element2_Genotype")) |> 
  filter(Element1_Gene == Element2_Gene)

ggplot(Bulk_expr_raw, aes(x = Genotype, y = dCt)) +
  stat_summary(geom = "col", fun = "mean") +
  geom_point() +
  facet_wrap(vars(Detector))

# CMSpec ----

p <- CM_expr |> 
  tidyplot(x = Gen, y = RQ, fill = Genotype) |> 
  ad_mean_bar(dodge_width = 0.9) |> 
  adjust_colors(new_color_scheme(c("#0072B2","#ff3b30"))) |> 
  remove_legend() |> 
  adjust_y_axis_title("Relative miRNA levels") |> 
  remove_x_axis_title() |> 
  adjust_font(fontsize = 10) +
  geom_errorbar(
    data = CM_expr,
    aes(
      x = Gen,
      ymin = RQ - SEM,
      ymax = RQ + SEM,
      group = Genotype
    ),
    width = 0.2,
    position = position_dodge(width = 0.9)
  )



save_plot(p, "Out/qPCR_CM.pdf")

## Stats ----

CM_AOV <- aov(avgCt ~ Detector * Genotype, data= CM_expr_raw)
summary(CM_AOV)
TukeyHSD(CM_AOV)$`Detector:Genotype` |> 
  as_tibble(rownames = "Comparison") |> 
  filter(`p adj` < 0.05) |> 
  mutate(Comparison = str_replace_all(Comparison, "miR-29","miR29")) |> 
  separate_wider_delim(Comparison,delim = "-", names = c("Element1","Element2")) |> 
  separate_wider_delim(Element1,delim = ":", names = c("Element1_Gene","Element1_Genotype")) |> 
  separate_wider_delim(Element2,delim = ":", names = c("Element2_Gene","Element2_Genotype")) |> 
  filter(Element1_Gene == Element2_Gene)




