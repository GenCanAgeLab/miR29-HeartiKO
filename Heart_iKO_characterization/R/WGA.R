library(dplyr)
library(stringr)
library(readr)
library(ggplot2)

# Import ----

areaData <- read_csv("Data/Histology/WGA_CM_area.csv") |> 
  mutate(ID = str_extract(image_name,"^[0-9][0-9][0-9]")) |> 
  mutate(Genotype = if_else(
    ID %in% c("797","800","807","808","809"),
    "Heart-iKO",
    "miR-29fl/fl"
  )) |> 
  mutate(Genotype = factor(Genotype, levels = c("miR-29fl/fl","Heart-iKO")))

areaData_img <- areaData |> 
  group_by(image_name,ID,Genotype) |> 
  summarize(
    median_area = median(area),
    sd_area = sd(area),
    n = n()
  )

areaData_ind <- areaData |> 
  group_by(ID,Genotype) |> 
  summarize(
    area = mean(area),
    mean_sd = sd(area),
    n = n()
  )

ggplot(areaData_ind, aes(Genotype,area, fill = Genotype)) +
  geom_boxplot() +
  geom_jitter()

ggplot(areaData, aes(image_name,area, fill = Genotype)) +
  geom_boxplot(outliers = FALSE) +
  facet_wrap(vars(ID),scales = "free_x")

ggplot(areaData_img, aes(ID,sd_area, fill = Genotype)) +
  geom_boxplot() +
  geom_jitter()
