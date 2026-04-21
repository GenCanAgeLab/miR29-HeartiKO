library(readr)
library(dplyr)
library(ggplot2)
library(tidyplots)
library(forcats)
library(tibble)


# Import data ----


dataFiles <- list.files(path = "Data/TEM/MitoNet_processed/",
                        pattern = ".tsv",full.names = T)

mitoData <- read_delim(dataFiles ,show_col_types = F)



mitoData <- mitoData |>
  filter(area > 0.1) |>
  mutate(
    Circularity = 4*pi*(area/perimeter^2),
    aspect_ratio = axis_major_length/axis_minor_length,
    roundness = 4*(area/(pi*axis_major_length^2)),
    ID = gsub("-.*","",basename(Image))) |>
  mutate(ID = gsub("Animal ","A",ID)) |>
  mutate(Group = ifelse(ID == "A1" | ID == "A2",
                        "miR-29fl/fl",
                        "Heart-iKO")) |> 
  mutate(Group = fct_relevel(Group,
                             "miR-29fl/fl",
                             "Heart-iKO"))


# Comparisons ----

## Individual level -----

plotDataInd <- function(variable) {
  mitoData |> 
    tidyplot(x = ID, y = !!as.symbol(variable), color = Group) |> 
    add_data_points_beeswarm(alpha = 0.1) |> 
    add_boxplot() |> 
    adjust_y_axis(limits = c(0,NA)) |> 
    add_test_pvalue(hide_info = TRUE,
                    method = "wilcox_test") |> 
    adjust_x_axis_title(NULL) |> 
    adjust_colors(new_color_scheme(c("#0072B2","#ff3b30"))) |>
    remove_legend()
}

variables <- c("area", "Circularity",
               "aspect_ratio", "roundness")

pdf("Out/TEM/indiv_data.pdf")

lapply(variables, plotDataInd)

dev.off()




## Group level -----

# Summarize by image

mitoData_img <- mitoData |>
  select(-label) |> 
  group_by(Image,ID,Group,TotalArea) |>
  summarise(
    across(everything(),mean)
  )

# mitoData_img |> 
#   group_by(Group,ID) |> 
#   summarize(
#     n = n()
#   )

plotDataGroup <- function(variable) {
  mitoData_img |> 
    tidyplot(x = Group, y = !!as.symbol(variable), color = Group) |> 
    add_data_points_beeswarm() |>
    add_boxplot() |> 
    adjust_y_axis(limits = c(0,NA)) |> 
    add_test_asterisks(hide_info = TRUE,
                       label.size = 13/ggplot2::.pt,
                       hide.ns = FALSE,
                       vjust = -0.1,
                       method = "wilcox_test") |>
    adjust_colors(new_color_scheme(c("#0072B2","#ff3b30"))) |>
    adjust_font(fontsize = 15) |> 
    remove_x_axis_title() |> 
    remove_x_axis_labels() |> 
    remove_x_axis_ticks() |>  
    remove_legend()
}

variables <- c("area", "Circularity",
               "aspect_ratio", "roundness")

pdf("Out/TEM/group_data.pdf")

lapply(variables, plotDataGroup)

dev.off()


# Mitochondria number ----


mitoCount <- mitoData |>
  group_by(Image,ID,Group,TotalArea) |>
  summarise(n = n()) |>
  mutate(n = n/TotalArea)

# shapiro.test(mitoCount$n) # Data is normal
# var.test(n ~ Group, mitoCount, alternative = "two.sided") # Data groups have equal variance

mitoCount |> 
  tidyplot(x = Group, y = n, color = Group) |> 
  add_data_points_beeswarm() |> 
  add_boxplot() |> 
  adjust_y_axis(limits = c(0,NA)) |> 
  add_test_asterisks(hide_info = TRUE,
                     label.size = 13/ggplot2::.pt,
                     hide.ns = FALSE,
                     vjust = -0.1) |> 
  adjust_colors(new_color_scheme(c("#0072B2","#ff3b30"))) |>
  adjust_font(fontsize = 15) |> 
  adjust_y_axis_title("Mitochondria/um2") |> 
  remove_x_axis_title() |> 
  remove_x_axis_labels() |> 
  remove_x_axis_ticks() |> 
  save_plot("Out/TEM/mitoNumber.pdf")

# Area perc. with mitochondria ----


mitoRelArea <- mitoData |>
  group_by(Image,ID,Group,TotalArea) |>
  summarise(RelMitoArea = sum(area)) |>
  mutate(RelMitoArea = RelMitoArea / TotalArea * 100)

# shapiro.test(mitoRelArea$RelMitoArea) # Data is normal
# var.test(RelMitoArea ~ Group, mitoRelArea, alternative = "two.sided") # Data groups have equal variance

mitoRelArea |> 
  tidyplot(x = Group, y = RelMitoArea, color = Group) |> 
  add_data_points_beeswarm() |> 
  add_boxplot() |> 
  adjust_y_axis(limits = c(0,NA)) |> 
  add_test_asterisks(hide_info = TRUE,
                     label.size = 13/ggplot2::.pt,
                     hide.ns = FALSE,
                     vjust = -0.1) |>
  adjust_colors(new_color_scheme(c("#0072B2","#ff3b30"))) |>
  adjust_font(fontsize = 15) |> 
  adjust_y_axis_title("Area with mitochondria (%)") |> 
  remove_x_axis_title() |> 
  remove_x_axis_labels() |> 
  remove_x_axis_ticks() |> 
  remove_legend() |> 
  save_plot("Out/TEM/mitoRelArea.pdf")

# Large and abnormal mitochondria ----


areaCutoff = 2
circCutoff = 0.3


mitoNumber <- mitoData |>
  mutate(largeMit = area > areaCutoff,
         abnorMit = Circularity < circCutoff) |>
  group_by(ID,Group) |>
  summarise(largePerc = sum(largeMit)/n()*100,
            abnPerc = sum(abnorMit)/n()*100) |>
  ungroup()


mitoNumber |> 
  tidyplot(x = Group, y = largePerc, color = Group) |> 
  add_data_points_beeswarm() |>
  # add_sem_errorbar(alpha = 0.5) |>
  add_mean_bar(alpha = 0.5) |> 
  adjust_colors(new_color_scheme(c("#0072B2","#ff3b30"))) |>
  adjust_font(fontsize = 15) |> 
  adjust_y_axis_title("Abnormally large\nmitochondria (%)") |> 
  adjust_x_axis_title(NULL) |> 
  remove_legend() |> 
  save_plot("Out/TEM/AbnLargeMito.pdf")

mitoNumber |> 
  tidyplot(x = Group, y = abnPerc, color = Group) |> 
  add_data_points_beeswarm() |>
  # add_sem_errorbar(alpha = 0.5) |>
  add_mean_bar(alpha = 0.5) |> 
  adjust_colors(new_color_scheme(c("#0072B2","#ff3b30"))) |>
  adjust_font(fontsize = 15) |> 
  adjust_y_axis_title("Abnormally shaped\nmitochondria (%)") |> 
  adjust_x_axis_title(NULL) |> 
  remove_legend() |> 
  save_plot("Out/TEM/AbnShapeMito.pdf")


# Chi square ----


mitoChi <- mitoData |>
  mutate(largeMit = area > areaCutoff,
         abnMit = Circularity < circCutoff) |>
  group_by(Group) |>
  summarise(n = n(),
            largeMit = sum(largeMit),
            abnMit = sum(abnMit))

mitoChi_large <- mitoChi |>
  dplyr::select(Group,n,largeMit) |>
  mutate(normal = n - largeMit) |>
  column_to_rownames(var = "Group") |>
  dplyr::select(-n)

chisq.test(mitoChi_large)

mitoChi_abn <- mitoChi |>
  dplyr::select(Group,n,abnMit) |>
  mutate(normal = n - abnMit) |>
  column_to_rownames(var = "Group") |>
  dplyr::select(-n)

chisq.test(mitoChi_abn)



# Area and shape Histogram ----


# ggplot(mitoData,aes(area,after_stat(count/sum(count)),fill=Group,group=Group,color=Group)) + 
#   # geom_histogram(binwidth = 0.02,position = "dodge") +
#   geom_area(binwidth=0.02,stat = "bin",alpha=0.5,position = "dodge") +
#   # geom_freqpoly(binwidth = 0.02) +
#   # geom_density() +
#   labs(y="Frequency (%)") +
#   theme_bw()
# 
# 
# 
# ggplot(mitoData,aes(Circularity,after_stat(count/sum(count)*100),fill=Group,group=Group,color=Group)) + 
#   # geom_histogram(binwidth = 0.02,position = "dodge") +
#   geom_area(binwidth=0.02,stat = "bin",alpha=0.5,position = "dodge") +
#   # geom_freqpoly(binwidth = 0.02) +
#   # geom_density() +
#   labs(y="Frequency (%)") +
#   theme_bw()
# 
# 
# 
# library(ggforce)
# 
# mitoCircle <- mitoNumber |>
#   group_by(Group) |>
#   mutate(largeRadius = sqrt(mean(largePerc)*100/pi),
#          abnRadius = sqrt(mean(abnPerc)*100/pi)) |>
#   ungroup() |>
#   add_row(Group="Total",largeRadius = sqrt(100/pi),abnRadius = sqrt(100/pi)) |>
#   mutate(x0 = 50,
#          y0_large = largeRadius,
#          y0_abn = abnRadius) |>
#   dplyr::select(Group,largeRadius,abnRadius,x0,y0_large,y0_abn)
# 
# ggplot(mitoCircle,aes(x0=x0,y0=desc(y0_abn),r=abnRadius,fill=fct_relevel(Group,c("Total","cKO","Ctrl.")))) + 
#   geom_circle(alpha=0.7) + 
#   coord_fixed() +
#   scale_fill_manual(values=c("lightgrey","coral2","steelblue2")) +
#   theme_void() +
#   labs(fill="Group")


