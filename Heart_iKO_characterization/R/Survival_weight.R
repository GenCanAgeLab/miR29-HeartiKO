library(readxl)
library(dplyr)
library(tidyr)
library(stringr)
library(survival)
library(ggsurvfit)
library(forcats)
library(patchwork)
library(lubridate)
library(tidyplots)

curveData <- read_excel("Data/Survival_weight.xlsx",
                        .name_repair = "universal") |> 
  pivot_longer(starts_with("..."),
               names_to = "Date",
               values_to = "Weight",
               values_transform = as.character) |> 
  mutate(Date = str_remove(Date, "..."))


weightData <- curveData |> 
  filter(Weight != "RIP" & Weight != "Euthanized")

lastDate <- max(weightData$Date)

# Weight plot ----

weightData <- weightData |> 
  mutate(Weight = as.numeric(Weight)) |> 
  mutate(Date = as.Date(as.numeric(Date), origin = "1899-12-30")) |> 
  mutate(Date = as.POSIXct(Date)) |> 
  mutate(Age = as.numeric(Date - DOB, units = "weeks")) |> 
  mutate(Group = paste(MYH6, Treatment)) |> 
  filter(Group %in% c("WT Tamoxifen",
                      "Tg+ Tamoxifen")) |> 
  mutate(Group = if_else(Group == "Tg+ Tamoxifen",
                         "Heart-iKO",
                         "miR-29fl/fl")) |> 
  mutate(Group = fct_relevel(Group,
                             "miR-29fl/fl",
                             "Heart-iKO")) |>
  filter(Age > 8 & Age < 45)

out_times <- seq(from = round(as.numeric(weightData$Age[1])), 
                 to = round(as.numeric(weightData$Age[length(weightData$Age)])),
                 by = 1)

interweight <- weightData |>
  group_by(ID, Group, Sex) |>
  reframe(
    time = out_times,
    intercWeight = approx(x = Age, y = Weight, xout = out_times)$y) |>
  filter(time > 8 & time < 45)

interweight |> 
  tidyplot(x = time, y = intercWeight, color = Group) |> 
  add_mean_line(linewidth = 1) |> 
  add_ci95_ribbon() |>
  adjust_font(fontsize = 8) |> 
  adjust_x_axis_title("Time (weeks)") |> 
  adjust_y_axis_title("Weight (g)") |> 
  adjust_colors(new_color_scheme(c("#0072B2","#ff3b30"))) |> 
  split_plot(by = Sex) |>
  save_plot("Out/Weight_plot.pdf")

# Weight statistics (LMEM) ----
# Load libraries
library(lmerTest)
library(emmeans)

weight_LMEM <- lmer(Weight ~ Group * Sex * Age + (1 | ID), data = weightData)

summary(weight_LMEM)

posthoc <- emtrends(weight_LMEM, pairwise ~ Group | Sex, var = "Age")

posthoc

# Survival plot ----

survivalData <- curveData |> 
  filter(Weight == "RIP" | Weight == "Euthanized") |> 
  right_join(curveData |> 
               select(-Date, -Weight) |> 
               distinct()) |> 
  mutate(Date = if_else(is.na(Date),
                        lastDate,
                        Date)) |> 
  filter(Weight != "Euthanized" | is.na(Weight)) |> 
  select(-Weight) |> 
  mutate(Date = as.Date(as.numeric(Date),
                        origin = "1899-12-30")) |> 
  mutate(DOB = as.Date(DOB)) |> 
  mutate(status = if_else(Date == max(Date),
                          0,
                          1)) |> 
  mutate(time = difftime(Date, DOB, units = "weeks")) |> 
  mutate(Group = paste(MYH6, Treatment)) |> 
  filter(Group %in% c("WT Tamoxifen",
                      "Tg+ Tamoxifen")) |> 
  mutate(Group = if_else(Group == "Tg+ Tamoxifen",
                         "Heart-iKO",
                         "miR-29fl/fl")) |> 
  mutate(Group = fct_relevel(Group,
                             "miR-29fl/fl",
                             "Heart-iKO"))

survFit <- survfit2(Surv(time, status) ~ Group,
             data=survivalData)



ggsurvfit(survFit,
          linewidth = 1) +
  theme_bw() +
  add_censor_mark(shape = 16,
                  size = 2) +
  geom_vline(xintercept = 8) +
  scale_ggsurvfit() +
  add_quantile(y_value = 0.5, linetype = "dotted", color = "grey30", linewidth = 0.8) +
  add_pvalue(location  = "annotation") +
  theme_bw() +
  theme(text = element_text(size = 12),
        line = element_blank()) +
  scale_color_manual(values = c("#0072B2","#ff3b30")) +
  labs(
    y = "Survival (%)",
    x = "Time (weeks)"
  )

ggsave("Out/SurvCurve.pdf",
       width = 5,
       height = 3)



