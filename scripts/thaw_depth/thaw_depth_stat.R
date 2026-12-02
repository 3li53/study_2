load_or_install(c("dplyr", "ggplot2", "tools", "readr", "lmerTest", "lme4" ))

thaw_depth_clean = read.csv("data/clean/thaw_depth/thaw_depth_clean.csv", header = TRUE)

# check data looks fine

ggplot(thaw_depth_clean, aes(x = hrs_after_incubation, y = thin_center)) +
  geom_point()
ggplot(thaw_depth_clean, aes(x = hrs_after_incubation, y = thin_periphery)) +
  geom_point()

# summary df all

summary_thaw <- thaw_depth_clean %>%
  group_by(hrs_after_incubation) %>%
  summarise(
    mean_center = mean(thin_center, na.rm = TRUE),
    sd_center = sd(thin_center, na.rm = TRUE),
    n_center = sum(!is.na(thin_center)),
    mean_periphery = mean(thin_periphery, na.rm = TRUE),
    sd_periphery = sd(thin_periphery, na.rm = TRUE),
    n_periphery = sum(!is.na(thin_periphery))
  )

# Plot 

ggplot(summary_thaw, aes(x = hrs_after_incubation)) +
  geom_line(aes(y = -mean_center, linetype = "Center")) +
  geom_point(aes(y = -mean_center)) +
  geom_errorbar(
    aes(ymin = -mean_center - sd_center,
        ymax = -mean_center + sd_center),
    width = 1
  ) +
  geom_line(aes(y = -mean_periphery, linetype = "Periphery")) +
  geom_point(aes(y = -mean_periphery)) +
  geom_errorbar(
    aes(ymin = -mean_periphery - sd_periphery,
        ymax = -mean_periphery + sd_periphery),
    width = 2
  ) +
  labs(
    x = "Hours after incubation",
    y = "Mean thaw depth",
    linetype = NULL
  ) +
  theme_bw()

# summary df vegetation type

summary_thaw_veg <- thaw_depth_clean %>%
  group_by(hrs_after_incubation, vegetation_type) %>%
  summarise(
    mean_center = mean(thin_center, na.rm = TRUE),
    sd_center = sd(thin_center, na.rm = TRUE),
    n_center = sum(!is.na(thin_center)),
    mean_periphery = mean(thin_periphery, na.rm = TRUE),
    sd_periphery = sd(thin_periphery, na.rm = TRUE),
    n_periphery = sum(!is.na(thin_periphery))
  )

# plot group by veg

ggplot(summary_thaw_veg, aes(x = hrs_after_incubation, group = vegetation_type)) +
  geom_line(aes(y = -mean_center, linetype = vegetation_type)) +
  geom_point(aes(y = -mean_center)) +
  geom_errorbar(
    aes(ymin = -mean_center - sd_center,
        ymax = -mean_center + sd_center),
    width = 1
  ) +
  theme_bw()

ggplot(summary_thaw_veg, aes(x = hrs_after_incubation, group = vegetation_type)) +
  geom_line(aes(y = -mean_periphery, linetype = vegetation_type)) +
  geom_point(aes(y = -mean_periphery)) +
  geom_errorbar(
    aes(ymin = -mean_periphery - sd_periphery,
        ymax = -mean_periphery + sd_periphery),
    width = 2
  ) +
  theme_bw()

# mixed effects model veg

mod_veg <- lmer(
  thin_center ~ factor(hrs_after_incubation) * vegetation_type +
    (1 | pipe_nr),
  data = thaw_depth_clean
)

anova(mod_veg)

# summary df wet

summary_thaw_wet <- thaw_depth_clean %>%
  group_by(hrs_after_incubation, moisture) %>%
  summarise(
    mean_center = mean(thin_center, na.rm = TRUE),
    sd_center = sd(thin_center, na.rm = TRUE),
    n_center = sum(!is.na(thin_center)),
    mean_periphery = mean(thin_periphery, na.rm = TRUE),
    sd_periphery = sd(thin_periphery, na.rm = TRUE),
    n_periphery = sum(!is.na(thin_periphery))
  )

# plot group by wet

ggplot(summary_thaw_wet, aes(x = hrs_after_incubation, group = moisture)) +
  geom_line(aes(y = -mean_center, linetype = moisture)) +
  geom_point(aes(y = -mean_center)) +
  geom_errorbar(
    aes(ymin = -mean_center - sd_center,
        ymax = -mean_center + sd_center),
    width = 1
  ) +
  theme_bw()

ggplot(summary_thaw_wet, aes(x = hrs_after_incubation, group = moisture)) +
  geom_line(aes(y = -mean_periphery, linetype = moisture)) +
  geom_point(aes(y = -mean_periphery)) +
  geom_errorbar(
    aes(ymin = -mean_periphery - sd_periphery,
        ymax = -mean_periphery + sd_periphery),
    width = 2
  ) +
  theme_bw()

# mixed effects model wet

mod_wet <- lmer(
  thin_center ~ factor(hrs_after_incubation) * moisture +
    (1 | pipe_nr),
  data = thaw_depth_clean
)

anova(mod_wet)

# summary df cut

summary_thaw_cut <- thaw_depth_clean %>%
  group_by(hrs_after_incubation, cut) %>%
  summarise(
    mean_center = mean(thin_center, na.rm = TRUE),
    sd_center = sd(thin_center, na.rm = TRUE),
    n_center = sum(!is.na(thin_center)),
    mean_periphery = mean(thin_periphery, na.rm = TRUE),
    sd_periphery = sd(thin_periphery, na.rm = TRUE),
    n_periphery = sum(!is.na(thin_periphery))
  )

# plot group by wet

ggplot(summary_thaw_cut, aes(x = hrs_after_incubation, group = cut)) +
  geom_line(aes(y = -mean_center, linetype = cut)) +
  geom_point(aes(y = -mean_center)) +
  geom_errorbar(
    aes(ymin = -mean_center - sd_center,
        ymax = -mean_center + sd_center),
    width = 1
  ) +
  theme_bw()

ggplot(summary_thaw_cut, aes(x = hrs_after_incubation, group = cut)) +
  geom_line(aes(y = -mean_periphery, linetype = cut)) +
  geom_point(aes(y = -mean_periphery)) +
  geom_errorbar(
    aes(ymin = -mean_periphery - sd_periphery,
        ymax = -mean_periphery + sd_periphery),
    width = 2
  ) +
  theme_bw()

# mixed effects model cut

mod_cut <- lmer(
  thin_center ~ factor(hrs_after_incubation) * cut +
    (1 | pipe_nr),
  data = thaw_depth_clean
)

anova(mod_cut)
0