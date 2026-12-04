load_or_install(c("dplyr", "ggplot2", "tools", "readr", "lmerTest", "lme4", "emmeans", "patchwork" ))

thaw_depth_clean = read.csv("data/clean/thaw_depth/thaw_depth_clean.csv", header = TRUE)

# check data looks ok

ggplot(thaw_depth_clean, aes(x = hrs_after_incubation, y = thin_center)) +
  geom_point()
ggplot(thaw_depth_clean, aes(x = hrs_after_incubation, y = thin_periphery)) +
  geom_point()
ggplot(thaw_depth_clean, aes(x = hrs_after_incubation, y = thaw_average)) +
  geom_point()

# summary df all
#group only by time
summary_thaw <- thaw_depth_clean %>%
  group_by(hrs_after_incubation) %>%
  summarise(
    mean_center = mean(thin_center, na.rm = TRUE), # center
    se_center = sd(thin_center)/ sqrt(length(thin_center)),
    n_center = sum(!is.na(thin_center)),
    
    mean_periphery = mean(thin_periphery, na.rm = TRUE), # periphery
    se_periphery = sd(thin_periphery)/ sqrt(length(thin_periphery)),
    n_periphery = sum(!is.na(thin_periphery)),
    
    mean_average = mean(thaw_average, na.rm = TRUE), # mean
    se_average = sd(thaw_average)/ sqrt(length(thaw_average)),
    n_average = sum(!is.na(thaw_average))
  )

# fully factorial summary
summary_thaw_all <- thaw_depth_clean %>%
  group_by(hrs_after_incubation, vegetation_type, cut, moisture) %>%
  summarise(
    mean_center = mean(thin_center, na.rm = TRUE), # center
    se_center = sd(thin_center)/ sqrt(length(thin_center)),
    n_center = sum(!is.na(thin_center)),
    
    mean_periphery = mean(thin_periphery, na.rm = TRUE), # periphery
    se_periphery = sd(thin_periphery)/ sqrt(length(thin_periphery)),
    n_periphery = sum(!is.na(thin_periphery)),
    
    mean_average = mean(thaw_average, na.rm = TRUE), # mean
    se_average = sd(thaw_average)/ sqrt(length(thaw_average)),
    n_average = sum(!is.na(thaw_average))
  )

# ---- Plot center, mean, peripheral measurements ----

ggplot(summary_thaw, aes(x = hrs_after_incubation)) +
  geom_line(aes(y = -mean_center, linetype = "Center")) +
  geom_point(aes(y = -mean_center)) +
  geom_errorbar(
    aes(ymin = -mean_center - se_center,
        ymax = -mean_center + se_center),
    width = 1
  ) +
  geom_line(aes(y = -mean_periphery, linetype = "Periphery")) +
  geom_point(aes(y = -mean_periphery)) +
  geom_errorbar(
    aes(ymin = -mean_periphery - se_periphery,
        ymax = -mean_periphery + se_periphery),
    width = 2
  ) +
  geom_line(aes(y = -mean_average, linetype = "Average")) +
  geom_point(aes(y = -mean_average)) +
  geom_errorbar(
    aes(ymin = -mean_average - se_average,
        ymax = -mean_average + se_average),
    width = 2
  ) +
  labs(
    x = "Hours after incubation",
    y = "Mean thaw depth",
    linetype = NULL
  ) +
  theme_bw(base_size = 20)

# plot all factor AVERAGE thaw. colour by vegetation, facet by cut and wet

ggplot(summary_thaw_all,
       aes(x = hrs_after_incubation,
           y = -mean_average,
           linetype = vegetation_type,
           group = vegetation_type)) +
  geom_line(size = 1) +
  geom_point(size = 3) +
  geom_errorbar(
    aes(ymin = -mean_average - se_average,
        ymax = -mean_average + se_average),
    width = 1
  ) +
  facet_grid(cut ~ moisture,
             labeller = labeller(
               moisture = c(D = "Dry treatment",
                            W = "Wet treatment"),
               cut = c(C = "Cut  treatment",
                       U = "Uncut  treatment"))
             ) +
  labs(
    x = "Hours after incubation",
    y = "Mean thaw depth"
  ) +
  scale_linetype_discrete(name = "Vegetation type",
                          labels = c(B = "Bryophyte", S = "Salix")) +
  theme_bw(base_size = 18) +
  theme(legend.position = "inside", legend.position.inside = c(0.12, 0.12))

# plot all factor CENTER thaw. colour by vegetation, facet by cut and wet

ggplot(summary_thaw_all,
       aes(x = hrs_after_incubation,
           y = -mean_center,
           linetype = vegetation_type,
           group = vegetation_type)) +
  geom_line(size = 1) +
  geom_point(size = 3) +
  geom_errorbar(
    aes(ymin = -mean_center - se_center,
        ymax = -mean_center + se_center),
    width = 1
  ) +
  facet_grid(cut ~ moisture,
             labeller = labeller(
               moisture = c(D = "Dry treatment",
                            W = "Wet treatment"),
               cut = c(C = "Cut  treatment",
                       U = "Uncut  treatment"))
  ) +
  labs(
    x = "Hours after incubation",
    y = "Mean center thaw depth"
  ) +
  scale_linetype_discrete(name = "Vegetation type",
                          labels = c(B = "Bryophyte", S = "Salix")) +
  theme_bw(base_size = 18) +
  theme(legend.position = "inside", legend.position.inside = c(0.12, 0.12))

# plot all factor PERIPHERY thaw. colour by vegetation, facet by cut and wet

ggplot(summary_thaw_all,
       aes(x = hrs_after_incubation,
           y = -mean_periphery,
           linetype = vegetation_type,
           group = vegetation_type)) +
  geom_line(size = 1) +
  geom_point(size = 3) +
  geom_errorbar(
    aes(ymin = -mean_periphery - se_periphery,
        ymax = -mean_periphery + se_periphery),
    width = 1
  ) +
  facet_grid(cut ~ moisture,
             labeller = labeller(
               moisture = c(D = "Dry treatment",
                            W = "Wet treatment"),
               cut = c(C = "Cut  treatment",
                       U = "Uncut  treatment"))
  ) +
  labs(
    x = "Hours after incubation",
    y = "Mean peripheral thaw depth"
  ) +
  scale_linetype_discrete(name = "Vegetation type",
                          labels = c(B = "Bryophyte", S = "Salix")) +
  theme_bw(base_size = 18) +
  theme(legend.position = "inside", legend.position.inside = c(0.12, 0.12))

# model average

lin_mod_all <- lmer( # average thaw
  thaw_average ~ as.numeric(hrs_after_incubation) + vegetation_type * moisture * cut +
    (1 | pipe_nr),
  data = thaw_depth_clean
)
summary(lin_mod_all)
anova(lin_mod_all)



# model center

lin_mod_all <- lmer( # average thaw
  thin_center ~ as.numeric(hrs_after_incubation) + vegetation_type * moisture * cut +
    (1 | pipe_nr),
  data = thaw_depth_clean
)
summary(lin_mod_all)
anova(lin_mod_all)


# model periphery
lin_mod_all <- lmer( # average thaw
  thin_periphery ~ as.numeric(hrs_after_incubation) + vegetation_type * moisture * cut +
    (1 | pipe_nr),
  data = thaw_depth_clean
)
summary(lin_mod_all)
anova(lin_mod_all)
