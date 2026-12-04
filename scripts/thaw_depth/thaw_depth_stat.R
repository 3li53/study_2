load_or_install(c("dplyr", "ggplot2", "tools", "readr", "lmerTest", "lme4", "emmeans", "patchwork" ))

thaw_depth_clean = read.csv("data/clean/thaw_depth/thaw_depth_clean.csv", header = TRUE)

# check data looks fine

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
    mean_center = mean(thin_center, na.rm = TRUE),
    se_center = sd(thin_center)/ sqrt(length(thin_center)),
    n_center = sum(!is.na(thin_center)),
    
    mean_periphery = mean(thin_periphery, na.rm = TRUE),
    se_periphery = sd(thin_periphery)/ sqrt(length(thin_periphery)),
    n_periphery = sum(!is.na(thin_periphery)),
    
    mean_average = mean(thaw_average, na.rm = TRUE),
    se_average = sd(thaw_average)/ sqrt(length(thaw_average)),
    n_average = sum(!is.na(thaw_average))
  )

# fully factorial summary
summary_thaw_all <- thaw_depth_clean %>%
  group_by(hrs_after_incubation, vegetation_type, cut, moisture) %>%
  summarise(
    mean_center = mean(thin_center, na.rm = TRUE),
    se_center = sd(thin_center)/ sqrt(length(thin_center)),
    n_center = sum(!is.na(thin_center)),
    
    mean_periphery = mean(thin_periphery, na.rm = TRUE),
    se_periphery = sd(thin_periphery)/ sqrt(length(thin_periphery)),
    n_periphery = sum(!is.na(thin_periphery)),
    
    mean_average = mean(thaw_average, na.rm = TRUE),
    se_average = sd(thaw_average)/ sqrt(length(thaw_average)),
    n_average = sum(!is.na(thaw_average))
  )

'''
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
  
  '''

# ---- Plot ----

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


'''
# plot group by veg

p_veg_c <- ggplot(summary_thaw_veg, aes(x = hrs_after_incubation, group = vegetation_type)) +
  geom_line(aes(y = -mean_center, linetype = vegetation_type)) +
  geom_point(aes(y = -mean_center)) +
  geom_errorbar(
    aes(ymin = -mean_center - sd_center,
        ymax = -mean_center + sd_center),
    width = 1
  ) +
  theme_bw()

p_veg_p <- ggplot(summary_thaw_veg, aes(x = hrs_after_incubation, group = vegetation_type)) +
  geom_line(aes(y = -mean_periphery, linetype = vegetation_type)) +
  geom_point(aes(y = -mean_periphery)) +
  geom_errorbar(
    aes(ymin = -mean_periphery - sd_periphery,
        ymax = -mean_periphery + sd_periphery),
    width = 2
  ) +
  theme_bw()

# plot group by wet

p_wet_c <- ggplot(summary_thaw_wet, aes(x = hrs_after_incubation, group = moisture)) +
  geom_line(aes(y = -mean_center, linetype = moisture)) +
  geom_point(aes(y = -mean_center)) +
  geom_errorbar(
    aes(ymin = -mean_center - sd_center,
        ymax = -mean_center + sd_center),
    width = 1
  ) +
  theme_bw()

p_wet_p <- ggplot(summary_thaw_wet, aes(x = hrs_after_incubation, group = moisture)) +
  geom_line(aes(y = -mean_periphery, linetype = moisture)) +
  geom_point(aes(y = -mean_periphery)) +
  geom_errorbar(
    aes(ymin = -mean_periphery - sd_periphery,
        ymax = -mean_periphery + sd_periphery),
    width = 2
  ) +
  theme_bw()

# plot group by wet

p_cut_c <- ggplot(summary_thaw_cut, aes(x = hrs_after_incubation, group = cut)) +
  geom_line(aes(y = -mean_center, linetype = cut)) +
  geom_point(aes(y = -mean_center)) +
  geom_errorbar(
    aes(ymin = -mean_center - sd_center,
        ymax = -mean_center + sd_center),
    width = 1
  ) +
  theme_bw()

p_cut_p <- ggplot(summary_thaw_cut, aes(x = hrs_after_incubation, group = cut)) +
  geom_line(aes(y = -mean_periphery, linetype = cut)) +
  geom_point(aes(y = -mean_periphery)) +
  geom_errorbar(
    aes(ymin = -mean_periphery - sd_periphery,
        ymax = -mean_periphery + sd_periphery),
    width = 2
  ) +
  theme_bw()

(p_veg_c + p_veg_p) /
(p_wet_c + p_wet_p) /
(p_cut_c + p_cut_p)
'''

# ------ mixed effects model all factors -------

lin_mod_all <- lmer( # average thaw
  thaw_average ~ as.numeric(hrs_after_incubation) * vegetation_type * moisture * cut+
    (1 | pipe_nr),
  data = thaw_depth_clean
)
summary(lin_mod_all)
anova(lin_mod_all)

lin_mod_all <- lmer( # center 
  thin_center ~ as.numeric(hrs_after_incubation) * vegetation_type * moisture * cut+
    (1 | pipe_nr),
  data = thaw_depth_clean
)
summary(lin_mod_all)
anova(lin_mod_all)

lin_mod_all <- lmer( # periphery
  thin_periphery ~ as.numeric(hrs_after_incubation) * vegetation_type * moisture * cut+
    (1 | pipe_nr),
  data = thaw_depth_clean
)
summary(lin_mod_all)
anova(lin_mod_all)

# --------


lin_mod_all <- lmer( # average thaw
  thaw_average ~ as.numeric(hrs_after_incubation) * vegetation_type * moisture * cut+
    (1|run),
  data = thaw_depth_clean
)
summary(lin_mod_all)
anova(lin_mod_all)

lin_mod_all <- lmer( # center 
  thin_center ~ as.numeric(hrs_after_incubation) * vegetation_type * moisture * cut+
  (1|run),
  data = thaw_depth_clean
)
summary(lin_mod_all)
anova(lin_mod_all)

lin_mod_all <- lmer( # periphery
  thin_periphery ~ as.numeric(hrs_after_incubation) * vegetation_type * moisture * cut+
  (1|run),
  data = thaw_depth_clean
)
summary(lin_mod_all)
anova(lin_mod_all)

'''
# ---- mixed effects veg ----


mod_veg_c <- lmer(
  thin_center ~ factor(hrs_after_incubation) * vegetation_type +
    (1 | pipe_nr),
  data = thaw_depth_clean
)
anova(mod_veg_c)

mod_veg_p <- lmer(
  thin_periphery ~ factor(hrs_after_incubation) * vegetation_type +
    (1 | pipe_nr),
  data = thaw_depth_clean
)
anova(mod_veg_p)

# mixed effects model wet

mod_wet_c <- lmer(
  thin_center ~ factor(hrs_after_incubation) * moisture +
    (1 | pipe_nr),
  data = thaw_depth_clean
)
anova(mod_wet_c)

mod_wet_p <- lmer(
  thin_periphery ~ factor(hrs_after_incubation) * moisture +
    (1 | pipe_nr),
  data = thaw_depth_clean
)
anova(mod_wet_p)

# mixed effects model cut

mod_cut_c <- lmer(
  thin_center ~ factor(hrs_after_incubation) * cut +
    (1 | pipe_nr),
  data = thaw_depth_clean
)
anova(mod_cut_c)

mod_cut_p <- lmer(
  thin_periphery ~ factor(hrs_after_incubation) * cut +
    (1 | pipe_nr),
  data = thaw_depth_clean
)
anova(mod_cut_p)
'''