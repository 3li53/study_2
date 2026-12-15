#### ---- 00 preprocessing biomass script ----

load_or_install(c("dplyr", "ggplot2", "tidyverse", "lme4", "nlme"))

### ---- roots ----

root_biomass_raw <- read.csv(
  "./data/raw/biomass/pipes_data_roots.csv",       # import raw csv
  header = TRUE,
)

root_biomass_raw <- root_biomass_raw %>% 
  mutate(pipe_diameter = as.numeric(pipe_diameter))

root_biomass_raw <- root_biomass_raw %>% 
  mutate(area_m2 = pi * (pipe_diameter / 200) ^2)

area_top <- (pi * (0.057 / 2)^2)
area_mid <- (pi * (0.039 / 2)^2)

root_biomass <- root_biomass_raw %>%
  mutate(
    
    mid_fine_g_m2      = (mid_fine_dry      - mid_fine_bag)      / area_mid,
    mid_coarse_g_m2    = (mid_coarse_dry    - mid_coarse_bag)    / area_mid,
    
    top_fine_g_m2      = (top_fine_dry      - top_fine_bag)      / area_top,
    top_coarse_g_m2    = (top_coarse_dry    - top_coarse_bag)    / area_top,
    
    bottom_fine_g_m2   = (bottom_fine_dry   - bottom_fine_bag)   / area_top,
    bottom_coarse_g_m2 = (bottom_coarse_dry - bottom_coarse_bag) / area_top,
    
    total_root_g_m2 = mid_fine_g_m2 + mid_coarse_g_m2 + top_fine_g_m2 + top_coarse_g_m2 +
      bottom_fine_g_m2 + bottom_coarse_g_m2,
    
    pipe_diameter = as.numeric(pipe_diameter),
    pipe_nr = as.integer(pipe_nr)
  ) %>%
  select(-matches("fresh|dry|bag"))

# summary

root_biomass_summary <- root_biomass %>%
  pivot_longer(
    cols = c(
      mid_fine_g_m2, mid_coarse_g_m2, top_fine_g_m2, top_coarse_g_m2,
      bottom_fine_g_m2, bottom_coarse_g_m2, total_root_g_m2
    ),
    names_to = "component",
    values_to = "biomass"
  ) %>%
  group_by(veg, component) %>%
  summarise(
    mean = mean(biomass, na.rm = TRUE),
    se   = sd(biomass, na.rm = TRUE) / sqrt(sum(!is.na(biomass))),
    .groups = "drop"
  )

# plot

ggplot(root_biomass_summary,
       aes(x = component, y = mean, fill = veg)) +
  geom_col(position = position_dodge()) +
  geom_errorbar(
    aes(ymin = mean - se,
        ymax = mean + se),
    position = position_dodge(0.9),
    width = 0.2
  ) +
  scale_fill_grey() +
  theme_bw()

write.csv(root_biomass, "./data/raw/biomass/roots.csv")  # save cleaned dataset

# stats

root_biomass_long <- root_biomass %>%
  pivot_longer(
    cols = matches("^(top|mid|bottom)_(fine|coarse)_g_m2$"),
    names_to = c("depth", "diameter"),
    names_pattern = "(top|mid|bottom)_(fine|coarse)_g_m2",
    values_to = "root_biomass_g_m2"
  )

lm_root <- lmer(root_biomass_g_m2 ~ veg * wet + depth * diameter +
                (1 | run:ID), data = root_biomass_long)
summary(lm_root)

plot(lm_root) # x = predicted root biomass g/m2. y = residuals (diff between predicted and observed values.)
qqnorm(resid(lm_root))
qqline(resid(lm_root))

lm_root_log <- lmer(log1p(root_biomass_g_m2) ~ veg * wet + depth * diameter +
                      (1 | run:ID), data = root_biomass_long)
plot(lm_root_log)
qqnorm(resid(lm_root_log))
qqline(resid(lm_root_log))

sum(root_biomass_long$root_biomass_g_m2 == 0, na.rm = TRUE)
summary(root_biomass_long$root_biomass_g_m2)

root_biomass_long %>% # investigate where the zeroes are
  group_by(depth, diameter) %>%
  summarise(
    n = n(),
    zeros = sum(root_biomass_g_m2 == 0, na.rm = TRUE),
    mean = mean(root_biomass_g_m2, na.rm = TRUE),
    median = median(root_biomass_g_m2, na.rm = TRUE),
    .groups = "drop"
  )

root_biomass_long %>% # check if residual variability differs between the six depth-diameter combinations
  mutate(residual = resid(lm_root_log)) %>%
  group_by(depth, diameter) %>%
  summarise(
    sd_residual = sd(residual),
    .groups = "drop"
  )

lme_root <- lme( # account for different residual variances between the six depth-diameter combinations
  fixed = log1p(root_biomass_g_m2) ~ veg * wet + depth * diameter,
  random = ~ 1 | run/ID,
  weights = varIdent(form = ~ 1 | depth * diameter),
  data = root_biomass_long
  )
summary(lme_root)

### ---- vegetation ----

aboveground_biomass_raw <- read.csv(
  "./data/raw/biomass/pipes_data_aboveground.csv",   # import aboveground biomass csv
  header = TRUE,                                     # use first row as column names
  skip = 1                                           # skip extra header/description row
)

aboveground_biomass_raw <- aboveground_biomass_raw %>%
  filter(!is.na(run)) %>%                            # remove rows without run identifier
  mutate(
    run = as.character(run),                         # ensure run is treated as categorical
    veg = as.character(veg),               # ensure vegetation type is character
    cut = as.character(cut),             # ensure cutting treatment is character
    wet = as.character(wet),              # ensure moisture treatment is character
    
    grami_bag   = as.numeric(grami_bag),
    dirt_bag    = as.numeric(dirt_bag),
    dirt_weight = as.numeric(dirt_weight),
    poop_bag    = as.numeric(poop_bag),
    dry_poop    = as.numeric(dry_poop),
    
    pipe_nr = as.integer(pipe_nr)
  )

# copy pipe_diameter col to vegetation biomass

aboveground_biomass_raw <- aboveground_biomass_raw %>%
  left_join(root_biomass %>% 
              select(pipe_nr, pipe_diameter), by = "pipe_nr")
aboveground_biomass_raw <- aboveground_biomass_raw %>% 
  mutate(area_m2 = pi * (pipe_diameter / 200) ^2)

# correct all weights

aboveground_biomass <- aboveground_biomass_raw %>%
  mutate(
    beriget = !(run == "1" | cut == "C"),            # logical flag for unlabelled (not run 1 or cut C)
    treatment = paste0(veg, cut, wet),               # combined treatment identifier
    
    aboveground_weight_tot_g = aboveground_weight_tot_g - bag_g,  # subtract bag weight from total
    vascular_weight_g        = vascular_weight_g        - vas_bag_g,
    graminoid_weight         = graminoid_weight         - grami_bag,
    bryophyte_weight         = bryophyte_weight         - bryo_bag,
    dirt_weight              = dirt_weight              - dirt_bag,
    litter_weight            = litter_weight            - litter_bag,
    dry_poop                 = dry_poop                 - poop_bag,
    unidentified_weight      = unidentified_weight      - unid_bag,
    
    vascular_weight_g = equ_weight + stem_weight + leaves_weight + rest_weight, # correct the weight of vascular
    vascular_g_m2 = ((vascular_weight_g / weight_sorted_excl.bag_g) * aboveground_weight_tot_g) / area_m2,
    
    equi_g_m2 = (vascular_weight_g * (weight_sorted_excl.bag_g / vascular_weight_g) * (equ_weight / vascular_weight_g)) / area_m2,
    
    stem_g_m2 = (vascular_weight_g * (weight_sorted_excl.bag_g / vascular_weight_g) * (stem_weight / vascular_weight_g)) / area_m2,
    leaf_g_m2 = (vascular_weight_g * (weight_sorted_excl.bag_g / vascular_weight_g) * (leaves_weight / vascular_weight_g)) / area_m2,
    salix_g_m2 = leaf_g_m2 + stem_g_m2,
    
    graminoid_g_m2 = ((graminoid_weight / weight_sorted_excl.bag_g) * aboveground_weight_tot_g) / area_m2,
    bryophyte_g_m2 = ((bryophyte_weight + lichen_weight) * (weight_sorted_excl.bag_g / (bryophyte_weight + lichen_weight)) 
    * (bryophyte_weight / (bryophyte_weight + lichen_weight))) / area_m2,
    lichen_g_m2 = ((bryophyte_weight + lichen_weight) * (weight_sorted_excl.bag_g / (bryophyte_weight + lichen_weight)) 
    * (lichen_weight / (bryophyte_weight + lichen_weight))) / area_m2,
    
    dirt_g_m2 = ((dirt_weight / weight_sorted_excl.bag_g) * aboveground_weight_tot_g) / area_m2,
    litter_g_m2 = ((litter_weight / weight_sorted_excl.bag_g) * aboveground_weight_tot_g) / area_m2,
    poop_g_m2 = ((dry_poop / weight_sorted_excl.bag_g) * aboveground_weight_tot_g) / area_m2,
    unid_g_m2 = ((unidentified_weight / weight_sorted_excl.bag_g) * aboveground_weight_tot_g) / area_m2,
    
    total_g_m2 = equi_g_m2 + salix_g_m2 + graminoid_g_m2 + bryophyte_g_m2 + lichen_g_m2 + dirt_g_m2 + litter_g_m2 + unid_g_m2,
    
    weight_sorted_excl_bag_g = weight_sorted_excl.bag_g,          # rename sorted weight variable
    
  ) %>%
  select(   # retain only wanted columns listed below
    pipe_nr, run, veg, cut, wet, treatment, beriget,    
    fresh_g, aboveground_weight_tot_g, weight_sorted_excl_bag_g, vascular_weight_g,
    vascular_g_m2, equi_g_m2, stem_g_m2, leaf_g_m2, salix_g_m2,
    graminoid_g_m2, bryophyte_g_m2, lichen_g_m2,
    dirt_g_m2, litter_g_m2, 
    poop_g_m2, unid_g_m2, total_g_m2
  )

veg_biomass_summary <- aboveground_biomass %>%
  pivot_longer(
    cols = c(
      equi_g_m2, salix_g_m2, graminoid_g_m2,
      bryophyte_g_m2, lichen_g_m2, dirt_g_m2, litter_g_m2, unid_g_m2, total_g_m2
    ),
    names_to = "component",
    values_to = "biomass"
  ) %>%
  group_by(veg, component) %>%
  summarise(
    mean = mean(biomass, na.rm = TRUE),
    se   = sd(biomass, na.rm = TRUE) / sqrt(sum(!is.na(biomass))),
    .groups = "drop"
  )

ggplot(veg_biomass_summary,
       aes(x = component, y = mean, fill = veg)) +
  geom_col(position = position_dodge()) +
  geom_errorbar(
    aes(ymin = mean - se,
        ymax = mean + se),
    position = position_dodge(0.9),
    width = 0.2
  ) +
  scale_fill_grey() +
  theme_bw()

# stats

veg_biomass_long <- aboveground_biomass %>%
  pivot_longer(
    cols = matches("^(vascular|lichen|bryophyte|dirt|equi|graminoid|litter|salix|stem|leaf|unid|poop)_g_m2$"),
    names_to = c("component"),
    names_pattern = "(vascular|lichen|bryophyte|dirt|equi|graminoid|litter|salix|stem|leaf|unid|poop)_g_m2",
    values_to = "veg_biomass_g_m2"
  )



library(readr)
write.csv(aboveground_biomass, "./data/raw/biomass/vegetation.csv")

