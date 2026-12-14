#### ---- 00 preprocessing biomass script ----

load_or_install(c("dplyr", "ggplot2", "tidyverse"))

### ---- roots ----

root_biomass_raw <- read.csv(
  "./data/raw/biomass/pipes_data_roots.csv",       # import raw csv
  header = TRUE,
)

root_biomass_raw <- root_biomass_raw %>% 
  mutate(pipe_diameter = as.numeric(pipe_diameter))

root_biomass_raw <- root_biomass_raw %>% 
  mutate(area_m2 = pi * (pipe_diameter / 200) ^2)

root_biomass <- root_biomass_raw %>%
  mutate(
    mid_coarse_bag     = as.numeric(mid_coarse_bag     ),
    mid_coarse_fresh   = as.numeric(mid_coarse_fresh   ),
    mid_coarse_dry     = as.numeric(mid_coarse_dry     ),
    top_coarse_bag     = as.numeric(top_coarse_bag     ),
    top_coarse_fresh   = as.numeric(top_coarse_fresh   ),
    top_coarse_dry     = as.numeric(top_coarse_dry     ),
    bottom_coarse_bag  = as.numeric(bottom_coarse_bag  ),
    bottom_coarse_fresh= as.numeric(bottom_coarse_fresh),
    bottom_coarse_dry  = as.numeric(bottom_coarse_dry  ),
    
    area_top = pi * (0.057 / 2)^2,
    area_mid = pi * (0.039 / 2)^2,
    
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


### ---- vegetation ----

aboveground_biomass_raw <- read.csv(
  "./data/raw/biomass/pipes_data_aboveground.csv",   # import aboveground biomass csv
  header = TRUE,                                     # use first row as column names
  skip = 1                                           # skip extra header/description row
)

aboveground_biomass <- aboveground_biomass_raw %>%
  filter(!is.na(run)) %>%                            # remove rows without run identifier
  mutate(
    run       = as.character(run),                         # ensure run is treated as categorical
    veg_type  = as.character(veg_type),               # ensure vegetation type is character
    cut_treat = as.character(cut_treat),             # ensure cutting treatment is character
    wet_treat = as.character(wet_treat),              # ensure moisture treatment is character
    
    grami_bag   = as.numeric(grami_bag),
    dirt_bag    = as.numeric(dirt_bag),
    dirt_weight = as.numeric(dirt_weight),
    poop_bag    = as.numeric(poop_bag),
    dry_poop    = as.numeric(dry_poop),
    
    pipe_nr = as.integer(pipe.nr)
  )

# copy pipe_diameter col to vegetation biomass

aboveground_biomass <- aboveground_biomass %>%
  left_join(root_biomass %>% 
              select(pipe_nr, pipe_diameter), by = "pipe_nr")
aboveground_biomass <- aboveground_biomass %>% 
  mutate(area_m2 = pi * (pipe_diameter / 200) ^2)

# correct all weights

aboveground_biomass <- aboveground_biomass %>%
  mutate(
    veg = veg_type,                                  # create shorthand variable for vegetation type
    cut = cut_treat,                                 # create shorthand variable for cutting treatment
    wet = wet_treat,                                 # create shorthand variable for moisture treatment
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
    pipe.nr, run, veg, cut, wet, treatment, beriget,    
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


library(readr)
write.csv(aboveground_biomass, "./data/raw/biomass/vegetation.csv")

