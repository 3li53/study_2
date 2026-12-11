#### ---- 00 preprocessing biomass script ----

### ---- roots ----

root_biomass_raw <- read.csv(
  "./data/raw/biomass/pipes_data_roots.csv",       # import raw csv without headers
  header = FALSE,                                  # first rows contain metadata, not column names
  stringsAsFactors = FALSE,                        # keep all text as character (no factors)
  check.names = FALSE                              # preserve original column names (no auto-fixing)
)

h_pos  <- root_biomass_raw[1, ] |> as.character()  # row 1: vertical position (mid / top / bottom)
h_frac <- root_biomass_raw[2, ] |> as.character()  # row 2: root fraction (fine / coarse)
h_var  <- root_biomass_raw[3, ] |> as.character()  # row 3: variable names (pipe nr / bag / fresh / dry)

fill_right <- function(x) {                        # helper: propagate last non-empty value to the right
  for (i in 2:length(x)) {
    if (is.na(x[i]) || x[i] == "") {               # if missing or empty
      x[i] <- x[i - 1]                             # fill with previous value
    }
  }
  x                                                # return filled vector
}

h_pos  <- fill_right(h_pos)                        # fill missing position labels across columns
h_frac <- fill_right(h_frac)                       # fill missing fraction labels across columns

new_names <- character(length(h_var))              # pre-allocate vector for new column names

for (i in seq_along(h_var)) {
  if (i <= 4) {                                    # first 4 columns = metadata (keep original names)
    new_names[i] <- h_var[i]
  } else {
    new_names[i] <- paste(h_pos[i], h_frac[i], h_var[i], sep = "_")  # construct hierarchical names
  }
}

root_biomass_raw <- root_biomass_raw[-c(1:3), ]    # remove header rows used to build column names
colnames(root_biomass_raw) <- new_names            # assign cleaned and combined column names

root_biomass_raw[ , -c(1:5)] <-
  lapply(root_biomass_raw[ , -c(1:5)], as.numeric) # convert measurement columns to numeric

# calculate root biomass
root_biomass <- root_biomass_raw %>% 
  mutate( #weight = dry sample        - bag weight
    mid_fine      = mid_fine_dry      - mid_fine_bag,
    mid_coarse    = mid_coarse_dry    - mid_coarse_bag,
    top_fine      = top_fine_dry      - top_fine_bag,
    top_coarse    = top_coarse_dry    - top_coarse_bag,
    bottom_fine   = bottom_fine_dry   - bottom_fine_bag,
    bottom_coarse = bottom_coarse_dry - bottom_coarse_bag
  ) %>% 
  select(-matches("fresh|dry|bag")) # drop fresh, dry and bag weights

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
    run = as.character(run),                         # ensure run is treated as categorical
    veg_type = as.character(veg_type),               # ensure vegetation type is character
    cut_treat = as.character(cut_treat),             # ensure cutting treatment is character
    wet_treat = as.character(wet_treat),              # ensure moisture treatment is character
    
    grami_bag = as.numeric(grami_bag),
    dirt_bag  = as.numeric(dirt_bag),
    dirt_weight = as.numeric(dirt_weight),
    poop_bag = as.numeric(poop_bag),
    dry_poop = as.numeric(dry_poop)               
  )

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
    upscale_vascular = vascular_weight_g / weight_sorted_excl.bag_g, # scale sorted variables
    vascular_g = upscale_vascular * aboveground_weight_tot_g,
    
    equi_g = vascular_weight_g * (weight_sorted_excl.bag_g / vascular_weight_g) * (equ_weight / vascular_weight_g),
    
    stem_g = vascular_weight_g * (weight_sorted_excl.bag_g / vascular_weight_g) * (stem_weight / vascular_weight_g),
    
    leaf_g = vascular_weight_g * (weight_sorted_excl.bag_g / vascular_weight_g) * (leaves_weight / vascular_weight_g),
    
    upscale_grami = graminoid_weight / weight_sorted_excl.bag_g,
    graminoid_g = upscale_grami * aboveground_weight_tot_g,
    
    upscale_bryo = bryophyte_weight / weight_sorted_excl.bag_g,
    bryophyte_g = upscale_bryo * aboveground_weight_tot_g,
    
    bryophyte_g = (bryophyte_weight + lichen_weight) * (weight_sorted_excl.bag_g / (bryophyte_weight + lichen_weight)) * (bryophyte_weight / (bryophyte_weight + lichen_weight)),
    
    lichen_g = (bryophyte_weight + lichen_weight) * (weight_sorted_excl.bag_g / (bryophyte_weight + lichen_weight)) * (lichen_weight / (bryophyte_weight + lichen_weight)),
    
    upscale_dirt = dirt_weight / weight_sorted_excl.bag_g,
    dirt_g = upscale_dirt * aboveground_weight_tot_g,
    
    upscale_litter = litter_weight / weight_sorted_excl.bag_g,
    litter_g = upscale_litter * aboveground_weight_tot_g,
    
    upscale_poop = dry_poop / weight_sorted_excl.bag_g,
    poop_g = upscale_poop * aboveground_weight_tot_g,
    
    upscale_unid = unidentified_weight / weight_sorted_excl.bag_g,
    unid_g = upscale_unid * aboveground_weight_tot_g,
    
    weight_sorted_excl_bag_g = weight_sorted_excl.bag_g,          # rename sorted weight variable
    
  ) %>%
  select(   # retain only wanted columns listed below
    pipe.nr, run, veg, cut, wet, treatment, beriget,    
    fresh_g, aboveground_weight_tot_g, weight_sorted_excl_bag_g, vascular_weight_g,
    equi_g, equ_weight, stem_g, stem_weight, leaf_g, leaves_weight, 
    graminoid_g, graminoid_weight, bryophyte_g, bryophyte_weight, lichen_g, lichen_weight,
    dirt_g, dirt_weight, litter_g, litter_weight, 
    poop_g, dry_poop, unid_g, unidentified_weight
  )

veg_biomass_summary <- aboveground_biomass %>%
  pivot_longer(
    cols = c(
      equi_g, stem_g, leaf_g, graminoid_g,
      bryophyte_g, lichen_g, dirt_g, litter_g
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

ggplot(veg_biomass_summary,
       aes(x = veg, y = mean, fill = component)) +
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

# remove from global environment to declutter
rm(new_names, h_frac, h_pos, h_var)
