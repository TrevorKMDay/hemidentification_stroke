library(tidyverse)
library(reticulate)
library(infer)

# install.packages("ggseg",
#   repos = c("https://ggsegverse.r-universe.dev", getOption("repos")))

library(ggseg)
library(ggsegBrainnetome)

setwd("~/MyDrive/Projects/hemisphere_fingerprinting_stroke/code")

# Get the true model =====

true_model <- py_load_object("results/input-all_outcome-class_model.pickle")
true_features <- true_model[[2]]$feature_names_in_
true_scalings <- as_tibble(true_model[[2]]$scalings_)

# Create nice tibble of true results
scalings <- true_scalings %>%
  add_column(feature = true_features, .before = 1) %>%
  select_all(~str_replace(., "V", "LD"))

# What p-threshold are we using for initial feature selection?
p_thresh <- 0.05
# n <- 10000

dir.create("bootstrapping/")

if (!file.exists("bootstrapping/p_simulation.rds")) {

  # Get the bootstrapped scalings (R can read a CSV from a ZIP)
  bs0 <- read_csv(str_glue("results/null/input-all_outcome-class_nulldist.zip"),
                  show_col_types=FALSE, num_threads=10)

  bs <- bs0 %>%
    pivot_longer(starts_with("LD"), names_to = "LD") %>%
    group_by(feature, LD) %>%
    nest() 

  ld1 <- bs %>%
    filter(
      LD == "LD1"
    ) %>%
    left_join(
      select(scalings, feature, LD1),
      join_by(feature)
    ) %>%
    mutate(
      
      p = map2_dbl(data, LD1,
                    ~get_p_value(tibble(scaling1 = .x$value), .y,
                                direction = "two_sided")[[1]],
                  .progress = TRUE),

    )

  table(ld1$p < p_thresh)

  ld2 <- bs %>%
    filter(
      LD == "LD2"
    ) %>%
    left_join(
      select(scalings, feature, LD2),
      by = join_by(feature)
    ) %>%
    mutate(
      
      p = map2_dbl(data, LD2,
                    ~get_p_value(tibble(scaling1 = .x$value), .y,
                                direction = "two_sided")[[1]],
                  .progress = TRUE),

    )

  table(ld2$p < p_thresh)
  table(ld1$p < p_thresh, ld2$p < p_thresh)

  save_me <- bind_rows(ld1, ld2) %>%
    select(-data)

  # Don't save out the null distributions to save space
  write_rds(save_me, "bootstrapping/p_simulation.rds")
  
} else {

  x <- read_rds("bootstrapping/p_simulation.rds")

  ld1 <- filter(x, LD == "LD1")
  ld2 <- filter(x, LD == "LD2")

}

# By region =====

ld1_by_region <- ld1 %>%
  ungroup() %>%
  select(feature, p) %>%
  mutate(
    sig = p < p_thresh
  ) %>%
  separate_wider_delim(feature, delim = "_", names = c(NA, "ROI1", "ROI2")) %>%
  pivot_longer(c(ROI1, ROI2), values_to = "ROI") %>%
  group_by(ROI) %>%
  summarize(
    sig = sum(sig)
  ) %>%
  arrange(desc(sig))


ld2_by_region <- ld2 %>%
  ungroup() %>%
  select(feature, p) %>%
  mutate(
    sig = p < p_thresh
  ) %>%
  separate_wider_delim(feature, delim = "_", names = c(NA, "ROI1", "ROI2")) %>%
  pivot_longer(c(ROI1, ROI2), values_to = "ROI") %>%
  group_by(ROI) %>%
  summarize(
    sig = sum(sig)
  ) %>%
  arrange(desc(sig))

# My data removes special characters from the region names, but ggseg still
# has them. Create a table to replace the cleaned names with their actual names.
fix_names <- as.data.frame(brainnetome()$core) %>%
  filter_out(
    is.na(region)
  ) %>%
  select(region) %>%
  mutate(
    region = str_remove(region, "_[LR]$"),
    clean_name = str_remove_all(region, "[/+.]")
  )

by_region <- left_join(ld1_by_region, ld2_by_region, by = join_by(ROI),
                        suffix = c(".ld1", ".ld2")) %>%
  mutate(

    # Recode values to match Brainnetome atlas
    region = recode_values(ROI, from = fix_names$clean_name, 
                           to = fix_names$region) %>%
      paste0(., "_L"),

    # Don't plot 0 values
    across(starts_with("sig"), ~replace_values(.x, 0 ~ NA))

  )

cor.test(by_region$sig.ld1, by_region$sig.ld2, use = "c")

ggplot(by_region, aes(x = sig.ld1, y = sig.ld2)) +
  geom_jitter(width = 0.2, height = 0.2) +
  geom_smooth(method = "lm") +
  theme_bw()

by_region_wide <- by_region %>%
  select(-ROI) %>%
  pivot_longer(starts_with("sig"), values_to = "n_sig", names_to = "LD", 
               names_pattern = "sig.(.*)") %>%
  mutate(
    hemi = "left",
    # label = str_glue("lh_{region}")
  ) 

breaks <- c(1, 5, 10, 15, 20)
range_of_values <- range(by_region_wide$n_sig, na.rm = TRUE)

ggplot() +
  geom_brain(
    data = filter(by_region_wide, LD == "ld1"),
    atlas = brainnetome(),
    hemi = "left",
    aes(fill = sqrt(n_sig))
  ) +
  viridis::scale_fill_viridis(limits = c(1, sqrt(range_of_values[2])), 
                              breaks = sqrt(breaks),
                              labels = breaks) +
  facet_grid(rows = vars(LD)) +
  theme_bw() +
  labs(title = "Regions with >0 significant connections (LD1)",
        fill = "N", 
        caption = "Fills sqrt(val)") +
  theme(axis.text = element_blank(), axis.ticks = element_blank())

ggplot() +
  geom_brain(
    data = filter(by_region_wide, LD == "ld2"),
    atlas = brainnetome(),
    hemi = "left",
    aes(fill = sqrt(n_sig))
  ) +
  viridis::scale_fill_viridis(limits = c(1, sqrt(range_of_values[2])), 
                              breaks = sqrt(breaks),
                              labels = breaks) +
  facet_grid(rows = vars(LD)) +
  theme_bw() +
  labs(title = "Regions with >0 significant connections (LD2)",
        fill = "N", 
        caption = "Fills sqrt(val)") +
  theme(axis.text = element_blank(), axis.ticks = element_blank())

# Bootstrap connections 

# Number and probability of sig connection for binom
n_sig <- c("ld1" = sum(ld1$p < p_thresh), "ld2" = sum(ld2$p < p_thresh))
p_sig <- n_sig / nrow(ld1)

# how to do a binomial test:
# binom.test(21, nrow(by_region), p = p_sig["ld1"], alternative = "g")

by_region2 <- by_region %>%
  mutate(

    across(starts_with("sig."), ~replace_na(., 0)),

    sig.ld1.binom = map(sig.ld1, 
                        ~binom.test(x = .x, n = nrow(by_region), 
                                    p = p_sig["ld1"], alternative = "g")),
    sig.ld2.binom = map(sig.ld2, 
                        ~binom.test(x = .x, n = nrow(by_region), 
                                    p = p_sig["ld2"], alternative = "g")),

    sig.ld1.p = map_dbl(sig.ld1.binom, ~ .x$p.value),
    sig.ld2.p = map_dbl(sig.ld2.binom, ~ .x$p.value),

    sig.ld1_thresh = if_else(sig.ld1.p < .1, sig.ld1, NA),
    sig.ld2_thresh = if_else(sig.ld2.p < .1, sig.ld2, NA),

  )

# Merge together to put in one plot
by_region3 <- by_region2 %>%
  select(region, ends_with("thresh")) %>%
  pivot_longer(ends_with("thresh"), values_to = "n_abovechance",
                names_to = c("LD"), names_pattern = "sig.(.*)_thresh")

by_region3 %>%
  group_by(LD) %>%
  reframe(
    n = sum(!is.na(n_abovechance))
  )

min_n_abovechance <- min(by_region3$n_abovechance, na.rm = TRUE)
max_n_abovechance <- max(by_region3$n_abovechance, na.rm = TRUE)

p_abovechance_LD1 <- ggplot() +
  geom_brain(
    data = filter(by_region3, LD == "ld1"),
    atlas = brainnetome(),
    hemi = "left",
    aes(fill = sqrt(n_abovechance))
  ) +
  viridis::scale_fill_viridis(limits = sqrt(c(min_n_abovechance, max_n_abovechance)), 
                              breaks = sqrt(breaks),
                              labels = breaks) +
  facet_grid(rows = vars(LD)) +
  theme_bw() +
  labs(title = str_glue("Regions with more connections than expected by ",
                        "chance\n", 
                        "LD1: \"hemisphere axis\""),
        fill = "N") +
  theme(axis.text = element_blank(), axis.ticks = element_blank())

p_abovechance_ld2 <- ggplot() +
  geom_brain(
    data = filter(by_region3, LD == "ld2"),
    atlas = brainnetome(),
    hemi = "left",
    aes(fill = sqrt(n_abovechance))
  ) +
  viridis::scale_fill_viridis(limits = sqrt(c(min_n_abovechance, max_n_abovechance)), 
                              breaks = sqrt(breaks),
                              labels = breaks) +
  facet_grid(rows = vars(LD)) +
  theme_bw() +
  labs(title = "LD2: \"stroke axis\"", fill = "N") +
  theme(axis.text = element_blank(), axis.ticks = element_blank())

library(patchwork)

p_abovechance_LD1 / p_abovechance_ld2 + plot_layout(guides = "collect")

ggsave("plots/bootstrapped_regions.png", width = 6.5)

overlap <- by_region2 %>%
  filter(
    !is.na(sig.ld1_thresh),
    !is.na(sig.ld2_thresh)
  )

library(ggrepel)

atlas <- if (is.function(brainnetome)) brainnetome() else brainnetome

lab_dat <- reposition_brain(ggseg.formats::as_sf_atlas(atlas), hemi ~ view) %>%
  slice_sample(n = 10)

class(lab_dat)        # should include "sf"
names(lab_dat)        # is there a 'geometry' column, and 'region'/'label'?
nrow(lab_dat)
unique(lab_dat$view)  # is "lateral" actually in here?
head(lab_dat$region)

ggseg.formats::is_atlas_sf(atlas)       # TRUE or FALSE?
ggseg.formats::is_atlas_polygon(atlas)

ggplot() +
  geom_brain(atlas = atlas, position = pos, show.legend = FALSE) +
  geom_label_repel(
    data = lab_dat,
    aes(label = label, geometry = geometry), 
    stat = "sf_coordinates",
  )  +
  theme_bw()

# labeled versions

borders <- c("LD1", "LD2", "both")

ld1_labels <- by_region3 %>%
  filter(
    LD == "ld1",
    !is.na(n_abovechance)
  )
  
library(sf)

lab_dat0 <- reposition_brain(ggseg.formats::as_sf_atlas(atlas), 
                                hemi ~ view) %>%
  mutate(
    label2 = str_remove_all(label, "(lh_A?|_L)"),
    area = map_dbl(geometry, sf::st_area),
    group = if_else(region %in% overlap$region, "both", "LD"),
  ) %>%
  group_by(region) %>%
  filter(
    # Filter to their largest area
    area == max(area),
    hemi == "left"
  ) %>%
  left_join(
    pivot_wider(by_region3, names_from = LD, values_from = n_abovechance)
  ) %>%
  ungroup() %>%
  mutate(
    across(c(ld1, ld2), ~ifelse(scales::rescale(.x) > 0.6, "black", "white"),
            .names = "{.col}_textcolor"),
    y_pos = map_dbl(geometry, ~st_coordinates(st_centroid(.x))[, 2]),
    top = y_pos > median(y_pos)
  )

lab_dat_ld1 <- lab_dat0 %>%
  filter(
    region %in% by_region3$region[by_region3$LD == "ld1" & !is.na(by_region3$n_abovechance)]
  )

lab_dat_ld2 <- lab_dat0 %>%
  filter(
    region %in% by_region3$region[by_region3$LD == "ld2" & !is.na(by_region3$n_abovechance)]
  )

p <- ggplot() + geom_brain(atlas = brainnetome())
brainnetome_y <- ggplot_build(p)$layout$panel_params[[1]]$y.range

p_abovechance_ld1_labeled <- p_abovechance_LD1 +
  geom_label_repel(
    data = filter(lab_dat_ld1, top),
    aes(label = label2, geometry = geometry, fill = sqrt(ld1),
        linetype = group), 
    linewidth = 0.5,
    stat = "sf_coordinates",
    ylim = c(brainnetome_y[2], NA),
    seed = 42,
    box.padding = 0.25,        # space around the label box (default 0.25)
    point.padding = 0,      # space between label and its data point (default 1e-6)
    force = 4,              # strength of repulsion between labels (default 1)
    force_pull = 0.5,       # lower = labels pulled less toward their points (default 1)
    min.segment.length = 0, # always draw the connecting line
    max.overlaps = Inf,      # don't drop labels
    alpha = 0.5
  ) +
  geom_label_repel(
    data = filter(lab_dat_ld1, !top),
    aes(label = label2, geometry = geometry, fill = sqrt(ld1),
        linetype = group), 
    linewidth = 0.5,
    stat = "sf_coordinates",
    ylim = c(NA, brainnetome_y[1]),
    seed = 42,
    box.padding = 0.25,        # space around the label box (default 0.25)
    point.padding = 0,      # space between label and its data point (default 1e-6)
    force = 2.5,              # strength of repulsion between labels (default 1)
    force_pull = 0.5,       # lower = labels pulled less toward their points (default 1)
    min.segment.length = 0, # always draw the connecting line
    max.overlaps = Inf,      # don't drop labels
    alpha = 0.5
  ) +
  coord_sf(expand = TRUE) +
  scale_y_continuous(expand = expansion(mult = 1)) +
  labs(x = NULL, y = NULL, linetype = "ROI")

p_abovechance_ld2_labeled <- p_abovechance_ld2 +
  geom_label_repel(
    data = filter(lab_dat_ld2, top),
    aes(label = label2, geometry = geometry, fill = sqrt(ld2),
        linetype = group), 
    linewidth = 0.5,
    stat = "sf_coordinates",
    ylim = c(brainnetome_y[2], NA),
    seed = 42,
    box.padding = 0.25,        # space around the label box (default 0.25)
    point.padding = 0,      # space between label and its data point (default 1e-6)
    force = 4,              # strength of repulsion between labels (default 1)
    force_pull = 0.5,       # lower = labels pulled less toward their points (default 1)
    min.segment.length = 0, # always draw the connecting line
    max.overlaps = Inf,      # don't drop labels
    alpha = 0.5
  ) +
  geom_label_repel(
    data = filter(lab_dat_ld2, !top),
    aes(label = label2, geometry = geometry, fill = sqrt(ld2),
        linetype = group), 
    linewidth = 0.5,
    stat = "sf_coordinates",
    ylim = c(NA, brainnetome_y[1]),
    seed = 42,
    box.padding = 0.25,        # space around the label box (default 0.25)
    point.padding = 0,      # space between label and its data point (default 1e-6)
    force = 2.5,              # strength of repulsion between labels (default 1)
    force_pull = 0.5,       # lower = labels pulled less toward their points (default 1)
    min.segment.length = 0, # always draw the connecting line
    max.overlaps = Inf,      # don't drop labels
    alpha = 0.5
  ) +
  coord_sf(expand = TRUE) +
  scale_y_continuous(expand = expansion(mult = 1)) +
  labs(x = NULL, y = NULL, linetype = "ROI")

p_abovechance_ld1_labeled / p_abovechance_ld2_labeled + 
  plot_layout(guides = "collect")

ggsave("plots/bootstrapped_regions_labeled.png", width = 6.5)
