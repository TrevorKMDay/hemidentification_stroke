library(tidyverse)
library(MASS)

select <- dplyr::select

actual_data <- read_csv("~/MyDrive/Projects/hemisphere_fingerprinting_stroke/code/input/group-all_parc-brainnetome_normed.csv",
                        show_col_types = FALSE)

f <- reformulate(str_subset(colnames(actual_data), "^cx_"), response = "class")

actual_data %>%
    group_by(class) |>
    select(starts_with("cx_")) |>
    summarise(across(everything(), var)) |>
    tidyr::pivot_longer(-class, names_to = "var", values_to = "variance") |>
    filter(variance < 1e-8 | is.na(variance))

X <- actual_data %>%
    select(starts_with("cx_")) %>%
    as.matrix()

qr(X)$rank; ncol(X)      # rank < ncol means dependency

# which columns are redundant (QR pivoting puts them last)
colnames(X)[qr(X)$pivot[-seq_len(qr(X)$rank)]]

# lda_fit <- lda(Species ~ ., data = iris)
lda_fit <- lda(f, data = actual_data)
pred <- predict(lda_fit)

# rot <- varimax(lda_fit$scaling)
rot <- promax(lda_fit$scaling)
rot <- GPArotation::oblimin(lda_fit$scaling)

scaling_rot <- unclass(rot$loadings)   # rotated coefficients
scores_rot  <- pred$x %*% rot$rotmat   # rotated discriminant scores

# back to tibbles
scaling_tbl <- as_tibble(scaling_rot, rownames = "variable")

scores_tbl <- scores_rot |>
    as_tibble(.name_repair = "minimal") |>
    setNames(paste0("RLD", seq_len(ncol(scores_rot)))) |>
    bind_cols(select(actual_data, sub, hemi, class))

raw_scores <- pred$x %>%
    as_tibble() %>%
    bind_cols(select(actual_data, sub, hemi, class))

ggplot(scores_tbl, aes(x = RLD1, y = RLD2, color = class)) +
    geom_point()

ggplot(raw_scores, aes(x = LD1, y = LD2, color = class)) +
    geom_point()

library(gganimate)

scores_tbl2 <- scores_tbl %>%
    add_column(state = "rotated") %>%
    select_all(~str_remove(., "^R"))

raw_scores2 <- raw_scores %>%
    add_column(state = "raw")

animation <- bind_rows(raw_scores2, scores_tbl2)

p <- ggplot(animation, aes(x = LD1, y = LD2, colour = class, group = interaction(sub, hemi))) +
    geom_point() +
    coord_equal() +
    transition_states(state, transition_length = 2, state_length = 3) +
    ease_aes("cubic-in-out") +
    labs(title = "{closest_state}") +
    shadow_wake(0.5) +
    theme_bw()

animate(
  p, nframes = 60, fps = 20,
  renderer = gifski_renderer("stroke_class_oblimin.gif")
)

