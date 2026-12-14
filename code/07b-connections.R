library(tidyverse)
library(patchwork)

setwd("/Users/tkmd/MyDrive/Projects/hemisphere_fingerprinting_stroke/code")

# Read p values and reformat
p_values_0 <- read_rds("bootstrapping/p_simulation.rds")
p_values <- p_values_0 %>%
    mutate(
        scaling = if_else(LD == "LD1", LD1, LD2)
    ) %>%
    select(-c(LD1, LD2))

# Just the hemi axis
ld <- p_values %>%
    filter(
        LD == "LD1"
    ) %>%
    arrange(p)

# ACTUAL CONNECTIVITY =====

# Load actual connections
allrows0 <- read_csv("input/group-allrows_parc-brainnetome_normed.csv",
                     show_col_types = FALSE)

allrows_mean <- allrows0 %>%
    select(sub, hemi, PatientStatus, starts_with("cx_")) %>%
    pivot_longer(starts_with("cx_"), names_to = "cx") %>%
    group_by(PatientStatus, hemi, cx) %>%
    nest() %>%
    mutate(
        n = map_int(data, nrow),
        m = map_dbl(data, ~mean(.x$value)),
        sd = map_dbl(data, ~sd(.x$value)),
    )

cx_mean_wide <- allrows_mean %>%
    pivot_wider(
        id_cols = cx, 
        names_from = c(PatientStatus, hemi), 
        values_from = c(m, sd)
    ) %>%
    mutate(
        # Effect size: (M1 - M2) / sd_pooled
        HC_LR_d = (m_HC_L - m_HC_R) / sqrt((sd_HC_L + sd_HC_R) / 2),
        RH_LHSHC_d = (m_LHS_R - m_HC_R) / sqrt((sd_LHS_R + sd_HC_R) / 2)
    ) %>%
    arrange(desc(abs(HC_LR_d))) %>%
    left_join(
        select(filter(p_values, LD == "LD1"), feature, p),
        by = join_by(cx == feature)
    ) %>%
    mutate(
        sig = case_when(
                p < .01 ~ "<.01",
                p < .05 ~ "<.05",
                TRUE ~ ">.05"
            ) %>%
            factor(levels = c(">.05", "<.05", "<.01"))
    )

cx_summary <- cx_mean_wide %>%
    mutate(
        sig = p < .01
    ) %>%
    select(cx, ends_with("_d"), sig) %>%
    pivot_longer(ends_with("_d"), values_to = "d") %>%
    group_by(name) %>%
    summarize(
        min_abs_d = min(abs(d)),
        max_abs_d = max(abs(d))
    )

cx_mean_wide %>%
    arrange(abs(HC_LR_d)) %>%
    filter(
        p < .01
    )


p1 <- ggplot(cx_mean_wide, aes(HC_LR_d, fill = sig)) +
    geom_histogram() +
    geom_vline(xintercept = 0) +
    theme_bw() +
    labs(title = "LH-RH")

p2 <- ggplot(cx_mean_wide, aes(RH_LHSHC_d, fill = sig)) +
    geom_histogram() +
    geom_vline(xintercept = 0) +
    theme_bw() +
    labs(title = "LHS-RH")

p1 + p2 + plot_layout(axes = "collect", guides = "collect")

# Connection level ====

# Get the top values - around 78
ld_sig_p01 <- ld %>%
    filter(
        p < 0.01
    )

# Get the top values - around 300
ld_sig_p05 <- ld %>%
    filter(
        p < 0.05
    )

sig_cxs <- ld_sig_p05$feature 
cxs_LgtR <- cx_mean_wide$cx[cx_mean_wide$HC_LR_d > 0]
cxs_LltR <- cx_mean_wide$cx[cx_mean_wide$HC_LR_d < 0]

get_order <- function(cx1, list_of_cxs) {

    rois <- list_of_cxs %>%
        str_remove("cx_") %>%
        map(., \(x) str_split_1(x, pattern = "_")) %>%
        unlist()

    ns <- tibble(roi = rois) %>%
        group_by(roi) %>%
        summarize(
            n = n()
        ) %>%
        arrange(desc(n))

    the_cx <- tibble(roi = str_split_1(str_remove(cx1, "cx_"), "_")) %>%
        left_join(ns, by = join_by(roi)) %>%
        arrange(desc(n))

    result <- tribble(
        ~rank1, ~rank2,
        the_cx$n[1], the_cx$n[2]
    )

    return(result)

}

t_tests <- allrows_mean %>%
    pivot_wider(id_cols = cx, names_from = c(hemi, PatientStatus), 
                values_from = data) %>%
    ungroup() %>%
    mutate(
        healthy_diff = map2(L_HC, R_HC, ~t.test(.x$value, .y$value, 
                            paired = TRUE)),
        rh_diff = map2(R_LHS, R_HC, ~t.test(.x$value, .y$value)),
    ) %>%
    mutate(
        
        # When paired, there is only one estimate
        healthy_m = map_dbl(healthy_diff, \(x) x$estimate),
        healthy_p = map_dbl(healthy_diff, \(x) x$p.value),
        healthy_sig = healthy_p < .05,

        rh_m = map_dbl(rh_diff, \(x) x$estimate[1] - x$estimate[2]),
        rh_p = map_dbl(rh_diff, \(x) x$p.value),
        rh_sig = rh_p < 0.05

    )

interpretation <- tribble(
    ~LgtR, ~LHSgtHC, ~interpret, ~column,

    "R>L", "LHS==HC", "no change in stroke", 3,
    "L>R", "LHS==HC", "no change in stroke", 3, 
    "L==R", "LHS==HC", "no change in stroke", 3,

    "R>L", "LHS>HC", "reinforcement", 1,  
    "L>R", "HC>LHS", "reinforcement", 1,

    "R>L", "HC>LHS", "vicaration", 2, 
    "L>R", "LHS>HC", "vicaration", 2,
    
    "L==R", "HC>LHS", "weakening", 2,
    "L==R", "LHS>HC", "strengthening", 1,
)

plotting_order <- allrows_mean %>%
    filter(
        cx %in% sig_cxs
    ) %>%
    mutate(
        order = map(cx, \(x) get_order(x, sig_cxs))
    ) %>%
    unnest(order) %>%
    ungroup() %>%
    select(cx, rank1, rank2) %>%
    distinct() %>%
    arrange(desc(rank1), desc(rank2)) %>%
    mutate(
        plot_order = row_number()
    )

plot_order_levels_nocx <- str_remove(plotting_order$cx, "cx_")

sig_cxs_compare <- allrows_mean %>%
    filter(
        cx %in% sig_cxs
    ) %>%    
    left_join(
        select(t_tests, cx, ends_with("sig"), ends_with("_m")),
        by = join_by(cx)
    ) %>%
    mutate(
        
        class = str_glue("{PatientStatus}_{hemi}"),
        se = sd / sqrt(n),

        LgtR = case_when(
            !healthy_sig ~ "L==R",
            healthy_m > 0 & healthy_sig ~ "L>R",
            healthy_m < 0 & healthy_sig ~ "R>L",
        ),

        LHSgtHC = case_when(
            !rh_sig ~ "LHS==HC",
            rh_m > 0 & rh_sig ~ "LHS>HC",
            rh_m < 0 & rh_sig ~ "HC>LHS",
        ),

        # Simplify connection names after checking them
        sig_level = if_else(cx %in% ld_sig_p01$feature, "<0.01", "<0.05"),
        cx = str_remove(cx, "cx_"),

        # For plotting
        important = case_when(
            hemi == "L" & !healthy_sig ~ FALSE,
            hemi == "L" & healthy_sig ~ TRUE,
            hemi == "R" & PatientStatus == "LHS" & rh_sig ~ TRUE,
            hemi == "R" & PatientStatus == "HC" & (rh_sig | healthy_sig) ~ TRUE,
            .default = FALSE
        ),

    ) %>%
    arrange(cx, hemi) %>%
    left_join(interpretation, by = join_by(LgtR, LHSgtHC)) %>%
    left_join(
        select(plotting_order, cx, plot_order),
        by = join_by(cx)
    ) 

plot_style <- list(

    geom_vline(xintercept = 0, color = "red"),
    geom_pointrange(
        aes(xmin = m - se, xmax = m + se, fill = class), 
        size = 0.75, shape = 21, stroke = 0.1
    ),
    geom_path(
        aes(group = interaction(cx, hemi), alpha = rh_sig, color = interpret), 
        arrow = arrow(length = unit(0.08, "inches")),
        linewidth = 1.25
    ),
    scale_color_manual(
        values = c("no change in stroke" = "black", "reinforcement" = "red",
                    "vicaration" = "darkblue", "strengthening" = "orange",
                    "weakening" = "darkgreen")
    ),
    scale_alpha_manual(
        values = c(0.2, 0.8)
    ),
    facet_wrap(vars(LgtR), scales = "free"),
    labs(
        x = "LH - RH", y = "Connection", 
        fill = "Hemi Class", color = "Pattern",
        caption = str_glue(
            "Ordered by most frequent ROI in pair, ", "then the second\n",
            "Bars: 1 SE"
        )
    ),
    theme_bw(),
    theme(
        legend.position = "bottom", legend.title.position = "top"
    ),
    guides(
        alpha = guide_legend(nrow = 2),
        fill = guide_legend(nrow = 3),
        color = guide_legend(nrow = 3)
    )
)

ggplot(sig_cxs_compare, aes(x = m, y = cx, alpha = important)) +
    plot_style +
    scale_y_discrete(labels = NULL) +
    labs(
        title = "All connections sig. at p < .05"
    )

ggplot(filter(sig_cxs_compare, sig_level == "<0.01"), 
        aes(x = m, y = cx, alpha = important)) +
    plot_style +
    labs(
        title = "All connections sig. at p < .01"
    )

tabulate_conculsions <- function(cxs, interpretation) {

    cxs %>%
        ungroup() %>%
        select(cx, LgtR, LHSgtHC) %>%
        distinct() %>%
        group_by(LgtR, LHSgtHC) %>%
        summarize(
            n = n(),
            .groups = "drop_last"
        ) %>%
        group_by(LgtR) %>%
        mutate(
            total_LgtR_group = sum(n),
            pct = round(100 * n / total_LgtR_group)
        ) %>%
        left_join(interpretation, by = join_by(LgtR, LHSgtHC)) %>%
    return()

}

conclusions_p05 <- tabulate_conculsions(sig_cxs_compare, interpretation)
conclusions_p05

conclusions_p01 <- sig_cxs_compare %>%
    filter(
        sig_level == "<0.01"
    ) %>%
    tabulate_conculsions(interpretation)

conclusions_p01

conclusions <- left_join(
        conclusions_p01,
        conclusions_p05,
        by = join_by(LgtR, LHSgtHC, interpret, column),
        suffix = c(".p01", ".p05")
    ) %>%
    select(LgtR, LHSgtHC, interpret, column, 
            ends_with(".p01"), ends_with(".p05"))

conclusions

conclusions2 <- conclusions %>%
    pivot_longer(matches(".p0.$"), names_sep = "[.]", 
                    names_to = c("name", "p")) %>%
    pivot_wider

ggplot(conclusions2, aes(x = column, y = LgtR)) +
    geom_tile(aes(fill = pct)) +
    geom_label(aes(label = str_glue("n = {n}\n{pct}%"))) +
    scale_x_continuous(
        breaks = 1:3, 
        labels = c("Reinf.", "Vicarate", "No change")) +
    scale_y_discrete(limits = c("L>R", "L==R", "R>L")) +
    viridis::scale_fill_viridis(limits = c(0, 100)) + 
    facet_grid(rows = vars(p)) + 
    theme_bw()
