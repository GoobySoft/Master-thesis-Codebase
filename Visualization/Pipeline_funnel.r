suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
  library(scales)
})

# sets the input path, panel order and colour palette for the funnel
args     <- commandArgs(trailingOnly = TRUE)
csv_path <- if (length(args) >= 1) args[1] else "funnel_B_integration.csv"
out_stub <- "funnel_B_diagram"

contrast_levels <- c("META_vs_NU", "SCC_vs_NU", "META_vs_SCC",
                     "CIS_vs_NU",  "META_vs_CIS", "SCC_vs_CIS")
contrast_labels <- c("META vs NU", "SCC vs NU", "META vs SCC",
                     "CIS vs NU",  "META vs CIS", "SCC vs CIS")

col_expr     <- "#0072B2"
col_promoter <- "#009E73"
col_enhancer <- "#D55E00"
col_all      <- "#444444"

# reads the stage counts and lays them out as symmetric log-scaled bars
raw <- read_csv(csv_path, show_col_types = FALSE)

stopifnot(all(c("stage_order", "stage", "arm", "layer", "contrast", "n") %in%
                names(raw)))

stage_tbl <- raw %>%
  distinct(stage_order, stage) %>%
  arrange(stage_order)

# returns the counting unit that applies to a given funnel stage
unit_for_stage <- function(so) {
  dplyr::case_when(
    so %in% c(1, 2) ~ "genes",
    so %in% c(3, 4) ~ "CpGs",
    TRUE            ~ "CpG\u2013gene pairs"
  )
}

df <- raw %>%
  filter(contrast %in% contrast_levels) %>%
  mutate(
    contrast = factor(contrast, levels = contrast_levels, labels = contrast_labels),
    unit     = unit_for_stage(stage_order),
    y        = max(stage_tbl$stage_order) - stage_order
  )

plot_df <- df %>%
  mutate(
    width   = log10(n + 1),
    half    = width / 2,
    layer_f = factor(layer, levels = c("all", "promoter", "enhancer"))
  )

split_df <- plot_df %>%
  filter(layer %in% c("promoter", "enhancer")) %>%
  group_by(contrast, stage_order) %>%
  arrange(layer_f, .by_group = TRUE) %>%
  mutate(
    total_half = sum(width) / 2,
    xmax_raw   = cumsum(width),
    xmin       = xmax_raw - width - total_half,
    xmax       = xmax_raw - total_half
  ) %>%
  ungroup()

single_df <- plot_df %>%
  filter(layer == "all") %>%
  mutate(xmin = -half, xmax = half)

bars <- bind_rows(
  split_df  %>% select(contrast, stage_order, stage, y, layer, n, xmin, xmax),
  single_df %>% select(contrast, stage_order, stage, y, layer, n, xmin, xmax)
) %>%
  mutate(
    fill = dplyr::case_when(
      stage_order %in% c(1, 2) ~ "expression",
      layer == "promoter"      ~ "promoter",
      layer == "enhancer"      ~ "enhancer",
      TRUE                     ~ "combined"
    )
  )

stage_axis <- df %>%
  distinct(stage_order, stage, unit, y) %>%
  arrange(desc(y)) %>%
  mutate(stage_lab = paste0(stage, "\n(", unit, ")"))

# draws the faceted funnel with one panel per contrast and totals labelled at the right
bar_height <- 0.62

label_df <- bars %>%
  group_by(contrast, stage_order, y) %>%
  summarise(x = max(xmax), .groups = "drop") %>%
  left_join(
    bars %>%
      group_by(contrast, stage_order) %>%
      summarise(lab = scales::comma(sum(n)), .groups = "drop"),
    by = c("contrast", "stage_order")
  )

p <- ggplot(bars) +
  geom_rect(
    aes(xmin = xmin, xmax = xmax,
        ymin = y - bar_height / 2, ymax = y + bar_height / 2,
        fill = fill),
    colour = "white", linewidth = 0.3
  ) +
  geom_text(
    data = label_df,
    aes(x = x + 0.15, y = y, label = lab),
    hjust = 0, size = 2.7, colour = "grey20"
  ) +
  facet_wrap(~ contrast, ncol = 3) +
  scale_fill_manual(
    name   = NULL,
    values = c(expression = col_expr, promoter = col_promoter,
               enhancer = col_enhancer, combined = col_all),
    labels = c(expression = "Expression arm",
               promoter = "Methylation \u2013 promoter",
               enhancer = "Methylation \u2013 enhancer",
               combined = "Combined / integrated"),
    breaks = c("expression", "promoter", "enhancer", "combined")
  ) +
  scale_y_continuous(
    breaks = stage_axis$y,
    labels = stage_axis$stage_lab,
    expand = expansion(mult = c(0.04, 0.04))
  ) +
  scale_x_continuous(expand = expansion(mult = c(0.10, 0.22))) +
  labs(
    title    = "Candidate cascade per contrast",
    subtitle = paste0("Bar width \u221d log10(count); counts shown at right. ",
                      "Units change down the funnel ",
                      "(genes \u2192 CpGs \u2192 CpG\u2013gene pairs)."),
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 11, base_family = "") +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor   = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.text.x        = element_blank(),
    axis.ticks.x       = element_blank(),
    axis.text.y        = element_text(size = 8, lineheight = 0.9, colour = "grey20"),
    strip.text         = element_text(face = "bold", size = 10),
    strip.background   = element_rect(fill = "grey92", colour = NA),
    legend.position    = "bottom",
    plot.title         = element_text(face = "bold", size = 13),
    plot.subtitle      = element_text(size = 8.5, colour = "grey35"),
    plot.margin        = margin(10, 14, 10, 10)
  )

# writes the diagram to PDF and PNG
ggsave(paste0(out_stub, ".pdf"), p, width = 11, height = 7.5, device = cairo_pdf)
ggsave(paste0(out_stub, ".png"), p, width = 11, height = 7.5, dpi = 300, bg = "white")

message("Wrote ", out_stub, ".pdf and ", out_stub, ".png")