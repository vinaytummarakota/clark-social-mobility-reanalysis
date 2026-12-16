library(ggplot2)

relationship_labels <- c(
  brothers = "Sibling",
  father_son = "Parent-Child",
  uncle_nephew = "Uncle-Nephew",
  grandfather_grandson = "Grandparent-Grandchild",
  first_cousins = "First cousin",
  first_cousins_once_removed = "First cousin once removed",
  second_cousins = "Second cousin",
  second_cousins_once_removed = "Second cousin once removed",
  third_cousins = "Third cousin",
  third_cousins_once_removed = "Third cousin once removed",
  fourth_cousins = "Fourth cousin"
)

label_panels <- function(data) {
  data |>
    mutate(
      outcome = factor(outcome, levels = c("occupational_status", "higher_education"),
                       labels = c("Occupational status", "Higher education")),
      cohort = if_else(cohort_start == 1780, "1780–1859", "1860–1919")
    )
}

plot_data <- correlations |>
  select(outcome, cohort_start, relationship, correlation, published_correlation) |>
  label_panels() |>
  mutate(
    relationship = factor(relationship, levels = rev(relationship_types$relationship))
  ) |>
  tidyr::pivot_longer(c(correlation, published_correlation),
                      names_to = "source_name", values_to = "pearson_correlation") |>
  mutate(source_name = factor(source_name, levels = c("correlation", "published_correlation"),
                              labels = c("Replication", "Clark (2023)")))

plot_caption <- paste(
  "Visualization: Vinay Tummarakota, @unboxpolitics",
  "Sources: Table 2 of Clark (2023), author's own calculations",
  sep = "\n"
)

comparison_plot <- ggplot(
  plot_data, aes(x = pearson_correlation, y = relationship, colour = source_name, shape = source_name)
) +
  geom_point(position = position_dodge(width = 0.40, orientation = "y"), size = 2.7) +
  facet_wrap(vars(outcome, cohort), ncol = 2, axes = "all_x",
             labeller = labeller(.multi_line = FALSE)) +
  scale_y_discrete(labels = relationship_labels) +
  scale_x_continuous(breaks = seq(0, 0.6, 0.1), limits = c(0, 0.64),
                     expand = expansion(add = 0.012)) +
  scale_colour_manual(values = c("#007677", "#bf5119")) +
  scale_shape_manual(values = c(16, 17)) +
  guides(colour = guide_legend(reverse = TRUE), shape = guide_legend(reverse = TRUE)) +
  labs(title = "Social status correlations in England",
       x = "Pearson correlation", y = NULL, colour = NULL, shape = NULL,
       caption = plot_caption) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title.position = "plot",
    plot.title = element_text(face = "bold", size = 21, colour = "#152839"),
    legend.position = "top", legend.justification = "left",
    legend.margin = margin(3, 0, 7, 0),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "#e6ebee", linewidth = 0.4),
    panel.spacing = grid::unit(1.3, "lines"),
    strip.background = element_rect(fill = "#eef3f5", colour = NA),
    strip.text = element_text(face = "bold", colour = "#22394a", size = 12),
    axis.text = element_text(colour = "#293b48"),
    axis.title.x = element_text(face = "bold", margin = margin(t = 10)),
    plot.caption.position = "plot",
    plot.caption = element_text(hjust = 0, size = 10, lineheight = 1.13,
                                colour = "#344652", margin = margin(t = 16)),
    plot.margin = margin(16, 22, 16, 18)
  )

ggsave("results/comparison.png", comparison_plot, width = 13, height = 11,
       dpi = 160, bg = "white")

# Use the log-correlation WLS fit from 01f for each panel.
figure_fits <- model_estimates |>
  filter(standard_error_scale == "log_correlation") |>
  select(outcome, cohort_start, persistence, marital_genetic_correlation, heritability, r_squared) |>
  label_panels()

figure_points <- correlations |>
  select(outcome, cohort_start, relationship, distance, is_lineal, correlation) |>
  label_panels() |>
  inner_join(select(figure_fits, outcome, cohort, persistence),
             by = c("outcome", "cohort"), relationship = "many-to-one", unmatched = "error") |>
  mutate(implied_share = persistence^distance) |>
  mutate(
    label = recode(relationship, brothers = "Sibling", father_son = "Parent-Child",
                   uncle_nephew = "Uncle-Nephew", grandfather_grandson = "Grandchild",
                   .default = relationship_types$axis_label[
                     match(relationship, relationship_types$relationship)]),
    # At distances one and two, label the higher observation above the pair.
    above = case_when(
      relationship %in% c("brothers", "father_son", "uncle_nephew", "grandfather_grandson") ~
        correlation == max(correlation),
      TRUE ~ label %in% c("C1R", "C2R", "C3R")
    ),
    label_y = correlation + if_else(above, 0.043, -0.043),
    .by = c(outcome, cohort_start, implied_share)
  )

stopifnot(nrow(figure_fits) == 4, nrow(figure_points) == 44,
          !anyDuplicated(figure_points[c("outcome", "cohort", "relationship")]))

genotype_plot <- ggplot(figure_points, aes(implied_share, correlation)) +
  geom_abline(data = figure_fits, aes(slope = heritability, intercept = 0),
              linetype = "dashed", linewidth = 0.7, colour = "#536c80") +
  geom_point(aes(fill = is_lineal), size = 3.6, shape = 21, colour = "white", stroke = 0.7) +
  scale_fill_manual(values = c("FALSE" = "#007677", "TRUE" = "#e56a19"), guide = "none") +
  geom_label(aes(y = label_y, label = label),
            label.padding = grid::unit(0.07, "lines"), linewidth = 0, size = 3.25, colour = "#172e40") +
  geom_text(data = figure_fits, aes(label = sprintf("b = %.3f    m = %.3f\nh² = %.3f    R² = %.3f", persistence, marital_genetic_correlation, heritability, r_squared)),
            x = 0.97, y = 0.06, hjust = 1, fontface = "bold", size = 3.65,
            colour = "#152839") +
  facet_wrap(vars(outcome, cohort), ncol = 2, axes = "all",
             labeller = labeller(.multi_line = FALSE)) +
  scale_x_continuous(breaks = seq(0, 1, 0.2), limits = c(0, 1), expand = c(0, 0)) +
  scale_y_continuous(breaks = seq(0, 0.7, 0.1), limits = c(-0.06, 0.72), expand = c(0, 0)) +
  labs(title = "Social status correlations and implied shared genotype in England",
       x = "Implied shared genotype", y = "Observed Pearson correlation",
       caption = paste("Visualization: Vinay Tummarakota, @unboxpolitics",
                       "Sources: Dataset S1 of Clark (2023), author's own calculations",
                       "",
                       "Notes:",
                       "1. C1–C4 denote first through fourth cousins. R means once removed.",
                       "2. Orange circles show parent-child and grandparent-grandchild correlations. These correlations may deviate from the dashed line.",
                       sep = "\n")) +
  comparison_plot$theme +
  theme(plot.title = element_text(size = 19, margin = margin(b = 14)),
        axis.title.y = element_text(face = "bold", margin = margin(r = 10)))

ggsave("results/implied_shared_genotype.png", genotype_plot,
       width = 13, height = 10, dpi = 200, bg = "white")
