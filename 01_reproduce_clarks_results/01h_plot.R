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

plot_data <- correlations |>
  mutate(
    relationship = factor(relationship, levels = rev(relationship_types$relationship)),
    outcome = factor(outcome, levels = c("occupational_status", "higher_education"),
                     labels = c("Occupational status", "Higher education")),
    cohort = if_else(cohort_start == 1780, "1780–1859", "1860–1919")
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
