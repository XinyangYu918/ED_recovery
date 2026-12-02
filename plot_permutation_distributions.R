suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(cowplot)
})

# Both primary score-permutation distributions.
code_dir <- normalizePath(Sys.getenv("SCCA_CODE_DIR", "."), mustWork = TRUE)
analysis_dir <- Sys.getenv("SCCA_RESULTS_DIR", file.path(code_dir, "reference_results"))
output_dir <- file.path(code_dir, "outputs", "figures")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
summary <- read.csv(file.path(analysis_dir, "final_scca_model_summary.csv"))
summary <- summary[match(c("recovery", "persistence"), summary$model), ]
models <- data.frame(
  key = summary$model,
  title = c("Recovery-related model", "Persistence-related model"),
  tag = c("a", "b"),
  sample = paste0(summary$sample, "; n = ", summary$n),
  observed = summary$r_cv, ci_low = summary$ci_low, ci_high = summary$ci_high,
  p_value = summary$permutation_p,
  stringsAsFactors = FALSE
)

read_null <- function(key) {
  f <- file.path(analysis_dir, paste0("final_", key, "_permutation_distribution.csv"))
  x <- read.csv(f, check.names = FALSE)
  stopifnot(identical(names(x), c("permutation", "statistic")))
  stopifnot(nrow(x) == 10000L, all(is.finite(x$statistic)))
  x
}

nulls <- lapply(models$key, read_null)
names(nulls) <- models$key

binwidth <- 0.015
x_limits <- c(-0.30, 0.36)
x_breaks <- seq(-0.3, 0.3, by = 0.1)

max_count <- max(vapply(nulls, function(x) {
  max(hist(x$statistic, breaks = seq(-0.315, 0.375, by = binwidth), plot = FALSE)$counts)
}, numeric(1)))
y_limit <- ceiling((max_count * 1.10) / 100) * 100

pal <- c(
  null_fill = "#CBD5E1",
  null_edge = "#94A3B8",
  observed = "#C53A32",
  threshold = "#24557A",
  text = "#202124"
)

theme_pub <- function() {
  theme_classic(base_size = 7.4, base_family = "sans") +
    theme(
      axis.line = element_line(linewidth = 0.38, colour = "black"),
      axis.ticks = element_line(linewidth = 0.35, colour = "black"),
      axis.text = element_text(size = 7.0, colour = pal[["text"]]),
      axis.title = element_text(size = 7.5, colour = pal[["text"]]),
      plot.title = element_text(size = 8.2, face = "bold", hjust = 0),
      plot.tag = element_text(size = 9.0, face = "bold", colour = "black"),
      plot.tag.position = c(0.01, 1.02),
      legend.text = element_text(size = 7.0),
      legend.key.width = grid::unit(9, "mm"),
      legend.key.height = grid::unit(3, "mm"),
      panel.grid = element_blank(),
      plot.margin = margin(6, 6, 6, 8)
    )
}

make_panel <- function(i, show_y = TRUE) {
  m <- models[i, ]
  null <- nulls[[m$key]]
  q95 <- unname(quantile(null$statistic, 0.95, na.rm = TRUE))
  line_data <- data.frame(
    value = c(m$observed, q95),
    type = factor(
      c("Observed rCV", "95th percentile of null"),
      levels = c("Observed rCV", "95th percentile of null")
    )
  )
  p_label <- paste0("= ", sprintf("%.4f", m$p_value))
  stat_label <- paste0(
    m$sample,
    "\n", "rCV = ", sprintf("%.3f", m$observed),
    " (95% CI ", sprintf("%.3f", m$ci_low), " to ", sprintf("%.3f", m$ci_high), ")",
    "\n", "Permutation P ", p_label
  )

  ggplot(null, aes(x = statistic)) +
    geom_histogram(
      binwidth = binwidth, boundary = 0, closed = "left",
      fill = pal[["null_fill"]], colour = pal[["null_edge"]], linewidth = 0.25
    ) +
    geom_vline(
      data = line_data,
      aes(xintercept = value, colour = type, linetype = type),
      linewidth = 0.9
    ) +
    annotate(
      "label", x = -0.285, y = y_limit * 0.97, label = stat_label,
      hjust = 0, vjust = 1, size = 2.50, lineheight = 1.10,
      linewidth = 0.25, label.padding = grid::unit(1.4, "mm"),
      colour = pal[["text"]], fill = "white"
    ) +
    scale_colour_manual(
      name = NULL,
      values = c(
        "Observed rCV" = pal[["observed"]],
        "95th percentile of null" = pal[["threshold"]]
      )
    ) +
    scale_linetype_manual(
      name = NULL,
      values = c("Observed rCV" = "solid", "95th percentile of null" = "22")
    ) +
    scale_x_continuous(breaks = x_breaks, labels = function(x) sprintf("%.1f", x)) +
    scale_y_continuous(
      limits = c(0, y_limit),
      expand = expansion(mult = c(0, 0)),
      labels = scales::label_comma()
    ) +
    coord_cartesian(xlim = x_limits, clip = "off") +
    guides(
      colour = guide_legend(override.aes = list(linewidth = 1.0)),
      linetype = "none"
    ) +
    labs(
      title = m$title,
      tag = m$tag,
      x = expression("Canonical correlation under permutation (" * r[CV] * ")"),
      y = if (show_y) "Permutation count" else NULL
    ) +
    theme_pub() +
    theme(
      legend.position = "none",
      axis.text.y = if (show_y) element_text() else element_blank(),
      axis.ticks.y = if (show_y) element_line(linewidth = 0.35) else element_blank(),
      axis.line.y = if (show_y) element_line(linewidth = 0.38) else element_blank()
    )
}

p1 <- make_panel(1, TRUE)
p2 <- make_panel(2, FALSE)
legend <- cowplot::get_legend(
  p1 +
    theme(
      legend.position = "top",
      legend.direction = "horizontal",
      legend.justification = "center",
      legend.box.just = "center"
    )
)

panel_row <- cowplot::plot_grid(p1, p2, nrow = 1, rel_widths = c(1, 1), align = "hv", axis = "tb")
combined <- cowplot::plot_grid(legend, panel_row, ncol = 1, rel_heights = c(0.11, 0.89))

width_mm <- 183
height_mm <- 82
dpi <- 600
stem <- file.path(output_dir, "sCCA_primary_recovery_persistence_permutation_distributions")
w <- width_mm / 25.4
h <- height_mm / 25.4

svglite::svglite(paste0(stem, ".svg"), width = w, height = h)
print(combined)
dev.off()

grDevices::cairo_pdf(paste0(stem, ".pdf"), width = w, height = h, family = "sans")
print(combined)
dev.off()

ragg::agg_tiff(
  paste0(stem, ".tiff"), width = w, height = h,
  units = "in", res = dpi, compression = "lzw"
)
print(combined)
dev.off()

ragg::agg_png(
  paste0(stem, "_preview.png"), width = w, height = h,
  units = "in", res = 300
)
print(combined)
dev.off()

source_data <- bind_rows(lapply(seq_len(nrow(models)), function(i) {
  transform(
    nulls[[models$key[i]]],
    model = models$title[i],
    observed_r_cv = models$observed[i],
    ci_low = models$ci_low[i],
    ci_high = models$ci_high[i],
    permutation_p = models$p_value[i],
    null_q95 = unname(quantile(nulls[[models$key[i]]]$statistic, 0.95))
  )
}))
write.csv(source_data, paste0(stem, "_source.csv"), row.names = FALSE)

qa <- models |>
  rowwise() |>
  mutate(
    permutations = nrow(nulls[[key]]),
    null_mean = mean(nulls[[key]]$statistic),
    null_sd = sd(nulls[[key]]$statistic),
    null_q95 = unname(quantile(nulls[[key]]$statistic, 0.95)),
    width_mm = width_mm,
    height_mm = height_mm,
    dpi = dpi
  ) |>
  ungroup()
write.csv(qa, paste0(stem, "_QA.csv"), row.names = FALSE)

print(qa)
