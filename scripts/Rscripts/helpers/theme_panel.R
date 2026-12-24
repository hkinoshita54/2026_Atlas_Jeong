

theme_panel <- function(base_family = "Helvetica") {
  ggplot2::theme_classic(base_size = 7, base_family = base_family) +
    ggplot2::theme(
      # ---- Text ----
      text              = ggplot2::element_text(color = "black"),
      plot.title        = ggplot2::element_text(size = 7, face = "plain", hjust = 0.5, margin = ggplot2::margin(b = 1.5, unit = "mm")),
      plot.subtitle     = ggplot2::element_text(size = 6.5, hjust = 0.5, margin = ggplot2::margin(b = 1.5, unit = "mm")),
      plot.caption      = ggplot2::element_text(size = 6, hjust = 0.5, margin = ggplot2::margin(t = 1.5, unit = "mm")),
      
      axis.title        = ggplot2::element_text(size = 7),
      axis.title.x      = ggplot2::element_text(margin = ggplot2::margin(t = 1.2, unit = "mm")),
      axis.title.y      = ggplot2::element_text(margin = ggplot2::margin(r = 1.2, unit = "mm")),
      
      axis.text         = ggplot2::element_text(size = 6),
      axis.text.x       = ggplot2::element_text(margin = ggplot2::margin(t = 0, unit = "mm")),
      axis.text.y       = ggplot2::element_text(margin = ggplot2::margin(r = 0.6, unit = "mm")),
      
      # ---- Legend (compact) ----
      legend.title      = ggplot2::element_text(size = 7),
      legend.text       = ggplot2::element_text(size = 6),
      legend.key.size   = grid::unit(3, "mm"),
      legend.key.height = grid::unit(3, "mm"),
      legend.key.width  = grid::unit(3, "mm"),
      legend.spacing.x  = grid::unit(1, "mm"),
      legend.spacing.y  = grid::unit(1, "mm"),
      legend.box.spacing= grid::unit(1, "mm"),
      legend.margin     = ggplot2::margin(0, 0, 0, 0, unit = "mm"),
      
      legend.position   = "right",
      legend.direction  = "vertical",
      legend.background = ggplot2::element_blank(),
      
      # ---- Panel sizing / margins ----
      plot.margin       = ggplot2::margin(2.0, 1.0, 2.0, 1.0, unit = "mm"),
      
      # ---- Strips (facet labels) ----
      strip.background  = ggplot2::element_blank(),
      strip.text        = ggplot2::element_text(size = 6.5, face = "plain", margin = ggplot2::margin(b = 1, t = 1, unit = "mm"))
    )
}

save_fp <- function(feature, seu, path, pt.size = 2){
  tryCatch({
    p <- FeaturePlot(seu, features = feature, cols = c("lightgrey","darkred"), raster = TRUE, pt.size = pt.size) &
      theme_panel() & NoAxes() & NoLegend()
    ggsave(paste0(feature, ".pdf"), plot = p, path = path, width = 25, height = 30, units = "mm")
  }, error = function(e){cat("ERROR :", conditionMessage(e), "\n")})
}

DotPlot_fig <- function(
    seu,
    features,
    group.by = "celltype1",
    dot.scale = 2.3,
    ...
) {
  DotPlot(
    seu,
    features = features,
    group.by = group.by,
    dot.scale = dot.scale,
    ...
  ) +
    theme_panel() +
    RotatedAxis() +
    labs(x = NULL, y = NULL) +
    guides(
      size = guide_legend(
        title = "% Expr",
        title.position = "top"
      ),
      colour = guide_colorbar(
        title = "Avg Expr",
        title.position = "top",
        barheight = grid::unit(10, "mm"),
        barwidth  = grid::unit(3, "mm")
      )
    ) +
    theme(
      axis.text.x = element_text(
        margin = margin(t = 0, unit = "mm")
      ),
      plot.margin = margin(t = 2, r = 2, b = 3.5, l = 2, unit = "mm"),
      legend.title = element_text(size = 6),
      legend.text = element_text(size = 5.5),
      legend.key.size = grid::unit(2.5, "mm"),
      legend.spacing.y = grid::unit(0.5, "mm")
    )
}
