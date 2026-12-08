mean_feature_colourbar <- function(title_position = "left", order = 0L) {
  ggplot2::guide_colourbar(
    direction = "horizontal",
    order = order,
    theme = ggplot2::theme(
      legend.key.width = grid::unit(32, "mm"),
      legend.key.height = grid::unit(3, "mm"),
      legend.title.position = title_position,
      legend.title = ggplot2::element_text(face = "plain", colour = "black"),
      legend.text = ggplot2::element_text(colour = "black")
    )
  )
}

mean_feature_legend_theme <- function() {
  ggplot2::theme(
    legend.position = "bottom",
    legend.location = "plot",
    legend.justification.bottom = "left",
    legend.box.just = "left"
  )
}
