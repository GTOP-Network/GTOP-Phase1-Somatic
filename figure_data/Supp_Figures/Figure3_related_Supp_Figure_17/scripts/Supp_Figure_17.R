rm(list = ls())
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(grid)
  library(proxy)
})
.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))
load(file.path(figure_dir, "input", "Supp_Figure_17.RData"))
OUT_DIR <- figure_dir
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

signature_legend_breaks <- function(signatures) {
  intersect(signature_legend_order, unique(as.character(signatures)))
}
sample_to_tissue_code <- function(sample) {
  code <- sub("^.*-", "", sub("_integrated$", "", as.character(sample)))
  code <- sub("^0+", "", code)
  code[code == ""] <- "0"
  suppressWarnings(as.integer(code))
}
make_heatmap_sample_labels <- function(samples, fallback_tissues) {
  codes <- sample_to_tissue_code(samples)
  idx <- match(codes, tissue_code_dt$Tissue_Code)
  labels <- tissue_code_dt$Heatmap_Label[idx]
  labels[is.na(labels) | !nzchar(labels)] <-
    as.character(fallback_tissues[is.na(labels) | !nzchar(labels)])
  duplicated_labels <- labels %in% labels[duplicated(labels)]
  if (any(duplicated_labels)) {
    labels[duplicated_labels] <- paste0(labels[duplicated_labels], "_", codes[duplicated_labels])
  }
  make.unique(labels, sep = "_")
}
format_trinucleotide_label <- function(tri) {
  vapply(tri, function(x) {
    bases <- strsplit(as.character(x), "", fixed = TRUE)[[1]]
    if (length(bases) != 3 || any(!nzchar(bases))) return("")
    paste0("5'-", paste(bases, collapse = "p"), "-3'")
  }, character(1))
}
get_signature_columns <- function(dt) {
  setdiff(names(dt), c("Sample", "Donor", "Tissue", "Source", "Total"))
}

make_donut <- function(sample_name, sig_data, tissue_label, source_label) {
  pie_df <- sig_data %>%
    filter(Sample == sample_name, Pct > 0) %>%
    arrange(desc(Pct)) %>%
    mutate(
      yend = cumsum(Pct),
      ystart = lag(yend, default = 0),
      ymid = (ystart + yend) / 2,
      label = ifelse(
        Pct >= 3,
        paste0(as.character(Signature), "\n", round(Pct, 1), "%"),
        ""
      )
    )

  short_id <- sub("_.*", "", sample_name)

  ggplot(pie_df, aes(x = 2, y = Pct, fill = Signature)) +
    geom_col(width = 1, colour = "white", linewidth = 0.2) +
    geom_text(aes(y = ymid, label = label),
              x = 2.1, size = 3.4, colour = "black") +
    coord_polar(theta = "y", start = 0) +
    xlim(0.5, 2.8) +
    scale_fill_manual(
      values = base_colors,
      breaks = signature_legend_breaks(pie_df$Signature)
    ) +
    labs(
      title = short_id,
      subtitle = paste0(tissue_label, " | ", source_label),
      fill = NULL
    ) +
    theme_void(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 13, face = "bold"),
      plot.subtitle = element_text(
        hjust = 0.5, size = 10, colour = "grey40",
        margin = margin(t = 4, b = 8)
      ),
      legend.position = "bottom",
      legend.text = element_text(size = 9),
      plot.margin = margin(15, 15, 15, 15)
    )
}

make_spectra <- function(sample_name, sbs_long) {
  df <- sbs_long %>%
    filter(Sample == sample_name) %>%
    rename(Mean_Proportion = Proportion)

  if (nrow(df) == 0 || all(df$Count == 0)) {
    return(
      ggplot() +
        annotate(
          "text", x = 0.5, y = 0.5,
          label = paste("No spectra data for\n", sample_name),
          size = 5, hjust = 0.5
        ) +
        theme_void()
    )
  }

  total_muts <- sum(df$Count, na.rm = TRUE)
  y_nudge <- max(df$Mean_Proportion, na.rm = TRUE) * 0.05
  if (!is.finite(y_nudge) || y_nudge <= 0) y_nudge <- 0.01

  peak_df <- df %>%
    filter(Count > 0) %>%
    group_by(Substitution) %>%
    slice_max(Mean_Proportion, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    mutate(
      Peak_Label = format_trinucleotide_label(Trinucleotide),
      Label_Y = Mean_Proportion + y_nudge
    )

  p <- ggplot(
    df,
    aes(x = Trinucleotide, y = Mean_Proportion, fill = Substitution)
  ) +
    geom_bar(stat = "identity", width = 0.6) +
    geom_text(
      data = peak_df,
      aes(x = Trinucleotide, y = Label_Y, label = Peak_Label),
      inherit.aes = FALSE,
      size = 2.6,
      fontface = "bold",
      vjust = 0,
      check_overlap = TRUE
    ) +
    facet_grid(. ~ Substitution, scales = "free_x", space = "free_x") +
    scale_fill_manual(values = mutation_colors) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
    labs(
      title = sub("_.*", "", sample_name),
      subtitle = sprintf("Total mutations: %d", total_muts),
      x = "",
      y = "Proportion"
    ) +
    theme_minimal(base_size = 9) +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
      axis.text.y = element_text(color = "black"),
      strip.text = element_text(size = 11, face = "bold", color = "white"),
      strip.background = element_rect(fill = "grey50", color = NA),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      panel.spacing = unit(0.25, "lines"),
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
      plot.subtitle = element_text(hjust = 0.5, size = 9, color = "grey40")
    )

  g <- ggplot_gtable(ggplot_build(p))
  strip_t <- which(grepl("strip-t", g$layout$name))

  for (i in seq_along(strip_t)) {
    j <- which(grepl("rect", g$grobs[[strip_t[i]]]$grobs[[1]]$childrenOrder))
    col <- mutation_colors[substitution_levels[i]]
    g$grobs[[strip_t[i]]]$grobs[[1]]$children[[j]]$gp$fill <- col
    g$grobs[[strip_t[i]]]$grobs[[1]]$children[[j]]$gp$col <- NA
  }

  g
}

compute_cosine_sim <- function(mat) {
  cos_dist <- proxy::dist(t(mat), method = "cosine")
  1 - as.matrix(cos_dist)
}

make_cosine_heatmap <- function(sim_matrix, donor_id) {
  diag(sim_matrix) <- 1
  labels <- colnames(sim_matrix)
  if (anyDuplicated(labels)) {
    labels <- make.unique(labels, sep = "_")
    colnames(sim_matrix) <- labels
    rownames(sim_matrix) <- labels
  }
  sim_df <- as.data.frame(as.table(sim_matrix), stringsAsFactors = FALSE)
  names(sim_df) <- c("Y", "X", "Cosine")
  sim_df$X <- factor(sim_df$X, levels = labels)
  sim_df$Y <- factor(sim_df$Y, levels = rev(labels))
  sim_df$xi <- match(as.character(sim_df$X), labels)
  sim_df$yi <- match(as.character(sim_df$Y), labels)
  sim_df <- sim_df[sim_df$yi >= sim_df$xi, , drop = FALSE]

  ggplot(sim_df, aes(x = X, y = Y, fill = Cosine)) +
    geom_tile(color = "white", linewidth = 0.4) +
    geom_text(aes(label = sprintf("%.2f", Cosine)), size = 3) +
    scale_fill_gradient2(
      limits = c(0, 1),
      low = "#6D9EC1",
      mid = "white",
      high = "#E46726",
      midpoint = 0.5,
      name = "Cosine\nSim"
    ) +
    coord_fixed() +
    labs(
      title = sprintf("%s - Cross-tissue Cosine Similarity", donor_id),
      subtitle = "Mutation spectra (SBS96 proportions)",
      x = NULL,
      y = NULL
    ) +
    theme_minimal(base_size = 10) +
    theme(
      text = element_text(color = "black"),
      panel.grid = element_blank(),
      axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, size = 9),
      axis.text.y = element_text(size = 9),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
      plot.subtitle = element_text(
        hjust = 0.5, size = 9, color = "grey40",
        margin = margin(b = 8)
      )
    )
}

build_cosine_heatmap_page <- function(donor_id, donor_activity, donor_sbs) {
  if (nrow(donor_sbs) == 0) return(NULL)

  spectra_mat <- donor_sbs %>%
    select(MutationType, Sample, Proportion) %>%
    group_by(MutationType, Sample) %>%
    summarise(Proportion = mean(Proportion, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = Sample, values_from = Proportion, values_fill = 0) %>%
    column_to_rownames("MutationType") %>%
    as.matrix()

  sample_to_tissue <- donor_activity %>%
    as_tibble() %>%
    distinct(Sample, Tissue)

  valid_samples <- intersect(colnames(spectra_mat), sample_to_tissue$Sample)
  if (length(valid_samples) < 2) return(NULL)

  valid_samples <- sample_to_tissue %>%
    filter(Sample %in% valid_samples) %>%
    arrange(match(Sample, valid_samples)) %>%
    pull(Sample)

  cos_sim <- compute_cosine_sim(spectra_mat[, valid_samples, drop = FALSE])

  heatmap_meta <- sample_to_tissue %>%
    filter(Sample %in% valid_samples) %>%
    arrange(match(Sample, valid_samples))
  tissue_labels <- make_heatmap_sample_labels(
    samples = heatmap_meta$Sample,
    fallback_tissues = heatmap_meta$Tissue
  )

  rownames(cos_sim) <- tissue_labels
  colnames(cos_sim) <- tissue_labels
  make_cosine_heatmap(cos_sim, donor_id)
}

# ══════════════════════════════════════════════════════════════════════════════
## ⑧ 单个 donor PDF 输出
# ══════════════════════════════════════════════════════════════════════════════

write_donor_pdf <- function(donor_id) {
  donor_activity <- plot_activity[Donor == donor_id]
  if (nrow(donor_activity) == 0) {
    warning("No plotting activity found for donor: ", donor_id)
    return(invisible(NULL))
  }

  sig_cols <- get_signature_columns(donor_activity)
  long_donor <- melt(
    donor_activity,
    id.vars = c("Sample", "Donor", "Tissue", "Source", "Total"),
    measure.vars = sig_cols,
    variable.name = "Signature",
    value.name = "Pct"
  ) %>%
    as_tibble() %>%
    filter(Pct > 0)

  sample_meta <- donor_activity %>%
    as_tibble() %>%
    distinct(Sample, Tissue, Source) %>%
    mutate(Tissue = factor(Tissue, levels = spa_activity_files$Tissue)) %>%
    arrange(Tissue, Sample)

  donor_sbs <- sbs_long_all[Donor == donor_id]
  cosine_heatmap_page <- build_cosine_heatmap_page(
    donor_id = donor_id,
    donor_activity = donor_activity,
    donor_sbs = donor_sbs
  )

  pdf_path <- file.path(OUT_DIR, paste0(donor_id, "_all_tissues.pdf"))
  pdf(pdf_path, width = 7, height = 4, onefile = TRUE, useDingbats = FALSE)
  on.exit(dev.off(), add = TRUE)

  for (i in seq_len(nrow(sample_meta))) {
    s <- sample_meta$Sample[i]
    tiss <- as.character(sample_meta$Tissue[i])
    src <- sample_meta$Source[i]

    message(sprintf(
      "  %s sample [%d/%d]: %s (%s; %s)",
      donor_id, i, nrow(sample_meta), s, tiss, src
    ))

    p_donut <- make_donut(s, long_donor, tiss, src)
    print(p_donut)

    sbs_sample <- unique(donor_sbs$Sample[donor_sbs$Sample == s])
    if (length(sbs_sample) > 0) {
      g_spec <- make_spectra(sbs_sample[1], donor_sbs)
      grid.newpage()
      if (inherits(g_spec, "gtable")) {
        grid.draw(g_spec)
      } else {
        print(g_spec)
      }
    } else {
      grid.newpage()
      grid.text(
        label = sprintf("No SBS96 spectra data found\nfor sample: %s", s),
        gp = gpar(fontsize = 14, col = "grey50")
      )
      message(sprintf("    No spectra data: %s", s))
    }
  }

  grid.newpage()
  if (!is.null(cosine_heatmap_page)) {
    print(cosine_heatmap_page, newpage = FALSE)
  } else {
    grid.text(
      label = "Not enough samples\nfor cosine similarity heatmap\n(need >= 2)",
      gp = gpar(fontsize = 14, col = "grey50")
    )
  }

  message(sprintf(
    "Saved PDF: %s (%d samples, %d pages)",
    pdf_path, nrow(sample_meta), nrow(sample_meta) * 2 + 1
  ))
  invisible(pdf_path)
}


lapply(selected_donors, write_donor_pdf)
