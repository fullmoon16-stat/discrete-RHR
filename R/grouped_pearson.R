# Grouped Pearson diagnostics for bivariate count data.
# Matrices always have X1 groups in rows and X2 groups in columns.
count_bands <- function(x, cuts) {
  if (!is.numeric(cuts) || !length(cuts) || any(!is.finite(cuts)) ||
      any(cuts < 0 | cuts != floor(cuts)) || any(diff(cuts) <= 0)) {
    stop("Group cutoffs must be strictly increasing nonnegative integers.")
  }
  if (!is.numeric(x) || any(!is.finite(x)) || any(x < 0 | x != floor(x))) {
    stop("Observations must be nonnegative integer counts.")
  }
  lower <- c(0, cuts + 1)
  upper <- c(cuts, Inf)
  labels <- ifelse(lower == upper, as.character(lower), paste0(lower, "-", upper))
  if (upper[1] > 0) labels[1] <- paste0("<=", upper[1])
  labels[length(labels)] <- paste0(">=", tail(lower, 1))
  factor(findInterval(x, cuts + 1) + 1L, levels = seq_along(labels), labels = labels)
}

# Supply one pair per observation, or a weight per pair (frequency or fitted mass).
group_bivariate <- function(x1, x2, cuts1, cuts2, weights = NULL) {
  if (length(x1) != length(x2) || !length(x1)) stop("Supply paired observations.")
  if (is.null(weights)) weights <- rep.int(1L, length(x1))
  if (!is.numeric(weights) || length(weights) != length(x1) ||
      any(!is.finite(weights)) || any(weights < 0)) stop("Invalid cell weights.")
  bands <- data.frame(X1 = count_bands(x1, cuts1), X2 = count_bands(x2, cuts2),
                      weight = weights)
  tab <- xtabs(weight ~ X1 + X2, bands, drop.unused.levels = FALSE)
  matrix(as.numeric(tab), nrow = nrow(tab), dimnames = dimnames(tab))
}

# Each fitted model supplies its probability for each complete grouped cell,
# including the open upper bands. The matrices must use the observed band order.
grouped_pearson <- function(observed, probabilities) {
  if (!is.matrix(observed) || !is.numeric(observed) || any(!is.finite(observed)) ||
      any(observed < 0 | observed != floor(observed)) || sum(observed) <= 0 ||
      is.null(rownames(observed)) || is.null(colnames(observed))) {
    stop("Supply a labeled matrix of observed cell counts with a positive total.")
  }
  models <- names(probabilities)
  if (!is.list(probabilities) || !length(probabilities) || is.null(models) ||
      anyNA(models) || any(!nzchar(models)) || anyDuplicated(models)) {
    stop("Supply a named list of grouped probability matrices, one per model.")
  }
  group <- expand.grid(X1 = rownames(observed), X2 = colnames(observed),
                       KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  cells <- summaries <- vector("list", length(models))
  for (i in seq_along(models)) {
    prob <- probabilities[[i]]
    if (!is.matrix(prob) || !is.numeric(prob) || !identical(dim(prob), dim(observed)) ||
        !identical(rownames(prob), rownames(observed)) ||
        !identical(colnames(prob), colnames(observed)) || any(!is.finite(prob)) ||
        any(prob <= 0) || abs(sum(prob) - 1) > 1e-9) {
      stop("Check the group labels, axis order, positive cell masses and total for ", models[i])
    }
    expected <- sum(observed) * prob
    r <- (observed - expected) / sqrt(expected)
    cells[[i]] <- data.frame(model = models[i], group, observed = as.vector(observed),
                             expected = as.vector(expected), residual = as.vector(r))
    summaries[[i]] <- data.frame(model = models[i], sum_squared = sum(r^2),
                                 mean_absolute = mean(abs(r)), max_absolute = max(abs(r)))
  }
  list(observed = observed, cells = do.call(rbind, cells), summary = do.call(rbind, summaries))
}

plot_grouped_pearson <- function(result, horizontal = c("X1", "X2"),
                                reverse_vertical = FALSE, axis_titles = c(X1 = "X1", X2 = "X2"),
                                panel_expressions = NULL, ncol = 2L, cap = 15) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install ggplot2 to draw the heatmap.")
  horizontal <- match.arg(horizontal)
  vertical <- if (horizontal == "X1") "X2" else "X1"
  stopifnot(length(cap) == 1L, is.finite(cap), cap > 0, all(c("X1", "X2") %in% names(axis_titles)))
  bands <- list(X1 = rownames(result$observed), X2 = colnames(result$observed))
  vertical_bands <- bands[[vertical]]
  if (reverse_vertical) vertical_bands <- rev(vertical_bands)
  tiles <- result$cells
  tiles$x <- factor(tiles[[horizontal]], levels = bands[[horizontal]])
  tiles$y <- factor(tiles[[vertical]], levels = vertical_bands)
  models <- result$summary$model
  tiles$panel <- factor(tiles$model, levels = models)
  labeller <- ggplot2::label_value
  if (!is.null(panel_expressions)) {
    stopifnot(all(models %in% names(panel_expressions)))
    levels(tiles$panel) <- unname(panel_expressions[models])
    labeller <- ggplot2::label_parsed
  }
  tiles$fill <- pmax(-cap, pmin(cap, tiles$residual))
  tiles$text_color <- ifelse(abs(tiles$fill) > 0.65 * cap, "white", "black")
  ticks <- seq(-cap, cap, length.out = 7L)
  tick_labels <- format(ticks, trim = TRUE)
  tick_labels[c(1, 7)] <- c(paste("<=", tick_labels[1]), paste(">=", tick_labels[7]))
  ggplot2::ggplot(tiles, ggplot2::aes(x, y, fill = fill)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.5) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", residual), color = text_color),
                       size = 3.8) +
    ggplot2::scale_color_identity() +
    ggplot2::scale_fill_gradient2(low = "blue", mid = "white", high = "red",
                                 limits = c(-cap, cap), breaks = ticks, labels = tick_labels,
                                 name = expression(r[ij]),
                                 guide = ggplot2::guide_colorbar(barheight = grid::unit(7, "cm"),
                                                                 barwidth = grid::unit(0.6, "cm"))) +
    ggplot2::facet_wrap(~panel, ncol = ncol, labeller = labeller) +
    ggplot2::coord_equal() +
    ggplot2::labs(x = axis_titles[[horizontal]], y = axis_titles[[vertical]]) +
    ggplot2::theme_bw(base_size = 13) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   strip.background = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(size = 15, face = "bold"),
                   axis.title = ggplot2::element_text(size = 12),
                   axis.text = ggplot2::element_text(size = 10))
}
