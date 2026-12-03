# Copyright (C) 2026 Agencia Estatal Consejo Superior de Investigaciones
# Científicas (CSIC). Author: David Olmeda Casadomé.
# GPL-3; see DESCRIPTION and <https://www.gnu.org/licenses/gpl-3.0.html>.

# Classical MDS may return fewer than two positive axes (e.g. identical
# sets). Pad missing axes with zero and orient each axis by its first
# largest-magnitude coordinate in stable set-ID order.
lisa_gene_contacts_module_xy <- function(n, left, right, similarity) {
  if (n == 1L) return(matrix(0, 1L, 2L))
  if (n == 2L) return(cbind(c(-.32, .32), 0))
  distance <- matrix(1, n, n)
  diag(distance) <- 0
  distance[cbind(left, right)] <- distance[cbind(right, left)] <- 1 - similarity
  points <- suppressWarnings(stats::cmdscale(stats::as.dist(distance), k = 2L))
  xy <- matrix(0, n, 2L)
  for (axis in seq_len(ncol(points))) {
    values <- points[, axis]
    anchor <- which.max(abs(values))
    xy[, axis] <- values * sign(values[[anchor]])
  }
  extent <- max(abs(xy))
  if (extent > 0) xy <- .36 * xy / extent
  xy
}

# The module table is already ordered by module ID, then set ID. Pack
# nonisolated modules in this order and use one compact block for isolates.
lisa_gene_contacts_layout <- function(modules, left, right, similarity, partition) {
  out <- modules[c("scope_type", "scope_id", "direction", "set_id", "module_id")]
  out$x <- out$y <- numeric(nrow(out))
  active <- which(!modules$isolated)
  groups <- split(active, out$module_id[active])
  columns <- max(1L, ceiling(sqrt(length(groups))))
  within <- which(partition[left] == partition[right])
  pair_groups <- split(within, partition[left[within]])
  original <- order(order(out$set_id, method = "radix"), method = "radix")
  for (i in seq_along(groups)) {
    rows <- groups[[i]]
    ids <- original[rows]
    pairs <- pair_groups[[as.character(partition[ids[[1L]]])]]
    xy <- lisa_gene_contacts_module_xy(length(rows),
      match(left[pairs], ids), match(right[pairs], ids), similarity[pairs])
    out$x[rows] <- xy[, 1L] + (i - 1L) %% columns
    out$y[rows] <- xy[, 2L] - (i - 1L) %/% columns
  }
  isolated <- which(modules$isolated)
  block_width <- ceiling(sqrt(length(isolated)))
  if (length(isolated)) {
    position <- seq_along(isolated) - 1L
    out$x[isolated] <- .18 * (position %% block_width)
    out$y[isolated] <- -ceiling(length(groups) / columns) - .18 * (position %/% block_width)
  }
  out
}

# Keep dots and edges at the saved 2-D geometry, fitting both axes with
# the same scale. Move only colliding number badges, with a leader back
# to the dot. Work in drawing order (largest leading edge, then set ID).
lisa_contact_numbered_layout <- function(nodes) {
  order <- lisa_evidence_order(-nodes$le_n, nodes$set_id)
  nodes$node_number <- match(seq_len(nrow(nodes)), order)
  span <- max(diff(range(nodes$x)), diff(range(nodes$y)))
  scale <- if (span > 0) .72 / span else 0
  nodes$draw_x <- .5 + (nodes$x - mean(range(nodes$x))) * scale
  nodes$draw_y <- .5 + (nodes$y - mean(range(nodes$y))) * scale
  nodes$badge_x <- nodes$draw_x + .048
  nodes$badge_y <- nodes$draw_y + .048
  grid <- seq(.05, .95, length.out = 11L)
  candidates <- expand.grid(x = grid, y = grid)
  # Reserve separation in the fixed square network panel.
  gap <- min(.09, .82 / ceiling(sqrt(nrow(nodes))))
  placed <- integer()
  for (i in order) {
    x <- nodes$badge_x[i]
    y <- nodes$badge_y[i]
    if (any((x - nodes$badge_x[placed])^2 + (y - nodes$badge_y[placed])^2 < gap^2)) {
      open <- rep(TRUE, nrow(candidates))
      for (j in placed) open <- open &
        ((candidates$x - nodes$badge_x[j])^2 + (candidates$y - nodes$badge_y[j])^2 >= gap^2)
      nearest <- which(open)
      if (length(nearest)) {
        at <- nearest[which.min((x - candidates$x[nearest])^2 + (y - candidates$y[nearest])^2)]
        nodes$badge_x[i] <- candidates$x[at]
        nodes$badge_y[i] <- candidates$y[at]
      }
    }
    placed <- c(placed, i)
  }
  nodes
}
