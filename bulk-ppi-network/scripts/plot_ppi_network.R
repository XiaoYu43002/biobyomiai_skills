#!/usr/bin/env Rscript
# plot_ppi_network.R
#
# Local igraph-based network visualization -- deliberately not STRINGdb's server-round-trip
# get_png()/post_payload(), to keep this skill's network usage limited to the documented
# one-time reference data cache (see references/string-network-construction.md).
#
# Requires: igraph

suppressMessages(library(igraph))

#' Plot the PPI network with hub nodes highlighted. Writes a PNG file.
#' g: igraph object from build_ppi_network()
#' node_topology: data.frame from compute_network_topology() (gene_symbol, degree, is_hub,
#'   in the same STRING_id order as V(g))
plot_ppi_network <- function(g, node_topology, out_path, label_hubs_only = TRUE) {
  if (vcount(g) == 0) stop("network has no nodes -- nothing to plot")

  ord <- match(V(g)$name, node_topology$STRING_id)
  symbols <- node_topology$gene_symbol[ord]
  is_hub <- node_topology$is_hub[ord]

  vertex_colors <- ifelse(is_hub, "#d62728", "#1f77b4")
  vertex_sizes <- ifelse(is_hub, 12, 7)
  labels <- if (label_hubs_only) ifelse(is_hub, symbols, NA) else symbols

  png(out_path, width = 1100, height = 1000, res = 130)
  on.exit(dev.off())
  plot(
    g,
    vertex.label = labels,
    vertex.color = vertex_colors,
    vertex.size = vertex_sizes,
    vertex.label.cex = 0.8,
    vertex.label.color = "black",
    edge.width = 1 + (E(g)$combined_score / 500),
    layout = layout_with_fr(g),
    main = "PPI network (red = hub candidate)"
  )
  out_path
}
