# =============================================================
# BIOSTAT 681 project DAG
# Effect of playing the 2nd night of a back-to-back (A) on point margin (Y)
#
# Run once first:  install.packages(c("dagitty", "ggplot2"))
# Output: b2b_dag.png in your working folder
# =============================================================

library(dagitty)
library(ggplot2)

# ---- 1. The arrows -------------------------------------------
# Edit this list to change the DAG. Everything else updates automatically.
edges_main <- c(
  "S -> A",                                  # schedule decides who plays a back-to-back
  "S -> H", "S -> R", "S -> D", "S -> O",    # schedule also decides game context
  "H -> Y", "R -> Y", "D -> Y", "O -> Y",    # ...and that context affects margin
  "T -> S", "T -> Y",                        # season/era affects both
  "Q -> Y",                                  # team strength (precision variable)
  "A -> Y",                                  # direct effect (fatigue)
  "A -> M", "M -> Y"                         # effect through resting players (mediator)
)
edges_travel <- c("S -> U", "U -> Y")        # travel: unmeasured

build_dag <- function(edges, latent) {
  d <- dagitty(paste0("dag {\n", paste(edges, collapse = "\n"), "\n}"))
  exposures(d) <- "A"
  outcomes(d)  <- "Y"
  latents(d)   <- latent
  d
}

dag_full <- build_dag(c(edges_main, edges_travel), latent = c("S", "U", "M"))
dag_noU  <- build_dag(edges_main,                  latent = c("S", "M"))

# ---- 2. Check the backdoor criterion -------------------------
adj_set <- c("H", "R", "D", "O", "T", "Q")

isAdjustmentSet(dag_full, adj_set)  # FALSE: A <- S -> U -> Y (travel) stays open
isAdjustmentSet(dag_noU,  adj_set)  # TRUE: sufficient if travel is ignored
adjustmentSets(dag_noU)             # minimal set: same as adj_set but without Q (Q is a precision variable)

# ---- 3. Layout and labels ------------------------------------
# Schedule children sit on a diagonal between S and Y so their arrows don't cross
nodes <- data.frame(
  name = c("A", "Y",  "M",  "S", "H",  "R",  "D", "O",  "U",  "T",  "Q"),
  x    = c(0,   7,    3.5,  0,   5.46, 4.58, 3.7, 2.82, 1.94, 8.2,  8.7),
  y    = c(0,   0,   -1.5,  6,   5.25, 4.22, 3.2, 2.18, 1.15, 7.8,  2.6),
  label = c("Back-to-back\n(A)", "Point\nmargin (Y)", "Player rest\n(M)",
            "League\nschedule (S)", "Home/away\n(H)", "Opponent\nrest (R)",
            "Games in\ndays 3-7 (D)", "Opponent\nstrength (O)", "Travel\n(U)",
            "Season\n(T)", "Team strength,\nprior season (Q)")
)
nodes$role <- ifelse(nodes$name == "A", "Treatment",
                     ifelse(nodes$name == "Y", "Outcome",
                            ifelse(nodes$name %in% adj_set, "Adjusted for", "Unmeasured")))
nodes$role <- factor(nodes$role, levels = c("Treatment", "Outcome", "Adjusted for", "Unmeasured"))

# Approximate half-width / half-height of each label box (plot units)
nodes$w <- sapply(strsplit(nodes$label, "\n"), function(l) max(nchar(l))) * 0.048 + 0.12
nodes$h <- 0.38

# Turn the edge list into segments that start and stop at the edge of each box
el   <- do.call(rbind, strsplit(c(edges_main, edges_travel), " -> "))
segs <- data.frame(from = el[, 1], to = el[, 2])
fr   <- nodes[match(segs$from, nodes$name), ]
to   <- nodes[match(segs$to,   nodes$name), ]
len  <- sqrt((to$x - fr$x)^2 + (to$y - fr$y)^2)
ux   <- (to$x - fr$x) / len
uy   <- (to$y - fr$y) / len
trim <- function(w, h) pmin(ifelse(ux == 0, Inf, w / abs(ux)),
                            ifelse(uy == 0, Inf, h / abs(uy))) + 0.06
segs$xs <- fr$x + trim(fr$w, fr$h) * ux
segs$ys <- fr$y + trim(fr$w, fr$h) * uy
segs$xe <- to$x - trim(to$w, to$h) * ux
segs$ye <- to$y - trim(to$w, to$h) * uy
segs$unmeasured <- segs$from %in% c("S", "U", "M") | segs$to %in% c("U", "M")

# ---- 4. Plot -------------------------------------------------
role_cols <- c("Treatment" = "#E69F00", "Outcome" = "#56B4E9",
               "Adjusted for" = "#009E73", "Unmeasured" = "grey82")

p <- ggplot() +
  geom_segment(data = segs[segs$unmeasured, ],          # unmeasured paths: grey, dashed
               aes(x = xs, y = ys, xend = xe, yend = ye),
               arrow = arrow(length = unit(0.18, "cm"), type = "closed"),
               colour = "grey55", linetype = "dashed", linewidth = 0.45) +
  geom_segment(data = segs[!segs$unmeasured, ],         # measured paths: dark, solid
               aes(x = xs, y = ys, xend = xe, yend = ye),
               arrow = arrow(length = unit(0.18, "cm"), type = "closed"),
               colour = "grey20", linewidth = 0.5) +
  geom_label(data = nodes,
             aes(x = x, y = y, label = label, fill = role),
             size = 3.3, lineheight = 0.9, label.size = 0,
             label.padding = unit(0.3, "lines"), key_glyph = "point") +
  scale_fill_manual(values = role_cols, name = NULL) +
  guides(fill = guide_legend(override.aes = list(shape = 22, size = 6, colour = NA))) +
  coord_cartesian(xlim = c(-1.2, 10), ylim = c(-2.3, 8.5)) +
  theme_void() +
  theme(legend.position = "bottom", legend.text = element_text(size = 11))

print(p)
%ggsave("b2b_dag.png", p, width = 10, height = 7.5, dpi = 300, bg = "white")
