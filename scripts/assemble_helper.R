# Compose the standalone panels into complete figures.
# Each panel script is sourced for its side effect of registering its plot, so
# the assembled figure and the individual SVGs can never disagree.
source("scripts/eemc_theme.R")

build <- function(scripts) {
  for (s in scripts) {
    suppressMessages(suppressWarnings(
      capture.output(source(s, local = new.env()))))
  }
}

# Several panels are themselves two plots side by side. A nested patchwork is
# passed through directly rather than through wrap_elements(), so that each row
# fills the height the layout gives it; wrap_elements() would render the panel at
# its natural size instead. The tag is therefore applied to the panel's first
# plot, so the figure is lettered once per panel rather than once per axis.
# Panels nest to two levels in places (Fig. 4c is two paired panels stacked), so
# the letter is walked down to the first leaf plot; applied to a nested patchwork
# it would render inside the panel rather than at its top-left corner.
add_tag <- function(p, tag) {
  if (inherits(p, "patchwork")) { p[[1]] <- add_tag(p[[1]], tag); p }
  else p + labs(tag = tag)
}

# A data panel should stretch to whatever space the layout gives it: the axes
# rescale and the text stays the size it was set. A drawn schematic must not -
# its text is positioned against fixed coordinates, so narrowing the panel spills
# labels out of their boxes. fixed = TRUE renders such a panel at its own
# proportions and scales the whole drawing, text included, to fit.
panel <- function(name, tag = NULL, fixed = FALSE) {
  p <- get(name, envir = get(".PANELS", envir = globalenv()))$plot
  if (fixed) {
    p <- patchwork::wrap_elements(full = p)
    if (!is.null(tag)) p <- p + labs(tag = tag)
    return(p)
  }
  if (is.null(tag)) p else add_tag(p, tag)
}

save_figure <- function(p, name, w_mm, h_mm) {
  out <- file.path("figures", paste0(name, ".svg"))
  dir.create("figures", showWarnings = FALSE)
  svglite::svglite(out, width = w_mm / 25.4, height = h_mm / 25.4,
                   bg = "white", fix_text_size = FALSE)
  print(p)
  invisible(dev.off())
  cat("wrote", out, "\n")
}
