# Shared grid fragments for site-label rendering and physical measurement.
ggchord_site_label_parts <- function(enzyme, coordinate, size, family = '',
    enzyme_face = 'plain', lineheight = 1.2, colour = NULL) {
  common <- list(fontsize = size*(72.27/25.4), fontfamily = family,
    lineheight = lineheight, col = colour)
  a <- textGrob(enzyme, gp = do.call(gpar, c(common, list(fontface = enzyme_face))))
  b <- textGrob(coordinate, gp = do.call(gpar, c(common, list(fontface = 'plain'))))
  has_a <- !is.na(enzyme) && nzchar(enzyme)
  has_b <- !is.na(coordinate) && nzchar(coordinate)
  gap <- unit(if (has_a && has_b) .65 else 0, 'mm')
  list(enzyme = a, coordinate = b, gap = gap, has_enzyme = has_a, has_coordinate = has_b)
}

ggchord_site_label_metrics <- function(enzyme, coordinate, size, family = '',
    enzyme_face = 'plain', lineheight = 1.2, units_per_inch = 25.4) {
  n <- length(enzyme)
  size <- rep_len(size, n); family <- rep_len(family, n)
  enzyme_face <- rep_len(enzyme_face, n); lineheight <- rep_len(lineheight, n)
  close <- if (dev.cur() > 1L) function() invisible(NULL) else
    ggchord_measurement_device(text = c(enzyme, coordinate))
  on.exit(close())
  inches <- ggchord_measure_inches(enzyme, size, family, enzyme_face, lineheight,
    "site", extra = coordinate, measure = function(i) {
    part <- ggchord_site_label_parts(enzyme[i], coordinate[i], size[i], family[i],
      enzyme_face[i], lineheight[i])
    a_w <- if (part$has_enzyme) grobWidth(part$enzyme) else unit(0, 'mm')
    b_w <- if (part$has_coordinate) grobWidth(part$coordinate) else unit(0, 'mm')
    a_h <- if (part$has_enzyme) grobHeight(part$enzyme) else unit(0, 'mm')
    b_h <- if (part$has_coordinate) grobHeight(part$coordinate) else unit(0, 'mm')
    c(convertWidth(a_w+b_w+part$gap, 'inches', valueOnly = TRUE),
      max(convertHeight(a_h, 'inches', valueOnly = TRUE),
        convertHeight(b_h, 'inches', valueOnly = TRUE)))
  })
  data.frame(width = inches[1L, ] * units_per_inch, height = inches[2L, ] * units_per_inch)
}
