ggchord_restriction_text_metrics <- function(text, size, units_per_inch,
                                             parse = TRUE,
                                             fontface = "plain",
                                             family = "", lineheight = 1.2) {
  n <- length(text)
  size <- rep_len(size, n)
  fontface <- rep_len(fontface, n)
  family <- rep_len(family, n)
  lineheight <- rep_len(lineheight, n)
  width <- height <- numeric(n)
  valid <- !is.na(text) & nzchar(text)
  if (!any(valid)) return(data.frame(width = width, height = height))
  close_device <- if (dev.cur() > 1L) function() invisible(NULL) else
    ggchord_measurement_device(text = text[valid])
  on.exit(close_device())
  inches <- ggchord_text_inches(text[valid], size[valid], family[valid],
    fontface[valid], lineheight[valid], if (isTRUE(parse)) "fragment" else "text")
  width[valid] <- inches[1L, ] * units_per_inch
  height[valid] <- inches[2L, ] * units_per_inch
  data.frame(width = width, height = height)
}

