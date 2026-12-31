# Region, gene and fixed sequence-label geometry.
ggchord_layout_annotation_step <- function(
    arrow_head_length, circular, draw_gene_geometry, ends,
    gene_color_scheme, gene_colors, gene_data, gene_label_family, gene_label_fit,
    gene_label_fontface, gene_label_lineheight, gene_label_min_size, gene_label_orientation,
    gene_label_show, gene_label_side, gene_label_size, gene_label_wrap, gene_order,
    gene_track_radius, geneLabelCircumLimit, geneLabelCircumOffset, geneLabelRadialOffset,
    geneLabelRotation, geneWidth, lens, orientation, region_alpha, region_color, region_data,
    region_fill, region_offset, region_side, region_width, rotation, seq_arcs, seq_label_hjust,
    seq_label_radius, seq_label_rotation, seq_label_size, seq_label_text, seq_label_vjust, seq_refs,
    seqRadius, seqs, short_feature, starts, domain_type = NULL) {
  # ====================================================================
  # Step 6b: generate sequence-region bands
  # ====================================================================
  region_polys <- data.frame()
  if (!is.null(region_data) && nrow(region_data) > 0) {
    req <- c("seq_id", "start", "end")
    if (!all(req %in% colnames(region_data))) {
      ggchord_stop("regions must contain seq_id, start and end columns")
    }
    region_data$.source_row <- seq_len(nrow(region_data))
    region_data$start <- as.numeric(region_data$start)
    region_data$end <- as.numeric(region_data$end)
    ok_rows <- is.finite(region_data$start) & is.finite(region_data$end) &
      region_data$seq_id %in% seqs
    if (any(!ok_rows)) region_data <- region_data[ok_rows, , drop = FALSE]
    if (nrow(region_data) > 0) {
      region_poly_list <- lapply(seq_len(nrow(region_data)), function(i) {
        row <- region_data[i, ]
        sid <- as.character(row$seq_id)
        len <- lens[sid]
        w_id <- ggchord_cell_width(sid, domain_type)
        sp <- max(0, min(row$start, row$end) - w_id)
        ep <- min(len, max(row$start, row$end))
        if (ep <= sp) return(NULL)

        frac_sp <- if (orientation[sid] == 1) sp / len else 1 - sp / len
        frac_ep <- if (orientation[sid] == 1) ep / len else 1 - ep / len
        a_start <- starts[sid] + frac_sp * (ends[sid] - starts[sid])
        a_end <- starts[sid] + frac_ep * (ends[sid] - starts[sid])

        ref <- seq_refs[[sid]]
        # Determine which side of the local curve normal points toward the
        # chord centre. This remains correct for non-circular curvature.
        mid_angle <- (a_start + a_end) / 2
        mid_base <- map_to_curve(mid_angle, seqRadius[sid], ref)
        mid_plus <- map_to_curve(mid_angle, seqRadius[sid] + 1e-4, ref)
        normal <- mid_plus - mid_base
        inward_sign <- if (sum(normal * -mid_base) >= 0) 1 else -1
        side <- if (identical(region_side, "auto")) "inside" else region_side
        side_sign <- if (identical(side, "inside")) inward_sign else -inward_sign
        base_radius <- seqRadius[sid] + side_sign * region_offset

        n <- 30
        angs <- seq(a_start, a_end, length.out = n)
        outer_r <- base_radius + region_width / 2
        inner_r <- base_radius - region_width / 2
        orig_ang <- c(angs, rev(angs))
        orig_rad <- c(rep(outer_r, n), rep(inner_r, n))
        mapped <- map_to_curve_many(orig_ang, orig_rad, ref)

        if (all(c("colour", "color") %in% colnames(region_data))) {
          ggchord_stop("geom_seq_region(): data may contain only one of colour and color")
        }
        colour_column <- intersect(c("colour", "color"), colnames(region_data))
        fill_col <- if (length(colour_column) && !is.na(row[[colour_column]])) {
          as.character(row[[colour_column]])
        } else {
          region_fill
        }
        data.frame(
          x = mapped[, 1], y = mapped[, 2],
          group = i,
          zregionfill = fill_col,
          colour = region_color,
          alpha = region_alpha,
          label = if ("label" %in% colnames(region_data)) as.character(row$label) else NA_character_,
          category = if ("category" %in% colnames(region_data)) as.character(row$category) else NA_character_,
          source_row = row$.source_row,
          stringsAsFactors = FALSE
        )
      })
      region_poly_list <- Filter(Negate(is.null), region_poly_list)
      if (length(region_poly_list) > 0) {
        region_polys <- do.call(rbind, region_poly_list)
      }
    }
  }

  # ====================================================================
  # Step 7: generate gene arrow polygons
  # ====================================================================
  gene_polys <- data.frame()
  gene_labels <- data.frame()

  if (!is.null(gene_data) && nrow(gene_data) > 0) {
    valid_gene_rows <- which(gene_data$seq_id %in% seqs)
    valid_genes <- gene_data[valid_gene_rows, , drop = FALSE]
    valid_genes$.source_row <- valid_gene_rows
    geometry_genes <- ggchord_expand_feature_render_runs(valid_genes,
      lengths = lens, circular = circular, domain_type = domain_type)

    # Process gene colors
    gene_pal <- NULL
    final_gene_order <- NULL
    if (nrow(valid_genes) > 0) {
      unique_anno <- unique(valid_genes$anno)

      if (!is.null(gene_order)) {
        final_gene_order <- c(gene_order, setdiff(unique_anno, gene_order))
      } else {
        final_gene_order <- unique_anno
      }

      if (gene_color_scheme == "strand") {
        gene_pal <- process_strand_colors(gene_colors)
      } else if (gene_color_scheme == "manual") {
        gene_pal <- process_manual_colors(gene_colors, unique_anno, gene_order)
      }
    } else {
      gene_pal <- character(0)
      final_gene_order <- character(0)
    }

    gene_polys <- ggchord_arc_gene_polygons(geometry_genes, draw_gene_geometry,
      geneWidth, lens, seq_refs, circular, orientation, starts, ends, seqRadius,
      gene_track_radius, arrow_head_length, short_feature, domain_type = domain_type)

    # Generate gene labels
    if (gene_label_show && nrow(valid_genes) > 0) {
      label_measure_units <- ggchord_device_units_per_inch(
        unlist(lapply(seq_arcs, `[[`, "x"), use.names = FALSE),
        unlist(lapply(seq_arcs, `[[`, "y"), use.names = FALSE)
      )
      gene_labels <- do.call(rbind, lapply(seq_len(nrow(valid_genes)), function(i) {
        gene <- valid_genes[i, ]
        sid <- gene$seq_id
        strand <- gene$strand
        seq_len <- lens[sid]
        ref <- seq_refs[[sid]]
        orient <- orientation[sid]

        sp <- min(gene$start, gene$end)
        ep <- max(gene$start, gene$end)
        feature_midpoint_position <- if (
            isTRUE(circular) && gene$start > gene$end) {
          (gene$start + ((seq_len - gene$start) + gene$end) / 2) %% seq_len
        } else {
          (sp + ep) / 2
        }
        feature_anchor_position <- if (
            identical(as.character(gene$.feature_label_anchor %||% "midpoint"),
              "head")) {
          if (identical(strand, "-")) gene$start else gene$end
        } else feature_midpoint_position
        frac_mid <- ggchord_project_pos(feature_anchor_position, sid, domain_type, "center") / seq_len

        circum_ratio <- geneLabelCircumOffset[[sid]][strand]
        if (geneLabelCircumLimit[[sid]][strand]) {
          gene_length_ratio <- (ep - sp) / seq_len
          max_offset_ratio <- gene_length_ratio * 0.5
          circum_ratio <- pmin(max_offset_ratio, pmax(-max_offset_ratio, circum_ratio))
        }
        frac_mid <- frac_mid + circum_ratio
        frac_mid <- pmin(1, pmax(0, frac_mid))

        if (orient != 1) frac_mid <- 1 - frac_mid

        ref_n <- length(ref$angles)
        idx <- round(frac_mid * (ref_n - 1)) + 1
        idx <- pmin(ref_n, pmax(1, idx))

        if (idx < ref_n) {
          dx <- ref$path$x[idx + 1] - ref$path$x[idx]
          dy <- ref$path$y[idx + 1] - ref$path$y[idx]
        } else {
          dx <- ref$path$x[idx] - ref$path$x[idx - 1]
          dy <- ref$path$y[idx] - ref$path$y[idx - 1]
        }
        dx <- dx * orient
        dy <- dy * orient

        width <- geneWidth[[sid]][strand]
        width <- width * as.numeric(gene$.feature_width_factor %||% 1)

        r0 <- gene_track_radius(gene, sid, strand, ref$angles[idx])

        center_r <- if (gene$start == gene$end && !feature_shape %in% ggchord_midpoint_shapes) {
          unname(seqRadius[sid])
        } else r0
        center_pt <- map_to_curve(angle = ref$angles[idx], radius = center_r, ref = ref)

        normal_x <- -dy
        normal_y <- dx
        nl <- sqrt(normal_x^2 + normal_y^2)
        if (nl > 0) {
          normal_x <- normal_x / nl
          normal_y <- normal_y / nl
        }

        direction_factor <- ifelse(strand == "+", 1, -1) * orient
        normal_x <- normal_x * direction_factor
        normal_y <- normal_y * direction_factor

        text_x <- center_pt[1] - normal_x * geneLabelRadialOffset[[sid]][strand]
        text_y <- center_pt[2] - normal_y * geneLabelRadialOffset[[sid]][strand]
        # Leader-line origin: the fixed label position next to the gene. When
        # the label is moved to the other side of its arc, the line still
        # starts here (at the gene) and only the repelled text position moves.
        anchor_x <- text_x
        anchor_y <- text_y

        # Optional side flip: mirror labels across their sequence arc (e.g.
        # inner labels to the outside so they do not overlap the ribbons).
        # map_to_curve() uses a radius parameter R where R < seqRadius places
        # points outside the chord and R > seqRadius inside; reflecting across
        # the arc means R' = 2 * seqRadius - R, which preserves the label's
        # distance from the arc.
        side_flipped <- FALSE
        R_label <- r0 - direction_factor * geneLabelRadialOffset[[sid]][strand]
        if ((identical(gene_label_side, "outside") && R_label > seqRadius[sid]) ||
            (identical(gene_label_side, "inside") && R_label < seqRadius[sid])) {
          dR <- 2 * seqRadius[sid] - 2 * R_label
          # text = base + norm * (R - r0) with norm the direction-adjusted
          # normal; the unadjusted normal is normal / direction_factor.
          text_x <- text_x + (normal_x / direction_factor) * dR
          text_y <- text_y + (normal_y / direction_factor) * dR
          side_flipped <- TRUE
        }

        base_angle <- atan2(dy, dx) * 180 / pi
        resolved_label_orientation <- gene_label_orientation
        feature_label_inside <- NA
        label_size_resolved <- gene_label_size
        label_fit_reason <- "unchanged"
        label_text_original <- as.character(gene$.anchor_label_text %||% gene$anno)
        label_text_resolved <- label_text_original
        if (identical(gene_label_fit, "shrink") && !is.null(gene_label_wrap)) {
          label_text_resolved <- ggchord_label_wrap_text(label_text_resolved,
            gene_label_wrap)
        }
        if (identical(resolved_label_orientation, "feature")) {
          feature_fraction <- if (isTRUE(circular) && gene$start > gene$end) {
            ((seq_len - gene$start) + gene$end) / seq_len
          } else (ep - sp) / seq_len
          feature_arc_length <- feature_fraction * sum(sqrt(
            diff(ref$path$x)^2 + diff(ref$path$y)^2
          ))
          # Circular feature bands have their own circumference, smaller than
          # the backbone used by ref$path.
          if (isTRUE(circular)) feature_arc_length <- feature_arc_length *
            sqrt(sum(center_pt^2)) / max(sqrt(ref$path$x^2 + ref$path$y^2))
          measured_label <- ggchord_text_boxes(data.frame(
            text = label_text_resolved, text_x = 0, text_y = 0,
            text_angle = 0, hjust = .5, vjust = .5,
            size = gene_label_size, family = gene_label_family,
            fontface = gene_label_fontface,
            lineheight = gene_label_lineheight
          ), units_per_inch = label_measure_units)
          shape <- as.character(gene$.feature_shape %||% "arrow_block")
          head_reserve <- if (shape %in% ggchord_block_arrow_shapes)
            gene$.feature_head_length %||% arrow_head_length else 0
          if (identical(as.character(gene$.feature_biological_strand %||% strand), "+/-"))
            head_reserve <- 2 * head_reserve
          body_padding <- max(.008, measured_label$h * .24)
          available_length <- max(0,
            feature_arc_length - head_reserve - 2 * body_padding)
          if (identical(gene_label_fit, "shrink")) {
            fitted_label <- ggchord_shrink_label_text(data.frame(
              text = label_text_resolved, text_x = 0, text_y = 0,
              text_angle = 0, hjust = .5, vjust = .5,
              size = gene_label_size, family = gene_label_family,
              fontface = gene_label_fontface, lineheight = gene_label_lineheight),
              available_width = available_length * .90,
              available_height = width * .90,
              min_size = gene_label_min_size, units_per_inch = label_measure_units)
            label_size_resolved <- fitted_label$size
            label_fit_reason <- fitted_label$label_fit_reason
            measured_label <- ggchord_text_boxes(fitted_label,
              units_per_inch = label_measure_units)
          }
          # Keep a safety margin inside the rectangular body; text that only
          # fits by touching a shoulder belongs on the adjacent inner track.
          feature_label_inside <- measured_label$w <= available_length * .90
          if (identical(gene_label_fit, "shrink")) {
            feature_label_inside <- isTRUE(fitted_label$label_inside_fit)
            if (feature_label_inside) {
              text_x <- center_pt[1L]; text_y <- center_pt[2L]
              anchor_x <- text_x; anchor_y <- text_y
            }
          }
          # Plasmid feature text follows the interval direction whether it is
          # inside the polygon or immediately adjacent to it. Compact labels
          # move toward the map centre instead of changing to radial text.
          resolved_label_orientation <- "tangent"
          if (!isTRUE(feature_label_inside)) {
            centre_length <- sqrt(sum(center_pt^2))
            if (is.finite(centre_length) && centre_length > 1e-8) {
              compact_shape <- shape %in% c(
                "diamond"
              )
              adjacent_gap <- measured_label$h *
                if (compact_shape) 1.05 else .64
              adjacent_offset <- width / 2 + adjacent_gap + .014
              inward_x <- -center_pt[1L] / centre_length
              inward_y <- -center_pt[2L] / centre_length
              anchor_x <- center_pt[1L] + inward_x * width / 2
              anchor_y <- center_pt[2L] + inward_y * width / 2
              text_x <- text_x + inward_x * adjacent_offset
              text_y <- text_y + inward_y * adjacent_offset
            }
          }
        }
        text_angle <- switch(
          resolved_label_orientation,
          radial = base_angle + 90,
          tangent = base_angle,
          # coord_chord() subsequently rotates every grob by `rotation`;
          # compensate here so "horizontal" means horizontal on the device.
          horizontal = -rotation
        ) + geneLabelRotation[[sid]][strand]

        if (strand == "+" && orient == 1) {
          hjust <- 1
        } else if (strand == "+" && orient != 1) {
          hjust <- 0
        } else if (strand == "-" && orient == 1) {
          hjust <- 0
        } else {
          hjust <- 1
        }

        upright <- ggchord_normalize_text_orientation(text_angle, hjust)
        text_angle <- upright$angle
        hjust <- upright$hjust
        vjust <- 0.5

        if (identical(resolved_label_orientation, "tangent")) {
          hjust <- 0.5
        } else if (identical(resolved_label_orientation, "horizontal")) {
          rotation_rad <- rotation * pi / 180
          # Anchor text by the direction in which it was actually displaced
          # from its own sequence curve. Using its position relative to the
          # global origin made an inside label extend back across the arc in
          # some quadrants, especially with gene_label_side = "auto".
          label_dx <- text_x - center_pt[1]
          label_dy <- text_y - center_pt[2]
          device_x <- cos(rotation_rad) * label_dx -
            sin(rotation_rad) * label_dy
          device_y <- sin(rotation_rad) * label_dx +
            cos(rotation_rad) * label_dy
          # Prefer a left/right anchor in diagonal quadrants so horizontal
          # text extends away from the chord rather than half back across it.
          if (abs(device_x) >= 0.75 * abs(device_y)) {
            hjust <- if (device_x >= 0) 0 else 1
            vjust <- 0.5
          } else {
            hjust <- 0.5
            vjust <- if (device_y >= 0) 0 else 1
          }
        }

        feature_label_colour <- if (
            isTRUE(feature_label_inside) &&
            "feature_label_colour" %in% names(gene)) {
          as.character(gene$feature_label_colour)
        } else "#202020"

        data.frame(
          text = label_text_resolved,
          text_x = text_x,
          text_y = text_y,
          text_angle = text_angle,
          hjust = hjust,
          vjust = vjust,
          size = label_size_resolved,
          label_text_original = label_text_original,
          label_repeat = as.character(gene$.feature_label_repeat %||% "individual"),
          repeat_type = as.character(gene$type %||% ""),
          repeat_direction = as.character(gene$.feature_biological_strand %||% strand),
          interval_start = gene$start, interval_end = gene$end,
          label_size_requested = gene_label_size,
          label_size_final = label_size_resolved,
          label_size_min = if (identical(gene_label_fit,
    "shrink")) gene_label_min_size else NA_real_,
          label_fit_reason = label_fit_reason,
          family = gene_label_family,
          fontface = gene_label_fontface,
          lineheight = gene_label_lineheight,
          seq_id = sid,
          group = i,
          source_row = gene$.source_row,
          anchor_position = feature_anchor_position,
          sequence_length = seq_len,
          position_name = as.character(gene$.position_name %||% "identity"),
          base_offset = as.numeric(gene$.normal_offset %||% 0),
          lane = as.integer(gene$.position_lane %||% NA_integer_),
          lane_offset = 0,
          normal_offset = as.numeric(gene$.normal_offset %||% 0),
          anchor_x = anchor_x,
          anchor_y = anchor_y,
          side_flipped = side_flipped,
          feature_label_colour = feature_label_colour,
          feature_label_fill = as.character(
            gene$feature_label_fill %||% "#F2F3F4"
          ),
          feature_label_orientation = resolved_label_orientation,
          feature_label_inside = feature_label_inside,
          .feature_width = width,
          stringsAsFactors = FALSE
        )
      }))
    }
  } else {
    gene_pal <- character(0)
    final_gene_order <- character(0)
  }

  # ====================================================================
  # Step 7b: generate sequence labels (if requested)
  # ====================================================================
  seq_labels_df <- data.frame()
  if (!is.null(seq_label_text)) {
    seq_labels_df <- do.call(rbind, lapply(seqs, function(id) {
      ref <- seq_refs[[id]]
      mid_angle <- (starts[id] + ends[id]) / 2
      # seq_label_radius is a multiplier of the arc radius: 1 = on the arc,
      # > 1 = outside (away from the chord center), < 1 = inside. map_to_curve()
      # measures its radius parameter along the inward normal, so the
      # multiplier must be mirrored: R = seqRadius * (2 - multiplier).
      r <- seqRadius[id] * (2 - seq_label_radius[id])
      pt <- map_to_curve(mid_angle, r, ref)
      # Tangent angle at the midpoint, used to orient the label along the arc.
      idx <- which.min(abs(ref$angles - mid_angle))
      if (idx < length(ref$angles)) {
        dx <- ref$path$x[idx + 1] - ref$path$x[idx]
        dy <- ref$path$y[idx + 1] - ref$path$y[idx]
      } else {
        dx <- ref$path$x[idx] - ref$path$x[idx - 1]
        dy <- ref$path$y[idx] - ref$path$y[idx - 1]
      }
      text_angle <- atan2(dy, dx) * 180 / pi + 90 + seq_label_rotation[id]
      hjust <- if (is.null(seq_label_hjust)) 0.5 else seq_label_hjust[[id]]
      vjust <- if (is.null(seq_label_vjust)) 0.5 else seq_label_vjust[[id]]
      text_angle <- (text_angle + 360) %% 360
      if (text_angle > 90 && text_angle < 270) {
        text_angle <- text_angle + 180
        # keep the text box anchored when a user-supplied hjust is flipped
        if (!is.null(seq_label_hjust)) hjust <- 1 - hjust
      }
      text_angle <- text_angle %% 360
      data.frame(
        text_x = pt[1], text_y = pt[2],
        label = seq_label_text[id],
        text_angle = text_angle,
        size = seq_label_size[id],
        hjust = hjust, vjust = vjust,
        seq_id = id,
        stringsAsFactors = FALSE
      )
    }))
  }

  list(region_polys = region_polys, gene_polys = gene_polys, gene_labels = gene_labels,
    gene_pal = gene_pal, final_gene_order = final_gene_order, seq_labels_df = seq_labels_df)
}

# Draw positioned intervals using the shared arc reference.
ggchord_arc_gene_polygons <- function(geometry_genes, draw_gene_geometry, geneWidth,
    lens, seq_refs, circular, orientation, starts, ends, seqRadius,
    gene_track_radius, arrow_head_length, short_feature, is_cont = FALSE, domain_type = NULL) {
  gene_rows_to_draw <- if (isTRUE(draw_gene_geometry)) {
    seq_len(nrow(geometry_genes))
  } else {
    integer(0)
  }
  if (!length(gene_rows_to_draw)) return(data.frame())
  cap <- length(gene_rows_to_draw) * 2L + 16L
  p_x <- vector("list", cap); p_y <- vector("list", cap); p_ord <- vector("list", cap)
  p_tip <- vector("list", cap); p_nv <- integer(cap)
  p_grp <- integer(cap); p_anno <- character(cap); p_strand <- character(cap)
  p_fshape <- character(cap); p_sspec <- character(cap); p_spart <- character(cap)
  p_spaint <- character(cap); p_bstrand <- character(cap); p_ffill <- character(cap)
  p_pname <- character(cap); p_boff <- numeric(cap); p_lane <- integer(cap)
  p_noff <- numeric(cap); p_srow <- integer(cap); p_comp <- character(cap)
  p_blt <- character(cap); p_bdlt <- character(cap)
  has_poly <- FALSE; has_bndry <- FALSE
  k_p <- 0L
  add_part_rec <- function(xv, yv, grp, anno, strand, fshape, sspec, spart, spaint,
      bstrand, ffill, pname, boff, lane, noff, srow, tip_v, comp, blt, bdlt) {
    k_p <<- k_p + 1L
    if (k_p > cap) {
      nc <- cap * 2L
      length(p_x) <<- nc; length(p_y) <<- nc; length(p_ord) <<- nc
      length(p_tip) <<- nc; length(p_nv) <<- nc
      length(p_grp) <<- nc; length(p_anno) <<- nc; length(p_strand) <<- nc
      length(p_fshape) <<- nc; length(p_sspec) <<- nc; length(p_spart) <<- nc
      length(p_spaint) <<- nc; length(p_bstrand) <<- nc; length(p_ffill) <<- nc
      length(p_pname) <<- nc; length(p_boff) <<- nc; length(p_lane) <<- nc
      length(p_noff) <<- nc; length(p_srow) <<- nc; length(p_comp) <<- nc
      length(p_blt) <<- nc; length(p_bdlt) <<- nc
      cap <<- nc
    }
    nv <- length(xv)
    p_x[[k_p]] <<- xv; p_y[[k_p]] <<- yv; p_ord[[k_p]] <<- seq_len(nv)
    p_tip[[k_p]] <<- tip_v; p_nv[k_p] <<- nv
    p_grp[k_p] <<- grp; p_anno[k_p] <<- anno; p_strand[k_p] <<- strand
    p_fshape[k_p] <<- fshape; p_sspec[k_p] <<- sspec; p_spart[k_p] <<- spart
    p_spaint[k_p] <<- spaint; p_bstrand[k_p] <<- bstrand; p_ffill[k_p] <<- ffill
    p_pname[k_p] <<- pname; p_boff[k_p] <<- boff; p_lane[k_p] <<- lane
    p_noff[k_p] <<- noff; p_srow[k_p] <<- srow; p_comp[k_p] <<- comp
    p_blt[k_p] <<- blt; p_bdlt[k_p] <<- bdlt
  }
  has_fshape_col <- ".feature_shape" %in% names(geometry_genes)
  has_fcolor_col <- "feature_color" %in% names(geometry_genes)
  has_bndry_col <- ".feature_boundaries" %in% names(geometry_genes)
  has_bstyle_col <- ".feature_boundary_styles" %in% names(geometry_genes)
  for (i in gene_rows_to_draw) {
    gene <- geometry_genes[i, ]
    sid <- gene$seq_id
    strand <- gene$strand
    anno <- gene$anno

    width <- geneWidth[[sid]][strand]
    width <- width * as.numeric(gene$.feature_width_factor %||% 1)
    if (!is.numeric(width) || width <= 0) width <- 0.1

    is_pt_row <- if (!is.null(domain_type)) ggchord_cell_width(sid, domain_type) == 0 else isTRUE(is_cont)
    sequence_length <- lens[sid]
    if (!is.finite(gene$start) || !is.finite(gene$end)) next
    ref <- seq_refs[[sid]]
    ref$periodic <- isTRUE(circular) && ggchord_closed_reference(ref)
    feature_shape <- if (has_fshape_col) as.character(gene[[".feature_shape"]]) else "arrow_block"
    full_cells <- isTRUE(gene$.feature_full_cells)
    pname <- as.character(gene$.position_name %||% "identity")
    noff <- as.numeric(gene$.normal_offset %||% 0)
    lane <- as.integer(gene$.position_lane %||% NA_integer_)
    srow <- as.integer(gene$.source_row)
    sspec <- as.character(gene$.shape_spec %||% "block")
    bstrand <- as.character(gene$.feature_biological_strand %||% strand)
    ffill <- if (has_fcolor_col) as.character(gene$feature_color) else NA_character_
    if ((!full_cells || is_pt_row) && gene$start == gene$end && !feature_shape %in% ggchord_midpoint_shapes) {
      at <- ggchord_residue_center(gene$start, continuous = is_pt_row)
      point_piece <- list(start = at, end = at)
      point_angle <- ggchord_feature_angle_interval(
        point_piece, sequence_length, orientation[sid], starts[sid], ends[sid]
      )[1L]
      r0 <- gene_track_radius(gene, sid, strand, point_angle)
      tick_half <- width / 2
      mapped <- map_to_curve_many(
        rep(point_angle, 2L), c(r0 - tick_half, r0 + tick_half), ref
      )
      add_part_rec(mapped[, 1L], mapped[, 2L], i * 100L + 1L, anno, strand,
        "point", sspec, NA_character_, NA_character_, bstrand, ffill,
        pname, noff, lane, noff, srow, rep(NA_character_, 2L), "point",
        NA_character_, NA_character_)
      next
    }
    pieces <- ggchord_feature_intervals(
      gene$start, gene$end, sequence_length, strand,
      circular = circular, continuous = isTRUE(ref$periodic), full_cells = full_cells, row = gene,
      continuous_domain = is_pt_row
    )
    cut <- ggchord_feature_cut_ends(gene)
    part_index <- 0L
    for (piece_index in seq_along(pieces)) {
      piece <- pieces[[piece_index]]
      interval <- ggchord_feature_angle_interval(
        piece, sequence_length, orientation[sid], starts[sid], ends[sid]
      )
      r0 <- gene_track_radius(gene, sid, strand, mean(interval))
      draw_head <- !cut$head && piece$draw_head && isTRUE(gene$.feature_draw_head %||% TRUE)
      draw_start_head <- !cut$tail && piece_index == 1L && isTRUE(
        gene$.feature_draw_start_head %||% identical(bstrand, "+/-")
      )
      shape_parts <- ggchord_feature_geometry(
        feature_shape, interval[1L], interval[2L], r0, width,
        seqRadius[sid], ref,
        arrow_head_length = gene$.feature_head_length %||% arrow_head_length,
        arrow_head_width = if (is.finite(gene$.feature_head_width %||% NA_real_))
          gene$.feature_head_width / width,
        short_feature = gene$.feature_short %||% short_feature,
        end_stroke_mm = if (identical(gene$.position_name, "plasmid_inside"))
          gene$.position_outline_mm else 0,
        draw_head = draw_head, draw_start_head = draw_start_head,
        bidirectional = identical(bstrand, "+/-"),
        fixed_body_width = isTRUE(gene$.feature_fixed_body_width),
        profile = gene$.feature_profile[[1L]], nominal_width = gene$.feature_nominal_width %||% width,
        along_metric = ggchord_units_per_mm(), normal_metric = ggchord_units_per_mm(),
        draw_tail = piece_index == 1L && !cut$tail
      )
      piece_polygons <- list()
      for (part in seq_along(shape_parts)) {
        part_index <- part_index + 1L
        vertices <- shape_parts[[part]]
        mapped <- if (!is.null(vertices$xy)) {
          vertices$xy
        } else {
          map_to_curve_many(vertices$angle, vertices$radius, ref)
        }
        tip <- rep(NA_character_, nrow(mapped))
        if (isTRUE(circular) && feature_shape %in% ggchord_feature_heads &&
            length(vertices$angle)) {
          along <- vertices$angle * sign(diff(interval))
          on_axis <- abs(vertices$radius - r0) < 1e-9
          if (draw_head) tip[on_axis & along == max(along)] <- "head"
          if (draw_start_head) tip[on_axis & along == min(along)] <- "tail"
        }
        if (!identical(vertices$paint, "path")) {
          piece_polygons[[length(piece_polygons) + 1L]] <- data.frame(
            x = mapped[, 1L], y = mapped[, 2L])
        }
        has_poly <- TRUE
        add_part_rec(mapped[, 1L], mapped[, 2L], i * 100L + part_index, anno, strand,
          feature_shape, sspec, vertices$part %||% NA_character_, vertices$paint %||% NA_character_,
          bstrand, ffill, pname, noff, lane, noff, srow, tip, "polygon",
          NA_character_, NA_character_)
      }

      boundaries <- if (has_bndry_col) gene$.feature_boundaries[[1L]] else numeric()
      boundary_styles <- if (has_bstyle_col) as.character(gene$.feature_boundary_styles[[1L]]) else
        rep(NA_character_, length(boundaries))
      if (length(boundaries) && length(pieces) == 1L) {
        keep_boundaries <- if (isTRUE(circular) && gene$start > gene$end) {
          boundaries > gene$start | boundaries < gene$end
        } else boundaries > min(gene$start, gene$end) &
          boundaries < max(gene$start, gene$end)
        boundaries <- boundaries[keep_boundaries]
        boundary_styles <- boundary_styles[keep_boundaries]
        for (boundary_index in seq_along(boundaries)) {
          boundary <- boundaries[boundary_index]
          boundary_piece <- list(start = boundary, end = boundary)
          boundary_angle <- ggchord_feature_angle_interval(
            boundary_piece, sequence_length, orientation[sid],
            starts[sid], ends[sid]
          )[1L]
          boundary_style <- boundary_styles[boundary_index]
          pattern <- if (identical(boundary_style, "dotted")) {
            matrix(c(0, .13, .29, .42, .58, .71, .87, 1), ncol = 2, byrow = TRUE)
          } else if (identical(boundary_style, "dashed")) {
            matrix(c(0, .38, .62, 1), ncol = 2, byrow = TRUE)
          } else matrix(c(0, 1), ncol = 2)
          bdlt <- if (boundary_style %in% c("dotted", "dashed")) "solid" else boundary_style
          for (pattern_row in seq_len(nrow(pattern))) {
            radii <- r0 - width / 2 + pattern[pattern_row, ] * width
            boundary_xy <- map_to_curve_many(rep(boundary_angle, 2L), radii, ref)
            clipped_marks <- ggchord_clip_feature_boundary(boundary_xy, piece_polygons)
            for (bxy in clipped_marks) {
              part_index <- part_index + 1L
              has_bndry <- TRUE
              add_part_rec(bxy[, 1L], bxy[, 2L], i * 100L + part_index, anno, strand,
                feature_shape, NA_character_, NA_character_, NA_character_,
                NA_character_, NA_character_, pname, noff, lane, noff, srow,
                rep(NA_character_, nrow(bxy)), "boundary", boundary_style, bdlt)
            }
          }
        }
      }
    }
  }
  if (!k_p) return(data.frame())
  idx <- seq_len(k_p)
  nv <- p_nv[idx]
  total_n <- sum(nv)
  cols <- list(
    x = unlist(p_x[idx], use.names = FALSE),
    y = unlist(p_y[idx], use.names = FALSE),
    group = rep(p_grp[idx], nv),
    anno = rep(p_anno[idx], nv),
    strand = rep(p_strand[idx], nv),
    feature_shape = rep(p_fshape[idx], nv),
    .shape_spec = rep(p_sspec[idx], nv),
    biological_strand = rep(p_bstrand[idx], nv),
    feature_fill_explicit = rep(p_ffill[idx], nv),
    position_name = rep(p_pname[idx], nv),
    base_offset = rep(p_boff[idx], nv),
    lane = rep(p_lane[idx], nv),
    lane_offset = rep(0, total_n),
    normal_offset = rep(p_noff[idx], nv),
    source_row = rep(p_srow[idx], nv),
    ord = unlist(p_ord[idx], use.names = FALSE),
    .component = rep(p_comp[idx], nv)
  )
  if (has_poly) {
    cols$.shape_part <- rep(p_spart[idx], nv)
    cols$.shape_paint <- rep(p_spaint[idx], nv)
    cols$.feature_tip <- unlist(p_tip[idx], use.names = FALSE)
  }
  if (has_bndry) {
    cols$boundary_linetype <- rep(p_blt[idx], nv)
    cols$boundary_draw_linetype <- rep(p_bdlt[idx], nv)
  }
  list2DF(cols)
}
