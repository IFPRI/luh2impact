# nolint start: object_usage_linter
#' Build the pixel-level data frame with weights
#'
#' Rasterizes the IMPACT regions shapefile onto the LUH2 grid, merges every
#' raster input into one pixel-level data frame, rebalances the pixel areas
#' so they add up to the IMPACT country totals, and computes the spatial
#' weights LUMEN uses to place land use change within a country. This is the
#' step that produces everything [luh2_export_gdx()] writes.
#'
#' @details
#' The IMPACT control totals are first harmonized with the pixels by
#' [luh2_harmonize_totals()], which shifts IMPACT's `other` land so that each
#' country's pools add up to its available pixel land. Without that step the
#' fitting below cannot close the gap wherever IMPACT reports more land than
#' the pixels hold.
#'
#' Pixel areas are then reconciled with the harmonized totals by iterative
#' proportional fitting: up to 100 passes that distribute each country's gap
#' for a pool across its pixels in proportion to the pool's current pixel
#' area, cap each pixel at its available land, and rescale when the pools
#' together overshoot. Each pass then runs a fill step: land left free in a
#' pixel (for instance where LUH2 forest exceeds FAO forest and the forest
#' pool shrinks) is handed to the pools still short of their country total,
#' split within the pixel in proportion to each pool's deficit times its
#' suitability index (plus 0.01, so land unsuitable for every short pool is
#' still filled), and capped so no country receives more of a pool than it
#' is short of. Planted forest uses the natural forest suitability. Without
#' this step land could only move into pools already present in a pixel.
#' Suitability is therefore computed before the IPF. The loop stops early
#' once the largest country level absolute gap falls below 1000 ha, or once
#' the total gap improves by less than 1 ha in a pass (countries where IMPACT
#' reports more land than the pixels hold can never close), and progress is
#' printed for each pass.
#' A warning lists any countries still above that tolerance after the last
#' pass. The control totals are taken from `landx0` for 2021, which is
#' hard-coded.
#'
#' Two other fixed choices are worth knowing about. Pixels are assigned to
#' countries with `touches = TRUE`, so border pixels go to a country instead
#' of dropping out as `NA`, and South Sudan (`SSD`) is removed because it is
#' not an IMPACT region. Protected area per pixel is capped at 90 percent of
#' available land, since WDPA polygon edges can otherwise report more
#' protected area than a 0.25 degree cell contains.
#'
#' Weights are area times the relevant historical trend times suitability,
#' normalised to sum to 1 within each country, separately for expansion and
#' contraction of crop, natural forest and other land. Pasture is weighted by
#' area and suitability only, and planted forest by area and the mean planted
#' area of neighbouring cells, because neither has a trend layer.
#'
#' @param luh A `SpatRaster` of historical land use shares returned by
#'   [luh2_load()], used here to derive the suitability index.
#' @param shares A `SpatRaster` of adjusted land use shares returned by
#'   [luh2_merge_planted()].
#' @param crop_trend A single-layer `SpatRaster` of crop slope returned by
#'   [luh2_pool_trend()].
#' @param natfor_trend A single-layer `SpatRaster` of natural forest slope
#'   returned by [luh2_pool_trend()].
#' @param other_trend A single-layer `SpatRaster` of other land slope
#'   returned by [luh2_pool_trend()].
#' @param cellarea A single-layer `SpatRaster` of cell areas in km^2.
#' @param icwtr A single-layer `SpatRaster` of ice/water fraction.
#' @param cty_shp Path to the IMPACT regions shapefile. Must contain a
#'   `NEW_REGION` field used as the country identifier.
#' @param landx0 A data frame of IMPACT land use results with columns `cty`,
#'   `fland`, `yrs`, `value` (1000 ha), e.g. `LANDX0` read from an IMPACT
#'   solution GDX. Must contain the year 2021.
#' @param pa_tif Path to a WDPA protected area raster (km^2 per pixel) on the
#'   LUH2 grid, as produced by [wdpa_process()]. If `NULL` (default),
#'   `pa_area` is set to 0 for every pixel.
#'
#' @return A data frame with one row per land pixel and a unique `pid`,
#'   containing:
#' \describe{
#'   \item{`pid`, `cty`, `x`, `y`}{Pixel identifier, IMPACT country, and cell
#'     centre coordinates.}
#'   \item{`carea_km2`, `carea_kha`, `icwtr`, `land_frac`, `avail_kha`}{Cell
#'     area, ice/water fraction, and land available for allocation
#'     (`carea_kha * land_frac` less urban), in 1000 ha unless named km2.}
#'   \item{`crop_area`, `natfor_area`, `past_area`, `other_area`,
#'     `plant_area`, `urban_area`}{Rebalanced pool areas in 1000 ha.}
#'   \item{`*_share`, `sharetotal`}{The same pools as shares of cell area,
#'     recomputed after rebalancing.}
#'   \item{`pa_area`}{Protected area in 1000 ha, capped as described above.}
#'   \item{`crop_slope`, `natfor_slope`, `other_slope`, `plant_prox`}{Trend
#'     and proximity inputs to the weights, with `NA` set to 0.}
#'   \item{`suit_crop`, `suit_natfor`, `suit_past`, `suit_other`}{Suitability
#'     index from [luh2_suitability()].}
#'   \item{`w_crop_exp`, `w_crop_con`, `w_natfor_loss`, `w_natfor_gain`,
#'     `w_other_loss`, `w_other_gain`, `w_past`, `w_plant`}{Allocation
#'     weights, each summing to 1 within a country.}
#' }
#' The harmonized IMPACT totals returned by [luh2_harmonize_totals()] are
#' attached as the attribute `"landx0"`; pass them to [luh2_export_gdx()] so
#' that LUMEN's control totals match the pixels.
#' @family pixel pipeline functions
#' @author Abhijeet Mishra, Claude Code
#' @importFrom dplyr summarise left_join mutate select group_by
#' @importFrom tidyr pivot_wider
#' @importFrom magrittr %>%
#' @export
luh2_build_pixels <- function(luh, shares, crop_trend, natfor_trend, other_trend,
                              cellarea, icwtr, cty_shp, landx0, pa_tif = NULL) {
    cty <- terra::vect(cty_shp)
    names(cty)[names(cty) %in% "NEW_REGION"] <- "cty"

    # Project to match LUH2 CRS exactly
    cty <- terra::project(cty, "OGC:CRS84")
    # touches = TRUE ensures border pixels are assigned to a country rather than
    # dropped as NA, preventing holes along country edges
    cty_rast <- terra::rasterize(cty, shares[[1]], field = "cty", touches = TRUE)

    # Rename range to past for consistency with IMPACT
    names(shares)[names(shares) == "range_share"] <- "past_share"
    names(shares)[names(shares) == "planted_forest_share"] <- "plant_share"

    df <- as.data.frame(c(cty_rast, shares), xy = TRUE, na.rm = TRUE)

    # Normalize shares to sum to 1
    share_cols <- paste0(c("crop", "natfor", "past", "other", "urban", "plant"), "_share")
    df$sharetotal <- rowSums(df[, share_cols], na.rm = TRUE)

    # Drop SSD (not in IMPACT)
    df <- df[df$cty != "SSD", ]

    pts <- terra::vect(df, geom = c("x", "y"), crs = terra::crs(cty_rast))

    # Cell area and available land
    df$carea_km2 <- terra::extract(cellarea, pts)[, 2]
    df$carea_kha <- df$carea_km2 * 100 / 1000

    df$icwtr <- terra::extract(icwtr, pts)[, 2]
    df$land_frac <- 1 - df$icwtr

    # Pool areas
    landpools <- c("crop", "natfor", "past", "other", "urban", "plant")
    pool_cols  <- paste0(landpools, "_share")
    area_cols  <- paste0(landpools, "_area")
    df[, area_cols] <- df[, pool_cols] * df$carea_kha

    df$avail_kha <- pmax(df$carea_kha * df$land_frac - df$urban_area, 0)

    # Protected area coverage per pixel - converted to 000 ha to match other areas
    # Capped at 90% of available land per pixel to account for WDPA boundary
    # mismatches with LUH2 grid (some pixels show >100% PA coverage due to
    # polygon edge effects)
    if (!is.null(pa_tif)) {
        pa_rast        <- terra::rast(pa_tif)
        df$pa_area     <- terra::extract(pa_rast, pts)[, 2] * 100 / 1000 # original tif is in km2 so we make here conversion to 000ha from km2
        df$pa_area[is.na(df$pa_area)] <- 0
        df$pa_area     <- pmin(df$pa_area, 0.9 * df$avail_kha)
    } else {
        df$pa_area <- 0
    }

    # Generate suitability numbers (needed by the IPF fill step below)

    suit <- luh2_suitability(luh = luh)

    df$suit_crop   <- terra::extract(suit[["suit_crop"]],   pts)[, 2]
    df$suit_natfor <- terra::extract(suit[["suit_natfor"]], pts)[, 2]
    df$suit_past   <- terra::extract(suit[["suit_past"]],   pts)[, 2]
    df$suit_other  <- terra::extract(suit[["suit_other"]],  pts)[, 2]

    df[, c("suit_crop","suit_natfor","suit_past","suit_other")] <-
        lapply(df[, c("suit_crop","suit_natfor","suit_past","suit_other")],
               function(x) ifelse(is.na(x), 0, x))

    ##########################

    # Harmonize IMPACT totals with available pixel land so the IPF below can
    # close: the gap (water, urban, border cells) goes into IMPACT's other land
    avail_cty <- df %>%
        group_by(cty) %>%
        summarise(avail_kha = sum(avail_kha, na.rm = TRUE))
    landx0 <- luh2_harmonize_totals(landx0, avail_cty, pool = "other", year = 2021)

    # A pool missing from IMPACT means zero, not NA, which would otherwise
    # propagate through the IPF and wipe out every pixel in the country
    landx0_2021 <- landx0 %>%
        filter(yrs == 2021) %>%
        mutate(yrs = NULL) %>%
        pivot_wider(names_from = fland, values_from = value, values_fill = 0)

    # Pixel share of the country's pool total. Where the country has none of
    # the pool in its pixels the share is 0 rather than 0/0 = NaN, so the pool
    # stays empty and the gap is reported after the IPF instead of zeroing
    # the whole country
    pool_share <- function(x) if (sum(x) > 0) x / sum(x) else 0 * x

    # Absolute gap to the 2021 IMPACT totals per country, summed over pools
    ipf_gap <- function(df) {
        df %>%
            group_by(cty) %>%
            summarise(across(c(crop_area, natfor_area, past_area, other_area, plant_area),
                             sum, .names = "{.col}_tot")) %>%
            left_join(landx0_2021, by = "cty") %>%
            mutate(diff = abs(crop_area_tot - crop) + abs(natfor_area_tot - natfor) +
                       abs(past_area_tot - past)  + abs(other_area_tot - other) +
                       abs(plant_area_tot - plant)) %>%
            select(cty, diff)
    }

    # Fill step setup. Planted forest has no suitability layer and borrows the
    # natural forest one. suit_eps lets land in pixels unsuitable for every
    # short pool still be filled, split by deficit alone
    fill_pools <- c("crop", "natfor", "past", "other", "plant")
    fill_area  <- paste0(fill_pools, "_area")
    fill_suit  <- c("suit_crop", "suit_natfor", "suit_past", "suit_other", "suit_natfor")
    suit_eps   <- 0.01

    # IPF adjustment (itrerative proportional fitting)
    n_iter <- 100
    tol <- 1
    prev_sum <- Inf
    for (i in 1:n_iter) {

        cty_totals <- df %>%
            group_by(cty) %>%
            summarise(
                crop_tot   = sum(crop_area),
                natfor_tot = sum(natfor_area),
                past_tot   = sum(past_area),
                other_tot  = sum(other_area),
                plant_tot  = sum(plant_area)
            )

        deltas <- cty_totals %>%
            left_join(landx0_2021, by = "cty") %>%
            mutate(
                d_crop   = crop   - crop_tot,
                d_natfor = natfor - natfor_tot,
                d_past   = past   - past_tot,
                d_other  = other  - other_tot,
                d_plant  = plant  - plant_tot
            ) %>%
            # countries without IMPACT totals are left as they are
            mutate(across(starts_with("d_"), ~ dplyr::coalesce(.x, 0))) %>%
            select(cty, starts_with("d_"))

        df <- df %>%
            left_join(deltas, by = "cty") %>%
            group_by(cty) %>%
            mutate(
                crop_area   = pmin(crop_area   + pool_share(crop_area)   * d_crop,   avail_kha),
                natfor_area = pmin(natfor_area + pool_share(natfor_area) * d_natfor, avail_kha),
                past_area   = pmin(past_area   + pool_share(past_area)   * d_past,   avail_kha),
                other_area  = pmin(other_area  + pool_share(other_area)  * d_other,  avail_kha),
                plant_area  = pmin(plant_area  + pool_share(plant_area)  * d_plant,  avail_kha)
            ) %>%
            ungroup() %>%
            select(-starts_with("d_"))

        df <- df %>%
            mutate(
                pool_total  = crop_area + natfor_area + past_area + other_area + plant_area,
                scale_down  = ifelse(pool_total > avail_kha, avail_kha / pool_total, 1),
                crop_area   = crop_area   * scale_down,
                natfor_area = natfor_area * scale_down,
                past_area   = past_area   * scale_down,
                other_area  = other_area  * scale_down,
                plant_area  = plant_area  * scale_down
            ) %>%
            select(-pool_total, -scale_down)

        # Fill step: the proportional step above can only grow a pool where
        # it already exists, so land freed by a shrinking pool (e.g. LUH2
        # forest above FAO forest) would stay unassigned. Hand each pixel's
        # free land to the pools still short in its country, split within the
        # pixel by deficit x suitability, and never give a country more of a
        # pool than it is short of
        tot   <- rowsum(as.matrix(df[, fill_area]), as.character(df$cty))
        targ  <- as.matrix(landx0_2021[match(rownames(tot), landx0_2021$cty), fill_pools])
        targ[is.na(targ)] <- tot[is.na(targ)]   # no IMPACT totals: no deficit
        short <- pmax(targ - tot, 0)
        row   <- match(as.character(df$cty), rownames(tot))
        w     <- short[row, , drop = FALSE] * (as.matrix(as.data.frame(df)[, fill_suit]) + suit_eps)
        free  <- pmax(df$avail_kha - rowSums(df[, fill_area]), 0)
        wsum  <- rowSums(w)
        fill  <- w * ifelse(wsum > 0, free / wsum, 0)
        given <- rowsum(fill, as.character(df$cty))
        cap   <- ifelse(given > short, short / given, 1)
        fill  <- fill * cap[row, , drop = FALSE]
        for (j in seq_along(fill_area)) {
            df[[fill_area[j]]] <- df[[fill_area[j]]] + fill[, j]
        }
        if (anyNA(df[, fill_area])) stop("IPF produced NA pixel areas in pass ", i)

        # convergence check against the 2021 totals only. Also stop once the
        # total gap stalls: countries IMPACT makes infeasible (more land than
        # the pixels hold) never close and would otherwise run every pass
        gaps     <- ipf_gap(df)$diff
        max_diff <- max(gaps, na.rm = TRUE)
        sum_diff <- sum(gaps, na.rm = TRUE)

        cat("Iteration", i, "- max diff:", max_diff, "- total diff:", sum_diff, "\n")
        if(max_diff < tol || prev_sum - sum_diff < 1e-3) break
        prev_sum <- sum_diff
    }

    unclosed <- ipf_gap(df) %>% filter(diff >= tol)
    if (nrow(unclosed) > 0) {
        unclosed <- unclosed[order(-unclosed$diff), ]
        warning(sprintf(
            "IPF left a gap of at least %s (1000 ha) to the IMPACT 2021 totals in %d countries: %s",
            tol, nrow(unclosed),
            paste0(unclosed$cty, " (", round(unclosed$diff), ")", collapse = ", ")
        ), call. = FALSE)
    }

    # recalc shares ----

    df <- df %>%
        mutate(
            crop_share   = crop_area   / carea_kha,
            natfor_share = natfor_area / carea_kha,
            past_share   = past_area   / carea_kha,
            other_share  = other_area  / carea_kha,
            plant_share  = plant_area  / carea_kha,
            urban_share  = urban_area  / carea_kha,
            sharetotal   = crop_share + natfor_share + past_share +
                other_share + plant_share + urban_share
        )

    ##########################

    # Pool trends
    df$crop_slope   <- terra::extract(crop_trend,   pts)[, 2]
    df$natfor_slope <- terra::extract(natfor_trend, pts)[, 2]
    df$other_slope  <- terra::extract(other_trend,  pts)[, 2]
    df$crop_slope[is.na(df$crop_slope)]     <- 0
    df$natfor_slope[is.na(df$natfor_slope)] <- 0
    df$other_slope[is.na(df$other_slope)]   <- 0

    # Planted forest proximity weight
    pts <- terra::vect(df, geom = c("x", "y"), crs = terra::crs(cty_rast))
    plant_rast  <- terra::rasterize(pts, cty_rast, field = "plant_area", fun = "sum")
    plant_prox  <- terra::focal(plant_rast, w = 3, fun = "mean", na.rm = TRUE)
    names(plant_prox) <- "plant_prox"
    df$plant_prox <- terra::extract(plant_prox, pts)[, 2]
    df$plant_prox[is.na(df$plant_prox)] <- 0

    # Pixel weights per country
    df <- df |>
        dplyr::group_by(cty) |>
        dplyr::mutate(
            w_crop_exp    = (crop_area   * pmax(crop_slope,    0) * suit_crop)   / sum(crop_area   * pmax(crop_slope,    0) * suit_crop,   na.rm = TRUE),
            w_crop_con    = (crop_area   * pmax(-crop_slope,   0) * suit_crop)   / sum(crop_area   * pmax(-crop_slope,   0) * suit_crop,   na.rm = TRUE),
            w_natfor_loss = (natfor_area * pmax(-natfor_slope, 0) * suit_natfor) / sum(natfor_area * pmax(-natfor_slope, 0) * suit_natfor, na.rm = TRUE),
            w_natfor_gain = (natfor_area * pmax(natfor_slope,  0) * suit_natfor) / sum(natfor_area * pmax(natfor_slope,  0) * suit_natfor, na.rm = TRUE),
            w_other_loss  = (other_area  * pmax(-other_slope,  0) * suit_other)  / sum(other_area  * pmax(-other_slope,  0) * suit_other,  na.rm = TRUE),
            w_other_gain  = (other_area  * pmax(other_slope,   0) * suit_other)  / sum(other_area  * pmax(other_slope,   0) * suit_other,  na.rm = TRUE),
            w_past        = (past_area   * suit_past)                             / sum(past_area   * suit_past,                           na.rm = TRUE),
            w_plant       = (plant_area  * plant_prox)                            / sum(plant_area  * plant_prox,                          na.rm = TRUE)
        ) |>
        dplyr::ungroup()

    # Clean up NaN weights
    w_cols <- c("w_crop_exp", "w_crop_con", "w_natfor_loss", "w_natfor_gain",
                "w_other_loss", "w_other_gain", "w_past", "w_plant")
    df[, w_cols] <- lapply(df[, w_cols], function(x) ifelse(is.nan(x) | is.na(x), 0, x))
    df[is.na(df)] <- 0

    df$pid <- paste0("p", seq_len(nrow(df)))
    attr(df, "landx0") <- landx0
    df
    # nolint end
}
