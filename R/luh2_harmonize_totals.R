#' Harmonize IMPACT control totals with available pixel land
#'
#' Shifts one IMPACT land pool (by default `other`) so that each country's
#' pool totals add up to the land available in its LUH2 pixels. Without this
#' step the iterative proportional fitting in [luh2_build_pixels()] cannot
#' close the gap wherever IMPACT reports more land than the pixels can hold,
#' and LUMEN carries the shortfall as slack in every year.
#'
#' @details
#' IMPACT totals follow FAOSTAT, whose `other` land is a residual that also
#' holds inland water and, when IMPACT has no urban pool, urban land. The
#' pixel side excludes both (`avail_kha` is cell area less ice/water and
#' urban) and additionally assigns whole border cells to a single country.
#' The two totals therefore differ by a country-specific constant.
#'
#' For each country the gap is computed once, in `year`, as available pixel
#' land minus the sum of the five LUMEN pools (`crop`, `natfor`, `past`,
#' `other`, `plant`). The same gap is then added to `pool` in every year, so
#' IMPACT's year-on-year changes are left untouched. Rows for any other
#' `fland` (such as `urban`) are dropped, because LUMEN does not allocate
#' them. Where `landx0` has an `urban` pool, its growth since `year` is
#' added back to `pool`: LUMEN keeps urban land fixed at its base map, so
#' without this IMPACT's five pools would shrink over time while LUMEN's
#' pixels conserve land.
#'
#' Where the shifted pool would turn negative it is floored at 0, and
#' warnings list the countries affected in two groups. If it happens in
#' `year`, IMPACT reports more land than the pixels hold even after the pool
#' is emptied, which usually points to a problem in the IMPACT land data
#' rather than in the pixels; the totals cannot be matched there. If it only
#' happens in later years, IMPACT's projected decline in the pool is larger
#' than what remains after the shift, so the floor changes IMPACT's
#' year-on-year totals in those years.
#'
#' Countries present in `landx0` but not in `avail_cty` are returned
#' unchanged.
#'
#' @param landx0 A data frame of IMPACT land use results with columns `cty`,
#'   `fland`, `yrs`, `value` (1000 ha), e.g. `LANDX0` read from an IMPACT
#'   solution GDX.
#' @param avail_cty A data frame with columns `cty` and `avail_kha`: the
#'   available pixel land per country in 1000 ha.
#' @param pool Character. The pool that absorbs the gap. Defaults to
#'   `"other"`.
#' @param year The year in which the gap is measured. Defaults to 2021, the
#'   control year used by [luh2_build_pixels()].
#'
#' @return `landx0` restricted to the five LUMEN pools, with `pool` shifted
#'   as described above. The per-country adjustment is attached as the
#'   attribute `"harmonization"`: a data frame with columns `cty`,
#'   `impact_kha`, `avail_kha`, `gap_kha` and `floored` (`TRUE` where the
#'   pool hit 0 in at least one year).
#' @family pixel pipeline functions
#' @author Abhijeet Mishra, Claude Code
#' @examples
#' \dontrun{
#' avail_cty <- df |>
#'     dplyr::group_by(cty) |>
#'     dplyr::summarise(avail_kha = sum(avail_kha, na.rm = TRUE))
#' landx0_h <- luh2_harmonize_totals(landx0, avail_cty)
#' attr(landx0_h, "harmonization")
#' }
#' @export
luh2_harmonize_totals <- function(landx0, avail_cty, pool = "other", year = 2021) {
    pools <- c("crop", "natfor", "past", "other", "plant")
    if (!pool %in% pools) {
        stop("`pool` must be one of: ", paste(pools, collapse = ", "))
    }

    landx0 <- landx0 |>
        dplyr::select(cty, fland, yrs, value) |>
        dplyr::mutate(cty = as.character(cty), fland = as.character(fland))

    # LUMEN keeps urban land fixed at its base map, so IMPACT's urban growth
    # since `year` is handed back to `pool`. Otherwise IMPACT's five pools
    # shrink over time while LUMEN's pixels conserve land
    urban_growth <- landx0 |>
        dplyr::filter(fland == "urban") |>
        dplyr::group_by(cty) |>
        dplyr::mutate(growth = value - sum(value[as.character(yrs) == as.character(year)])) |>
        dplyr::ungroup() |>
        dplyr::select(cty, yrs, growth)

    landx0 <- landx0 |> dplyr::filter(fland %in% pools)

    gaps <- landx0 |>
        dplyr::filter(as.character(yrs) == as.character(year)) |>
        dplyr::group_by(cty) |>
        dplyr::summarise(impact_kha = sum(value, na.rm = TRUE), .groups = "drop") |>
        dplyr::inner_join(avail_cty |> dplyr::mutate(cty = as.character(cty)), by = "cty") |>
        dplyr::mutate(gap_kha = avail_kha - impact_kha)

    if (nrow(gaps) == 0) {
        stop("No countries in common between `landx0` (year ", year, ") and `avail_cty`.")
    }

    # Every country/year gets a row for `pool`, even where IMPACT has none,
    # so the gap is never silently lost
    pool_rows <- tidyr::expand_grid(cty = gaps$cty, fland = pool, yrs = unique(landx0$yrs)) |>
        dplyr::left_join(landx0, by = c("cty", "fland", "yrs")) |>
        dplyr::left_join(gaps[, c("cty", "gap_kha")], by = "cty") |>
        dplyr::left_join(urban_growth, by = c("cty", "yrs")) |>
        dplyr::mutate(shifted = dplyr::coalesce(value, 0) + gap_kha + dplyr::coalesce(growth, 0),
                      value   = pmax(shifted, 0)) |>
        dplyr::select(-growth)

    neg <- pool_rows$shifted < 0
    floored      <- unique(pool_rows$cty[neg])
    floored_base <- unique(pool_rows$cty[neg & as.character(pool_rows$yrs) == as.character(year)])
    gaps$floored <- gaps$cty %in% floored

    if (length(floored_base) > 0) {
        bad <- gaps[gaps$cty %in% floored_base, ]
        bad <- bad[order(bad$gap_kha), ]
        warning(sprintf(
            "IMPACT land exceeds available pixel land by more than its '%s' land in %s in %d countries; '%s' floored at 0 and the totals cannot be matched: %s",
            pool, year, nrow(bad), pool,
            paste0(bad$cty, " (", round(-bad$gap_kha), " kha)", collapse = ", ")
        ), call. = FALSE)
    }
    later <- setdiff(floored, floored_base)
    if (length(later) > 0) {
        warning(sprintf(
            "'%s' would turn negative after %s in %d countries and is floored at 0 in those years, which changes IMPACT's year-on-year totals there: %s",
            pool, year, length(later), paste(sort(later), collapse = ", ")
        ), call. = FALSE)
    }

    big <- gaps[order(-abs(gaps$gap_kha)), ][seq_len(min(5, nrow(gaps))), ]
    message(sprintf(
        "Harmonized '%s' for %d countries to available pixel land (%s); largest shifts: %s",
        pool, nrow(gaps), year,
        paste0(big$cty, " ", sprintf("%+.0f", big$gap_kha), " kha", collapse = ", ")
    ))

    out <- dplyr::bind_rows(
        dplyr::anti_join(landx0, pool_rows, by = c("cty", "fland", "yrs")),
        pool_rows |> dplyr::select(cty, fland, yrs, value)
    ) |>
        dplyr::arrange(cty, fland, yrs)

    attr(out, "harmonization") <- gaps
    out
}
