#' Fit land-budget-consistent cropland displacement shares
#'
#' Estimates, per country, how many hectares of each non-crop pool are lost
#' per hectare of cropland gained, and how income shifts land between the
#' non-crop pools. Unlike [luh2_fit_elasticities()], which fits each pool on
#' its own in logs, the pools are fitted jointly in hectares with the land
#' budget imposed, so every hectare of new cropland comes from exactly one
#' hectare of other land.
#'
#' @details
#' For each country the model is, for `p` in `natfor`, `past`, `other` and
#' `plant`,
#' \deqn{\Delta L_{p,t} = s_p \, \Delta C_t + g_p \, \Delta \ln y_t}
#' where `\Delta` is the year-on-year change, `L` and `C` are pool and
#' cropland areas in 1000 ha and `y` is GDP per capita. There is no
#' intercept, so that the fitted equation is the one IMPACT projects with
#' (`QNONCROP`, `QPLANTFOR`): \eqn{L_p = L_{p,0} + s_p (C - C_0) + g_p \ln(y / y_0)}.
#'
#' The four equations are fitted together by constrained least squares
#' ([quadprog::solve.QP()]) subject to:
#' \itemize{
#'   \item \eqn{s_{natfor} + s_{past} + s_{other} = -1} and each of them
#'     between -1 and 0: new cropland takes land from these pools and never
#'     creates any.
#'   \item \eqn{s_{plant} = 0}: cropland does not take planted forest.
#'   \item \eqn{\sum_p g_p = 0}: income moves land between non-crop pools
#'     but does not create or destroy it.
#'   \item \eqn{g_{plant} \ge 0}: planted forest does not shrink with income.
#' }
#' `other` is taken as land area minus the four other pools, so the
#' accounting identity holds exactly in the data. Interior gaps are
#' linearly interpolated as in [luh2_fit_elasticities()].
#'
#' Countries with fewer than `min_obs` complete observations, no cropland
#' variation, or a failed fit fall back to displacement in proportion to
#' their `base_year` non-crop land (`natfor`, `past`, `other`) and no income
#' effect, flagged accordingly.
#'
#' FAOSTAT annual land series are largely interpolated between survey years
#' (almost all natural forest series are piecewise linear), so each fit
#' effectively rests on a few segments. The estimates are associations
#' within a country's history, not causal effects, and are not accompanied
#' by standard errors for that reason; `r2` is reported as a descriptive fit
#' measure only.
#'
#' @param faoland A data frame returned by [luh2_load_faoland()].
#' @param gdppc A data frame returned by [luh2_compute_gdppc()].
#' @param year_max Integer. Latest year to include. Default `2023`.
#' @param min_obs Integer. Minimum number of complete annual changes needed
#'   to fit a country. Default `10`.
#' @param base_year Integer. Year whose non-crop land composition is used
#'   for the fallback shares. Default `2021`.
#'
#' @return A data frame with one row per country and pool (`natfor`,
#'   `past`, `other`, `plant`): `share` (1000 ha of the pool per 1000 ha of
#'   cropland gained, \eqn{\le 0}), `gdp` (1000 ha per unit change in log
#'   GDP per capita), `r2` (share of the pool's variance explained, `NA` for
#'   fallback rows), `n_obs` and `flag` (`ok`, `insufficient_obs`,
#'   `no_crop_change` or `fit_failed`).
#' @family country pipeline functions
#' @author Abhijeet Mishra, Claude Code
#' @examples
#' \dontrun{
#' shares <- luh2_fit_land_shares(faoland, gdppc)
#' shares[shares$cty == "BRA", ]
#' }
#' @export
luh2_fit_land_shares <- function(faoland, gdppc, year_max = 2023, min_obs = 10, base_year = 2021) {
    pools  <- c("natfor", "past", "other", "plant")
    displ  <- c("natfor", "past", "other")

    df <- rbind(faoland, gdppc)
    df <- df[df$year %in% intersect(unique(faoland$year), unique(gdppc$year)) & df$year <= year_max, ]

    wide <- df |>
        dplyr::select(cty, item, year, value) |>
        tidyr::pivot_wider(names_from = item, values_from = value) |>
        dplyr::arrange(cty, year) |>
        dplyr::group_by(cty) |>
        tidyr::complete(year = seq(min(year), max(year))) |>
        dplyr::mutate(dplyr::across(c(land, crop, natfor, past, plant, gdppc), .luh2_approx_na)) |>
        dplyr::ungroup()

    # Other land as the residual, so the budget identity holds exactly
    wide$plant[is.na(wide$plant)] <- 0
    wide$other <- wide$land - wide$crop - wide$natfor - wide$past - wide$plant

    base <- faoland[faoland$year == base_year & faoland$item %in% displ, c("cty", "item", "value")]

    fallback <- function(cty, n_obs, flag) {
        b <- base[base$cty == cty, ]
        tot <- sum(b$value, na.rm = TRUE)
        s <- vapply(displ, function(p) {
            v <- b$value[b$item == p]
            if (length(v) == 0 || is.na(v) || tot <= 0) 0 else -v / tot
        }, numeric(1))
        if (tot <= 0) s["other"] <- -1
        data.frame(cty = cty, pool = pools, share = c(s, plant = 0), gdp = 0,
                   r2 = NA_real_, n_obs = n_obs, flag = flag)
    }

    fit_one <- function(d, cty) {
        d <- d |>
            dplyr::mutate(dC = c(NA, diff(crop)), dz = c(NA, diff(log(ifelse(gdppc <= 0, NA, gdppc)))),
                          dplyr::across(dplyr::all_of(pools), \(x) c(NA, diff(x)), .names = "d_{.col}")) |>
            dplyr::select(dC, dz, dplyr::starts_with("d_")) |>
            tidyr::drop_na()
        n <- nrow(d)
        if (n < min_obs) return(fallback(cty, n, "insufficient_obs"))
        sC <- stats::sd(d$dC); sz <- stats::sd(d$dz)
        if (!is.finite(sC) || sC == 0) return(fallback(cty, n, "no_crop_change"))
        if (!is.finite(sz) || sz == 0) sz <- 1

        # Standardise regressors for conditioning; constraints are rescaled to match
        x1 <- d$dC / sC; x2 <- d$dz / sz
        Y  <- as.matrix(d[, paste0("d_", pools)])

        # Parameter order: (s_natfor, g_natfor, s_past, g_past, s_other, g_other, g_plant)
        XtX <- matrix(c(sum(x1^2), sum(x1 * x2), sum(x1 * x2), sum(x2^2)), 2)
        D <- matrix(0, 7, 7); dv <- numeric(7)
        for (k in 1:3) {
            idx <- (2 * k - 1):(2 * k)
            D[idx, idx] <- XtX
            dv[idx] <- c(sum(x1 * Y[, k]), sum(x2 * Y[, k]))
        }
        D[7, 7] <- sum(x2^2); dv[7] <- sum(x2 * Y[, 4])
        D <- D + diag(1e-9 * max(diag(D)), 7)

        A <- cbind(
            c(1, 0, 1, 0, 1, 0, 0),     # sum of shares = -sC (i.e. -1 in hectares)
            c(0, 1, 0, 1, 0, 1, 1),     # sum of income terms = 0
            c(-1, 0, 0, 0, 0, 0, 0),    # shares <= 0
            c(0, 0, -1, 0, 0, 0, 0),
            c(0, 0, 0, 0, -1, 0, 0),
            c(0, 0, 0, 0, 0, 0, 1)      # g_plant >= 0
        )
        b0 <- c(-sC, 0, 0, 0, 0, 0)

        sol <- tryCatch(quadprog::solve.QP(D, dv, A, b0, meq = 2)$solution, error = \(e) NULL)
        if (is.null(sol)) return(fallback(cty, n, "fit_failed"))

        # Zero out solver residue at the bounds
        share <- c(sol[c(1, 3, 5)] / sC, 0)
        gdp   <- c(sol[c(2, 4, 6)], sol[7]) / sz
        share[abs(share) < 1e-9] <- 0
        gdp[abs(gdp) < 1e-9 * max(1, abs(gdp))] <- 0
        pred  <- cbind(sapply(1:3, \(k) share[k] * d$dC + gdp[k] * d$dz), gdp[4] * d$dz)
        r2 <- vapply(1:4, \(k) {
            tss <- sum((Y[, k] - mean(Y[, k]))^2)
            if (tss > 0) 1 - sum((Y[, k] - pred[, k])^2) / tss else NA_real_
        }, numeric(1))

        data.frame(cty = cty, pool = pools, share = share, gdp = gdp, r2 = r2, n_obs = n, flag = "ok")
    }

    wide |>
        dplyr::group_by(cty) |>
        dplyr::group_map(\(d, g) fit_one(d, as.character(g$cty))) |>
        dplyr::bind_rows()
}
