#' Run the full FAOSTAT land use elasticity pipeline
#'
#' Convenience wrapper that loads FAOSTAT land use and GDP per capita data,
#' fits per-country land use elasticities, optionally adds urban land,
#' protected area and biodiversity coefficients, and writes the IMPACT input
#' GDX. Each step is also exported and can be run on its own.
#'
#' @details
#' Only the elasticity core is mandatory. The optional pieces switch on when
#' their inputs are supplied:
#' \itemize{
#'   \item Urban land (`item = "urban"` in `LAND00`, via
#'     [luh2_urban_area_cty()]) is added when `states_nc` is given. It is a
#'     fixed baseline cover and gets no fitted elasticity.
#'   \item Protected area is written as an aggregate `LANDPA00(cty)` floor,
#'     not as a `LAND00` item, because it is not a land cover of its own -
#'     it overlays `natfor`, `past` and `other`. Supply either `pa_tif`
#'     (fast, via [luh2_pa_area_cty()]) or `gdb_path` (slow, via
#'     [wdpa_process()]); `pa_tif` wins if both are given.
#'   \item BII coefficients (`BII_COEFF(cty,fland)`) are always computed and
#'     written, since [luh2_bii_coeff_cty()] needs only `fao_land_csv` and
#'     `sets_xlsx`, which are required anyway. Supply `bii_pixel_csv` to use
#'     the imagery-derived coefficients from [luh2_bii_coeff_cty_pixel()]
#'     instead.
#' }
#' Inputs are validated before any of the slow steps run: `cty_shp` is
#' required whenever `pa_tif`, `gdb_path` or `states_nc` is supplied, and
#' `static_nc` whenever `states_nc` or a bare `gdb_path` is.
#'
#' @inheritParams luh2_load_faoland
#' @inheritParams luh2_compute_gdppc
#' @param output_gdx Path to write the output GDX file.
#' @param plot_dir Optional directory to save the elasticity distribution
#'   plots. If `NULL` (default), no plots are produced.
#' @param region_map_xlsx,region Passed to [luh2_plot_elasticities()].
#' @param year_max Integer. Latest year to include when fitting.
#'   Default `2023`.
#' @param base_year Integer. Year used for the baseline land areas in the
#'   GDX. Default `2021`.
#' @param min_obs Integer. Minimum observations required per country
#'   regression. Default `10`.
#' @param pa_tif Optional path to an already-processed WDPA raster (km^2 per
#'   pixel, the output of `wdpa_process(..., output = "pixel")`). Requires
#'   `cty_shp`. Takes precedence over `gdb_path`. Default `NULL`.
#' @param gdb_path Optional path to the WDPA geodatabase (`.gdb` folder),
#'   used only when `pa_tif` is not supplied. Requires `static_nc` and
#'   `cty_shp`, and is considerably slower. Default `NULL`.
#' @param states_nc Optional path to the LUH2 `states.nc` file. Requires
#'   `static_nc` and `cty_shp`. When supplied, urban area is added to
#'   `LAND00`. Default `NULL`.
#' @param static_nc Path to the LUH2 `staticData_quarterdeg.nc` file.
#'   Required when `states_nc`, or `gdb_path` without `pa_tif`, is supplied.
#' @param cty_shp Path to the IMPACT regions shapefile. Required when
#'   `pa_tif`, `gdb_path` or `states_nc` is supplied.
#' @param wdpa_year Integer. Only PAs designated by this year are included
#'   when processing from `gdb_path` (see [wdpa_process()]). Default `2021`.
#' @param urban_year Integer. Year for the urban area aggregation. Defaults
#'   to `base_year` when `NULL`.
#' @param bii_year Integer. Year used for the `natfor` primary-forest share
#'   (see [luh2_bii_coeff_cty()]). Defaults to `base_year` when `NULL`, and
#'   is ignored when `bii_pixel_csv` is supplied.
#' @param bii_pixel_csv Optional path to a pixel-derived BII coefficient CSV
#'   (see [luh2_bii_coeff_cty_pixel()]). When supplied, `BII_COEFF` is built
#'   from that imagery-derived table instead of the literature-based
#'   [luh2_bii_coeff_cty()]. The table shipped with the package is at
#'   `system.file("extdata", "pixel_bii_coeff_fraction_r090.csv", package = "luh2impact")`.
#'   Default `NULL`.
#'
#' @return Invisibly, a list with `results` (the elasticity estimates from
#'   [luh2_fit_elasticities()]), `shares` (the displacement shares from
#'   [luh2_fit_land_shares()], written as `LANDSHARE` and `LANDGDP`) and
#'   `output_gdx` (the path written).
#' @section Requirements:
#' Needs the `gamstransfer` package, which is shipped with GAMS rather than
#' installed from CRAN.
#' @family country pipeline functions
#' @author Abhijeet Mishra, Claude Code
#' @examples
#' \dontrun{
#' luh2_landuse_elasticities(
#'     fao_land_csv        = "data/FAOSTAT/Inputs_LandUse_E_All_Data_(Normalized).csv",
#'     sets_xlsx           = "data/IMPACT/Sets.xlsx",
#'     ssp_gdx             = "data/SSP/ssp.gdx",
#'     fao_country_map_csv = "data/FAOSTAT/country_codes.csv",
#'     wb_gdppc_csv        = "data/WorldBank/API_NY.GDP.PCAP.PP.CD.csv",
#'     output_gdx          = "outputs/landuse.gdx",
#'     states_nc           = "data/LUH2/states.nc",
#'     static_nc           = "data/LUH2/staticData_quarterdeg.nc",
#'     cty_shp             = "data/IMPACT/impact_regions.shp",
#'     pa_tif              = "data/WDPA/pa_area_km2.tif"
#' )
#' }
#' @export
luh2_landuse_elasticities <- function(fao_land_csv, sets_xlsx, ssp_gdx, fao_country_map_csv, wb_gdppc_csv,
                                      output_gdx, ssp = "SSP2", year_min = 1995, year_max = 2023,
                                      base_year = 2021, min_obs = 10,
                                      plot_dir = NULL, region_map_xlsx = NULL, region = "WLD",
                                      pa_tif = NULL, gdb_path = NULL,
                                      states_nc = NULL, static_nc = NULL, cty_shp = NULL,
                                      wdpa_year = 2021, urban_year = NULL, bii_year = NULL,
                                      bii_pixel_csv = NULL) {

    if ((!is.null(pa_tif) || !is.null(gdb_path) || !is.null(states_nc)) && is.null(cty_shp)) {
        stop("cty_shp is required when pa_tif, gdb_path, or states_nc is supplied")
    }
    if (is.null(pa_tif) && !is.null(gdb_path) && is.null(static_nc)) {
        stop("static_nc is required when gdb_path is supplied without pa_tif")
    }
    if (!is.null(states_nc) && is.null(static_nc)) {
        stop("static_nc is required when states_nc is supplied")
    }

    message("Loading FAOSTAT land use data...")
    faoland <- luh2_load_faoland(fao_land_csv, sets_xlsx, year_min = year_min)

    message("Computing GDP per capita by IMPACT country...")
    gdppc <- luh2_compute_gdppc(ssp_gdx, fao_country_map_csv, sets_xlsx, wb_gdppc_csv,
                                ssp = ssp, year_min = year_min, year_max = year_max)

    message("Fitting land-use elasticities...")
    fit <- luh2_fit_elasticities(faoland, gdppc, year_max = year_max, min_obs = min_obs)

    message("Fitting land-budget-consistent displacement shares...")
    shares <- luh2_fit_land_shares(faoland, gdppc, year_max = year_max, min_obs = min_obs,
                                   base_year = base_year)

    if (!is.null(plot_dir)) {
        message("Plotting elasticities...")
        luh2_plot_elasticities(fit$results, region_map_xlsx = region_map_xlsx, region = region, output_dir = plot_dir)
    }

    pa00 <- NULL

    if (!is.null(pa_tif)) {
        message("Aggregating pre-processed WDPA raster to IMPACT country level...")
        pa00 <- luh2_pa_area_cty(pa_tif, cty_shp)
    } else if (!is.null(gdb_path)) {
        message("Processing WDPA protected areas...")
        pa_cty <- wdpa_process(gdb_path, static_nc, output = "cty", cty_shp = cty_shp, year = wdpa_year)
        pa00 <- data.frame(cty = pa_cty$cty, value = pa_cty$pa_area_km2 * 100 / 1000)
    }

    extra_land00 <- NULL

    if (!is.null(states_nc)) {
        message("Computing urban area by IMPACT country...")
        urban_cty <- luh2_urban_area_cty(states_nc, static_nc, cty_shp,
                                         year = if (is.null(urban_year)) base_year else urban_year)
        extra_land00 <- rbind(extra_land00,
                              data.frame(cty = urban_cty$cty, item = "urban", value = urban_cty$value))
    }

    if (!is.null(bii_pixel_csv)) {
        message("Computing BII coefficients from pixel imagery (", bii_pixel_csv, ")...")
        bii_coeff <- luh2_bii_coeff_cty_pixel(bii_pixel_csv)
    } else {
        message("Computing BII coefficients...")
        bii_coeff <- luh2_bii_coeff_cty(fao_land_csv, sets_xlsx,
                                        year = if (is.null(bii_year)) base_year else bii_year)
    }

    message("Exporting GDX to ", output_gdx, "...")
    luh2_export_elasticities_gdx(fit$results, faoland, output_gdx, base_year = base_year,
                                 extra_land00 = extra_land00, pa00 = pa00, bii_coeff = bii_coeff,
                                 shares = shares)

    message("Done.")
    invisible(list(results = fit$results, shares = shares, output_gdx = output_gdx))
}
