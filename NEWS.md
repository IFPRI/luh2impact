# luh2impact 4.0.0

* `luh2_bii_coeff_cty_pixel()` now cites the source of the rasters behind
  its shipped tables: Nguyen, Vackarova and Weinzettel (2025), Scientific
  Data 12:1613, <https://doi.org/10.1038/s41597-025-05901-0>, data on
  Figshare <https://doi.org/10.6084/m9.figshare.28303442>.
* New `luh2_fit_land_shares()` estimates, per country, the hectares of
  natural forest, pasture and other land lost per hectare of cropland
  gained, plus income terms, fitting the pools jointly in hectares with the
  land budget imposed (shares sum to -1, income terms to 0, planted forest
  is never displaced by cropland and does not shrink with income). It
  replaces the per-pool log elasticities of `luh2_fit_elasticities()` in
  IMPACT, which did not add up: at 2021 areas Brazil's elasticities removed
  2.26 ha of forest and pasture per hectare of new cropland, and IMPACT's
  residual `other` absorbed the difference. The model has no intercept, so
  that it matches the equation IMPACT projects with.
* `luh2_landuse_elasticities()` fits the shares as well, and
  `luh2_export_elasticities_gdx()` writes them as `LANDSHARE(cty,pool)` and
  `LANDGDP(cty,pool)` when given `shares`. `LANDELAS` is still written for
  comparison.
* `quadprog` added to `Imports`.
* `luh2_harmonize_totals()` adds IMPACT's urban growth since the base year
  back into `other`. LUMEN keeps urban land fixed, so when IMPACT grows
  urban land (`QURBAN`) its five pools shrink while LUMEN's pixels conserve
  land; the gap ended up in LUMEN's `other` and forced spurious transitions
  out of cropland.

* New `luh2_harmonize_totals()` shifts IMPACT's `other` land by a constant per
  country so that the IMPACT pools add up to the available pixel land.
  IMPACT follows FAOSTAT, whose total includes inland water and urban land
  that `avail_kha` excludes, so in many countries IMPACT reported more land
  than the pixels could hold, the IPF could not close, and LUMEN carried the
  shortfall as slack every year. Year-on-year changes are unchanged. Where
  `other` would turn negative it is floored at 0 with a warning.
* `luh2_build_pixels()` calls it before the IPF and attaches the harmonized
  totals to its result as `attr(df, "landx0")`; `luh2gdx()` exports those as
  `impact_total`, so LUMEN's control totals now match the pixel areas.
* Fixed the IPF zeroing every pixel in a country whose pixels held none of a
  pool that IMPACT reported (for example planted forest in Saudi Arabia), or
  where IMPACT had no row for a pool: `0/0` and `NA` spread through the
  rescaling and were then replaced with 0, leaving 53 countries with an
  all-zero baseline. Such pools now stay empty and the rest of the pixel is
  fitted normally.
* The IPF convergence check compared the pixels against every IMPACT year
  instead of 2021, so it never passed and always ran all 20 passes. It now
  uses 2021, and a warning lists any countries still off by more than the
  tolerance after the last pass.
* The IPF gains a fill step. The proportional step can only grow a pool in
  pixels that already hold it, so where LUH2 and IMPACT define pools
  differently (LUH2 natural forest follows potential vegetation, IMPACT
  follows FAO forest; Canada has 647 Mha of the former and 350 Mha of the
  latter) the freed land stayed unassigned: 1.12 billion ha in total, and
  no country converged. Each pass now hands every pixel's free land to the
  pools still short in its country, split by deficit times suitability
  (planted forest uses natural forest suitability). Suitability is
  therefore computed before the IPF. All countries except those IMPACT
  makes infeasible now match their totals to within 1e-6 (1000 ha).
* The IPF runs up to 100 passes and stops early once the total gap stops
  improving, rather than a fixed 20.
* `luh2_harmonize_totals()` warns separately about countries where the
  totals cannot be matched in the base year and countries where `other` is
  only floored in later years.

# luh2impact 3.2.0

* Documentation overhaul ahead of publishing the package. Roxygen markdown is
  now enabled (`Roxygen: list(markdown = TRUE)` in `DESCRIPTION`), so the
  `[function()]` cross-references and backticked code in every help page now
  render as links and code rather than as literal text.
* Added a package overview page (`?luh2impact`) and a README describing both
  pipelines, the required input data, and the known limitations.
* Exported functions are grouped into `pixel pipeline functions`,
  `country pipeline functions` and `output functions` families, so each help
  page links to its neighbours.
* Documented behaviour that was previously only visible in the source: the
  iterative proportional fitting in `luh2_build_pixels()` and its fixed 2021
  control year, the full list of GDX symbols written by `luh2_export_gdx()`
  and `luh2_export_elasticities_gdx()`, the hard-coded band cache and layer
  name in `wdpa_process()`, the South Africa exemption in
  `luh2_merge_planted()`, and the LUH2 epoch assumed by `luh2_suitability()`.
* Corrected `luh2_extract_year()` (its return value documented three of five
  elements), `luh2_plot_results()` (the returned list was named wrongly), and
  `wdpa_process()` (`static_nc` is a file path, not a `SpatRaster`).
* `DESCRIPTION`: added `stats` and `utils` to `Imports`, declared
  `R (>= 4.1)`, added `URL` and `BugReports`, and dropped `LazyData`, which
  the package has no `data/` directory for.

# luh2impact 3.1.1

* `luh2_bii_coeff_cty_pixel()` now defaults to a BII coefficient table built
  from Nguyen's `Landuse_Fraction` rasters, which are co-registered with the
  BII raster, instead of the earlier table built from the 500 m HHLU raster
  through a custom cross-resolution alignment. The two agree to correlations
  above 0.9999 on every pool. Both tables ship under `inst/extdata` and
  either can be passed to `pixel_csv`.

# luh2impact 3.1.0

* Added `luh2_bii_coeff_cty_pixel()`, giving country-specific BII
  coefficients for all six land pools from pixel imagery, as an alternative
  to the literature-based `luh2_bii_coeff_cty()`.

# luh2impact 3.0.0

* Added the country-level FAOSTAT pipeline feeding IMPACT directly, rather
  than only the LUMEN pixel downscaler: `luh2_load_faoland()`,
  `luh2_compute_gdppc()`, `luh2_fit_elasticities()`,
  `luh2_export_elasticities_gdx()` and the `luh2_landuse_elasticities()`
  wrapper.
* Added protected area support through `wdpa_process()` and
  `luh2_pa_area_cty()`, written as an aggregate `LANDPA00` floor rather than
  as a land cover pool, and carried into the pixel table as `pa_area`.
* Added urban land as a fixed baseline pool via `luh2_urban_area_cty()`.
* Added `luh2_natfor_primary_share_cty()` and `luh2_bii_coeff_cty()` for
  country-level biodiversity intactness coefficients.
* Added `luh2_plot_elasticities()` and `luh2_plot_bii()`.

# luh2impact 2.2.0

* Added `luh2_suitability()`, a long-run mean share per pool used to weight
  reallocation, and exported it to LUMEN as the `suit` parameter.

# luh2impact 2.1.0

* Refinements to `luh2_plot_results()`, `luh2_pool_trend()` and
  `luh2_merge_planted()`.

# luh2impact 2.0.0

* `luh2_build_pixels()` now reconciles pixel areas to the IMPACT country
  totals by iterative proportional fitting, and computes per-country
  allocation weights for crop, natural forest, other land, pasture and
  planted forest.

# luh2impact 1.0.0

* First release: the LUH2 to LUMEN pixel pipeline.
