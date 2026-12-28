# Temperature, reinfection and periodic tuberculosis dynamics

## Current analysis (2010–2024)

Run `tb_climate` in this directory in MATLAB (tested in R2024b Update 10 with base MATLAB). Figures, 300 dpi EPS and lossless PNG copies, scalable versions and CSV tables are written to results. An optional destination may be passed as `tb_climate('other_results')`. Use Times New Roman to match the raster figure typography. No network access is used by MATLAB.

### Data

`climate_panel.csv` has 75 country-years, each containing a WHO annual TB incidence estimate per 100,000 and twelve mean monthly 2 m air temperatures in degrees Celsius. The order of country_id is 1 India, 2 Indonesia, 3 Philippines, 4 South Africa and 5 Brazil. The 900 monthly values are national land averages weighted by latitude. They are not population-weighted individual exposures.

- WHO via World Bank [SH.TBS.INCD](https://data.worldbank.org/indicator/SH.TBS.INCD), CC BY 4.0, five-country subset. See source notes below.
- Contains modified Copernicus Climate Change Service information (2026), with major processing by Our World in Data. [Average monthly surface temperature](https://ourworldindata.org/grapher/average-monthly-surface-temperature), from [ERA5 monthly averaged data on single levels](https://doi.org/10.24381/cds.f17050d7). The series was filtered to the five countries and reshaped by calendar year. See the linked provider for data terms. Neither the European Commission nor ECMWF is responsible for any use of these data.

`python climate_extract.py` retrieves temperatures, joins them to the included five_countries.csv and creates new_panel.csv. For an archived source, use `python climate_extract.py temperature.csv new_panel.csv`. The source series can change. The original temperature download SHA-256 was 63756df52b9a61a63f92740199b42906a9d6b99a2a0fda67d65fe75f721ff8e2. The included panel SHA-256 with LF newlines is ef7a792a4182dd05ff97b57bbbe97f07f9ec8077e2f82611b73d95457d04f67d.

### Calculations

The historical fit uses each recorded month and a secular trend. The bifurcation calculation freezes the trend and repeats the first harmonic of the calendar-month means. The periodic basic reproduction number, the critical reinfection coefficient and the direction belong to this reference system. Extrapolating them to national dynamics is unsupported. No individual data or private manuscripts are included.

- `profiles.csv` contains 450 conditional fits. The direction column uses the strict inequality q > qcrit. The chosen discrete grid and continuous parameter bounds are sensitivity assumptions. The algorithm uses multiple starts and does not guarantee global minima.
- `country_fits.csv` and `country_series.csv` give full-period results. The restricted grid uses q = 0.007, 0.0105 or 0.015. Larger q values are stress tests. Rmid uses a fixed midpoint contact level and the seasonal climatology.
- `sensitivity.csv` scenario 1 trains on 2010–2021, with 2022–2024 conditional predictions using observed temperatures. Scenario 2 increases the midpoint contact bound from 65 to 90 and uses all years. Group 1 is the restricted grid, 2 is restricted with zero temperature effect, 3 and 4 are the expanded forward and backward sets. In scenario 1 those directional group labels use the fixed full-period climate reference. The held-out comparison of groups 1 and 2 uses training-period centering and no held-out incidence for estimation. `heldout.csv` lists the predictions and estimates.
- `climatology.csv` gives amplitudes, phases and periodic thresholds. `climate_fold.csv`, `climate_orbits.csv`, `climate_branch.csv` and `shift.csv` describe a separate reduced-model experiment with the Indian annual temperature harmonic. The large latent fraction in this example and omission of rapid primary progression make it unsuitable as an estimate of national TB dynamics.
- The figures in manuscript order have stems Temp1, Temp4, Temp5, Temp6, Temp2 and Temp3. All numerical checks use floating-point arithmetic. The analytic bounds in the paper are independent of the fitted parameters.

## Earlier calculation without observed temperature

The MATLAB calculations examine branch direction, local coexistence and the limitations of using a single annual incidence value. No country is assigned a bifurcation regime. No patient data are included.

## Reproduce

Open this folder in MATLAB and run `tb_evidence`. The function uses base MATLAB (tested with R2024b Update 10) and reads `five_countries.csv` locally. Times New Roman should be installed for matching figure labels. An optional output folder can be supplied as `tb_evidence('results2')`. No random draws or network calls are made by the MATLAB program.

The output directory contains five paired figures in 300 dpi EPS and PNG, with additional vector EPS and PDF versions. The vector driver may map Times New Roman to the standard PostScript Times family. The numbered raster EPS files retain the MATLAB rendering. Figure 1 shows the relative timing of the two exposures. Figure 2 shows the reduced model's branch and two periodic solutions. Figure 3 shows an above-threshold seasonal wave with rapid primary progression. Figure 4 pairs annual totals with two model scenarios. Figure 5 uses two initial states for 2,500 days. The manuscript presents the figures in numerical order.

The program writes the following tables.

- `thresholds.csv` gives set (1 for T, 2 for G), rapid primary fraction, transmission threshold, critical q, projected coefficient and mode error.
- `timing.csv` and `weights.csv` describe the change in direction with phase for set T with p = 0 and q = k(d+k)/(mu*d).
- `branch.csv` contains annual points of set G at p = 0, q = 0.015, with I(0) in fractions. R is the mean transmission coefficient divided by the critical coefficient. The last columns give the two multiplier moduli, return error and minimum compartment fraction on the sampled mesh.
- `checks.csv` reports the estimated fold, test ratio, solutions at that ratio, leading multiplier moduli and numerical checks. The refinement statistic compares selected values at two solver tolerances and meshes. It includes a floor of 1e-8 on the relative-error denominator.
- `waves_G.csv` starts on each computed periodic orbit. `initial.csv` starts away from the periodic orbits at (L,I) = (0.02,0.0001) and (0.95,0.012). `returns.csv` samples the latter initial states once per year over a long numerical integration used to check slow decay. These are mathematical diagnostics, not forecasts.
- `waves_T.csv` and `scenario_T.csv` give the trajectory after spin-up for set T with p = 0.05 and q = 0.0105. A model year has 365 days.
- `pairs.csv` indexes the five countries in the order of the CSV columns. Each row matches one 2024 annual rate by varying transmission for a specified q in the p = 0 reduction. The model flow is d times mean infectious fraction times 100,000. Some matched solutions are saddles. These computations do not fit the national time series.

## Data and attribution

`five_countries.csv` is a reshaped subset of World Health Organization, Global Tuberculosis Report estimates distributed in World Bank World Development Indicators, [SH.TBS.INCD](https://data.worldbank.org/indicator/SH.TBS.INCD), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [definition](https://databank.worldbank.org/metadataglossary/world-development-indicators/series/SH.TBS.INCD) covers new and relapse TB of all forms including people living with HIV, per 100,000 population per year. The columns are year, India, Indonesia, Philippines, South Africa and Brazil. All 125 annual estimates for 2000–2024 are present. No smoothing or imputation was applied. The estimates may be revised by the source. The data providers do not endorse the model.

Run `python extract.py` with Python 3 to retrieve a new comparison file from the [bulk CSV endpoint](https://api.worldbank.org/v2/en/indicator/SH.TBS.INCD?downloadformat=csv), or `python extract.py input.zip new_estimates.csv` for an existing archive. The paper uses the included snapshot. The source archive SHA-256 is `2412b19cdf158544ca059bc69a7af27d7840bd611f4656ccfa1bd7c802b9dbc1`. The subset SHA-256 with LF line endings is `7c1e7ddc051f10fd4a27736bbe55b674b2e793e95aa9cb58b1aa9b49d23d181e`.

## Parameter sources and limitations

- [Tedijanto et al. (2018), Table 1 and Figs. 2 and 4](https://doi.org/10.1097/EDE.0000000000000877) motivate T. The removal rate combines treatment initiation and spontaneous cure. The assumed immediate repeat-exposure coefficient is 0.05 times 0.21.
- [Gomes et al. (2007), Table 1](https://doi.org/10.1016/j.jtbi.2007.06.005) motivate G. The proxy 0.05 times 0.25 combines the rapid progression fraction and partial susceptibility in an instantaneous approximation.
- [Andrews et al. (2012)](https://doi.org/10.1093/cid/cir951) report a pooled adjusted incidence rate ratio of 0.21 (95% CI 0.14–0.30). The alternative q = 0.015 uses 0.05 times 0.30 as a sensitivity value. This does not estimate q or identify an interval for q.

The periodic model collapses early stages, returns people leaving infectious disease to susceptibility, and omits TB mortality and relapse. Only transmission and the effective repeat exposure coefficient are seasonally forced. The p = 0 cases deliberately remove rapid primary progression while holding q fixed. The example with a backward branch has an unusually large latent fraction. It is a sensitivity experiment, not evidence of national bistability.
