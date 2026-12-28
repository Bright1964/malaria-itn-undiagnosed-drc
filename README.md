# Insecticide-treated nets, undiagnosed infections and malaria transmission in the DRC

Data and R code for the manuscript *Modelling the Impact of Insecticide-Treated Nets and Undiagnosed Infections on Malaria Transmission in the Democratic Republic of the Congo*.

The code fits a host-vector model with diagnosed and undiagnosed infections, coupled to an imitation dynamic for the use of insecticide-treated nets (ITNs). The model is fitted jointly to notified cases (2008-2024), five surveys of ITN use and three surveys of infection prevalence, with an ensemble Kalman smoother (ES-MDA, 600 members, 8 passes).

## Contents

| Path | Content |
|---|---|
| `R/malaria_esmda.R` | Model, estimation, out-of-sample test, scenarios, sensitivity analysis and figures |
| `R/robustness.R` | Estimation under 24 other sets of assumptions and tests on simulated data (Appendix E) |
| `R/robustness_tables.R` | LaTeX rows of the tables of Appendix E |
| `data/drc_annual.csv` | Population, births and notified cases by year |
| `data/drc_surveys.csv` | ITN use and prevalence from household surveys |
| `data/README.md` | Description of the variables and sources |
| `results/` | Numerical results quoted in the manuscript |
| `figures/` | Figures 2 to 6 (vector PDF and 600 dpi PNG) |

## How to run

R (version 4.4.1 was used) with `ggplot2` and `patchwork`:

```r
install.packages(c("ggplot2", "patchwork"))
```

In RStudio, open `malaria-itn-undiagnosed-drc.Rproj`, open `R/malaria_esmda.R` and click **Source**. From a terminal, in the project folder:

```
Rscript R/malaria_esmda.R
```

A run takes one to two minutes. The random seed is fixed, so the results are those of the manuscript.

## Parameters

All rates in the code are entered per day (`per_day` in `R/malaria_esmda.R`), as in Table 1 of the manuscript. The model is integrated with time in years, so they are multiplied by 365 when the script starts.

The imitation rate (`kappa = 0.0009` per day) and the sensitivity to prevalence (`omega = 10`) come from Laxmi, Ngonghala and Bhattacharyya (2022), *Royal Society Open Science* 9:220685, https://doi.org/10.1098/rsos.220685. The value fitted to the DRC by Laxmi et al. (2025), *BMC Infectious Diseases* 25:1707, https://doi.org/10.1186/s12879-025-12066-z, is tested in `R/robustness.R`.

## Sensitivity to the case data

```
Rscript R/malaria_esmda.R pmi out=results_pmi nofig
Rscript R/malaria_esmda.R raw out=results_raw nofig
Rscript R/malaria_esmda.R seed=1 out=results_seed1 nofig
```

`pmi` and `raw` replace the main case series by the two alternatives described in `data/README.md`.

## Robustness analyses

```
Rscript R/robustness.R cores=6
Rscript R/robustness_tables.R
```

The first script needs about 20 minutes on 6 cores and writes `results/robustness_variants.csv` and `results/robustness_synthetic.csv`. Run one part only with `variants` or `synthetic`.

## License

The code is released under the MIT License (see `LICENSE`). The data were compiled from the sources listed in `data/README.md` and remain subject to the terms of those sources, which should be cited when the data are reused.
