# Data

## `drc_annual.csv`

| Column | Description | Source |
|---|---|---|
| `year` | Calendar year | |
| `population` | Total population | World Bank, World Development Indicators, SP.POP.TOTL |
| `births` | Births per year, rounded to 10,000 | Consistent with World Bank birth rate (SP.DYN.CBRT.IN) times population |
| `cases_compiled` | Notified cases, initial compilation by the authors | Routine data of the National Malaria Control Programme |
| `cases_who` | Confirmed cases, 2015-2024 | WHO, World Malaria Report 2025, Annex 4-J |
| `cases_pmi` | Confirmed cases, 2015 and 2018 | U.S. President's Malaria Initiative, Malaria Operational Plan FY 2020 (2015) and Malaria Profile FY 2024 (2018) |

The main analysis uses `cases_who` for 2015-2024 and `cases_compiled` for 2008-2014. In `cases_compiled`, the values of 2015 and 2018 are equal to the numbers of patients **tested** in the programme data, not to numbers of cases.

## `drc_surveys.csv`

| Column | Description |
|---|---|
| `survey` | Household survey |
| `model_time` | Time at which the survey is compared with the model |
| `itn_under5_pct` | Children under five who slept under an ITN the previous night (%) |
| `itn_population_pct` | Household population who slept under an ITN the previous night (%) |
| `rdt_children_pct` | Prevalence by rapid test in children aged 6-59 months (%) |

Sources: DHS 2007, MICS 2010, DHS 2013-14, MICS 2017-18 and DHS 2023-24 (key indicators report); values for the MICS surveys and for DHS 2007 were taken from the PMI Malaria Operational Plans FY 2012 and FY 2020 and the PMI Malaria Profile FY 2024.

Where the population value is missing, the code uses 0.92 times the value for children under five. Prevalence in all ages is set to 32% in 2013-14 (PCR: 30.3% in adults, Deutsch-Feldman et al. 2020; 34.1% in children aged 6-59 months, DHS 2013-14) and follows the relative change of `rdt_children_pct` afterwards.

Individual survey records are not redistributed here. They can be requested from https://dhsprogram.com and https://mics.unicef.org.
