# Crop canopy performance after a change of operator

Aggregate replication data for *Does crop canopy performance follow the operator? Evidence from 20,618 field transfers in Denmark, Estonia and Czechia* by Wenzhe Dai.

This repository covers the three-country transfer analysis. The study relates the change in a field's relative canopy index to the performance gap between the incoming and outgoing farms. A slope describes an association. The outcome is a satellite index, and the inspection exercise is retrospective.

## Recalculate the results

Download the repository, extract it and run `python replicate.py` in the extracted directory. The check uses Python 3.9 or newer, reads local CSV files and requires no third-party packages. It checks sample totals, the main and matched-season estimates and intervals, heterogeneity, inspection gains and simulation means.

The primary sample contains 20,618 changes on 19,701 fields in 10,056 transactions. A change is a field and transfer year within one country. A transaction groups changes between one outgoing and incoming operator in a country and year. The separate inspection exercise covers 61,464 test events. The 10% and 20% budgets refer to the same events.

| Country | Primary events | Slope (95% CI) | Matched events | Extra detections per 100 visits at 10% coverage (95% CI) |
| --- | ---: | ---: | ---: | ---: |
| DK · Denmark | 11,055 | 0.74 (0.66 to 0.83) | 5,917 | 3.1 (1.1 to 5.1) |
| EE · Estonia | 2,218 | 0.75 (0.54 to 0.95) | 1,198 | 6.2 (−0.2 to 11.9) |
| CZ · Czechia | 7,345 | 0.52 (0.44 to 0.61) | 4,342 | 3.6 (1.5 to 5.8) |

## Files and units

- `sample_counts.csv` gives counts by country. An event can contribute a same-crop comparison and a different-crop comparison. Subtract `both` once to count distinct events.
- `transfer_sums.csv` gives the cross-products for the main estimator. After removing the means within country, transfer year and split, let a and b be the farm gaps measured on separate sets of fields and seasons, and y the field change, all in percentage points. Divide the sum of (a + b)y by the sum of 2ab. The uncorrected denominator sums a² + b². The three ss columns sum squared scores after grouping by outgoing operator, incoming operator or ordered pair. The script reproduces the two-way clustered intervals. The final two columns give the original estimates and standard errors used in Cochran's Q.
- `early_history.csv` reports the subset using only farm records through T−3, where T is the first season under the new operator. Intervals use dyadic clustering.
- `matched_seasons.csv` gives cross-products for the post hoc comparison of seasons T and T+1. It matches the event, pre-transfer season and split. The difference row stores the second slope minus the first with denominator one. The paired interval uses the difference in influence scores. The ss terms sum squared influence scores by operator in either role, unordered operator pair and event.
- `inspection.csv` gives visits and low-performing fields detected. Low performance means the lowest fifth within each country and year. Model A uses field records. B adds the outgoing farm's history and C adds the incoming farm's history to B. The gain is 100 times the difference between the C and B hit rates per visit. Its interval comes from 2,000 bootstrap samples of incoming operators. The aggregate table does not regenerate bootstrap draws or refit the models.
- `event_study.csv` gives coefficients by season relative to T. The reference season is −1. `binned.csv` gives group means for the measured gap and field change in percentage points, with bounds. The groups cover changes, fields with stable operators and fields retained by the outgoing operator. `robustness.csv` gives country estimates under alternative specifications. In these files cc denotes the country, theta the slope, se its standard error and lo and hi the interval limits.
- `simulation.csv` contains 24 simulation runs. Mean bias compares each fitted estimate with its noise-free benchmark.

## Scope and precision

The shared country inputs were rounded for release. The original pooled analysis applied percentile limits to the combined panel before forming gap measures. Combining the country-level replication inputs retains the national preprocessing. The two calculations yield 0.6417 and 0.6399, respectively. Both give 0.64 (95% CI 0.58 to 0.70) at the precision reported in the manuscript. The pooled row overlaps the three country rows.

The optional `build_tables.py` script shows how the public summaries were calculated or selected from the separate study archive. With that archive, NumPy and pandas, run `python build_tables.py code_and_data.zip tables`. The public release excludes field-level and operator-level records, source registers, imagery, working logs and the separate Norwegian comparison. Aggregate data support the checks above. Rebuilding the entire analysis from source imagery requires additional inputs.

Source services include the [harmonised field registers for Denmark and Estonia](https://doi.org/10.5281/zenodo.18670815), [Czech crop declarations](https://agrigis.gov.cz/download/lpis/plodiny) and the [Earth Search catalogue for Sentinel-2](https://earth-search.aws.element84.com/v1). The providers' terms apply to their respective source data.
