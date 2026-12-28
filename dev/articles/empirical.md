# Checking estimates against public data

What should agree when two methods use the same observations and the
same contrast? We check point estimates in three public panels. These
checks do not establish a causal interpretation or validate confidence
intervals. The [simulation
study](https://farach.github.io/fasttrop/dev/articles/validation.md)
examines coverage.

## California cigarette sales

[Arkhangelsky and colleagues, Table
1](https://arxiv.org/pdf/1812.09970#page=8) compare estimates of the
effect of Proposition 99 on cigarette sales in packs per capita. We use
the California panel in
[synthdid](https://synth-inference.github.io/synthdid/). For ordinary
difference-in-differences (DID), subtract the controls’ mean change from
California’s change. A two-way fixed effects regression in fixest and
fasttrop with `lambda = c(0, 0, Inf)` produce the same number here. The
synthetic DID row uses `synthdid_estimate()` with its own weights.

``` r

show_rows("California", c("comparison", "published", "reproduced", "fixest", "fasttrop"))
```

| comparison    | published | reproduced |   fixest | fasttrop |
|:--------------|----------:|-----------:|---------:|---------:|
| DID           |     -27.3 |   -27.3491 | -27.3491 | -27.3491 |
| Synthetic DID |     -15.6 |   -15.6038 |       NA |       NA |
| Local TROP    |        NA |         NA |       NA | -24.7626 |

The last row is a separate local fasttrop estimate using fixed penalties
`c(0.1, 0.1, 1)`. It has no published counterpart in that table. The
estimates vary because the methods predict different untreated sales.
California is the only treated state. We report no unit-bootstrap
interval.

## Youth employment in the 2004 adoption cohort

The [did worked
example](https://bcallaway11.github.io/did/articles/did-basics.html)
reports unadjusted group-time effects using county log employment. We
compare the 20 counties first treated in 2004 with 309 never-treated
counties. They have one common pre-period, 2003. The `reproduced` column
comes from `did::att_gt()` on the full panel. fasttrop uses only this
cohort and the never-treated group, with the same fixed effects limit as
above. All four differences agree within 0.0000001 log points.

``` r

show_rows("Youth employment", c("comparison", "published", "reproduced", "fasttrop"), 6)
```

| comparison          | published | reproduced |  fasttrop |
|:--------------------|----------:|-----------:|----------:|
| 2004 cohort in 2004 |   -0.0105 |  -0.010503 | -0.010503 |
| 2004 cohort in 2005 |   -0.0704 |  -0.070423 | -0.070423 |
| 2004 cohort in 2006 |   -0.1373 |  -0.137259 | -0.137259 |
| 2004 cohort in 2007 |   -0.1008 |  -0.100811 | -0.100811 |

This agreement depends on the shared baseline and controls. Adding
later-treated cohorts to the fasttrop fit changes the comparisons.

## Fast-food employment in New Jersey and Pennsylvania

[Card and Krueger, Table 3, column
iii](https://davidcard.berkeley.edu/papers/njmin-aer.pdf#page=8) use two
surveys of fast-food restaurants. We calculate full-time equivalents as
managers plus full-time staff plus half the part-time staff. Permanently
closed restaurants have zero employment at follow-up.

``` r

show_rows("New Jersey", c("comparison", "published", "reproduced", "fixest"), 6)
```

| comparison      | published | reproduced | fixest |
|:----------------|----------:|-----------:|-------:|
| Available waves |      2.76 |   2.753606 |     NA |
| Balanced DID    |      2.75 |   2.750000 |   2.75 |

Using every available observation in each wave gives 2.753606 extra
full-time equivalents in New Jersey relative to Pennsylvania. That is
0.006394 below the printed 2.76. The difference remains unresolved.
Restricting the comparison to the 384 stores observed in both waves
gives 2.75, matching row 4 and fixest. fasttrop requires at least three
periods, so this comparison checks sample selection and arithmetic only.

## Reproduce the checks

Run the [validation
script](https://github.com/farach/fasttrop/blob/main/tools/check-empirical.R)
from a checkout with the matching fasttrop version installed. We used
fasttrop 0.7.1, fixest 0.14.2, did 2.5.1 and synthdid 0.0.9. Supply [the
authors’ ZIP
archive](https://davidcard.berkeley.edu/data_sets/njmin.zip) for an
offline run. Omitting the argument downloads it to a temporary file.

``` sh
Rscript --vanilla tools/check-empirical.R /path/to/njmin.zip
```

The script compares the freshly calculated values with the aggregate
table shipped in the package. An NA means there is no corresponding
comparison. Neither the package tests nor the website build download the
restaurant records.
