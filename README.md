# shpcp <img src="man/figures/logo.png" align="right" height="145" alt="shpcp logo" />

**Change-point detection with the shortest Hamiltonian path**

`shpcp` finds changes in the distribution of a sequence of observations, in any dimension,
including dimensions far larger than the sample size. It implements the method of

> Ghoshal, S., Dawn, T., Roy, A. and Ghosh, A. K. (2026). *Change-point detection with the
> shortest Hamiltonian path: exact inference and optimal localisation in any dimension.*
> arXiv preprint.

The observations are joined by a shortest Hamiltonian path built from their distances alone,
and a change shows up as a split of the sequence that the path rarely crosses. Because the path
is a line, the null distribution of the test depends only on the sample size. So **p-values are
exact without permuting your data**, and the change-point comes with a **confidence set with
exact coverage**.

## Install

```r
# install.packages("remotes")
remotes::install_github("spandanghoshal/shpcp")
```

## Use

One function does everything.

```r
library(shpcp)
set.seed(1)
x <- rbind(matrix(rnorm(40 * 100), 40),             # 40 observations in dimension 100,
           matrix(rnorm(40 * 100, sd = 1.5), 40))   # then 40 with a larger spread
fit <- shpcp(x)
fit
#> SHP change-point analysis
#>   Data:      80 observations, 100 variables
#>   Distance:  euclidean
#>   Method:    single change-point scan  [method = "auto"]
#>
#>   Change-point:  40   (observations 1-40 before, 41-80 after)
#>   p-value:       <= 1e-04   (statistic T = -8.551)
#>   Purity:        0.95
#>   95% confidence set: 40  (1 split; exact coverage under a single change)
plot(fit)
summary(fit)
```

`x` can be a data matrix or data frame (one row per time point), a numeric vector, a `dist`
object or a distance matrix. With no other arguments `shpcp()` tests for a change with the
exact test and, if there is one, also looks for further change-points.

| You want | Call |
|---|---|
| one change-point, exact p-value and confidence set | `shpcp(x, method = "single")` |
| several change-points | `shpcp(x, method = "wbs")` (wild binary segmentation) or `method = "binseg"` |
| another distance | `shpcp(x, distance = "manhattan")`; also `"maximum"`, `"exp"`, `"cosine"`, `"madd"`, `"madd_exp"` |
| a generalized distance omega(mean of psi(\|x_q - y_q\|)) | `shpcp(x, distance = list(psi = "abs", omega = sqrt))`; `psi` may be `"exp"`, `"abs"`, `"square"` or any function |
| several distances at once | `shpcp(x, distance = c("euclidean", "manhattan", "exp"))` |
| your own distance function | `shpcp(x, distance = function(X) dist(X, "canberra"))` |
| a distance matrix you computed yourself | `shpcp(D)` (matrix or `dist` object; any dissimilarity, used as it is) |
| serially dependent data | `shpcp(x, gap = 4)` (interlaced scan) |
| the path itself | `shp_path(x)` |

The defaults need no tuning: trimming `delta = 0.1`, level `alpha = 0.05`, 100 windows for wild
binary segmentation with shortest window `max(20, 2 * sqrt(n))`. Results are reproducible, and
your own random-number stream is left alone.

## What is exact, and what is not

* **Single change-point test**: exact level for every sample size and dimension when the
  observations are independent and identically distributed under no change, whatever the
  distance (including one you computed yourself from the observations). With several
  distances the p-values are combined by the Bonferroni rule, which stays exact.
* **Confidence set**: coverage at least `1 - alpha` when there is exactly one change-point
  and the observations are independent. Not reported for several change-points.
* **Wild binary segmentation**: windows are drawn independently of the data and each is tested
  at level `alpha / M`. With probability at least `1 - alpha`, nothing is reported when there is
  no change, and every reported window contains at least one change-point.
* **Binary segmentation**: the first test is exact; later ones are on segments chosen from the
  data, so their p-values are approximate.
* **Serial dependence** breaks the exact null. `shpcp()` warns when the path joins too many
  observations that are neighbours in time; then use `gap = 2`, `4` or `8`.

## Checks

`tests/testthat` holds the unit tests. The package was also checked against the code behind the
paper's simulations: same path, same statistic (to 1e-13), same estimates, same null law and the
paper's table of exact cut-offs, plus the size of the test and the coverage of the confidence set by
simulation.

## Authors

* **Spandan Ghoshal** (maintainer), Theoretical Statistics and Mathematics Unit, Indian Statistical Institute, Kolkata
* **Trisha Dawn**, University of California, Santa Cruz
* **Angshuman Roy**, Indian Institute of Technology Tirupati (the Kruskal-type path code comes from his `HDCPA` package)
* **Anil K. Ghosh**, Theoretical Statistics and Mathematics Unit, Indian Statistical Institute, Kolkata

## Citation

If you use `shpcp`, please cite

> Ghoshal, S., Dawn, T., Roy, A. and Ghosh, A. K. (2026). *Change-point detection with the
> shortest Hamiltonian path: exact inference and optimal localisation in any dimension.*
> arXiv preprint.

or run `citation("shpcp")`.

## Copyright and licence

Copyright (c) 2026 Spandan Ghoshal, Trisha Dawn, Angshuman Roy and Anil K. Ghosh. All rights
reserved. You may install and use `shpcp` free of charge for non-commercial research, teaching
and study, provided you cite the paper above. Copying, redistributing, modifying or reusing the
code, and any commercial use, require the authors' written permission. See [LICENSE](LICENSE).
