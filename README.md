<img src="inst/www/MispiIcon.png" align="left" width="120">

# mispitools: Missing Person Identification Tools

<!-- badges: start -->
[![CRAN status](https://www.r-pkg.org/badges/version/mispitools)](https://CRAN.R-project.org/package=mispitools)
[![](https://cranlogs.r-pkg.org/badges/grand-total/mispitools?color=blue)](https://cran.r-project.org/package=mispitools)
[![R-CMD-check](https://github.com/MarsicoFL/mispitools/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/MarsicoFL/mispitools/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

<br clear="left"/>

When unidentified human remains are found, investigators compare them against the people reported missing. **mispitools** measures how strongly the evidence supports each possible identification. It combines DNA from relatives with other information, such as sex, age or hair colour, and helps decide when the support is strong enough to act on.

## Video tutorial

<p align="center">
<a href="https://github.com/user-attachments/assets/29a43d60-5d82-4465-be30-c42f3f062ca3">
<img src="man/figures/video_thumbnail.png" alt="Video Tutorial" width="700">
</a>
</p>

*Tutorial by [Suisei Nakagawa](https://github.com/SuiseiNakagawa)*

## The idea in one paragraph

For each candidate we compare two explanations of the evidence:

- **H1**: the candidate **is** the missing person.
- **H2**: the candidate is an unrelated person from the population.

The **likelihood ratio** (LR) says how many times more probable the evidence is under H1 than under H2:

$$LR = \frac{P(\text{evidence} \mid H_1)}{P(\text{evidence} \mid H_2)}$$

An LR of 1000 means the evidence is a thousand times more probable if the candidate is the missing person. An LR below 1 points the other way. The LR is not the probability that the identification is right: it is the weight of the evidence, which is then combined with everything else known about the case.

## Installation

```r
install.packages(c("mispitools", "forrel"))

# development version (needs Rtools on Windows, Xcode command line tools on macOS)
# install.packages("remotes")
remotes::install_github("MarsicoFL/mispitools")
```

## A worked example

A family reports a person missing. The grandparent gives a DNA sample, and the family describes the missing person's sex and age. Investigators have a database of unidentified remains to search.

### 1. How much can the DNA say?

We describe the family as a pedigree, give the grandparent a DNA profile, and simulate many candidates: some who really are the grandchild (H1) and some who are unrelated (H2).

```r
library(mispitools)
library(forrel)
library(pedtools)

ped <- linearPed(2)          # grandparent - parent - grandchild
ped <- setMarkers(ped, locusAttributes = NorwegianFrequencies[1:15])
ped <- profileSim(ped, N = 1, ids = 2, seed = 1, verbose = FALSE)  # the grandparent's profile

lr_dna <- lr_to_dataframe(sim_lr_genetic(ped, missing = 5, numsims = 500))
head(lr_dna, 3)
#>    Unrelated      Related
#> 1 0.25432653    0.5957418
#> 2 1.32901239 1316.5021547
#> 3 0.09276261   51.8558500
```

Each row is one simulated candidate. `Related` holds LRs of true grandchildren, `Unrelated` LRs of strangers.

### 2. Add the other evidence

Sex, age and other features also carry weight, smaller than DNA but not negligible:

```r
lr_sex <- sim_lr_prelim("sex", numsims = 500)
lr_age <- sim_lr_prelim("age", numsims = 500)
```

### 3. Combine everything

Independent pieces of evidence multiply their LRs:

```r
lr_total <- lr_combine(lr_combine(lr_dna, lr_sex), lr_age)
plot_lr_distribution(lr_total)
```

<p align="center">
<img src="man/figures/combined_evidence.png" width="550">
</p>

The further apart the two curves, the easier it is to tell the missing person from a stranger.

### 4. Search the database

Each candidate in the database gets an LR, and the list is ranked. With all the evidence combined, the true missing person (blue) rises to the top:

<p align="center">
<img src="man/figures/database_search.png" width="550">
</p>

### 5. Decide where to draw the line

Above what LR should a candidate be investigated as a match? `decision_threshold()` finds the threshold that balances the two possible mistakes, giving a false identification ten times the weight of a missed one (`weight = 10`):

```r
threshold <- decision_threshold(lr_total, weight = 10)
#> Decision threshold is: 9.5147
threshold_rates(lr_total, threshold)
#> FNR = 0.304 ;  FPR = 0.03 ;  MCC = 0.6925
```

- **FPR** (false positive rate): 3% of strangers would pass the threshold.
- **FNR** (false negative rate): 30% of true grandchildren would fall below it.

A grandparent is a weak reference: the grandchild inherits only a quarter of the grandparent's DNA, and some grandchildren share almost nothing with them. If a parent of the missing person gives the sample instead, the same analysis separates the groups completely:

```r
ped_p <- linearPed(2)
ped_p <- setMarkers(ped_p, locusAttributes = NorwegianFrequencies[1:15])
ped_p <- profileSim(ped_p, N = 1, ids = 3, seed = 1, verbose = FALSE)  # the parent's profile
lr_p <- lr_to_dataframe(sim_lr_genetic(ped_p, missing = 5, numsims = 500))

threshold_rates(lr_combine(lr_combine(lr_p, lr_sex), lr_age), threshold)
#> FNR = 0 ;  FPR = 0 ;  MCC = 1
```

The lesson: before searching, check whether the relatives available give the case enough power (Marsico et al. 2021).

## Exact evaluation without simulation

The steps above estimate the LR distributions by simulation. Since version 2.0, mispitools can also compute them exactly from the pedigree and the allele frequencies. This matters most in the tail: a false positive rate of one in a million cannot be estimated from a few thousand simulations, but it can be computed.

`mp_case()` collects the evidence of a case and `evaluate_evidence()` evaluates it in one call:

```r
case <- mp_case(
  genetic = list(
    ped      = nuclearPed(1),          # father, mother and the missing child "3"
    freqs    = Argentina,              # built-in allele frequency database
    markers  = c("THO1", "D16S539", "D5S818", "D13S317", "D3S1358", "VWA"),
    mutation = list(model = "equal", rate = 1e-3)
  ),
  non_genetic = list(
    sex = nongenetic_feature(type = "sex", observed = "F",
                             db_or_freqs = c(F = 0.5, M = 0.5), error = 0.05)
  )
)

res <- evaluate_evidence(case, method = "grid")
res$per_feature_kl[, c("feature", "e_log10_lr_h1", "e_log10_lr_h2")]
#>   feature e_log10_lr_h1 e_log10_lr_h2
#> 1    THO1         0.667        -2.599
#> 2 D16S539         0.749        -2.753
#> 3  D5S818         0.691        -2.362
#> 4 D13S317         0.776        -2.930
#> 5 D3S1358         0.673        -2.582
#> 6     VWA         0.767        -2.807
#> 7     sex         0.215        -0.361
```

`e_log10_lr_h1` is the expected weight of each piece of evidence when the candidate is the missing person (in powers of ten), known before anyone is typed. It ranks which markers are worth typing for this family.

The probability that an unrelated person exceeds a given `log10` LR is read straight from the combined distribution:

```r
d <- res$combined_lr_dist
sapply(2:5, function(t) sum(d$p_h2[d$log10_lr > t]))
#> [1] 2.115820e-04 9.341487e-05 2.167585e-05 1.116233e-06
```

`method = "grid"` keeps the computation fast for many markers; `method = "exact"` reproduces every atom but only fits two or three markers. The exact engine works best on small families; for large pedigrees, name the relatives who were actually typed with `typed = ` in the `genetic` list, and the rest are summed out. For the full details see `?lr_distribution` and `?marker_model`.

## More tools

- **Fragility**: two cases with the same LR can differ in how much they depend on a single marker. `fragility_report()` and `leave_one_out()` flag cases that would collapse if one marker were challenged.
- **Belief trajectories**: `belief_trajectory()` follows how the probability of identification changes as each piece of evidence is added.
- **Sensitivity**: non-genetic LRs depend on assumed error rates. `lr_sensitivity()` shows whether the conclusion survives other choices:

```r
lr_sensitivity(evidence_type = "sex", param = "eps", range = c(0.01, 0.2), steps = 5)
#>   param_value    LR  log10_LR
#> 1      0.0100 1.980 0.2966652
#> 2      0.0575 1.885 0.2753114
#> 3      0.1050 1.790 0.2528530
#> 4      0.1525 1.695 0.2291697
#> 5      0.2000 1.600 0.2041200
```

The vignettes go further: `vignette("introduction", "mispitools")`, `vignette("workflow", "mispitools")` and `vignette("belief_dynamics", "mispitools")`.

## Interactive application

```r
mispitools_app()
```

Also online at **https://francomarsico.shinyapps.io/mispitools/**. The app computes LRs for a single case from non-genetic evidence and explores decision thresholds. Its calculators are simpler than the package functions, so the numbers are not expected to match exactly.

## Main functions

| Task | Functions |
|------|-----------|
| Simulate LR distributions | `sim_lr_genetic()`, `sim_lr_prelim()`, `sim_mp_prelim()`, `sim_poi_prelim()` |
| LR for one feature | `lr_sex()`, `lr_age()`, `lr_birthdate()`, `lr_hair_color()`, `lr_pigmentation()` |
| Combine and plot | `lr_combine()`, `lr_to_dataframe()`, `plot_lr_distribution()` |
| Decide | `decision_threshold()`, `threshold_rates()`, `plot_decision_curve()` |
| Exact evaluation | `mp_case()`, `evaluate_evidence()`, `marker_model()`, `nongenetic_feature()`, `lr_distribution()`, `per_marker_kl_profile()` |
| Fragility and trajectories | `fragility_report()`, `leave_one_out()`, `belief_trajectory()`, `trajectory_metrics()` |
| Sensitivity and app | `lr_sensitivity()`, `mispitools_app()` |

The names used before version 2.0 (`simLRgen()`, `LRsex()`, `DeT()`, ...) still work and point to the new ones. See `?"mispitools-deprecated"`.

## Citation

Marsico FL, Caridi I (2023). Incorporating non-genetic evidence in large scale missing person searches: A general approach beyond filtering. *Forensic Science International: Genetics* 66, 102891. https://doi.org/10.1016/j.fsigen.2023.102891

Marsico FL, Vigeland MD, et al. (2021). Making decisions in missing person identification cases with low statistical power. *Forensic Science International: Genetics* 52, 102519. https://doi.org/10.1016/j.fsigen.2021.102519

Egeland T, Marsico FL (2026). Using all available evidence to solve kinship cases. *International Journal of Legal Medicine* 140(4):1981-1996. https://doi.org/10.1007/s00414-026-03773-6

## Related packages

[forrel](https://github.com/magnusdv/forrel) and [pedtools](https://github.com/magnusdv/pedtools), for pedigrees and forensic kinship analysis.

## Authors

**Franco L. Marsico**, creator and maintainer ([MarsicoFL](https://github.com/MarsicoFL)).

Main contributors: Suisei Nakagawa ([SuiseiNakagawa](https://github.com/SuiseiNakagawa)), Undral Ganbaatar ([undralg](https://github.com/undralg)).

To contribute, see [CONTRIBUTING](.github/CONTRIBUTING.md).

## License

GPL-3
