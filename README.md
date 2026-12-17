# SAS-AIC-Contiguous-Binning
SAS macro for AIC-guided contiguous predictor binning using Gray-code enumeration, generalized linear models, and a parsimony-oriented selection rule that favors fewer bins while maintaining competitive model fit.

A SAS macro for AIC-guided contiguous binning of a numeric predictor using Gray-code enumeration and generalized linear model fitting. The selection rule emphasizes parsimonious binning schemes while maintaining competitive model fit.

## Overview

When a continuous or ordinal predictor has a nonlinear relationship with a response, grouping adjacent predictor values can provide a more interpretable representation. Choosing too many bins, however, can introduce unnecessary model parameters.

The `%opt_cont_bin` macro begins with a fine partition of a predictor and evaluates candidate schemes formed by merging adjacent initial bins. Each candidate is evaluated using the Akaike Information Criterion (AIC) from `PROC GLIMMIX`. The selection procedure favors fewer bins when their AIC is sufficiently close to the current search baseline.

The macro is intended as a practical, single-predictor modeling and exploratory analysis tool.

## Features

- Initial quantile or equal-width (bucket) binning using `PROC HPBIN`.
- Gray-code enumeration of breakpoint configurations.
- Contiguous binning: only adjacent initial bins are merged.
- AIC-based model comparison using `PROC GLIMMIX`.
- Parsimony-oriented sequential selection rule.
- User-specified response, predictor, distribution, link function and initial bin count.
- Support for ordinary single-column responses, binary responses and grouped binomial events/trials responses.
- Adjustment of the requested initial bin count when it exceeds the number of distinct predictor values.
- Checks for required input columns.

## Methodology

### 1. Construct the initial partition

The predictor is partitioned into up to the requested number of initial bins using `PROC HPBIN`. The user can choose quantile or equal-width binning.

### 2. Enumerate contiguous partitions

A breakpoint indicator specifies whether an adjacent pair of initial bins is separated or merged. Gray-code enumeration generates the configurations by changing one indicator at a time.

For an ordered partition of K initial bins there are K - 1 possible internal breakpoints and 2^(K - 1) possible contiguous partitions, including the single-bin partition. The implementation uses the finest partition as the join key and excludes the single-bin configuration from the candidate fitting loop.

The search operates on the initial partition; it does not search every possible cutpoint in the raw predictor values.

### 3. Fit each candidate model

For every candidate, bin membership is treated as a categorical predictor in `PROC GLIMMIX` with the requested distribution and link function. Its AIC is obtained from the ODS FitStatistics table.

AIC combines a likelihood-based measure of fit and a penalty for model complexity:

```
AIC = -2 log(L) + 2k
```

where L is the maximized likelihood and k is the number of estimated parameters. Lower values indicate better relative performance under the usual likelihood-based AIC assumptions.

### 4. Favor parsimonious binning

The implementation applies a sequential selection rule:

- A candidate that improves the current AIC baseline by at least one unit becomes the selected model and updates the baseline.
- A candidate with fewer bins can replace the selected model if its AIC is no more than one unit above the current baseline.
- Candidates without an ordinary AIC are skipped.

This is a practical parsimony heuristic, not a guarantee that the final selection attains the global minimum AIC or lies within a fixed distance of that minimum. The selection may depend on the order in which the candidates are evaluated.

## Requirements

- A SAS environment with `PROC HPBIN`, `PROC GLIMMIX`, the SAS DATA step, SAS macro language and `PROC SQL`.
- A SAS data set accessible to the current session.
- A numeric predictor variable and a response compatible with the requested model.
- Sufficient memory and computation time for the exhaustive search over breakpoint configurations.

## Installation

Download `opt_cont_bin_biased_less_bins.sas` and submit it in SAS, or include the file in a program:

```sas
%include "/path/to/opt_cont_bin_biased_less_bins.sas";
```

Replace the example path with the actual location of the source file.

The macro name is `opt_cont_bin`.

## Macro parameters

| Parameter | Description |
|---|---|
| `data` | Input SAS data set, such as `work.demo`. |
| `resp_var` | Response column name or grouped binomial expression in the form `events/trials`. |
| `ind_var` | Numeric predictor to be binned. |
| `dist` | Distribution supported by the selected GLIMMIX model. |
| `link` | Compatible GLIMMIX link function. |
| `bin_type` | `quantile` or `bucket`. |
| `bin_num_max` | Requested maximum number of initial bins. Use an integer of at least two. |

Specify all seven parameters when calling the macro.

## Example data

The following self-contained example creates a small demonstration data set with a continuous response, binary outcome and grouped binomial counts.

```sas
data work.demo;
    do id = 1 to 120;
        predictor = ceil(id / 12);
        response = 5 + 0.6 * predictor + mod(id, 7) / 2;
        outcome = (mod(id, 12) < predictor);
        trials = 12;
        events = 1 + mod(id, 4) + floor(predictor / 2);
        output;
    end;
run;
```

### Example 1: Continuous response

```sas
%opt_cont_bin(
    data=work.demo,
    resp_var=response,
    ind_var=predictor,
    dist=normal,
    link=id,
    bin_type=quantile,
    bin_num_max=5
);
```

### Example 2: Binary response

Specify the name of the single 0/1 response variable. With `dist=binomial`, the macro internally uses `DIST=BINARY` for an individual Bernoulli response.

```sas
%opt_cont_bin(
    data=work.demo,
    resp_var=outcome,
    ind_var=predictor,
    dist=binomial,
    link=logit,
    bin_type=quantile,
    bin_num_max=5
);
```

### Example 3: Grouped binomial response

Specify two columns using the events/trials syntax. The events and trials columns can have arbitrary names and are required only for this form of response.

```sas
%opt_cont_bin(
    data=work.demo,
    resp_var=events/trials,
    ind_var=predictor,
    dist=binomial,
    link=logit,
    bin_type=quantile,
    bin_num_max=5
);
```

For grouped binomial data, each row should have a positive number of trials and an event count between zero and that number of trials. For single-column binary data, supply a valid binary response. Other distributions require appropriate response values and links.

## Output

The macro creates and prints `WORK.RESULT`, containing:

| Column | Meaning |
|---|---|
| `Bin` | Identifier of the selected contiguous bin. |
| `LB` | Smallest observed predictor value associated with the initial bin at the lower end of the selected bin. |
| `n` | Count of input rows assigned to the selected bin (not the number of binomial trials). |

The lower bound describes observed data and should not automatically be treated as an exact scoring cutpoint for new observations. The HPBIN mapping table is also requested through ODS as `BIN_MAPPING`; it describes the initial partition rather than the selected merged partition.

The macro uses and removes temporary SAS data sets named `TEMP1` through `TEMP7`, `TEMP7A`, and `FIT`. It replaces `RESULT` on a successful run. Avoid using these names for unrelated work in the same SAS session.

## Computational considerations

The number of candidate breakpoint configurations grows exponentially with the number of initial bins. If all initial bins are occupied, the candidate fitting loop evaluates 2^(K - 1) - 1 configurations:

| Initial bins (K) | Candidate configurations evaluated |
|---:|---:|
| 4 | 7 |
| 6 | 31 |
| 8 | 127 |
| 10 | 511 |
| 12 | 2,047 |

Each candidate requires a GLIMMIX fit. Begin with a modest number of initial bins and increase it only as computational resources permit.

## Scope and limitations

- The current implementation bins one predictor at a time; it does not support additional adjustment covariates, offsets or observation weights.
- Contiguous intervals do not impose monotonic fitted response means.
- The search excludes the single-bin model and requires at least two distinct usable predictor values. Review empty initial bins, ties and missing values before fitting.
- The selection baseline is sequential rather than a separately computed global minimum.
- AIC comparisons require comparable likelihoods calculated on the same analysis sample. Verify model suitability, convergence and the estimation method. In particular, fixed-effect comparisons for normal models require maximum-likelihood rather than restricted-likelihood AIC; review the GLIMMIX estimation settings before interpreting these comparisons.
- The macro skips candidates without AIC but does not independently certify model convergence.
- The macro is an exploratory modeling tool. Validate the selected binning on independent data before using it for prediction or production scoring.

## Potential extensions

- Genetic algorithm-based breakpoint search for finer initial partitions.
- Configurable parsimony thresholds and explicit comparison with the global minimum AIC.
- Support for multiple predictors and supplementary covariates.
- Cross-validation, minimum bin-size constraints and optional monotonic-response requirements.
- Automated model convergence checks and reusable scoring rules.

