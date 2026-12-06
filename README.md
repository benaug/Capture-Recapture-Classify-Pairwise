# Capture-Recapture-Classify-Pairwise

Classical (nonspatial) capture-recapture models with latent individual identity informed by pairwise match scores. The models jointly estimate abundance, detection parameters, latent identities, and match/nonmatch score distributions using R and NIMBLE.

## Models

The filename identifies both the encounter observation model (`obs`) and the pairwise score distribution (`score`). Eight versions are included: each of the four combinations below has a standard and a validation-enabled version. Append ` validate` to the space-separated filename suffix (or `.validate` to dot-separated names).

| Observation model | Score distribution | Filename suffix |
| --- | --- | --- |
| Hurdle-Poisson | Poisson | `obsHurdlePoisson scorePoisson` |
| Hurdle-Poisson | Categorical | `obsHurdlePoisson scoreMultiCat` |
| Bernoulli | Poisson | `obsBernoulli scorePoisson` |
| Bernoulli | Categorical | `obsBernoulli scoreMultiCat` |

Hurdle-Poisson allows multiple samples per individual per occasion, using a Bernoulli detection process and zero-truncated Poisson conditional counts. Bernoulli permits at most one sample per individual per occasion. Poisson scores use separate means for matches and nonmatches. MultiCat scores use separate categorical distributions for matches and nonmatches, with shared, classifier-specific, or partially shared parameters (`score.group`). The multiCat NIMBLE versions require at least two classifiers and a common number of categories. Simulation and fitted score groups can differ. In the multiCat test scripts, `simulate.classifier.specific` controls the optional three-category simulation example and `shared.score.pars` controls the fitted grouping. Scores are assumed conditionally independent given IDs and score parameters; missing scores are omitted. Both ID sampler setup functions explicitly convert score arrays to double storage before NIMBLE compilation, preserving missing values. The model likelihood and all sampler score differences use individual pairwise densities; no Poisson-specific sufficient statistics are used.

## Related spatial capture-recapture models

Less well-developed spatial extensions of these latent-ID models are available in two related repositories:

- [SCR-Classify-Pairwise](https://github.com/benaug/SCR-Classify-Pairwise): conventional spatial capture-recapture models that combine spatial detection information with pairwise identity scores. Versions with Poisson scores and categorical scores from multiple classifiers are provided.
- [RoyleYoung](https://github.com/benaug/RoyleYoung): spatial capture-recapture models for area or transect searches in which individuals themselves, rather than their sign, are detected. These models represent realized individual locations during sampling, distinguish availability within the searched area from detection conditional on availability, and allow density and within-home-range resource-selection covariates. Latent-ID versions use spatial information alone or combine it with Poisson or zero-inflated negative binomial pairwise scores.

## Files

Each version has five scripts (40 R model scripts in total). For example, the Bernoulli/Poisson version contains:

- `sim.CR.pairwise.obsBernoulli.scorePoisson.R`: simulate capture histories and scores.
- `init.data.CR.pairwise.obsBernoulli.scorePoisson.R`: initialize latent IDs and encounter histories.
- `NimbleModel CR pairwise obsBernoulli scorePoisson.R`: model and priors.
- `Nimble Functions CR pairwise obsBernoulli scorePoisson.R`: custom likelihoods and MCMC samplers.
- `testscript CR pairwise obsBernoulli scorePoisson.R`: simulate, initialize, configure, compile and fit.

Run the desired test script from the directory containing the files, in a fresh R session to avoid mixing identically named NIMBLE functions across versions. Packages: nimble, coda, vioplot; VGAM for hurdle simulation. The simulation and initialization function names match their filenames (without `.R`).

## Custom MCMC samplers (without validation)

- `IDSampler`: Hurdle versions transfer a single sample among included individuals, with count-allocation and proposal corrections. Bernoulli versions select a uniform included recipient and transfer the focal sample if its occasion slot is empty or exchange two sample IDs if occupied. Linked lists and an individual-by-occasion lookup support local updates. Bernoulli transfers retain full affected history likelihoods; exchanges leave encounter histories unchanged.
- `zSampler`: Add/remove undetected individuals and update abundance.
- `IDSamplerSM`: Optional joint birth-split/death-merge proposals changing abundance and ID partitions. Fixed anchor mixture: uniform, ambiguous-score, match-favoring. Bernoulli versions use only cross-occasion anchors, reject merges with overlapping detections, and omit allocation factorial corrections. Same-occasion scores remain in the likelihood as known nonmatches.

Bernoulli initialization prohibits same-occasion samples sharing an ID. Check posterior abundance against augmentation limit `M`. Set `use.SM`, `sm.ups`, `sm.anchor.probs` and `sm.report` in the test scripts to control the joint sampler; diagnostics report attempts, acceptances and mean MH probabilities.

## Validation-enabled versions

Each observation/score combination has an optional `validate` version assuming error-free human pair labels. The originals remain available.

### Simulation and validation design

The validation controls are near the beginning of each test script:

```r
n.validate <- 100
validation.strategy <- "high"
validation.fraction <- NULL
validation.score <- c(16,6) # Poisson; use NULL or design probabilities for MultiCat
validation.prior <- 0.02
validation.strata <- 5
validation.seed <- NULL
```

`n.validate` specifies the absolute number of pair reviews (not the number of confirmed matches). Set it to zero to disable validation. Alternatively set `n.validate=0` and `validation.fraction` to a number in [0,1]. The fraction is applied to eligible observed-score pairs and rounded to the nearest integer. Budgets exceeding the eligible number of pairs are capped with a warning.

| Strategy | Selection rule |
|---|---|
| `random` | Uniform random sample without replacement. |
| `high` | Poisson: highest raw score. MultiCat: highest summed design LLR across observed classifiers. Random tie breaking. |
| `match-favoring` | Largest approximate match log odds first, based on design score parameters. In MultiCat this gives the same ranking as `high` for a fixed prior; in Poisson it also works when matches have lower scores. |
| `ambiguous` | Approximate match log odds closest to zero (pairwise match probability closest to 0.5). |
| `stratified` | Approximately equal effort across equal-sized score-evidence rank strata; random sampling within strata. |

`validation.score` and `validation.prior` are fixed design inputs, not inferred from the simulation's true identities. For Poisson, supply two means. For MultiCat, supply a shared 2 x n.cat matrix or a classifier x 2 x n.cat array of positive normalized design probabilities, independently of fitted parameter groups. `NULL` (the MultiCat default) constructs rough probabilities favoring category 1 for matches and the last category for nonmatches. MultiCat ranks evidence by the sum of observed classifier LLRs; a pair is eligible if at least one classifier score is observed, and missing classifier scores contribute zero. The `stratified` strategy uses this summed LLR rather than arbitrary category numbers. For the two log-odds strategies the ranking is based on `qlogis(validation.prior) + log f_match(score) - log f_nonmatch(score)`. No strategy uses true labels to choose the pairs. The simulator reveals their true labels only after selection. Bernoulli simulations exclude same-occasion pairs from human review because these pairs are already known nonmatches. Pairs with no observed score are not selected by the simulation design; real validation labels may still be supplied for such pairs.

To compare validation strategies or budgets on exactly the same simulated dataset, simulate once and call the simulator's `validate.pairs()` helper again:

```r
data.high <- validate.pairs(data,n.validate=50,validation.strategy="high",validation.seed=123)
data.random <- validate.pairs(data,n.validate=50,validation.strategy="random",validation.seed=123)
data.ambiguous <- validate.pairs(data,n.validate=100,validation.strategy="ambiguous",
                                validation.score=c(16,6),validation.prior=0.02,validation.seed=123)
data.none <- validate.pairs(data,n.validate=0)
```

This helper replaces the validation matrix rather than accumulating previous reviews. It leaves the simulated capture histories, IDs, and scores unchanged. For a real-data analysis, provide the observed validation matrix directly instead of using this simulation helper.

### Data and likelihood

`data$validation` is an `n.samples x n.samples` matrix with 0 or NA for unknown comparisons, 1 for confirmed matches, and 2 for confirmed nonmatches. Either triangle can be supplied (conflicting entries are rejected); preprocessing normalizes it to the upper triangle. Validation labels may be supplied even for comparisons with missing scores. The score matrix itself uses the original upper-triangle convention.

`prepare.validation()` (in each initializer) constructs transitive connected components of confirmed matches, rejects contradictory match/nonmatch labels, and propagates cannot-link restrictions to pairs of components. For Bernoulli detection, components sharing any occasion are incompatible. A confirmed-match component with two samples on the same occasion is rejected. Initialization uses conservative complete-linkage clustering of components and respects all constraints; the `initTrue` option is also checked against them. If the initialized partition exceeds `M`, raise `M` or supply more informative initialization parameters.

The fused `dPairScores()` distribution evaluates the same Poisson or categorical score likelihood as before for every observed score, but returns zero probability (negative infinity on the log scale) if any supplied validation label is contradicted. There is no second copy of the validated score likelihood, score truncation correction, or inverse-probability weighting. With all scores retained and a validation design depending only on observed data, the selection mechanism is ignorable. This does not imply finite-sample unbiasedness or guarantee parameter identifiability. The existing conditional independence assumption for scores is unchanged.

### Custom MCMC updates

- `IDSampler` now sweeps through known-match components, including singleton components for samples without confirmed matches. The hurdle-Poisson version retains the original likelihood-informed proposal generalized to the component's counts, calculates reverse weights in the proposed count state, and uses the full factorial allocation correction. The Bernoulli version chooses a recipient uniformly; if precisely one recipient component overlaps in occasion, it exchanges the two whole components. More than one overlapping component is rejected. Both resulting individuals must be compatible, including their confirmed nonmatches. No proposal normalization is conditioned on compatibility: invalid proposals are rejected. Full affected encounter history likelihoods are calculated when the histories change. Exchanges leaving histories unchanged skip that calculation.
- `IDSamplerSM` uses fixed, observed-data-dependent component anchors and the original uniform/ambiguous/match-favoring mixture. Incompatible anchor pairs are excluded. Splits allocate indivisible components using summed pairwise LLRs; merges are rejected if any cross-component constraint is violated. A valid individual can be split arbitrarily into components without creating a constraint violation. Reverse split probabilities use the same canonical component order. The abundance correction is unchanged (log(N+1) for split, -log(N) for merge, before the sequential split-proposal correction). Hurdle-Poisson retains the full factorial allocation correction; Bernoulli does not need it. If there are no compatible anchors, split–merge proposals are disabled with `sm.ups=0` and diagnostics remain available.
- `zSampler` is unchanged: it activates/deactivates undetected individuals only.

The score difference between components is the sum of individual observed pairwise log likelihood ratios, evaluated through `pairLogDens()` in both ID samplers. No Poisson-specific sufficient statistics are used. Initialization and fixed anchor weights use individual score log densities. MultiCat sums LLRs over available classifiers using the corresponding classifier parameters. The full likelihood still includes every observed score, including known pairs. No score-mean ordering constraint is imposed.

Local linked lists are retained at the component level. Counts and detected abundance are recomputed once per accepted sweep, and synchronization with `mvSaved` is deferred to the end of the sweep. The no-validation case reduces to singleton components and the original statistical target; the implementation has changed, so identical random-number trajectories and runtime are not expected. Bernoulli multi-component exchanges that require moving more than one overlapping recipient component are not implemented; this may reduce mixing under extensive validation. Use the existing joint split–merge sampler and a sufficiently large augmentation limit.

**Potential mixing limitation with extensive validation and Bernoulli observation models.** The Bernoulli ID sampler supports transfers of confirmed-match components between individuals and exchanges of two components, subject to validation and encounter history constraints. However, exchanges requiring the simultaneous reassignment of multiple recipient components are not currently implemented. As validation effort increases, confirmed-match components may span more sampling occasions, increasing the frequency of such conflicts. Although alternative sequences of transfers and split–merge updates may reach these configurations, mixing may deteriorate if the intermediate configurations have low posterior probability. Users should assess MCMC mixing carefully under extensive validation. This limitation does not apply to the hurdle-Poisson observation model, which permits multiple detections per individual per occasion.

## Data augmentation and alternative likelihood formulations

These models use unordered-z N-prior data augmentation, as described in [SCR-N-Prior-Data-Augmentation](https://github.com/benaug/SCR-N-Prior-Data-Augmentation). Rather than specifying independent Bernoulli priors on the population membership indicators (`z`), we place a prior directly on abundance (`N`). Conditional on `N`, all configurations of `z` containing exactly `N` included individuals among the `M` augmentation slots are equally probable, with probability $1/\binom{M}{N}$. Included individuals need not occupy consecutive slots, which accommodates latent identities and a changing number of detected individuals. Custom joint updates of `N` and `z` account for this combinatorial term and the proposal probabilities. The current models use a Poisson prior on `N`, subject to the augmentation limit `M`.

Under the current homogeneous detection model ($M_0$) and Poisson abundance prior, the full conditional distribution of the number of undetected individuals, `N-n`, is Poisson with mean $\lambda_N(1-p_y)^K$, truncated above at `M-n`. Thus, abundance and population membership could be updated jointly using Gibbs sampling rather than Metropolis–Hastings. However, we retain the more general Metropolis–Hastings approach to facilitate extensions to models with individual detection heterogeneity, spatial detection processes, and other forms of individual-level variation for which Gibbs updates may not be readily available.

Alternatively, a semi-complete data likelihood could be used to integrate over the encounter histories and latent individual-level variables of undetected individuals. This would eliminate the need for population membership indicators and an upper data augmentation limit on abundance, potentially reducing computational costs and improving MCMC mixing. However, extensions involving individual heterogeneity or spatial detection may require numerical integration to calculate the marginal probability of remaining undetected. We retain the data augmentation formulation because of its flexibility and the relative ease with which more complex ecological process and observation models can be accommodated.

## Numerical safeguards

- All eight `IDSampler` and `IDSamplerSM` implementations convert the setup copy of `control$scores` to double with `storage.mode(scores) <- "double"`. This targets integer-NA handling in compiled NIMBLE without changing the model or replacing missing scores with real scores.
- Both ID samplers synchronize `capcounts` and `n` into `mvSaved` after accepted sweeps, alongside IDs and existing cached likelihoods.
- All simulators reject zero simulated individuals or fewer than two samples, and hurdle simulators preserve matrix dimensions when only one individual is detected.
- Existing univariate and block parameter samplers, priors, and MH calculations are retained. No additional ordering constraint or score-distribution-specific optimization has been introduced.

## Exact posterior tests of the custom samplers

`exact test samplers.R` tests whether the custom MCMC samplers reproduce a posterior distribution that can be calculated exactly. Unlike the regular simulation test scripts, it tests the latent-state updates with model parameters held fixed, rather than assessing parameter recovery from simulated data. It supports both observation models, both score distributions, and the validation-enabled and standard implementations.

### How it works

1. Construct a small fixed dataset with six samples, three occasions, and augmentation limit `M=7`. Scores are generated with a fixed seed and stored as integers; selected scores are deliberately set to missing to test compiled NA handling. MultiCat also includes a comparison missing only one classifier score when missing-score testing is enabled.
2. Hold detection, score-distribution, and abundance-prior parameters fixed. Enumerate all 203 unlabeled identity partitions before constraints, discard those inconsistent with the observation model or confirmed validation labels, and consider every feasible abundance from the number of detected individuals to `M`.
3. Calculate and normalize the exact joint posterior probabilities using the encounter history likelihood, pairwise score likelihood, Poisson abundance prior, count-allocation factor, and augmentation/label multiplicity correction. Undetected individuals contribute their all-zero encounter history likelihoods. The factorial allocation factor is one for valid Bernoulli histories.
4. Build and compile the selected NIMBLE model, run only the specified custom samplers, discard burn-in, and compare sampled abundance and unlabeled identity partitions with the exact posterior. Relabeling IDs by order of first appearance makes the comparison independent of arbitrary individual labels.

### Running the test in RStudio

Restart R (Ctrl+Shift+F10), open `exact test samplers.R` from the repository main directory, edit the settings at the top, and Source the script. Restart R between model variants because custom NIMBLE distributions share names. No terminal commands or changes to the model files are required.

```r
obs <- "Bernoulli" # "Bernoulli" or "Hurdle"
score <- "Poisson" # "Poisson" or "MultiCat"
validation.mode <- "none" # "none", "zero", or "validate"
samplers <- c("Z","SM") # c("ID","Z"), c("Z","SM"), or c("ID","Z","SM")
niter <- 300000
seed <- 1
lambda.N <- 4
napair <- c(2,5)
shared.score.pars <- FALSE # MultiCat only
burn <- 0.1
wd <- "."
```

Use 1,000 iterations for a quick build/compilation check, then 300,000 or more for posterior comparisons. Test `ID+Z` and `Z+SM` separately, as well as all three together, so that one identity-update mechanism cannot conceal deficiencies in another. Validation mode `none` uses the standard model; `zero` uses the validation-enabled implementation with no known labels; `validate` supplies a confirmed match (1,2) and nonmatch (1,4). The `zero` and `none` modes should target the same posterior for identical data and fixed parameters. Increasing `lambda.N` (e.g., to 20) tests behavior near `M`. For MultiCat, test both shared and separate score parameters.

### Interpreting the results

Total variation distance (TV) is half the sum of absolute differences in probability across the states of two distributions. It ranges from zero (identical distributions) to one (disjoint support).

| Output | Interpretation |
|---|---|
| `TV(N)` | Difference between exact and sampled marginal abundance distributions. |
| `TV(partition)` | Difference between exact and sampled distributions of unlabeled identity partitions. |
| `TV(joint)` | Difference between exact and sampled joint distributions of abundance and identity partitions. This checks their association as well as their marginal distributions. |
| `TV(half vs half)` | Difference between partition distributions in the two halves of the retained chain; an informal reference for Monte Carlo variability and mixing, not a formal significance test. |
| `E[N] exact` and `mcmc` | Exact and sampled posterior mean abundance. Agreement alone is insufficient to establish correctness. |
| `Missing-score pair match probability` | Exact and sampled probability that the deliberately missing-score pair shares an identity. |
| `N exact` and `N MCMC` | Exact and sampled probabilities for each feasible abundance, in increasing order. |
| Top six partitions | Exact and sampled probabilities of the six most probable exact partitions. For example, `122314` assigns samples 1 and 5 to one individual, samples 2 and 3 to another, and samples 4 and 6 to two other individuals. |
| `Stored/recalculated logProb` | Cached model log probability and the result of recalculating it at the final state; these should agree numerically. The script also checks sampled support and final ID, encounter history, capture count, membership, and abundance consistency. |

For example, a 300,000-iteration Bernoulli/Poisson `Z+SM` test produced `TV(N)=0.0014`, `TV(partition)=0.0074`, `TV(joint)=0.0102`, `TV(half vs half)=0.0093`, and identical posterior mean abundance to three decimals (4.537). These results indicate close agreement with the exact posterior for that test case. There is no universal TV pass threshold: discrepancies depend on effective sample size, posterior complexity, and mixing. Persistent discrepancies across longer runs or different seeds warrant investigation. A small half-chain discrepancy alone cannot establish correctness.

**Missing-score testing:** The default pair (2,5) is on the same occasion in the Bernoulli test, so its exact match probability is zero by construction; agreement at zero does not test whether the sampler can co-assign samples with missing scores. For that purpose, select a cross-occasion pair (e.g., `napair <- c(1,5)` in the Bernoulli test), and check that its exact match probability is appreciably greater than zero and less than one. Use an unconstrained pair for this test; confirmed matches and nonmatches are useful separately for testing validation constraints. Set `napair <- integer(0)` to disable deliberately missing scores.

Agreement with enumeration provides evidence of sampler correctness for the tested configurations, not a proof for all datasets or a test of parameter estimation, model adequacy, or mixing on realistic datasets. Regular simulation test scripts remain necessary for those purposes.

Optional command-line execution is also supported, for example:

```sh
Rscript "exact test samplers.R" Bernoulli Z,SM 300000 1 Poisson none
Rscript "exact test samplers.R" Hurdle ID,Z,SM 300000 1 MultiCat validate
```

The arguments are observation model, sampler combination, iterations, seed, score distribution, and validation mode. In command-line runs, environment variables `LN`, `NAPAIR`, `SHARED`, `BURN`, and `WD` can override the corresponding settings at the top of the script.

Validation test scripts additionally call `check.validated.state(Cmodel,nimbuild)` to check confirmed labels, ID/count consistency, inclusion indicators, abundance, and the Bernoulli constraint.
