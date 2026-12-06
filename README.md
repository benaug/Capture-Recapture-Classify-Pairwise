# Capture-Recapture-Classify-Pairwise

Classical (nonspatial) capture-recapture models with latent individual identity informed by pairwise match scores. The models jointly estimate abundance, detection parameters, latent identities, and match/nonmatch score distributions using R and NIMBLE.

## Models and files

The filename identifies both the encounter observation model (`obs`) and the pairwise score distribution (`score`). Each combination has a standard and a validation-enabled version. Append ` validate` to a space-separated filename suffix or `.validate` to a dot-separated suffix.

| Observation model | Score distribution | Filename suffix |
| --- | --- | --- |
| Hurdle-Poisson | Poisson | `obsHurdlePoisson scorePoisson` |
| Hurdle-Poisson | Categorical | `obsHurdlePoisson scoreMultiCat` |
| Bernoulli | Poisson | `obsBernoulli scorePoisson` |
| Bernoulli | Categorical | `obsBernoulli scoreMultiCat` |

Each version has five scripts (40 R model scripts in total). For example, the Bernoulli/Poisson-score version contains:

- `sim.CR.pairwise.obsBernoulli.scorePoisson.R`: simulate capture histories and scores.
- `init.data.CR.pairwise.obsBernoulli.scorePoisson.R`: initialize latent identities and encounter histories.
- `NimbleModel CR pairwise obsBernoulli scorePoisson.R`: model and priors.
- `Nimble Functions CR pairwise obsBernoulli scorePoisson.R`: custom likelihoods and MCMC samplers.
- `testscript CR pairwise obsBernoulli scorePoisson.R`: simulate, initialize, configure, compile and fit.

Run the desired testscript from the repository root in a fresh R session. Restart R between versions because custom NIMBLE functions use common names. Each version is self-contained within its five scripts, so versions can be modified independently. The posterior test and automated test runner are repository-wide utilities. Requires NIMBLE, coda and vioplot; VGAM is used for hurdle-Poisson simulation. The simulation and initialization function names match their filenames without `.R`.

The standard and validation-enabled versions target the same posterior when no validation labels are supplied. Standard versions operate on individual samples; validation-enabled versions operate on confirmed-match components, including singleton samples.

## Observation models

Both observation models use a homogeneous per-occasion detection probability `p.y` ($p_y$). The prior is `logit(p.y) ~ dlogis(0,1)`. The population model is `N ~ dpois(lambda.N)`, with `lambda.N ~ dunif(0,1000)`.

**Hurdle-Poisson:** Detection on each occasion is Bernoulli with probability $p_y$. Conditional on detection, the number of samples follows a zero-truncated Poisson distribution with rate `lambda.y` and prior `dunif(0,5)`. The observation model permits multiple samples per individual per occasion. The fitted encounter history `y.true` is an `M x K` matrix. The allocation correction for assigning distinguishable samples to individuals is proportional to the product of individual-occasion count factorials; terms involving observed occasion totals alone cancel in MH ratios. The fused `dHurdleVector` likelihood evaluates each individual's complete encounter history.

**Bernoulli:** Each individual can be detected at most once per occasion. The encounter history `y.true` is an `M x K` matrix, with independent Bernoulli outcomes conditional on inclusion and `p.y`. The fused `dBernoulliVector` likelihood evaluates each individual's complete encounter history. No combinatorial correction for sample assignments is needed.

The latent state contains `ID`, `z`, `N`, `y.true`, and derived quantities `capcounts` and `n`. No sample may be assigned to an excluded individual.

## Pairwise scores

Poisson pairwise scores use separate means `lambda.match[1:2]` for matching and nonmatching identities. These are toy distributions that may not be appropriate for the scores produced by real image-matching algorithms. No score-mean ordering is imposed.

The log likelihood ratio (LLR) is the log density of a score under the match distribution minus its log density under the nonmatch distribution.

The MultiCat versions accommodate multiple classifiers with a common number of categorical outcomes and distinct match/nonmatch categorical probability vectors. At least two classifiers are required by the current NIMBLE implementation. Set `shared.score.pars` to TRUE for fully shared parameters, FALSE for classifier-specific parameters, or explicitly set `score.group` (e.g., `c(1,1,2)` for partial sharing). The simulated distributions can differ from the fitted grouping. In the test scripts, `simulate.classifier.specific` controls the optional three-category simulation example; `shared.score.pars` controls the fitted grouping. Simulation and fitted groupings need not coincide.

All observed upper-triangle scores are retained in one fused `dPairScores()` node. Missing scores (including only one classifier's score for a pair) are omitted. Both ID samplers convert their setup copy of the score array to double storage to preserve missing values in compiled NIMBLE. Pairwise scores are assumed conditionally independent given the latent IDs and score parameters. The custom samplers evaluate individual pairwise log densities rather than distribution-specific sufficient statistics, so the implementation can be adapted to other score distributions.

## N-prior data augmentation

These models use unordered-z [N-prior data augmentation](https://github.com/benaug/SCR-N-Prior-Data-Augmentation). Rather than specifying independent Bernoulli priors on population membership indicators (`z`), we place a prior directly on abundance (`N`). A fixed superpopulation of `M` slots is used, with `sum(z)=N`. Conditional on `N`, all valid membership configurations are equally probable, with probability $1/\binom{M}{N}$. Included individuals need not occupy consecutive slots. Custom joint updates of `N` and `z`, including birth-split/death-merge proposals, account for this conditional prior and their proposal probabilities.

The current CR models use `N ~ dpois(lambda.N)`, subject to the augmentation limit `M`.

Choose `M` large enough that posterior mass near the augmentation limit is negligible in an ecological analysis. The posterior tests deliberately use a small `M`, with the same truncation in the reference calculation and MCMC.

Under homogeneous nonspatial detection ($M_0$) and a Poisson abundance prior, the number of undetected individuals has a truncated Poisson full conditional with mean $\lambda_N(1-p_y)^K$ before truncation and upper limit `M-n`. This permits a joint Gibbs update of abundance and membership. Both current CR observation models have this full conditional. We retain the more general Metropolis–Hastings (MH) update to facilitate extensions involving individual detection heterogeneity, spatial detection and additional individual-level latent variables.

Alternatively, a semi-complete data likelihood could integrate over the encounter histories and latent individual-level variables of undetected individuals. This removes the need for membership indicators and an abundance augmentation limit, potentially reducing computational cost and improving mixing. However, extensions involving heterogeneity or spatial detection may require numerical integration to calculate the marginal probability of remaining undetected. Data augmentation also provides a fixed-dimensional representation for split–merge proposals involving individual-level latent variables. We retain it for its flexibility.

## Validation-enabled versions

The validation-enabled versions assume error-free human pair labels.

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
| `stratified` | Approximately equal effort across equal-sized strata based on ranked log likelihood ratios; random sampling within strata. |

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

### Likelihood and initialization

The `data$validation` matrix has dimensions `n.samples x n.samples`, with 0 or NA for unknown comparisons, 1 for confirmed matches and 2 for confirmed nonmatches. Either triangle can be supplied; conflicting labels are rejected and preprocessing normalizes the matrix to the upper triangle. Validation labels may be supplied even for pairs with missing scores.

`prepare.validation()` constructs transitive connected components of confirmed matches, rejects contradictory labels and propagates cannot-link restrictions across components. For Bernoulli observations, components sharing any occasion are incompatible. A confirmed-match component containing two samples in the same occasion is rejected.

The fused `dPairScores()` distribution retains every observed score exactly once but returns zero probability (negative infinity on the log scale) if any supplied validation label is contradicted. With all scores retained and selection based only on observed scores or other observed data, the selection mechanism is ignorable. No second score likelihood, score truncation correction or inverse-probability weighting is required. This does not imply finite-sample unbiasedness, guarantee identifiability or remove the conditional-independence assumption for scores. Human validation errors would require a different model.

Initialization uses conservative complete-linkage clustering of components and respects all constraints. The `initTrue` option is checked against the constraints. If the initialized partition exceeds `M`, raise `M` or supply more informative initialization parameters.

## Custom MCMC samplers

### Fixed-N identity updates (`IDSampler`)

The sampler sweeps systematically over individual samples in the standard versions and confirmed-match components (including singletons) in the validation-enabled versions.

For hurdle-Poisson observations, recipient proposals are informed by the encounter likelihood for the proposed counts, excluding the source. The reverse weights are calculated in the proposed count state. A compatible sample or component can be transferred to an included individual; the MH ratio includes the full affected encounter histories, the combinatorial correction for sample assignments, local score differences and the forward/reverse proposal ratio.

For Bernoulli observations, recipients are selected uniformly from included individuals other than the source. Transfer is permitted when the recipient has no detection in the focal sample's occasion (or any of the focal component's occasions). If precisely one recipient component overlaps, the two components can be exchanged, provided both resulting histories are compatible. More than one overlapping component is rejected. Full affected encounter likelihoods are evaluated when histories change; exchanges leaving histories unchanged skip that calculation. Invalid proposals are rejected rather than conditioning proposal weights on compatibility. No combinatorial correction for sample assignments is needed.

### Abundance updates (`zSampler`)

The N-prior MH add/remove sampler updates `N` and one undetected individual's membership simultaneously, accounts for the N-prior augmentation and proposal corrections, and updates the affected encounter likelihood. Detected individuals are never deactivated by this sampler. `z.ups` controls the number of proposals.

### Birth-split / death-merge updates (`IDSamplerSM`)

The joint sampler changes the sample assignments, population membership and abundance simultaneously.

**1. Anchor selection.** Fixed anchor weights are constructed from observed score evidence, using fixed `score.init` parameters. The mixture uses uniform weights and weights favoring probable matches, the latter proportional to `plogis(LLR)`. The default mixture probabilities are 0.05 and 0.95, respectively. The positive uniform component retains support. Incompatible anchors are excluded, including same-occasion Bernoulli anchors. Orientations are equiprobable. The selection probabilities cancel conditional on the ordered anchor pair and mixture component.

**2. Split and merge proposals.** If both anchors have the same identity, select an excluded ID uniformly and propose a split; if none is available, reject. Otherwise propose a merge retaining the first anchor's ID and deactivating the second's. Reject merges that violate any validation or Bernoulli occasion constraint. Allocate non-anchor samples or indivisible confirmed-match components in a fixed order using their summed score LLRs to the two partial groups. Allocation probabilities are clipped away from zero and one. For a merge, the reverse split proposal probability is calculated using the same fixed order, assigning each sample or component to its original group and accumulating the log probabilities of those assignments.

**3. Metropolis–Hastings ratio.** The ratio includes the full affected encounter history likelihoods, change in N prior, pairwise score difference, hurdle-Poisson combinatorial factor for sample assignments when applicable, and the forward/reverse allocation proposal ratio. The augmentation prior and excluded-ID selection combine to `log(N+1)` for a split and `-log(N)` for a merge. The sequential allocation corrections are `-log.p.split` and `+log.p.split`, respectively. Only cross-group score pairs change, so their LLR is counted once, with negative sign for splits and positive sign for merges.

**4. Updating model state.** Linked lists support local score differences. On acceptance, affected encounter histories, membership and IDs are updated; the full score likelihood, derived capture counts and detected abundance, and saved MCMC state are synchronized after the sweep rather than after every proposal.

The testscript settings include:

```r
use.SM <- TRUE
sm.ups <- 100
sm.anchor.probs <- c(0.05,0.95) #uniform, match-favoring
sm.report <- 0
```

The proposal scales and mixture weights are starting values, not empirically optimized settings. Diagnostics report attempts, acceptances and MH probabilities for splits and merges using uniform weights or weights favoring probable matches. If no compatible anchor pairs are available, split–merge proposals are disabled.

### Potential mixing limitations under extensive validation

The Bernoulli ID sampler supports exchanges of at most one overlapping recipient component. Confirmed-match components may span many occasions, so exchanging a focal component can require simultaneous reassignment of several recipient components. Such moves are not implemented. Although some configurations may be reached through intermediate transfers and split–merge moves, mixing may deteriorate if intermediates have low posterior mass. Assess mixing under extensive validation. This particular overlap limitation does not apply to the Hurdle-Poisson observation model. More generally, strong score evidence can create poorly mixing partitions even when the sampler is correct. Irreducibility has not been established for every possible validation configuration.

## Numerical safeguards

- Both `IDSampler` and `IDSamplerSM` convert the setup copy of `control$scores` to double using `storage.mode(scores) <- "double"` to preserve missing scores in compiled NIMBLE.
- Local pairwise score differences use individual pairwise log densities rather than Poisson-specific sufficient statistics. Missing scores contribute nothing; MultiCat sums over observed classifiers.
- Both ID samplers synchronize `capcounts` and `n` with `mvSaved` after accepted sweeps, alongside IDs and cached likelihoods.
- Full affected encounter histories are used in MH ratios, including nondetections. Validation constraints and Bernoulli restrictions are checked before accepting proposals.
- No score-mean ordering constraint is imposed.
- Simulators reject zero simulated individuals or fewer than two samples; hurdle simulators preserve matrix dimensions when only one individual is detected.

## Posterior tests of the custom samplers

`exact test samplers.R` compares the MCMC distribution of abundance and unlabeled identity partitions against an independently calculated reference posterior. Detection, score-distribution and abundance-prior parameters are held fixed. This tests latent-state updates, not parameter recovery.

### Reference posterior calculation

1. Construct a small fixed dataset with six samples and augmentation limit `M=7`. Integer scores include deliberately missing values; MultiCat can include a pair with only one classifier missing.
2. Enumerate all 203 unlabeled partitions before constraints, discard incompatible partitions, and consider every feasible abundance from detected abundance `n` to `M`.
3. Evaluate each possible individual encounter history likelihood, including all-zero histories for undetected individuals. Calculate joint posterior probabilities using the Poisson abundance prior, score likelihood, encounter likelihood, combinatorial correction for sample assignments when applicable and the label multiplicity $N!/(N-n)!$. Normalize over admissible partitions and N.
4. Compile the selected model and run the specified samplers. Discard burn-in and compare posterior frequencies with the reference. Relabel IDs by order of first appearance to remove arbitrary individual labels.

### Running individual tests

Restart R (Ctrl+Shift+F10), open the posterior test from the repository root, edit the settings and source the script. Restart R between model variants.

```r
obs <- "Bernoulli" #"Hurdle" or "Bernoulli"
score <- "Poisson" #"Poisson" or "MultiCat"
validation.mode <- "none" #"none", "zero" or "validate"
samplers <- c("Z","SM") #c("ID","Z"), c("Z","SM") or c("ID","Z","SM")
niter <- 300000
seed <- 1
lambda.N <- 4
napair <- c(1,5)
shared.score.pars <- FALSE #MultiCat only
burn <- 0.1
wd <- "."

```

Use 1,000 iterations for a quick compilation and execution check, then longer chains for posterior comparisons. Test `ID+Z`, `Z+SM` and `ID+Z+SM` separately so that one identity-update mechanism cannot conceal deficiencies in another. Validation mode `none` uses the standard model; `zero` uses the validation-enabled implementation without labels; `validate` supplies a confirmed match and nonmatch. Standard and zero-validation versions should have the same reference posterior for identical data and parameters; their MCMC trajectories need not be identical. Increasing `lambda.N` (e.g., to 20) tests behavior near `M`. For MultiCat, test both shared and separate parameters.

Use an unconstrained missing-score pair with reference match probability appreciably greater than zero and less than one to test missing-score handling. The pair in the example spans different occasions. Set `napair <- integer(0)` to disable deliberately missing scores.

The original individual test default `(2,5)` is a structurally prohibited same-occasion pair under Bernoulli; use `(1,5)` for the missing-score test instead. The validation case supplies a confirmed match (1,2) and nonmatch (1,4).

Optional command-line execution is also supported, for example:

```sh
Rscript "exact test samplers.R" Bernoulli Z,SM 300000 1 Poisson none
Rscript "exact test samplers.R" Hurdle ID,Z,SM 300000 1 MultiCat validate
```

The arguments are observation model, sampler combination, iterations, seed, score distribution, and validation mode. In command-line runs, environment variables `LN`, `NAPAIR`, `SHARED`, `BURN`, and `WD` can override the corresponding settings at the top of the script.

### Interpreting the results

Total variation distance (TV) is half the sum of absolute differences in probability across the states of two distributions. It ranges from zero (identical distributions) to one (disjoint support).

| Output | Interpretation |
|---|---|
| `TV(N)` | Difference between reference and sampled marginal abundance distributions. |
| `TV(partition)` | Difference between reference and sampled distributions of unlabeled identity partitions. |
| `TV(joint)` | Difference between reference and sampled joint distributions of abundance and identity partitions. This checks their association as well as their marginal distributions. |
| `TV(half vs half)` | Difference between partition distributions in the two halves of the retained chain; an informal reference for Monte Carlo variability and mixing, not a formal significance test. |
| `E[N] exact` and `mcmc` | Reference and sampled posterior mean abundance. Agreement alone is insufficient to establish correctness. |
| `Missing-score pair match probability` | Reference and sampled probability that the deliberately missing-score pair shares an identity. |
| `N exact` and `N MCMC` | Reference and sampled probabilities for each feasible abundance, in increasing order. |
| Top six partitions | Reference and sampled probabilities of the six most probable reference partitions. For example, `122314` assigns samples 1 and 5 to one individual, samples 2 and 3 to another, and samples 4 and 6 to two other individuals. |
| `Stored/recalculated logProb` | Cached model log probability and the result of recalculating it at the final state; these should agree numerically. The script also checks sampled support and final ID, encounter history, capture count, membership, and abundance consistency. |

`check.CR.state()` is defined in each custom functions file and called in all eight regular test scripts. It independently reconstructs encounter histories and checks membership, abundance, validation (when applicable), Bernoulli occasion constraints and stored versus recalculated log probability.

Agreement provides evidence of sampler correctness for tested cases, not a proof for all datasets or evidence of adequate parameter recovery or mixing on realistic datasets.

### Automated testing and assessment

Open the self-contained `run all tests.R` in RStudio from the repository root. The same runner works in the CR and SCR repositories and detects the model family. No additional packages are needed for the runner itself; individual tests require the model dependencies.

```r
test.level <- "full" #"quick" or "full"
n.cores <- 4
niter.quick <- 1000
niter.full <- 300000
seeds <- 1
tv.tolerance <- 0.03
half.tolerance <- 0.03
assessment.confidence <- 0.99
```

The default grid contains 36 configurations: two observation models, two score distributions, three validation modes and three sampler combinations. Each runs in a separate R process. Quick tests use fewer iterations to detect initialization, compilation, execution and state-consistency failures early; full tests perform the same checks and assess posterior agreement. Quick tests are optional. Expand the grid with `lambda.N.values <- c(4,20)`, `shared.score.values <- c(FALSE,TRUE)`, additional seeds or missing-score pairs (`napairs`). Score grouping is tested only where relevant. Parameter recovery simulations are not included.

The script ends with:

```r
test.summary <- run.tests()

test.assessment <- assess.tests()
```

Source the entire script to run and assess tests. To assess existing results without rerunning MCMC, load the settings and function definitions and execute only the last line. Both calls use `test.level` to select the results directory.

Results are saved in `automated tests/quick/` or `automated tests/full/`:

- `test.summary.csv`: settings, execution status, warnings/errors, elapsed time and posterior diagnostics.
- `test.results.rds`: reference and sampled posterior distributions, state checks and ordered joint-state indices in newer runs.
- Per-configuration `test.log`, `settings.rds` and `result.rds`: detailed output and resumable results.
- `test.assessment.csv` and `test.assessment.rds`: automated verdicts and reasons.

A failed or crashed process does not stop the remaining configurations. With `resume <- TRUE`, successful configurations are skipped if settings, source hashes and software versions match. Set `resume <- FALSE` to rerun. Editing source files or changing iteration counts can invalidate previous results.

The automated assessment checks execution, saved-state consistency, reference posterior equivalence between standard and zero-validation versions when both are available, and posterior agreement. A status of `completed` means execution and state checks succeeded, not that posterior agreement is established.

| Verdict | Interpretation |
|---|---|
| `QUICK_PASS` | Execution, state and available reference checks passed; posterior accuracy not assessed. |
| `PASS` | Observed joint TV is consistent with estimated Monte Carlo error, the estimated upper bound on the true posterior TV discrepancy is within tolerance, and no mixing warning was flagged. |
| `SCREEN_PASS` | Older results without ordered draws meet joint and half-chain partition TV tolerances; this is a practical screen, not an autocorrelation-adjusted pass. |
| `REVIEW_SCREEN` | Older results exceed a screening tolerance; obtain ordered draws for a more informative assessment. |
| `REVIEW_POSTERIOR` | Discrepancy exceeds estimated Monte Carlo uncertainty, even if practically small. |
| `INCONCLUSIVE` | Insufficient precision or a mixing warning; longer runs, different initial states or improved proposals may be needed. |
| `FAIL_POSTERIOR` | Discrepancy exceeds the practical tolerance after accounting for estimated Monte Carlo uncertainty. |
| `FAIL_EXECUTION`, `FAIL_STATE`, `FAIL_REFERENCE`, `FAIL_ASSESSMENT`, `INCOMPLETE` | Inspect the reason and corresponding test log. |

The joint TV tolerance of 0.03 is a configurable practical accuracy requirement: a TV distance at most 0.03 bounds the difference in probability of any posterior event by three percentage points. It is not a universal statistical cutoff. For new full results, nonoverlapping batch means of joint-state indicators at two batch lengths (50 and 100 batches) account approximately for autocorrelation. Gaussian multiplier simulations estimate an upper confidence bound on Monte Carlo error measured in TV distance (`mc.radius` in the output), and the larger estimate from the two batch lengths is used. The triangle inequality gives approximate bounds on the true posterior TV discrepancy by adding or subtracting this estimated Monte Carlo error bound from observed TV (with the lower bound constrained to be nonnegative). The confidence level is per configuration, not familywise. The assessment also screens for unvisited reference mass, half-chain joint TV disagreement and sensitivity to batch length. At least 10,000 retained draws are required for this batch-means assessment.

These checks rely on adequate mixing and a Markov chain CLT. No finite-chain test establishes stationarity or correctness for every dataset. Investigate persistent discrepancies across longer chains or seeds; do not rerun passing tests solely because an assessment was generated.

### Testing status

All 36 full configurations completed and passed the practical screening assessment in the reported tests. Those runs did not retain ordered draws, so they were not autocorrelation-adjusted passes.

The current two-strategy split–merge anchor mixture (5% uniform, 95% match-favoring) requires renewed posterior testing; previous test results used the three-strategy implementation.

## Related work and repositories

[SCR-Classify-Pairwise](https://github.com/benaug/SCR-Classify-Pairwise) is the spatial counterpart, with half-normal detection, spatially informed identity and split–merge proposals, and joint AC updates.

[RoyleYoung](https://github.com/benaug/RoyleYoung) contains less-developed latent-ID spatial capture-recapture models for area or transect searches in which individuals themselves, rather than their sign, are detected. These models represent realized individual locations during sampling, distinguish availability within the searched area from detection conditional on availability, and allow density and within-home-range resource-selection covariates. Latent-ID versions use spatial information alone or combine it with Poisson or zero-inflated negative binomial pairwise scores. Split–merge updates are not currently implemented there.

See also Amanda Ellis's [PhD dissertation](https://uknowledge.uky.edu/statistics_etds/31/) for related nonspatial methods.
