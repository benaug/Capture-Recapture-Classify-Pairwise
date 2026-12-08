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

Run the desired testscript from the repository root in a fresh R session. Restart R between versions because custom NIMBLE functions use common names. Each version is self-contained within its five scripts, so versions can be modified independently. Requires NIMBLE, coda and vioplot; VGAM is used for hurdle-Poisson simulation. The simulation and initialization function names match their filenames without `.R`.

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

Choose `M` large enough that posterior mass near the augmentation limit is negligible in an ecological analysis.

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

The validation model also assumes that every selected pair can be definitively verified, or that, conditional on the observed scores and any other observed information used to select or verify pairs, the probability of obtaining a definitive label does not depend on whether the pair is truly a match or a nonmatch. Pairs that cannot be verified should be coded as unknown (0 or NA), not as nonmatches. If true matches and nonmatches differ in their probability of verification after conditioning on the observed data, the verification process is informative; ignoring it can bias inference. In this case, a model for the verification process or a different validation design is needed.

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

## Related work and repositories

[SCR-Classify-Pairwise](https://github.com/benaug/SCR-Classify-Pairwise) is the spatial counterpart, with half-normal detection, spatially informed identity and split–merge proposals, and joint AC updates.

[RoyleYoung](https://github.com/benaug/RoyleYoung) contains less-developed latent-ID spatial capture-recapture models for area or transect searches in which individuals themselves, rather than their sign, are detected. These models represent realized individual locations during sampling, distinguish availability within the searched area from detection conditional on availability, and allow density and within-home-range resource-selection covariates. Latent-ID versions use spatial information alone or combine it with Poisson or zero-inflated negative binomial pairwise scores. Split–merge updates are not currently implemented there.

See also Amanda Ellis's [PhD dissertation](https://uknowledge.uky.edu/statistics_etds/31/) for related nonspatial methods.
