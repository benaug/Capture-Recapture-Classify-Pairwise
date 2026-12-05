# Capture-Recapture-Classify-Pairwise

Classical (nonspatial) capture-recapture models with latent individual identity informed by pairwise match scores. The models jointly estimate abundance, detection parameters, latent identities, and match/nonmatch score distributions using R and NIMBLE.

## Models

The filename identifies both the encounter observation model (`obs`) and the pairwise score distribution (`score`). Four combinations are included:

| Observation model | Score distribution | Filename suffix |
| --- | --- | --- |
| Hurdle-Poisson | Poisson | `obsHurdlePoisson scorePoisson` |
| Hurdle-Poisson | Categorical | `obsHurdlePoisson scoreMultiCat` |
| Bernoulli | Poisson | `obsBernoulli scorePoisson` |
| Bernoulli | Categorical | `obsBernoulli scoreMultiCat` |

Hurdle-Poisson allows multiple samples per individual per occasion, using a Bernoulli detection process and zero-truncated Poisson conditional counts. Bernoulli permits at most one sample per individual per occasion. Poisson scores use separate means for matches and nonmatches. MultiCat scores use separate categorical distributions for matches and nonmatches, with shared, classifier-specific, or partially shared parameters (`score.group`). The multiCat NIMBLE versions require at least two classifiers and a common number of categories. Simulation and fitted score groups can differ. In the multiCat test scripts, `simulate.classifier.specific` controls the optional three-category simulation example and `shared.score.pars` controls the fitted grouping. Scores are assumed conditionally independent given IDs and score parameters; missing scores are omitted.

## Files

Each combination has five scripts. For example, the Bernoulli/Poisson version contains:

- `sim.CR.pairwise.obsBernoulli.scorePoisson.R`: simulate capture histories and scores.
- `init.data.CR.pairwise.obsBernoulli.scorePoisson.R`: initialize latent IDs and encounter histories.
- `NimbleModel CR pairwise obsBernoulli scorePoisson.R`: model and priors.
- `Nimble Functions CR pairwise obsBernoulli scorePoisson.R`: custom likelihoods and MCMC samplers.
- `testscript CR pairwise obsBernoulli scorePoisson.R`: simulate, initialize, configure, compile and fit.

Run the desired test script from the directory containing the files, in a fresh R session to avoid mixing identically named NIMBLE functions across versions. Packages: nimble, coda, vioplot; VGAM for hurdle simulation. The simulation and initialization function names match their filenames (without `.R`).

## Custom MCMC samplers

- `IDSampler`: Hurdle versions transfer a single sample among included individuals, with count-allocation and proposal corrections. Bernoulli versions select a uniform included recipient and transfer the focal sample if its occasion slot is empty or exchange two sample IDs if occupied. Linked lists and an individual-by-occasion lookup support local updates. Bernoulli transfers retain full affected history likelihoods; exchanges leave encounter histories unchanged.
- `zSampler`: Add/remove undetected individuals and update abundance.
- `IDSamplerSM`: Optional joint birth-split/death-merge proposals changing abundance and ID partitions. Fixed anchor mixture: uniform, ambiguous-score, match-favoring. Bernoulli versions use only cross-occasion anchors, reject merges with overlapping detections, and omit allocation factorial corrections. Same-occasion scores remain in the likelihood as known nonmatches.

Bernoulli initialization prohibits same-occasion samples sharing an ID. Check posterior abundance against augmentation limit `M`. Set `use.SM`, `sm.ups`, `sm.anchor.probs` and `sm.report` in the test scripts to control the joint sampler; diagnostics report attempts, acceptances and mean MH probabilities.
