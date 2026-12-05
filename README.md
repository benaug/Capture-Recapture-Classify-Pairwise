# Capture-Recapture-Classify-Pairwise

Classical (nonspatial) capture-recapture models with latent individual identity informed by pairwise match scores. The models jointly estimate abundance, detection parameters, individual identities, and match/nonmatch score distributions in a Bayesian framework using R and NIMBLE.

## Models

- **Poisson:** Pairwise scores are modeled using separate Poisson distributions for matches and nonmatches.
- **multiCat:** Pairwise scores are categorical, with separate category probabilities for matches and nonmatches. Multiple classifiers are supported, with shared score-distribution parameters in the current model.

Both versions use a hurdle-Poisson observation model: a Bernoulli detection process and a zero-truncated Poisson distribution for the number of detections conditional on detection. Pairwise scores are assumed conditionally independent given individual identities and score-distribution parameters. Missing scores are omitted from the score likelihood.

## Files

Each model version (`Poisson` or `multiCat`) has the following R scripts:

| File | Description |
| --- | --- |
| `sim.CR.pairwise.*.R` | Simulate capture-recapture data and pairwise match scores. |
| `init.data.CR.pairwise.*.R` | Prepare data and initialize latent identities and encounter histories using match scores. |
| `NimbleModel CR pairwise *.R` | Specify the hierarchical model and priors. |
| `Nimble Functions CR pairwise *.R` | Define custom likelihoods and MCMC samplers. |
| `testscript CR pairwise *.R` | Simulate data, initialize the model, configure and compile MCMC, and inspect results. |

## Custom MCMC samplers

- `IDSampler`: Reassign individual samples among included individuals, updating encounter histories and accounting for changes in the pairwise score likelihood.
- `zSampler`: Update abundance by adding or removing undetected individuals.
- `IDSamplerSM`: Optional joint birth-split and death-merge proposals that change abundance and the latent identity partition simultaneously. Anchor pairs are selected using a mixture of uniform, ambiguous-score, and match-favoring proposals.
