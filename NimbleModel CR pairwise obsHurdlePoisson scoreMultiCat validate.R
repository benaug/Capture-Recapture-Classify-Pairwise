NimModel <- nimbleCode({
  #--------------------------------------------------------------
  # priors
  #--------------------------------------------------------------
  logit(p.y) ~ dlogis(0,1)
  lambda.y ~ dunif(0,5)
  #Independent match/nonmatch score distributions for each parameter group.
  for(g in 1:n.score.groups){
    for(q in 1:2){ #q=1 match, q=2 nonmatch
      for(c in 1:n.cat){
        alpha.match[g,q,c] <- 1
      }
      pi.match[g,q,1:n.cat] ~ ddirch(alpha.match[g,q,1:n.cat])
    }
  }
  #--------------------------------------------------------------
  lambda.N ~ dunif(0,1000) #expected N
  N ~ dpois(lambda.N) #realized N
  for(i in 1:M){
    y.true[i,1:K] ~ dHurdleVector(p.y=p.y,lambda.y=lambda.y,K=K,z=z[i]) #vectorized obs mod
  }
  for(o in 1:n.classifiers){
    for(q in 1:2){
      pi.match.use[o,q,1:n.cat] <- pi.match[score.group[o],q,1:n.cat]
    }
  }
  #Pairwise score likelihood evaluated in a single node
  scores.dummy ~ dPairScores(pi.match=pi.match.use[1:n.classifiers,1:2,1:n.cat],ID=ID[1:n.samples],
                             scores=scores[1:n.classifiers,1:n.samples,1:n.samples],
                             validation=validation[1:n.samples,1:n.samples],
                             n.samples=n.samples,n.classifiers=n.classifiers)
  #latent ID derived variables
  #number of detections per individual
  capcounts[1:M] <- Getcapcounts(y.true=y.true[1:M,1:K])
  #number of detected individuals
  n <- Getncap(capcounts=capcounts[1:M],ID=ID[1:n.samples])
})# end model
