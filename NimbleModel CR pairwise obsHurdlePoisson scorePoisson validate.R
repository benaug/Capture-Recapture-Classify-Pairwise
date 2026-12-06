NimModel <- nimbleCode({
  #--------------------------------------------------------------
  # priors
  #--------------------------------------------------------------
  logit(p.y) ~ dlogis(0,1)
  lambda.y ~ dunif(0,5)
  for(i in 1:2){
    lambda.match[i] ~ dunif(0,50)
  }
  #--------------------------------------------------------------
  lambda.N ~ dunif(0,1000) #expected N
  N ~ dpois(lambda.N) #realized N
  for(i in 1:M){
    y.true[i,1:K] ~ dHurdleVector(p.y=p.y,lambda.y=lambda.y,K=K,z=z[i]) #vectorized obs mod
  }
  #Pairwise score likelihood evaluated in a single node
  scores.dummy ~ dPairScores(lambda.match=lambda.match[1:2],ID=ID[1:n.samples],
                             scores=scores[1:n.samples,1:n.samples],
                              validation=validation[1:n.samples,1:n.samples],n.samples=n.samples)
  #latent ID derived variables
  #number of detections per individual
  capcounts[1:M] <- Getcapcounts(y.true=y.true[1:M,1:K])
  #number of detected individuals
  n <- Getncap(capcounts=capcounts[1:M],ID=ID[1:n.samples])
})# end model
