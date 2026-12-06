source("sim.CR.pairwise.obsHurdlePoisson.scorePoisson.validate.R")
lambda.N <- 75 #expected N
p.y <- 0.2 #detection prob
lambda.y <- 1.5 #count lambda|detection
K <- 5
lambda.match <- c(16,6) #correct/incorrect

#Human validation design (selection uses observed scores only).
n.validate <- 100 #absolute number of pair reviews; 0 disables validation
validation.strategy <- "high" #random, high, match-favoring, ambiguous, stratified
validation.fraction <- NULL #alternative fraction of eligible pairs; set n.validate=0
validation.score <- c(16,6) #rough means for match-favoring/ambiguous selection
validation.prior <- 0.02 #rough prior probability of a match for ambiguity targeting
validation.strata <- 5
validation.seed <- NULL #optional separate seed for pair selection

data <- sim.CR.pairwise.obsHurdlePoisson.scorePoisson.validate(lambda.N=lambda.N,p.y=p.y,lambda.y=lambda.y,K=K,lambda.match=lambda.match,
  n.validate=n.validate,validation.strategy=validation.strategy,validation.fraction=validation.fraction,
  validation.score=validation.score,validation.prior=validation.prior,
  validation.strata=validation.strata,validation.seed=validation.seed)

table(factor(data$validation[data$validation>0],levels=1:2,labels=c("match","nonmatch")))
data$n.validate

data$N #realized N
data$n #number of inds captured
table(rowSums(data$y)) #number of inds captures X times
str(data$scores) #upper triangle matrix of scores
data$scores[1,] #scores for sample 1, self reference is NA

#visualize observed match scores
library(vioplot)
matches <- data$scores[data$match.type==1]
matches <- matches[!is.na(matches)]
nonmatches <- data$scores[data$match.type==2]
nonmatches <- nonmatches[!is.na(nonmatches)]

vioplot(matches,nonmatches,xaxt='n',ylab="Match Score",main="Observed Match Scores")
axis(1,at=c(1,2),labels=c("Match","No match"))

##Fit Model
library(nimble)
library(coda)
nimbleOptions(determinePredictiveNodesInModel = FALSE)
nimbleOptions(buildInterfacesForCompiledNestedNimbleFunctions = TRUE)
source("init.data.CR.pairwise.obsHurdlePoisson.scorePoisson.validate.R")
source("Nimble Functions CR pairwise obsHurdlePoisson scorePoisson validate.R") #nimble functions used in data simulator
source("NimbleModel CR pairwise obsHurdlePoisson scorePoisson validate.R")

M <- 200 #data augmentation limit. Must be larger than simulated N. If N posterior hits M, need to raise M and try again.
if(M<=data$N){
  stop("Raise M to be larger than N.")
}

#score-based initialization using rough starting score parameters (not necessarily truth).
score.init <- c(16,6) # rough match/nonmatch means for clustering only

nimbuild <- init.data.CR.pairwise.obsHurdlePoisson.scorePoisson.validate(data=data,M=M,initTrue=FALSE,score.init=score.init)
n.samples <- nimbuild$n.samples
nimbuild$n.groups #indivisible confirmed-match components
if(n.samples<2){
  stop("This test script requires at least two samples.")
}

Niminits <- list(z=nimbuild$z,N=nimbuild$N, #must initialize N to sum(z.init)
                 lambda.N=nimbuild$N, #converges faster if lambda.N initialized consistent with N
                 ID=nimbuild$ID,capcounts=rowSums(nimbuild$y.true),
                 y.true=nimbuild$y.true,
                 lambda.match=rep(max(1e-6,mean(data$scores,na.rm=TRUE)),2)) #setting both correct and incorrect lambdas to mean observed score

#constants for Nimble
constants <- list(M=M,n.samples=n.samples,K=K,scores=data$scores,validation=nimbuild$validation)

#supply data to nimble
Nimdata <- list(y.true=matrix(NA,nrow=M,ncol=K),scores.dummy=0)

# set parameters to monitor
parameters <- c('p.y','lambda.y','lambda.match','N','n','lambda.N')

#can also monitor a different set of parameters with a different thinning rate
nt <- 2 #thinning rate

# Build the model, configure the mcmc, and compile
start.time <- Sys.time()
Rmodel <- nimbleModel(code=NimModel, constants=constants, data=Nimdata,check=FALSE,inits=Niminits)
#tell nimble which nodes to configure so we don't waste time for samplers we will replace below
config.nodes <- c("lambda.N","logit_p.y","lambda.y","lambda.match")
conf <- configureMCMC(Rmodel,monitors=parameters, thin=nt,nodes=config.nodes) 

#add ID sampler
calcNodes.y.true <- Rmodel$expandNodeNames("y.true")
score.node <- Rmodel$expandNodeNames("scores.dummy")
calcNodes.all <- c(calcNodes.y.true,score.node)
conf$addSampler(target="y.true",type='IDSampler',
                control=list(M=M,K=K,n.samples=n.samples,
                              n.groups=nimbuild$n.groups,group.size=nimbuild$group.size,
                              group.members=nimbuild$group.members,group.y=nimbuild$group.y,
                              incompatible=nimbuild$incompatible,scores=data$scores,
                             calcNodes.y.true=calcNodes.y.true,
                             score.node=score.node,calcNodes.all=calcNodes.all),silent=TRUE)

#add N/z sampler
z.ups <- round(M*0.25) # how many N/z proposals per iteration? Not sure what is optimal, setting to 25% of M here.
#nodes used for update, calcNodes + z nodes
y.nodes <- Rmodel$expandNodeNames(paste("y.true[1:",M,",1:",K,"]"))
N.node <- Rmodel$expandNodeNames(paste("N"))
z.nodes <- Rmodel$expandNodeNames(paste("z[1:",M,"]"))
calcNodes <- c(N.node,y.nodes)
conf$addSampler(target = c("N"),
                type = 'zSampler',control = list(z.ups=z.ups,M=M,
                                                 y.nodes=y.nodes,
                                                 N.node=N.node,z.nodes=z.nodes,
                                                 calcNodes=calcNodes),
                silent = TRUE)

#Optional joint birth-split / death-merge updates, in addition to IDSampler and zSampler.
use.SM <- TRUE #set TRUE to enable
sm.ups <- 100 #joint proposals per MCMC iteration
sm.anchor.probs <- c(0.05,0.10,0.85) #uniform, ambiguous, match-favoring (should be most efficient)
sm.anchor.c <- 0.5 #ambiguity weight exp(-c*abs(LLR))
sm.report <- 0 #print cumulative attempts/acceptances; 0 disables reporting
if(use.SM){
  if(length(sm.anchor.probs)!=3 || any(!is.finite(sm.anchor.probs)) ||
     any(sm.anchor.probs<0) || sum(sm.anchor.probs)<=0){
    stop("Invalid sm.anchor.probs")
  }
  if(length(sm.anchor.c)!=1 || !is.finite(sm.anchor.c) || sm.anchor.c<0){
    stop("Invalid sm.anchor.c")
  }
  sm.anchor.probs <- sm.anchor.probs/sum(sm.anchor.probs)
  #Fixed component anchor pairs: only pairs that could share an identity.
  #Neither pair weights nor eligibility depends on current MCMC IDs or parameters.
  sm.anchor.pairs <- which(upper.tri(nimbuild$incompatible) & nimbuild$incompatible==0,arr.ind=TRUE)
  if(nrow(sm.anchor.pairs)==0){
    sm.anchor.pairs <- matrix(c(1,1),1,2)
    sm.anchor.cdf <- matrix(1,1,2)
    sm.ups <- 0
  }else{
    llr <- numeric(nrow(sm.anchor.pairs))
    for(r in seq_along(llr)){
      a <- sm.anchor.pairs[r,1]
      b <- sm.anchor.pairs[r,2]
      for(i in seq_len(nimbuild$group.size[a])){
        for(j in seq_len(nimbuild$group.size[b])){
          l <- min(nimbuild$group.members[a,i],nimbuild$group.members[b,j])
          m <- max(nimbuild$group.members[a,i],nimbuild$group.members[b,j])
          ss <- data$scores[l,m]
          if(!is.na(ss)){
            llr[r] <- llr[r]+dpois(ss,score.init[1],log=TRUE)-dpois(ss,score.init[2],log=TRUE)
          }
        }
      }
    }
    if(any(!is.finite(llr))){
      stop("Anchor LLRs must be finite; check score.init.")
    }
    log.w.amb <- -sm.anchor.c*abs(llr)
    log.w.match <- plogis(llr,log.p=TRUE)
    w.amb <- exp(log.w.amb-max(log.w.amb))
    w.match <- exp(log.w.match-max(log.w.match))
    sm.anchor.cdf <- cbind(cumsum(w.amb/sum(w.amb)),cumsum(w.match/sum(w.match)))
    sm.anchor.cdf[nrow(sm.anchor.cdf),] <- 1
  }
  conf$addSampler(target="y.true",type='IDSamplerSM',
                  control=list(M=M,K=K,n.samples=n.samples,
                              n.groups=nimbuild$n.groups,group.size=nimbuild$group.size,
                              group.members=nimbuild$group.members,group.y=nimbuild$group.y,
                              incompatible=nimbuild$incompatible,scores=data$scores,
                               calcNodes.y.true=calcNodes.y.true,
                               score.node=score.node,N.node=N.node,
                               calcNodes.all=c(N.node,calcNodes.all),
                               sm.ups=sm.ups,sm.report=sm.report,
                               sm.anchor.probs=sm.anchor.probs,sm.anchor.pairs=sm.anchor.pairs,
                               sm.anchor.cdf=sm.anchor.cdf),silent=TRUE)
}

# conf$removeSampler(c("lambda.N","logit_p.y"))
conf$addSampler(target = c("lambda.N","logit_p.y"),
                type = 'RW_block',control=list(adaptive=TRUE,tries=1),silent = TRUE)

#Find the index of IDSamplerSM in the MCMC sampler list
#so we can access its acceptance statistics after compilation.
if(use.SM){
  sm.idx <- which(vapply(conf$getSamplers(),function(x) x$name,character(1))=="IDSamplerSM")
  stopifnot(length(sm.idx)==1)
}

# Build and compile
Rmcmc <- buildMCMC(conf)
# runMCMC(Rmcmc,niter=1) #this will run in R, used for better debugging
Cmodel <- compileNimble(Rmodel)
Cmcmc <- compileNimble(Rmcmc, project = Rmodel)

# Run the model.
start.time2 <- Sys.time()
Cmcmc$run(2000,reset=FALSE) #can keep running this line to extend sampler
end.time <- Sys.time()
#Check the final compiled state against observed validation labels and encounter histories.
check.validated.state <- function(model,nimbuild){
  ID <- model$ID
  pairs <- which(nimbuild$validation>0,arr.ind=TRUE)
  if(nrow(pairs)>0){
    q <- 1+as.integer(ID[pairs[,1]]!=ID[pairs[,2]])
    stopifnot(all(q==nimbuild$validation[pairs]))
  }
  y.check <- matrix(0,nrow(model$y.true),ncol(model$y.true))
  for(l in seq_along(ID)){
    y.check[ID[l],nimbuild$this.k[l]] <- y.check[ID[l],nimbuild$this.k[l]]+1
  }
  stopifnot(all(y.check==model$y.true),all(model$z[ID]==1),sum(model$z)==model$N,
            all(rowSums(y.check)==model$capcounts),sum(rowSums(y.check)>0)==model$n)

  return(invisible(TRUE))
}
check.validated.state(Cmodel,nimbuild)
end.time - start.time  # total time for compilation, replacing samplers, and fitting
end.time - start.time2 # post-compilation run time

mvSamples <- as.matrix(Cmcmc$mvSamples)
plot(mcmc(mvSamples[500:nrow(mvSamples),])) #discarding some burnin here. Can't plot 1st sample which is all NA

lambda.N #target expected abundance
data$N #target realized abundance
data$n #target number detected


#Inspect cumulative split-merge acceptance statistics.
getSMdiagnostics <- function(){
  d <- Cmcmc$samplerFunctions[[sm.idx]]$getDiagnostics()
  out <- data.frame(anchor=rep(c("uniform","ambiguous","match-favoring"),each=2),
                    move=rep(c("split","merge"),3),attempts=d[,1],accepted=d[,2],
                    acceptance.rate=ifelse(d[,1]>0,d[,2]/d[,1],NA),
                    mean.MH.prob=ifelse(d[,1]>0,d[,3]/d[,1],NA))
  return(out)
}
if(use.SM){
  print(getSMdiagnostics(),row.names=FALSE)
  #Optional: reset acceptance statistics without
  #resetting the MCMC or discarding posterior samples.
  #Cmcmc$samplerFunctions[[sm.idx]]$resetDiagnostics()
}
