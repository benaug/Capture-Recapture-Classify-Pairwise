# Exact posterior test of the custom ID, z and split-merge samplers.
# RStudio: restart R, edit the settings below, then Source this file.
# Run from the repository main directory. Restart R between model variants
# because NIMBLE custom distributions share names across model files.

#-------------------- Test settings --------------------
obs <- "Bernoulli" # "Bernoulli" or "Hurdle"
score <- "Poisson" # "Poisson" or "MultiCat"
validation.mode <- "none" # "none", "zero", or "validate"
samplers <- c("Z","SM") # c("ID","Z"), c("Z","SM"), or c("ID","Z","SM")
niter <- 300000 # use 1000 for a quick compilation/debugging test
seed <- 1
lambda.N <- 4 #increase to 20 to concentrate posterior mass near M
napair <- c(2,5) # integer(0) disables deliberate missing scores
shared.score.pars <- FALSE # MultiCat only
burn <- 0.1 # fraction of MCMC samples discarded
wd <- "." # repository main directory
#-------------------------------------------------------

# Optional backward-compatible command line use:
# Rscript "exact test samplers.R" Bernoulli Z,SM 300000 1 Poisson none
# Command line arguments override the settings above only in noninteractive R.
if(!interactive()){
  args <- commandArgs(trailingOnly=TRUE)
  if(length(args)>0){
    if(length(args)<4 || length(args)>6){
      stop("Supply observation model, sampler combination, iterations, seed, optional score and validation mode.")
    }
    obs <- args[1]
    samplers <- strsplit(args[2],",",fixed=TRUE)[[1]]
    niter <- as.integer(args[3])
    seed <- as.integer(args[4])
    score <- "Poisson"
    validation.mode <- "none"
    if(length(args)>=5){
      score <- args[5]
    }
    if(length(args)>=6){
      validation.mode <- args[6]
    }
    wd <- Sys.getenv("WD",wd)
    lambda.N <- as.numeric(Sys.getenv("LN",as.character(lambda.N)))
    napair <- suppressWarnings(as.integer(strsplit(Sys.getenv("NAPAIR",paste(napair,collapse=",")),",",fixed=TRUE)[[1]]))
    if(length(napair)==1 && is.na(napair)){
      napair <- integer(0)
    }
    shared.score.pars <- Sys.getenv("SHARED",as.character(as.integer(shared.score.pars)))=="1"
    burn <- as.numeric(Sys.getenv("BURN",as.character(burn)))
  }
}
obs <- match.arg(obs,c("Hurdle","Bernoulli"))
score <- match.arg(score,c("Poisson","MultiCat"))
validation.mode <- match.arg(validation.mode,c("none","zero","validate"))
stopifnot(length(seed)==1,is.finite(seed),length(lambda.N)==1,is.finite(lambda.N),lambda.N>0,
          length(burn)==1,is.finite(burn),burn>=0,burn<1)
if(any(!samplers %in% c("ID","Z","SM")) || !"Z" %in% samplers ||
   !any(c("ID","SM") %in% samplers) || is.na(niter) || niter<100){
  stop("Use ID,Z; Z,SM; or ID,Z,SM, with at least 100 iterations.")
}
validated <- validation.mode!="none"
multicat <- score=="MultiCat"
suppressMessages(library(nimble))
nimbleOptions(determinePredictiveNodesInModel=FALSE)
nimbleOptions(buildInterfacesForCompiledNestedNimbleFunctions=TRUE)
nimbleOptions(verbose=FALSE)
tag <- "obsBernoulli"
if(obs=="Hurdle"){
  tag <- "obsHurdlePoisson"
}
suffix <- paste(tag,paste0("score",score))
if(validated){
  suffix <- paste(suffix,"validate")
}
cat("Testing:",suffix,"| samplers:",paste(samplers,collapse=","),"| iterations:",niter,"\n")
cat("NIMBLE version:",as.character(packageVersion("nimble")),"\n")
source(file.path(wd,paste0("Nimble Functions CR pairwise ",suffix,".R")))
source(file.path(wd,paste0("NimbleModel CR pairwise ",suffix,".R")))
if(validated){
  init.name <- paste0("init.data.CR.pairwise.",gsub(" ",".",suffix,fixed=TRUE))
  source(file.path(wd,paste0(init.name,".R")))
}

# Fixed data set, with both match and nonmatch scores.
K <- 3
M <- 7
p.y <- 0.35
lambda.y <- 1.2
lam <- c(7,4)
if(obs=="Hurdle"){
  this.k <- c(1,1,2,1,3,2)
}else{
  this.k <- c(1,2,3,1,2,3)
}
n.samples <- length(this.k)
trueID <- c(1,1,1,2,2,3)
set.seed(99)
if(multicat){
  n.classifiers <- 2
  n.cat <- 3
  score.group <- c(1L,2L)
  if(shared.score.pars){
    score.group <- c(1L,1L)
  }
  n.score.groups <- max(score.group)
  pm <- array(NA_real_,c(n.score.groups,2,n.cat))
  pm[1,1,] <- c(.65,.25,.10)
  pm[1,2,] <- c(.20,.35,.45)
  if(n.score.groups==2){
    pm[2,1,] <- c(.50,.35,.15)
    pm[2,2,] <- c(.15,.30,.55)
  }
  pm.use <- pm[score.group,,,drop=FALSE]
  scores <- array(NA_integer_,c(n.classifiers,n.samples,n.samples))
}else{
  scores <- matrix(NA_integer_,n.samples,n.samples)
}
for(i in 1:(n.samples-1)){
  for(j in (i+1):n.samples){
    q <- 2-(trueID[i]==trueID[j])
    if(multicat){
      for(o in 1:n.classifiers){
        scores[o,i,j] <- sample.int(n.cat,1,prob=pm.use[o,q,])
      }
    }else{
      scores[i,j] <- rpois(1,lam[q])
    }
  }
}
stopifnot(length(napair) %in% c(0,2))
if(length(napair)==2){
  stopifnot(all(!is.na(napair)),napair[1]>=1,napair[2]<=n.samples,napair[1]<napair[2])
  if(multicat){
    scores[,napair[1],napair[2]] <- NA_integer_
    # Also test a pair missing only one classifier.
    scores[1,1,6] <- NA_integer_
  }else{
    scores[napair[1],napair[2]] <- NA_integer_
  }
}
# Preserve integer storage in this test to exercise the compiled NA handling.
stopifnot(is.integer(scores))
validation <- matrix(0,n.samples,n.samples)
if(validation.mode=="validate"){
  validation[1,2] <- 1
  validation[1,4] <- 2
}
score.lp <- function(i,j,q){
  out <- 0
  if(multicat){
    for(o in 1:n.classifiers){
      if(!is.na(scores[o,i,j])){
        out <- out+log(pm.use[o,q,scores[o,i,j]])
      }
    }
  }else{
    if(!is.na(scores[i,j])){
      out <- dpois(scores[i,j],lam[q],log=TRUE)
    }
  }
  return(out)
}

# Enumerate restricted-growth strings (one representative per partition).
setparts <- function(n){
  out <- list()
  rec <- function(v,mx){
    if(length(v)==n){
      out[[length(out)+1]] <<- v
      return()
    }
    for(b in 1:(mx+1)){
      rec(c(v,b),max(mx,b))
    }
  }
  rec(1,1)
  return(do.call(rbind,out))
}
P <- setparts(n.samples)
hd <- function(x){
  if(x==0){
    return(log(1-p.y))
  }
  return(log(p.y)+dpois(x,lambda.y,log=TRUE)-ppois(0,lambda.y,lower.tail=FALSE,log.p=TRUE))
}
rowlp <- function(y){
  if(obs=="Hurdle"){
    return(sum(vapply(y,hd,numeric(1))))
  }
  if(any(y>1)){
    return(-Inf)
  }
  return(sum(dbinom(y,1,p.y,log=TRUE)))
}
key <- function(id){
  return(paste(match(id,unique(id)),collapse=""))
}
res <- list()
for(r in 1:nrow(P)){
  id <- P[r,]
  C <- max(id)
  if(C<=M){
    lp <- 0
    for(b in 1:C){
      y <- tabulate(this.k[id==b],K)
      lp <- lp+rowlp(y)+sum(lfactorial(y))
    }
    for(i in 1:(n.samples-1)){
      for(j in (i+1):n.samples){
        q <- 2-(id[i]==id[j])
        if(validation[i,j]>0 && validation[i,j]!=q){
          lp <- -Inf
        }else{
          lp <- lp+score.lp(i,j,q)
        }
      }
    }
    if(is.finite(lp)){
      for(N in C:M){
        l <- lp+dpois(N,lambda.N,log=TRUE)+lfactorial(N)-lfactorial(N-C)+(N-C)*rowlp(rep(0,K))
        res[[length(res)+1]] <- data.frame(key=key(id),N=N,lp=l)
      }
    }
  }
}
ex <- do.call(rbind,res)
ex$p <- exp(ex$lp-max(ex$lp))
ex$p <- ex$p/sum(ex$p)
exN <- tapply(ex$p,ex$N,sum)
exP <- tapply(ex$p,ex$key,sum)

# Build model, holding all detection and score parameters fixed.
initID <- seq_len(n.samples)
extra <- list()
constants <- list(M=M,n.samples=n.samples,K=K,scores=scores)
if(multicat){
  constants <- c(constants,list(n.classifiers=n.classifiers,n.cat=n.cat,score.group=score.group,n.score.groups=n.score.groups))
  extra$n.classifiers <- n.classifiers
}
if(validated){
  dat <- list(this.k=this.k,K=K,scores=scores,validation=validation)
  if(multicat){
    dat$n.cat <- n.cat
  }
  v <- get(init.name)(data=dat,M=M,initTrue=FALSE,score.init=NULL)
  initID <- v$ID
  constants$validation <- v$validation
  extra <- c(extra,v[c("n.groups","group.size","group.members","group.y","incompatible")])
}
y.true <- matrix(0,M,K)
for(l in 1:n.samples){
  y.true[initID[l],this.k[l]] <- y.true[initID[l],this.k[l]]+1
}
z <- 1*(rowSums(y.true)>0)
inits <- list(z=z,N=sum(z),lambda.N=lambda.N,ID=initID,y.true=y.true,capcounts=rowSums(y.true),logit_p.y=qlogis(p.y))
if(multicat){
  inits$pi.match <- pm
}else{
  inits$lambda.match <- lam
}
if(obs=="Hurdle"){
  inits$lambda.y <- lambda.y
}
cat("Building model...\n")
flush.console()
Rmodel <- nimbleModel(NimModel,constants=constants,data=list(y.true=matrix(NA,M,K),scores.dummy=0),inits=inits,check=FALSE)
conf <- configureMCMC(Rmodel,nodes=NULL,monitors=c("N","ID"))
calcNodes.y.true <- Rmodel$expandNodeNames("y.true")
score.node <- Rmodel$expandNodeNames("scores.dummy")
calcNodes.all <- c(calcNodes.y.true,score.node)
N.node <- Rmodel$expandNodeNames("N")
base.control <- c(list(M=M,K=K,n.samples=n.samples,this.k=this.k,calcNodes.y.true=calcNodes.y.true,scores=scores,score.node=score.node),extra)
if("ID" %in% samplers){
  conf$addSampler(target="y.true",type='IDSampler',control=c(base.control,list(calcNodes.all=calcNodes.all)),silent=TRUE)
}
if("Z" %in% samplers){
  conf$addSampler(target="N",type='zSampler',control=list(z.ups=3,M=M,y.nodes=calcNodes.y.true,N.node=N.node,
     z.nodes=Rmodel$expandNodeNames("z"),calcNodes=c(N.node,calcNodes.y.true)),silent=TRUE)
}
if("SM" %in% samplers){
  sm.anchor.probs <- c(1,1,1)/3
  if(validated){
    pairs <- which(upper.tri(v$incompatible) & v$incompatible==0,arr.ind=TRUE)
  }else{
    pairs <- which(upper.tri(matrix(0,n.samples,n.samples)),arr.ind=TRUE)
    if(obs=="Bernoulli"){
      pairs <- pairs[this.k[pairs[,1]]!=this.k[pairs[,2]],,drop=FALSE]
    }
  }
  sm.ups <- 3
  if(nrow(pairs)==0){
    pairs <- matrix(c(1,1),1,2)
    cdf <- matrix(1,1,2)
    sm.ups <- 0
  }else{
    llr <- numeric(nrow(pairs))
    for(r in seq_len(nrow(pairs))){
      a <- pairs[r,1]
      b <- pairs[r,2]
      aa <- a
      bb <- b
      if(validated){
        aa <- v$group.members[a,seq_len(v$group.size[a])]
        bb <- v$group.members[b,seq_len(v$group.size[b])]
      }
      for(i in aa){
        for(j in bb){
          llr[r] <- llr[r]+score.lp(min(i,j),max(i,j),1)-score.lp(min(i,j),max(i,j),2)
        }
      }
    }
    w.amb <- exp(-0.5*abs(llr))
    w.match <- plogis(llr)
    cdf <- cbind(cumsum(w.amb/sum(w.amb)),cumsum(w.match/sum(w.match)))
    cdf[nrow(cdf),] <- 1
  }
  conf$addSampler(target="y.true",type='IDSamplerSM',control=c(base.control,list(N.node=N.node,
     calcNodes.all=c(N.node,calcNodes.all),sm.ups=sm.ups,sm.report=0,sm.anchor.probs=sm.anchor.probs,
     sm.anchor.pairs=unname(pairs),sm.anchor.cdf=cdf)),silent=TRUE)
}
cat("Building MCMC...\n")
flush.console()
Rmcmc <- buildMCMC(conf)
cat("Compiling model...\n")
flush.console()
Cmodel <- compileNimble(Rmodel)
cat("Compiling MCMC...\n")
flush.console()
Cmcmc <- compileNimble(Rmcmc,project=Rmodel)
set.seed(seed)
cat("Running MCMC...\n")
flush.console()
Cmcmc$run(niter)
S <- as.matrix(Cmcmc$mvSamples)
stopifnot(is.finite(burn),burn>=0,burn<1)
S <- S[complete.cases(S),,drop=FALSE]
S <- S[(floor(nrow(S)*burn)+1):nrow(S),,drop=FALSE]
Ns <- S[,"N"]
IDs <- S[,grep("^ID",colnames(S)),drop=FALSE]
keys <- apply(IDs,1,key)
stopifnot(all(keys %in% names(exP)),all(Ns %in% as.numeric(names(exN))))
# Also check joint partition/N support and TV, not just the marginal distributions.
exJ <- setNames(ex$p,paste(ex$key,ex$N,sep=":"))
mc.keys <- paste(keys,Ns,sep=":")
stopifnot(all(mc.keys %in% names(exJ)))
mcJ <- table(factor(mc.keys,levels=names(exJ)))/length(mc.keys)
mcN <- table(factor(Ns,levels=names(exN)))/length(Ns)
mcP <- table(factor(keys,levels=names(exP)))/length(keys)
tvN <- 0.5*sum(abs(mcN-exN))
tvP <- 0.5*sum(abs(mcP-exP))
tvJ <- 0.5*sum(abs(mcJ-exJ))
h <- floor(length(keys)/2)
tvHalf <- 0.5*sum(abs(table(factor(keys[1:h],levels=names(exP)))/h-table(factor(keys[(h+1):(2*h)],levels=names(exP)))/h))
storedLP <- Cmodel$getLogProb()
recalcLP <- Cmodel$calculate()
stopifnot(isTRUE(all.equal(storedLP,recalcLP,tolerance=1e-8)))
y.check <- matrix(0,M,K)
for(l in seq_len(n.samples)){
  y.check[Cmodel$ID[l],this.k[l]] <- y.check[Cmodel$ID[l],this.k[l]]+1
}
stopifnot(all(y.check==Cmodel$y.true),all(rowSums(y.check)==Cmodel$capcounts),
          sum(rowSums(y.check)>0)==Cmodel$n,sum(Cmodel$z)==Cmodel$N,all(Cmodel$z[Cmodel$ID]==1))
cat(sprintf("%s [%s] niter=%d TV(N)=%.4f TV(partition)=%.4f TV(joint)=%.4f TV(half vs half)=%.4f E[N] exact=%.3f mcmc=%.3f\n",
    suffix,paste(samplers,collapse="+"),niter,tvN,tvP,tvJ,tvHalf,sum(as.numeric(names(exN))*exN),mean(Ns)))
if(length(napair)==2){
  matched <- vapply(strsplit(ex$key,""),function(x){
    return(x[napair[1]]==x[napair[2]])
  },logical(1))
  cat("Missing-score pair match probability: exact",sum(ex$p[matched]),"MCMC",mean(IDs[,napair[1]]==IDs[,napair[2]]),"\n")
}
cat("N exact:",round(exN,4),"\nN MCMC:",round(as.numeric(mcN),4),"\n")
top <- head(order(-exP),6)
print(round(rbind(exact=exP[top],mcmc=as.numeric(mcP[top])),4))
cat("Stored/recalculated logProb:",storedLP,recalcLP,"\n")
