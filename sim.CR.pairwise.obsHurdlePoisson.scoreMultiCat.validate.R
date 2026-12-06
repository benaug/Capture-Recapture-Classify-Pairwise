#Expand shared design probabilities to classifier-specific arrays.
expand.validation.score <- function(x,n.classifiers,n.cat){
  if(is.matrix(x)){
    if(!identical(dim(x),c(2L,as.integer(n.cat)))){
      stop("validation.score must have two match-status rows and n.cat columns.")
    }
    x <- array(rep(as.vector(x),each=n.classifiers),c(n.classifiers,2,n.cat))
  }
  if(length(dim(x))!=3 || any(dim(x)!=c(n.classifiers,2,n.cat)) ||
     any(!is.finite(x)) || any(x<=0) || any(abs(apply(x,c(1,2),sum)-1)>1e-8)){
    stop("Supply positive normalized design probabilities for each classifier and match status.")
  }
  return(x)
}

#Select pairs using observed scores only; reveal true labels only after selection.
#validation.strategy: random, high, match-favoring, ambiguous, stratified.
#n.validate is an absolute budget; validation.fraction is an alternative fraction of eligible pairs.
#Ambiguity targets P(match|score)=0.5 using rough design parameters, not true simulated IDs.
validate.pairs <- function(data,n.validate=0,validation.strategy="high",validation.fraction=NULL,
                           validation.score=NULL,validation.prior=0.02,
                           validation.strata=5,validation.seed=NULL){
  validation.strategy <- match.arg(validation.strategy,c("random","high","match-favoring","ambiguous","stratified"))
  if(length(n.validate)!=1 || !is.finite(n.validate) || n.validate<0 || n.validate!=floor(n.validate)){
    stop("n.validate must be a nonnegative integer.")
  }
  if(!is.null(validation.seed)){
    set.seed(validation.seed)
  }
  observed <- apply(!is.na(data$scores),c(2,3),any)
  pairs <- which(upper.tri(observed) & observed,arr.ind=TRUE)
  if(data$obsmod=="Bernoulli"){
    pairs <- pairs[data$this.k[pairs[,1]]!=data$this.k[pairs[,2]],,drop=FALSE]
  }
  n.eligible <- nrow(pairs)
  if(!is.null(validation.fraction)){
    if(length(validation.fraction)!=1 || !is.finite(validation.fraction) ||
       validation.fraction<0 || validation.fraction>1 || n.validate!=0){
      stop("Supply a fraction in [0,1] with n.validate=0, or an absolute budget.")
    }
    n.validate <- round(validation.fraction*n.eligible)
  }
  if(n.validate>n.eligible){
    warning("Validation budget exceeds eligible pairs; validating all eligible pairs.")
    n.validate <- n.eligible
  }
  selected <- integer(0)
  if(n.validate>0){
    if(validation.strategy!="random"){
      if(is.null(validation.score)){
        validation.score <- matrix(0.05,2,data$n.cat)
        validation.score[1,1] <- 0.95
        validation.score[2,data$n.cat] <- 0.95
        validation.score <- validation.score/rowSums(validation.score)
      }
      validation.score <- expand.validation.score(validation.score,dim(data$scores)[1],data$n.cat)
      ss <- numeric(n.eligible)
      for(r in seq_len(n.eligible)){
        for(o in seq_len(dim(data$scores)[1])){
          x <- data$scores[o,pairs[r,1],pairs[r,2]]
          if(!is.na(x)){
            ss[r] <- ss[r]+log(validation.score[o,1,x])-log(validation.score[o,2,x])
          }
        }
      }
    }
    if(validation.strategy=="random"){
      selected <- sample.int(n.eligible,n.validate)
    }else if(validation.strategy=="high"){
      #Highest combined design LLR first; break ties randomly.
      selected <- order(-ss,runif(n.eligible))[seq_len(n.validate)]
    }else if(validation.strategy=="ambiguous" || validation.strategy=="match-favoring"){
      if(length(validation.prior)!=1 || !is.finite(validation.prior) || validation.prior<=0 || validation.prior>=1){
        stop("Supply a match prior in (0,1).")
      }
      log.odds <- qlogis(validation.prior)+ss
      if(validation.strategy=="ambiguous"){
        selected <- order(abs(log.odds),runif(n.eligible))[seq_len(n.validate)]
      }else{
        selected <- order(-log.odds,runif(n.eligible))[seq_len(n.validate)]
      }
    }else{
      #Equal-sized observed-score rank strata; distribute the budget as evenly as possible.
      if(length(validation.strata)!=1 || !is.finite(validation.strata) ||
         validation.strata<1 || validation.strata!=floor(validation.strata)){
        stop("validation.strata must be a positive integer.")
      }
      n.strata <- min(validation.strata,n.eligible)
      ord <- order(ss,runif(n.eligible))
      strata <- split(ord,ceiling(seq_len(n.eligible)*n.strata/n.eligible))
      #Shuffle within strata, then take one from each nonempty stratum per round.
      strata <- lapply(strata,function(x){
        return(x[sample.int(length(x))])
      })
      selected <- integer(n.validate)
      pos <- 0
      for(r in seq_len(max(lengths(strata)))){
        for(h in sample.int(n.strata)){
          if(pos<n.validate && length(strata[[h]])>=r){
            pos <- pos+1
            selected[pos] <- strata[[h]][r]
          }
        }
      }
    }
  }
  validation <- matrix(0,dim(data$scores)[2],dim(data$scores)[3])
  if(length(selected)>0){
    chosen <- pairs[selected,,drop=FALSE]
    validation[chosen] <- data$match.type[chosen]
  }
  data$validation <- validation
  data$n.validate <- length(selected)
  data$validation.strategy <- validation.strategy
  data$n.validation.eligible <- n.eligible
  return(data)
}

sim.CR.pairwise.obsHurdlePoisson.scoreMultiCat.validate <-
  function(lambda.N=NA,p.y=NA,lambda.y=NA,K=NA,pi.match=NA,n.classifiers=NA,seed=NULL,n.validate=0,validation.strategy="high",
           validation.fraction=NULL,validation.score=NULL,validation.prior=0.02,
           validation.strata=5,validation.seed=NULL){
    library(VGAM)
    if(K==1){
      stop("K can't be 1 in classical CR")
    }
    if(!is.null(seed)&&!is.na(seed)){
      set.seed(seed)
    }
    #Accept a shared 2 x n.cat matrix or classifier-specific array.
    if(is.matrix(pi.match)){
      if(nrow(pi.match)!=2){
        stop("pi.match must have two match-status rows")
      }
      n.cat <- ncol(pi.match)
      pi.match <- array(rep(as.vector(pi.match),each=n.classifiers),
                        dim=c(n.classifiers,2,n.cat))
    }else{
      if(length(dim(pi.match))!=3 || dim(pi.match)[1]!=n.classifiers || dim(pi.match)[2]!=2){
        stop("pi.match must have dimensions n.classifiers x 2 x n.cat")
      }
      n.cat <- dim(pi.match)[3]
    }
    if(n.cat<2 || any(!is.finite(pi.match)) || any(pi.match<0) ||
       any(abs(apply(pi.match,c(1,2),sum)-1)>1e-8)){
      stop("Each match-status probability vector must sum to one")
    }

    N <- rpois(1,lambda.N)
    if(N<1){
      stop("No individuals simulated; increase lambda.N.")
    }
    
    #Capture individuals
    y.det <- y.count <- matrix(0,N,K)
    for(i in 1:N){
      for(k in 1:K){
        y.det[i,k] <- rbinom(1,1,p.y)
        if(y.det[i,k]==1){
          y.count[i,k] <- rzapois(1,lambda.y,pobs0=0)
        }
      }
    }
    
    #discard uncaptured inds
    caught <- which(rowSums(y.count)>0)
    y.true <- y.count
    y <- y.count[caught,,drop=FALSE]
    n <- length(caught)
    n.samples <- sum(y)
    if(n.samples<2){
      stop("Fewer than two simulated samples; increase N or detection probability.")
    }
    
    #disaggregate samples
    ID <- this.k <- rep(NA,n.samples)
    idx <- 1
    for(i in 1:n){ #loop through inds (uncaptured already removed)
      for(k in 1:K){ #then occasions
        if(y[i,k]>0){ #is there at least one sample here?
          for(l in 1:y[i,k]){ #then samples
            ID[idx] <- i #ID numbers don't count uncaptured guys
            this.k[idx] <- k
            idx <- idx+1
          }
        }
      }
    }
    
    #get pairwise match scores
    match.type <- matrix(NA,n.samples,n.samples)
    scores <- array(NA,dim=c(n.classifiers,n.samples,n.samples))
    for(o in 1:n.classifiers){
      for(i in 1:(n.samples-1)){
        for(j in (i+1):n.samples){
          match.type[i,j] <- 1*(ID[i]==ID[j]) + 2*(ID[i]!=ID[j])
          scores[o,i,j] <- sample.int(n.cat,1,prob=pi.match[o,match.type[i,j],])
        }
      }
    }
    
    out<-list(this.k=this.k,scores=scores,match.type=match.type,ID=ID,n.samples=n.samples,
              K=K,N=N,n=n,y=y,n.cat=n.cat,seed=seed)
    out$obsmod <- "HurdlePoisson"
    out <- validate.pairs(out,n.validate=n.validate,validation.strategy=validation.strategy,
                          validation.fraction=validation.fraction,validation.score=validation.score,
                          validation.prior=validation.prior,validation.strata=validation.strata,
                          validation.seed=validation.seed)
    return(out)
  }
