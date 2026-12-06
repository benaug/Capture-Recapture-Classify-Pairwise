#Select pairs using observed scores only; reveal true labels only after selection.
#validation.strategy: random, high, match-favoring, ambiguous, stratified.
#n.validate is an absolute budget; validation.fraction is an alternative fraction of eligible pairs.
#Ambiguity targets P(match|score)=0.5 using rough design parameters, not true simulated IDs.
validate.pairs <- function(data,n.validate=0,validation.strategy="high",validation.fraction=NULL,
                           validation.score=c(16,6),validation.prior=0.02,
                           validation.strata=5,validation.seed=NULL){
  validation.strategy <- match.arg(validation.strategy,c("random","high","match-favoring","ambiguous","stratified"))
  if(length(n.validate)!=1 || !is.finite(n.validate) || n.validate<0 || n.validate!=floor(n.validate)){
    stop("n.validate must be a nonnegative integer.")
  }
  if(!is.null(validation.seed)){
    set.seed(validation.seed)
  }
  pairs <- which(upper.tri(data$scores) & !is.na(data$scores),arr.ind=TRUE)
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
    ss <- data$scores[pairs]
    if(validation.strategy=="random"){
      selected <- sample.int(n.eligible,n.validate)
    }else if(validation.strategy=="high"){
      #Highest observed scores first; break ties randomly.
      selected <- order(-ss,runif(n.eligible))[seq_len(n.validate)]
    }else if(validation.strategy=="ambiguous" || validation.strategy=="match-favoring"){
      if(length(validation.score)!=2 || any(!is.finite(validation.score)) || any(validation.score<=0) ||
         length(validation.prior)!=1 || !is.finite(validation.prior) || validation.prior<=0 || validation.prior>=1){
        stop("Supply positive design score means and a match prior in (0,1).")
      }
      log.odds <- qlogis(validation.prior)+dpois(ss,validation.score[1],log=TRUE)-
        dpois(ss,validation.score[2],log=TRUE)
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
  validation <- matrix(0,nrow(data$scores),ncol(data$scores))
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

sim.CR.pairwise.obsHurdlePoisson.scorePoisson.validate <-
  function(lambda.N=NA,p.y=NA,lambda.y=NA,K=NA,lambda.match=NA,seed=NULL,n.validate=0,validation.strategy="high",
           validation.fraction=NULL,validation.score=c(16,6),validation.prior=0.02,
           validation.strata=5,validation.seed=NULL){
    library(VGAM)
    if(K==1){
      stop("K can't be 1 in classical CR")
    }
    if(!is.null(seed)&&!is.na(seed)){
      set.seed(seed)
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
    scores <- match.type <- matrix(NA,n.samples,n.samples)
    for(i in 1:(n.samples-1)){
      for(j in (i+1):n.samples){
        match.type[i,j] <- 1*(ID[i]==ID[j]) + 2*(ID[i]!=ID[j])
        scores[i,j] <- rpois(1,lambda.match[match.type[i,j]])
      }
    }
    
    out<-list(this.k=this.k,scores=scores,match.type=match.type,ID=ID,n.samples=n.samples,
              K=K,N=N,n=n,y=y,seed=seed)
    out$obsmod <- "HurdlePoisson"
    out <- validate.pairs(out,n.validate=n.validate,validation.strategy=validation.strategy,
                          validation.fraction=validation.fraction,validation.score=validation.score,
                          validation.prior=validation.prior,validation.strata=validation.strata,
                          validation.seed=validation.seed)
    return(out)
  }
