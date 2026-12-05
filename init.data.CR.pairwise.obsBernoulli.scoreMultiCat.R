#Expand shared initialization probabilities to classifier-specific indexing.
expand.score.init <- function(score.init,n.classifiers){
  if(is.matrix(score.init)){
    if(nrow(score.init)!=2){
      stop("score.init must have two match-status rows")
    }
    score.init <- array(rep(as.vector(score.init),each=n.classifiers),
                        dim=c(n.classifiers,2,ncol(score.init)))
  }
  if(length(dim(score.init))!=3 || dim(score.init)[1]!=n.classifiers || dim(score.init)[2]!=2){
    stop("score.init must be a 2 x n.cat matrix or n.classifiers x 2 x n.cat array")
  }
  if(any(!is.finite(score.init)) || any(score.init<=0)){
    stop("score.init must be positive and finite")
  }
  return(score.init)
}

#Sum classifier-specific log likelihood ratios over observed scores.
score.init.LLR <- function(scores,i,j,score.init){
  out <- 0
  for(o in 1:dim(scores)[1]){
    ss <- scores[o,i,j]
    if(!is.na(ss)){
      out <- out+log(score.init[o,1,ss])-log(score.init[o,2,ss])
    }
  }
  return(out)
}

init.data.CR.pairwise.obsBernoulli.scoreMultiCat <- function(data=NA,M=NA,initTrue=FALSE,score.init=NULL){
  this.k <- data$this.k
  K <- data$K
  n.samples <- length(this.k)
  
  #Build y.true
  y.true <- matrix(0,M,K)
  if(initTrue==TRUE){ #initialize at truth (for testing/sanity checks)
    ID <- data$ID
  }else{ # conservative complete-linkage clustering, no forced one-sample-per-ID allocation.
    ID <- seq_len(n.samples)
    if(n.samples>1 && !is.null(score.init)){
      score.init <- expand.score.init(score.init,dim(data$scores)[1])
      llr <- matrix(0,n.samples,n.samples)
      for(i in 1:(n.samples-1)){
        for(j in (i+1):n.samples){
          llr[i,j] <- score.init.LLR(data$scores,i,j,score.init)
          llr[j,i] <- llr[i,j]
        }
      }
      #Same-occasion samples cannot share an ID under Bernoulli detection.
      #Set their LLR to zero, below the complete-linkage merge threshold.
      for(i in 1:(n.samples-1)){
        for(j in (i+1):n.samples){
          if(this.k[i]==this.k[j]){
            llr[i,j] <- 0
            llr[j,i] <- 0
          }
        }
      }
      # A merge requires every cross-cluster comparison to favor a match by > 10:1.
      mx <- max(llr,log(10))
      dd <- mx-llr
      diag(dd) <- 0
      if(mx>log(10)){
        ID <- cutree(hclust(as.dist(dd),method="complete"),h=max(0,mx-log(10)-1e-10))
      }
    }
    if(length(unique(ID))>M){
      stop("Raise M or supply informative score.init for initialization.")
    }
  }
  if(anyNA(ID) || any(ID<1 | ID>M)){
    stop("Initialized IDs outside 1:M.")
  }
  for(l in 1:n.samples){
    y.true[ID[l],this.k[l]] <- y.true[ID[l],this.k[l]]+1
  }
  if(any(y.true>1)){
    stop("Bernoulli initialization assigns multiple samples per individual-occasion.")
  }
  z <- 1*(rowSums(y.true)>0)
  N <- sum(z) #must use these z and N inits
  return(list(y.true=y.true,z=z,ID=ID,n.samples=n.samples,
              this.k=this.k,N=N))
}
