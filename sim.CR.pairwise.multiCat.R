sim.CR.pairwise.multiCat <-
  function(lambda.N=NA,p.y=NA,lambda.y=NA,K=NA,pi.match=NA,n.classifiers=NA,seed=NA){
    library(VGAM)
    if(K==1)stop("K can't be 1 in classical CR")
    if(!is.na(seed)){
      set.seed(seed)
    }
    if(!is.matrix(pi.match))stop("pi.match must be a matrix of dimension 2 x n.cat")
    if(nrow(pi.match)!=2)stop("pi.match must be a matrix of dimension 2 x n.cat")
    
    N <- rpois(1,lambda.N)
    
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
    caught <- which(apply(y.count,c(1),sum)>0)
    y.true <- y.count
    y <- y.count[caught,]
    n <- length(caught)
    n.samples <- sum(y)
    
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
          scores[o,i,j] <- sample.int(ncol(pi.match),1,prob=pi.match[match.type[i,j],])
        }
      }
    }
    
    out<-list(this.k=this.k,scores=scores,match.type=match.type,ID=ID,n.samples=n.samples,
              K=K,N=N,n=n,y=y,n.cat=ncol(pi.match),seed=seed)
    return(out)
  }
