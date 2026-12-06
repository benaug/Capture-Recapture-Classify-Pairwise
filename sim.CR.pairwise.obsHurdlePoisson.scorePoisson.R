sim.CR.pairwise.obsHurdlePoisson.scorePoisson <-
  function(lambda.N=NA,p.y=NA,lambda.y=NA,K=NA,lambda.match=NA,seed=NULL){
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
    return(out)
  }
