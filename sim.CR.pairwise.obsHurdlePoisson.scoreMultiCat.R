sim.CR.pairwise.obsHurdlePoisson.scoreMultiCat <-
  function(lambda.N=NA,p.y=NA,lambda.y=NA,K=NA,pi.match=NA,n.classifiers=NA,seed=NULL){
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
    return(out)
  }
