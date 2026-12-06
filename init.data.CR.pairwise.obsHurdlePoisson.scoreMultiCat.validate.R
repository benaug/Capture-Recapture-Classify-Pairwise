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

#Create indivisible known-match components, and propagate known nonmatches.
#Validation matrix: 0 or NA = unknown, 1 = match, 2 = nonmatch; either triangle accepted.
prepare.validation <- function(data,bernoulli=FALSE){
  n.samples <- length(data$this.k)
  if(n.samples<2){
    stop("At least two samples are required by these model versions.")
  }
  if(length(data$K)!=1 || !is.finite(data$K) || data$K<2 || data$K!=floor(data$K) ||
     anyNA(data$this.k) || any(data$this.k<1 | data$this.k>data$K | data$this.k!=floor(data$this.k))){
    stop("Invalid occasion indices or K.")
  }
  dims <- dim(data$scores)
  if(length(dims)!=3 || dims[1]<2 || any(dims[2:3]!=n.samples)){
    stop("scores must be a classifier x sample x sample array with at least two classifiers.")
  }
  ss <- data$scores[!is.na(data$scores)]
  if(any(!is.finite(ss) | ss<1 | ss>data$n.cat | ss!=floor(ss))){
    stop("Invalid observed category codes.")
  }
  if(is.null(data$validation)){
    validation <- matrix(0,n.samples,n.samples)
  }else{
    validation <- data$validation
  }
  if(!is.matrix(validation) || !identical(dim(validation),c(n.samples,n.samples))){
    stop("validation must be an n.samples x n.samples matrix.")
  }
  validation[is.na(validation)] <- 0
  if(any(!validation %in% 0:2) || any(diag(validation)==2)){
    stop("Validation must contain 0 (unknown), 1 (match), or 2 (nonmatch).")
  }
  both <- validation>0 & t(validation)>0
  if(any(both & validation!=t(validation))){
    stop("Conflicting validation labels in the two triangles.")
  }
  validation <- pmax(validation,t(validation))
  diag(validation) <- 0
  validation[lower.tri(validation)] <- 0
  #Union of confirmed matches. Relabeling all members implements transitive closure.
  component <- seq_len(n.samples)
  matches <- which(validation==1,arr.ind=TRUE)
  for(r in seq_len(nrow(matches))){
    a <- component[matches[r,1]]
    b <- component[matches[r,2]]
    if(a!=b){
      component[component==b] <- a
    }
  }
  component <- match(component,unique(component))
  n.groups <- max(component)
  members <- split(seq_len(n.samples),component)
  group.size <- lengths(members)
  group.members <- matrix(0,n.groups,max(group.size))
  group.y <- matrix(0,n.groups,data$K)
  for(g in seq_len(n.groups)){
    group.members[g,seq_len(group.size[g])] <- members[[g]]
    group.y[g,] <- tabulate(data$this.k[members[[g]]],nbins=data$K)
  }
  if(bernoulli && any(group.y>1)){
    stop("Confirmed matches imply repeated detection on a Bernoulli occasion.")
  }
  incompatible <- matrix(0,n.groups,n.groups)
  nonmatches <- which(validation==2,arr.ind=TRUE)
  for(r in seq_len(nrow(nonmatches))){
    a <- component[nonmatches[r,1]]
    b <- component[nonmatches[r,2]]
    if(a==b){
      stop("Confirmed nonmatch contradicts a transitive confirmed match.")
    }
    incompatible[a,b] <- incompatible[b,a] <- 1
  }
  if(bernoulli && n.groups>1){
    for(a in seq_len(n.groups-1)){
      for(b in (a+1):n.groups){
        if(any(group.y[a,]+group.y[b,]>1)){
          incompatible[a,b] <- incompatible[b,a] <- 1
        }
      }
    }
  }
  return(list(validation=validation,component=component,n.groups=n.groups,
              group.size=group.size,group.members=group.members,group.y=group.y,
              incompatible=incompatible))
}

init.data.CR.pairwise.obsHurdlePoisson.scoreMultiCat.validate <- function(data=NA,M=NA,initTrue=FALSE,score.init=NULL){
  this.k <- data$this.k
  K <- data$K
  n.samples <- length(this.k)
  v <- prepare.validation(data)
  if(initTrue){
    ID <- data$ID
  }else{
    #Initialize with confirmed components; complete-linkage merges must satisfy every
    #cross-component nonmatch constraint and the original conservative LLR threshold.
    group.ID <- seq_len(v$n.groups)
    if(v$n.groups>1 && !is.null(score.init)){
      score.init <- expand.score.init(score.init,dim(data$scores)[1])
      if(dim(score.init)[3]!=data$n.cat){
        stop("score.init category dimension differs from data$n.cat.")
      }
      #Minimum pair LLR over each component pair, preserving complete-linkage logic.
      llr <- matrix(Inf,v$n.groups,v$n.groups)
      for(i in seq_len(n.samples-1)){
        for(j in (i+1):n.samples){
          a <- v$component[i]
          b <- v$component[j]
          if(a!=b){
            value <- 0
            if(v$incompatible[a,b]==0){
              value <- score.init.LLR(data$scores,i,j,score.init)
            }
            llr[a,b] <- llr[b,a] <- min(llr[a,b],value)
          }
        }
      }
      diag(llr) <- 0
      mx <- max(llr,log(10))
      dd <- mx-llr
      diag(dd) <- 0
      if(mx>log(10)){
        group.ID <- cutree(hclust(as.dist(dd),method="complete"),h=max(0,mx-log(10)-1e-10))
      }
    }
    ID <- group.ID[v$component]
  }
  if(length(ID)!=n.samples || anyNA(ID) || any(ID<1 | ID>M | ID!=floor(ID))){
    stop("Initialized IDs outside 1:M; raise M or supply informative score.init.")
  }
  #Check the truth-initialization option as well as the normal initialization.
  group.ID <- ID[v$group.members[,1]]
  if(any(ID!=group.ID[v$component])){
    stop("Initial IDs break confirmed matches.")
  }
  if(any(v$incompatible>0 & outer(group.ID,group.ID,"=="))){
    stop("Initial IDs violate confirmed nonmatches or the Bernoulli constraint.")
  }
  y.true <- matrix(0,M,K)
  for(l in seq_len(n.samples)){
    y.true[ID[l],this.k[l]] <- y.true[ID[l],this.k[l]]+1
  }
  z <- 1*(rowSums(y.true)>0)
  N <- sum(z)
  return(c(list(y.true=y.true,z=z,ID=ID,n.samples=n.samples,this.k=this.k,N=N),v))
}
