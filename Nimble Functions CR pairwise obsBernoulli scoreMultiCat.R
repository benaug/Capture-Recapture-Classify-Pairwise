#Vectorized Bernoulli encounter history likelihood.
#Excluded individuals must have all-zero histories.
dBernoulliVector <- nimbleFunction(
  run = function(x=double(1),p.y=double(0),z=double(0),K=double(0),log=integer(0)) {
    returnType(double(0))
    logProb <- 0
    for(k in 1:K){
      if(x[k]!=0 & x[k]!=1){
        logProb <- -Inf
      }else{
        logProb <- logProb+dbinom(x[k],size=1,prob=z*p.y,log=TRUE)
      }
    }
    if(log){
      return(logProb)
    }else{
      return(exp(logProb))
    }
  }
)

#RNG dummy, consistent with the hurdle observation model.
rBernoulliVector <- nimbleFunction(
  run = function(n=integer(0),p.y=double(0),z=double(0),K=double(0)) {
    returnType(double(1))
    return(rep(0,K))
  }
)

Getcapcounts <- nimbleFunction(
  run = function(y.true=double(2)){
    returnType(double(1))
    M <- nimDim(y.true)[1]
    K <- nimDim(y.true)[2]
    capcounts <- numeric(M, value = 0)
    for(i in 1:M){
      capcounts[i] <- sum(y.true[i,1:K])
    }
    return(capcounts)
  }
)
Getncap <- nimbleFunction(
  run = function(capcounts=double(1),ID=double(1)){ #don't need ID, but nimble requires is it used in a function 
    returnType(double(0))
    M <- nimDim(capcounts)[1]
    nstate <- numeric(M, value = 0)
    for(i in 1:M){
      if(capcounts[i]>0){
        nstate[i] <- 1
      }
    }
    n.cap <- sum(nstate)
    return(n.cap)
  }
)

# revised SCR zSampler, without spatial lam nodes.
zSampler <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model, mvSaved, target, control) {
    M <- control$M
    z.ups <- control$z.ups
    y.nodes <- control$y.nodes
    N.node <- control$N.node
    z.nodes <- control$z.nodes
    calcNodes <- control$calcNodes
  },
  run = function() {
    #build lists once per sweep using current latent IDs
    z.on <- rep(0,M)
    z.off <- rep(0,M)
    non.curr <- 0
    noff.curr <- 0
    for(i in 1:M){
      if(model$capcounts[i]==0){
        if(model$z[i]==1){
          non.curr <- non.curr+1
          z.on[non.curr] <- i
        }else{
          noff.curr <- noff.curr+1
          z.off[noff.curr] <- i
        }
      }
    }
    for(up in 1:z.ups){ #how many updates per iteration?
      #propose to add/subtract 1
      updown <- rbinom(1,1,0.5) #p=0.5 is symmetric. If you change this, must account for asymmetric proposal
      if(updown==0){#subtract
        non.init <- non.curr
        if(non.init>0){
          pick.pos <- rcat(1,rep(1/non.init,non.init))
          pick <- z.on[pick.pos]
          N.init <- model$N[1]
          #get initial logprobs for N and y
          lp.initial.N <- model$getLogProb(N.node)
          lp.initial.y <- model$getLogProb(y.nodes[pick])

          #propose new N/z
          model$N[1] <<-  model$N[1] - 1
          model$z[pick] <<- 0
          
          #get proposed logprobs for N and y
          lp.proposed.N <- model$calculate(N.node)
          lp.proposed.y <- model$calculate(y.nodes[pick]) #will always be 0

          #MH step
          log_MH_ratio <- (lp.proposed.N + lp.proposed.y) - (lp.initial.N + lp.initial.y) + log(non.init/N.init) #removal proposal correction
          accept <- decide(log_MH_ratio)

          if(accept) {
            mvSaved["N",1][1] <<- model[["N"]]
            mvSaved["z",1][pick] <<- model[["z"]][pick]
            #move accepted individual from on list to off list.
            z.on[pick.pos] <- z.on[non.curr]
            z.on[non.curr] <- 0
            non.curr <- non.curr-1
            noff.curr <- noff.curr+1
            z.off[noff.curr] <- pick
          }else{
            model[["N"]] <<- mvSaved["N",1][1]
            model[["z"]][pick] <<- mvSaved["z",1][pick]
            model$calculate(y.nodes[pick])
            model$calculate(N.node)
          }
        }
      }else{#add
        if(noff.curr>0){
          pick.pos <- rcat(1,rep(1/noff.curr,noff.curr))
          pick <- z.off[pick.pos]
          N.init <- model$N[1]
          #get initial logprobs for N and y
          lp.initial.N <- model$getLogProb(N.node)
          lp.initial.y <- model$getLogProb(y.nodes[pick]) #will always be 0
          
          #propose new N/z
          model$N[1] <<-  model$N[1] + 1
          model$z[pick] <<- 1
          
          #get proposed logprobs for N and y
          lp.proposed.N <- model$calculate(N.node)
          lp.proposed.y <- model$calculate(y.nodes[pick])
          
          #MH step
          log_MH_ratio <- (lp.proposed.N + lp.proposed.y) - (lp.initial.N + lp.initial.y) + log((N.init+1)/(non.curr+1)) #addition proposal correction
          accept <- decide(log_MH_ratio)
          if(accept) {
            mvSaved["N",1][1] <<- model[["N"]]
            mvSaved["z",1][pick] <<- model[["z"]][pick]
            #move accepted individual from off list to on list.
            z.off[pick.pos] <- z.off[noff.curr]
            z.off[noff.curr] <- 0
            noff.curr <- noff.curr-1
            non.curr <- non.curr+1
            z.on[non.curr] <- pick
          }else{
            model[["N"]] <<- mvSaved["N",1][1]
            model[["z"]][pick] <<- mvSaved["z",1][pick]
            model$calculate(y.nodes[pick])
            model$calculate(N.node)
          }
        }
      }
    }
    #copy back to mySaved to update logProbs which was not done above
    copy(from = model, to = mvSaved, row = 1, nodes = calcNodes, logProb = TRUE)
  },
  methods = list( reset = function () {} )
)


#ID update with uniform recipient proposals and transfer/exchange moves.
#Log density of one pairwise score, match type q (1 = same ID, 2 = different ID).
#Categorical score s in 1:n.cat from classifier o, same as dcat(s, pi.match[o,q,1:n.cat]).
#pi.match is [classifier, match type, category]; the model decides whether classifiers share parameters.
pairLogDens <- nimbleFunction(
  run = function(s = double(0), q = double(0), o = double(0), pi.match = double(3)) {
    returnType(double(0))
    return(log(pi.match[o,q,s]))
  }
)

#Scores matrix distribution
dPairScores <- nimbleFunction(
  run = function(x = double(0), pi.match = double(3), ID = double(1), scores = double(3),
                 n.samples = integer(0), n.classifiers = integer(0), log = integer(0)) {
    returnType(double(0))
    logProb <- 0
    if(n.samples<2){
      return(1-log) #empty pair likelihood
    }
    for(l1 in 1:(n.samples-1)){
      for(l2 in (l1+1):n.samples){
        q <- 2
        if(ID[l1]==ID[l2]){
          q <- 1
        }
        for(o in 1:n.classifiers){
          if(!is.na(scores[o,l1,l2])){
            logProb <- logProb + pairLogDens(s=scores[o,l1,l2], q=q, o=o, pi.match=pi.match)
          }
        }
      }
    }
    if(log){
      return(logProb)
    }else{
      return(exp(logProb))
    }
  }
)

#used to make nimble happy, not used.
rPairScores <- nimbleFunction(
  run = function(n = integer(0), pi.match = double(3), ID = double(1), scores = double(3),
                 n.samples = integer(0), n.classifiers = integer(0)) {
    returnType(double(0))
    return(0)
  }
)


IDSampler <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model, mvSaved, target, control) {
    M <-control$M
    K <- control$K
    n.samples <- control$n.samples
    this.k <- control$this.k
    calcNodes.y.true <- control$calcNodes.y.true
    scores <- control$scores
    storage.mode(scores) <- "double"
    score.node <- control$score.node
    n.classifiers <- control$n.classifiers 
    calcNodes.all <- control$calcNodes.all
  },
  run = function() {
    z <- model$z
    y.true <- model$y.true
    ID <- model$ID
    z.on <- which(z==1)
    N.on <- length(z.on)
    if(n.samples==0 | N.on<2){
      return()
    }
    #Linked lists for score likelihood differences and direct occasion lookup.
    head <- rep(0,M)
    next.sample <- rep(0,n.samples)
    prev.sample <- rep(0,n.samples)
    capcounts <- rep(0,M)
    pos.on <- rep(0,M)
    sample.idx <- matrix(0,M,K)
    for(h in 1:N.on){
      pos.on[z.on[h]] <- h
    }
    for(l in 1:n.samples){
      i <- ID[l]
      sample.idx[i,this.k[l]] <- l
      next.sample[l] <- head[i]
      if(head[i]>0){
        prev.sample[head[i]] <- l
      }
      head[i] <- l
      capcounts[i] <- capcounts[i]+1
    }
    n <- sum(capcounts>0)
    any.accept <- FALSE
    for(l in 1:n.samples){
      k <- this.k[l]
      ID.curr <- ID[l]
      #Uniform recipient among included IDs other than the focal ID.
      #Forward and reverse probabilities are both 1/(N.on-1).
      pick.pos <- floor(runif(1,0,N.on-1))+1
      if(pick.pos>=pos.on[ID.curr]){
        pick.pos <- pick.pos+1
      }
      ID.cand <- z.on[pick.pos]
      check.l <- sample.idx[ID.cand,k]
      swapped <- c(ID.curr,ID.cand)
      #Exclude the exchanged sample from the focal score delta: that pair
      #remains a nonmatch. Evaluate both deltas using the old linked lists.
      delta.scores <- scoreDelta(l,ID.curr,ID.cand,head,next.sample,check.l)
      delta.y <- 0
      if(check.l>0){
        delta.scores <- delta.scores+scoreDelta(check.l,ID.cand,ID.curr,head,next.sample,l)
        #Exchange leaves both encounter histories unchanged.
      }else{
        #Transfer changes two histories. Retain full row likelihoods.
        lp.initial.y <- model$getLogProb(calcNodes.y.true[swapped])
        model$y.true[ID.curr,k] <<- 0
        model$y.true[ID.cand,k] <<- 1
        delta.y <- model$calculate(calcNodes.y.true[swapped])-lp.initial.y
      }
      log_MH_ratio <- delta.y+delta.scores
      accept <- decide(log_MH_ratio)
      if(accept){
        any.accept <- TRUE
        ID[l] <- ID.cand
        model$ID[l] <<- ID.cand
        sample.idx[ID.cand,k] <- l
        sample.idx[ID.curr,k] <- check.l
        prev.l <- prev.sample[l]
        next.l <- next.sample[l]
        if(check.l>0){
          #Replace each sample with the other at its original list position.
          #The two lists are disjoint, so their neighbor indices cannot overlap.
          prev.m <- prev.sample[check.l]
          next.m <- next.sample[check.l]
          if(prev.l>0){
            next.sample[prev.l] <- check.l
          }else{
            head[ID.curr] <- check.l
          }
          if(next.l>0){
            prev.sample[next.l] <- check.l
          }
          if(prev.m>0){
            next.sample[prev.m] <- l
          }else{
            head[ID.cand] <- l
          }
          if(next.m>0){
            prev.sample[next.m] <- l
          }
          prev.sample[check.l] <- prev.l
          next.sample[check.l] <- next.l
          prev.sample[l] <- prev.m
          next.sample[l] <- next.m
          ID[check.l] <- ID.curr
          model$ID[check.l] <<- ID.curr
        }else{
          #Remove the focal sample from its old list and insert at new head.
          if(prev.l>0){
            next.sample[prev.l] <- next.l
          }else{
            head[ID.curr] <- next.l
          }
          if(next.l>0){
            prev.sample[next.l] <- prev.l
          }
          next.sample[l] <- head[ID.cand]
          prev.sample[l] <- 0
          if(head[ID.cand]>0){
            prev.sample[head[ID.cand]] <- l
          }
          head[ID.cand] <- l
          y.true[ID.curr,k] <- 0
          y.true[ID.cand,k] <- 1
          capcounts[ID.curr] <- capcounts[ID.curr]-1
          if(capcounts[ID.curr]==0){
            n <- n-1
          }
          if(capcounts[ID.cand]==0){
            n <- n+1
          }
          capcounts[ID.cand] <- capcounts[ID.cand]+1
        }
      }else{
        if(check.l==0){
          model$y.true[ID.curr,k] <<- y.true[ID.curr,k]
          model$y.true[ID.cand,k] <<- y.true[ID.cand,k]
          model$calculate(calcNodes.y.true[swapped])
        }
      }
    }
    #Synchronize once after the sweep.
    if(any.accept){
      model$calculate(score.node)
      model$capcounts <<- capcounts
      model$n[1] <<- n
      mvSaved["ID",1] <<- ID
      mvSaved["capcounts",1] <<- model$capcounts
      mvSaved["n",1][1] <<- model$n[1]
      copy(from=model,to=mvSaved,row=1,nodes=calcNodes.all,logProb=TRUE)
    }
  },
  methods = list(
    #only pairs switching match type contribute. Keep pairLogDens
    #as the distribution-specific interface; no analytic score shortcuts.
    scoreDelta = function(l=double(0),ID.curr=double(0),ID.cand=double(0),
                          head=double(1),next.sample=double(1),skip.sample=double(0)) {
      returnType(double(0))
      pm <- model$pi.match.use
      out <- 0
      #Old partners become nonmatches, new partners become matches.
      for(g in 1:2){
        if(g==1){
          m <- head[ID.curr]
          q.old <- 1
          q.new <- 2
        }else{
          m <- head[ID.cand]
          q.old <- 2
          q.new <- 1
        }
        while(m>0){
          if(m!=l & m!=skip.sample){
            a <- min(l,m)
            b <- max(l,m)
            for(o in 1:n.classifiers){
              if(!is.na(scores[o,a,b])){
                out <- out + pairLogDens(s=scores[o,a,b],q=q.new,o=o,pi.match=pm) -
                  pairLogDens(s=scores[o,a,b],q=q.old,o=o,pi.match=pm)
              }
            }
          }
          m <- next.sample[m]
        }
      }
      return(out)
    },
    reset = function() {}
  )
)

#Optional joint birth-split / death-merge sampler (N and n change together).
#Fixed mixture of anchor distributions; first anchor retains its ID in both directions.
#The same deterministic sample ordering is used for split and reverse split.
#No changes to the existing IDSampler or zSampler.
IDSamplerSM <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model, mvSaved, target, control) {
    M <- control$M
    K <- control$K
    n.samples <- control$n.samples
    this.k <- control$this.k
    scores <- control$scores
    storage.mode(scores) <- "double"
    n.classifiers <- control$n.classifiers
    calcNodes.y.true <- control$calcNodes.y.true
    score.node <- control$score.node
    N.node <- control$N.node
    calcNodes.all <- control$calcNodes.all
    sm.ups <- control$sm.ups
    sm.report <- control$sm.report
    calls <- 0
    anchor.probs <- control$sm.anchor.probs
    anchor.pairs <- control$sm.anchor.pairs
    anchor.cdf <- control$sm.anchor.cdf
    n.pairs <- nrow(anchor.pairs)
    #Rows: uniform split/merge, match-favoring split/merge.
    #Columns: attempts (including incompatible merges and splits at N=M), accepted, sum MH probabilities.
    diagnostics <- matrix(0,4,3)
  },
  run = function() {
    if(n.samples<2 | sm.ups<1){
      return()
    }
    ID <- model$ID
    z <- model$z
    N <- model$N[1]
    #Build linked lists and excluded-ID list once per call.
    head <- rep(0,M)
    next.sample <- rep(0,n.samples)
    z.off <- rep(0,M)
    noff <- 0
    for(i in 1:M){
      if(z[i]==0){
        noff <- noff+1
        z.off[noff] <- i
      }
    }
    for(l in 1:n.samples){
      i <- ID[l]
      next.sample[l] <- head[i]
      head[i] <- l
    }
    group <- rep(0,n.samples)
    side <- rep(0,n.samples)
    y.old.a <- rep(0,K)
    y.old.b <- rep(0,K)
    y.new.a <- rep(0,K)
    y.new.b <- rep(0,K)
    any.accept <- FALSE
    pm <- model$pi.match.use
    for(up in 1:sm.ups){
      #Fixed mixture: each component is reversible conditional on ordered anchors.
      method <- rcat(1,prob=anchor.probs)
      if(method==1){
        lo <- floor(runif(1,0,n.pairs))+1
      }else{
        #Binary search of fixed cumulative probabilities.
        u <- runif(1,0,1)
        lo <- 1
        hi <- n.pairs
        while(lo<hi){
          mid <- floor((lo+hi)/2)
          if(u<anchor.cdf[mid,1]){
            hi <- mid
          }else{
            lo <- mid+1
          }
        }
      }
      l1 <- anchor.pairs[lo,1]
      l2 <- anchor.pairs[lo,2]
      if(rbinom(1,1,0.5)==1){
        tmp <- l1
        l1 <- l2
        l2 <- tmp
      }
      a <- ID[l1]
      b <- ID[l2]
      split <- (a==b)
      diag.row <- 2*method
      if(split){
        diag.row <- diag.row-1
      }
      diagnostics[diag.row,1] <<- diagnostics[diag.row,1]+1
      pick.pos <- 0
      valid.move <- TRUE
      if(split){
        if(noff==0){
          valid.move <- FALSE
        }
      }else{
        #Reject a merge if the two histories overlap on any occasion.
        for(k in 1:K){
          if(model$y.true[a,k]+model$y.true[b,k]>1){
            valid.move <- FALSE
          }
        }
      }
      if(valid.move){
        if(split){
          pick.pos <- floor(runif(1,0,noff))+1
          b <- z.off[pick.pos]
        }
        #Anchors first; collect remaining samples from the affected linked lists.
        group[1] <- l1
        group[2] <- l2
        m <- 2
        for(g in 1:2){
          i <- a
          if(g==2){
            i <- b
          }
          l <- head[i]
          while(l>0){
            if(l!=l1 & l!=l2){
              m <- m+1
              group[m] <- l
            }
            l <- next.sample[l]
          }
        }
        #Insertion sort only the non-anchor samples: canonical order independent
        #of linked-list history or whether the current move is a split or merge.
        if(m>3){
          for(t in 4:m){
            key <- group[t]
            j <- t-1
            keep.shifting <- TRUE
            while(j>=3 & keep.shifting){
              if(group[j]>key){
                group[j+1] <- group[j]
                j <- j-1
              }else{
                keep.shifting <- FALSE
              }
            }
            group[j+1] <- key
          }
        }
        side[1] <- 1
        side[2] <- 2
        log.p.split <- 0
        #Cross-group LLR: negative for split, positive for merge.
        cross.llr <- pairLLR(l1,l2,pm)
        if(m>2){
          for(t in 3:m){
            l <- group[t]
            w1 <- 0
            w2 <- 0
            for(j in 1:(t-1)){
              llr <- pairLLR(l,group[j],pm)
              if(side[j]==1){
                w1 <- w1+llr
              }else{
                w2 <- w2+llr
              }
            }
            #Score-informed allocation, with a small probability floor to
            #preserve support for the reverse move (and avoid log(0)).
            diff <- w1-w2
            if(is.nan(diff)){
              diff <- 0
            }
            diff <- max(-30,min(30,diff))
            prob.a <- 1/(1+exp(-diff))
            prob.a <- max(0.000001,min(0.999999,prob.a))
            if(split){
              side[t] <- 2-rbinom(1,1,prob.a)
            }else{
              #Replay the reverse split: force the original assignment.
              side[t] <- 1
              if(ID[l]==b){
                side[t] <- 2
              }
            }
            if(side[t]==1){
              log.p.split <- log.p.split+log(prob.a)
              cross.llr <- cross.llr+w2
            }else{
              log.p.split <- log.p.split+log(1-prob.a)
              cross.llr <- cross.llr+w1
            }
          }
        }
        #Construct proposed encounter histories. Full row likelihoods are used.
        y.old.a <- model$y.true[a,1:K]
        y.old.b <- model$y.true[b,1:K]
        for(k in 1:K){
          y.new.a[k] <- 0
          y.new.b[k] <- 0
        }
        for(t in 1:m){
          k <- this.k[group[t]]
          if(split & side[t]==2){
            y.new.b[k] <- y.new.b[k]+1
          }else{
            y.new.a[k] <- y.new.a[k]+1
          }
        }
        swapped <- c(a,b)
        lp.old <- model$getLogProb(calcNodes.y.true[swapped])+model$getLogProb(N.node)
        #Augmentation prior 1/choose(M,N) and uniform excluded-ID proposal
        #cancel to log(N+1) for split and -log(N) for merge. Keep actual N prior.
        if(split){
          model$z[b] <<- 1
          model$N[1] <<- N+1
          log.q <- log(N+1)-log.p.split
          delta.scores <- -cross.llr
        }else{
          model$z[b] <<- 0
          model$N[1] <<- N-1
          log.q <- -log(N)+log.p.split
          delta.scores <- cross.llr
        }
        model$y.true[a,1:K] <<- y.new.a
        model$y.true[b,1:K] <<- y.new.b
        for(t in 1:m){
          l <- group[t]
          if(split & side[t]==2){
            model$ID[l] <<- b
          }else{
            model$ID[l] <<- a
          }
        }
        lp.new <- model$calculate(calcNodes.y.true[swapped])+model$calculate(N.node)
        log.MH <- lp.new-lp.old+delta.scores+log.q
        accept <- FALSE
        if(!is.nan(log.MH)){
          diagnostics[diag.row,3] <<- diagnostics[diag.row,3]+exp(min(0,log.MH))
          accept <- decide(log.MH)
        }
        if(accept){
          any.accept <- TRUE
          diagnostics[diag.row,2] <<- diagnostics[diag.row,2]+1
          if(split){
            N <- N+1
            z[b] <- 1
            z.off[pick.pos] <- z.off[noff]
            z.off[noff] <- 0
            noff <- noff-1
          }else{
            N <- N-1
            z[b] <- 0
            noff <- noff+1
            z.off[noff] <- b
          }
          #Rebuild only the two affected linked lists.
          head[a] <- 0
          head[b] <- 0
          for(t in 1:m){
            l <- group[t]
            i <- a
            if(split & side[t]==2){
              i <- b
            }
            ID[l] <- i
            next.sample[l] <- head[i]
            head[i] <- l
          }
        }else{
          #Restore all changed state, then refresh the affected log probabilities.
          model$z[b] <<- z[b]
          model$N[1] <<- N
          model$y.true[a,1:K] <<- y.old.a
          model$y.true[b,1:K] <<- y.old.b
          for(t in 1:m){
            l <- group[t]
            model$ID[l] <<- ID[l]
          }
          model$calculate(calcNodes.y.true[swapped])
          model$calculate(N.node)
        }
      }
    }
    #Full score likelihood is stale during local updates but not used there.
    #Synchronize once per sampler call after all proposals.
    if(any.accept){
      model$calculate(score.node)
      capcounts <- Getcapcounts(model$y.true)
      model$capcounts <<- capcounts
      model$n[1] <<- Getncap(capcounts,ID)
      mvSaved["ID",1] <<- ID
      mvSaved["capcounts",1] <<- model$capcounts
      mvSaved["n",1][1] <<- model$n[1]
      mvSaved["z",1] <<- z
      copy(from=model,to=mvSaved,row=1,nodes=calcNodes.all,logProb=TRUE)
    }
    calls <<- calls+1
    if(sm.report>0){
      if(calls %% sm.report==0){
        print("IDSamplerSM: uniform S/M, match-favoring S/M; attempts, accepted, sum MH probability")
        print(diagnostics)
      }
    }
  },
  methods = list(
    #Distribution-specific joint pair LLR; skip missing scores.
    #Only this method and its parameter argument depend on score distribution.
    pairLLR = function(l=double(0),r=double(0),pm=double(3)){
      returnType(double(0))
      i <- min(l,r)
      j <- max(l,r)
      out <- 0
      for(o in 1:n.classifiers){
        if(!is.na(scores[o,i,j])){
          out <- out+pairLogDens(s=scores[o,i,j],q=1,o=o,pi.match=pm)-
            pairLogDens(s=scores[o,i,j],q=2,o=o,pi.match=pm)
        }
      }
      return(out)
    },
    getDiagnostics = function(){
      returnType(double(2))
      return(diagnostics)
    },
    resetDiagnostics = function(){
      calls <<- 0
      for(i in 1:4){
        for(j in 1:3){
          diagnostics[i,j] <<- 0
        }
      }
    },
    reset = function(){
      resetDiagnostics()
    }
  )
)

#Verify final ID/count/membership consistency and validation.
check.CR.state <- function(model,nimbuild,tolerance=1e-8){
  M <- nrow(model$y.true)
  K <- ncol(model$y.true)
  ID <- as.numeric(model$ID)
  z <- as.numeric(model$z)
  if(anyNA(ID)||any(ID<1|ID>M|ID!=floor(ID))||any(!z %in% 0:1)||any(z[ID]!=1)){
    stop("Invalid latent IDs or membership.")
  }
  y.check <- matrix(0,M,K)
  for(l in seq_along(ID)){
    y.check[ID[l],nimbuild$this.k[l]] <- y.check[ID[l],nimbuild$this.k[l]]+1
  }
  stopifnot(all(y.check==model$y.true),all(rowSums(y.check)==model$capcounts),
            sum(rowSums(y.check)>0)==model$n,sum(z)==model$N,model$N<=M)
  stopifnot(all(y.check<=1))
  stored <- model$getLogProb()
  recalc <- model$calculate()
  stopifnot(is.finite(stored),isTRUE(all.equal(stored,recalc,tolerance=tolerance)))
  return(invisible(c(stored=stored,recalculated=recalc)))
}
