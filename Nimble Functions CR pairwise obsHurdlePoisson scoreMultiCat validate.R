#shared scalar hurdle log likelihood for observation model and MH proposals.
hurdleLogDens <- nimbleFunction(
  run = function(x=double(0),p.y=double(0),lambda.y=double(0)) {
    returnType(double(0))
    if(x==0){
      return(dbinom(0,size=1,prob=p.y,log=TRUE))
    }
    #log(dpois(x,lambda=lambda.y)/(1-dpois(0,lambda=lambda.y)))
    #log-scale calculation is more efficient (no probability-scale conversion)
    #and avoids underflow/cancellation; Poisson upper tail is P(X>0).
    if(lambda.y==0){
      if(x==1){
        return(dbinom(1,size=1,prob=p.y,log=TRUE))
      }
      return(-Inf)
    }
    return(dbinom(1,size=1,prob=p.y,log=TRUE) + 
             dpois(x,lambda=lambda.y,log=TRUE) - ppois(0,lambda=lambda.y,lower.tail=FALSE,log.p=TRUE))
  }
)

dHurdleVector <- nimbleFunction(
  run = function(x = double(1),p.y=double(0),lambda.y=double(0),z=double(0),K=double(0), log = integer(0)) {
    returnType(double(0))
    logProb <- 0
    #enforce zero detections for excluded individuals.
    if(z==0){
      if(sum(x)>0){
        logProb <- -Inf
      }
    }else{
      for(k in 1:K){
        logProb <- logProb + hurdleLogDens(x[k],p.y,lambda.y)
      }
    }
    if(log){
      return(logProb)
    }else{
      return(exp(logProb))
    }
  }
)

#RNG dummy to make nimble happy
rHurdleVector <- nimbleFunction(
  run = function(n = integer(0),p.y=double(0),lambda.y=double(0),z=double(0),K=double(0)) {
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

# N/z sampler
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
    #build lists once per sweep using current latent IDs, as in Royle-Young.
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
        #sample only undetected included individuals; skip empty list.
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


#fused likelihood from SCR V2.
#Log density of one pairwise score, match type q (1 = same ID, 2 = different ID).
pairLogDens <- nimbleFunction(
  run = function(s = double(0), q = double(0), o = double(0), pi.match = double(3)) {
    returnType(double(0))
    return(log(pi.match[o,q,s]))
  }
)

#Scores matrix distribution
dPairScores <- nimbleFunction(
  run = function(x = double(0), pi.match = double(3), ID = double(1), scores = double(3), validation = double(2),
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
        if(validation[l1,l2]>0 & validation[l1,l2]!=q){
          if(log){
            return(-Inf)
          }else{
            return(0)
          }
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
  run = function(n = integer(0), pi.match = double(3), ID = double(1), scores = double(3), validation = double(2),
                 n.samples = integer(0), n.classifiers = integer(0)) {
    returnType(double(0))
    return(0)
  }
)


#Fixed-N component transfer (and Bernoulli exchange) sampler.
#Each known-match component is an indivisible unit; incompatible moves are rejected.
IDSampler <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model,mvSaved,target,control){
    M <- control$M
    K <- control$K
    n.samples <- control$n.samples
    n.groups <- control$n.groups
    group.size <- control$group.size
    group.members <- control$group.members
    group.y <- control$group.y
    incompatible <- control$incompatible
    n.classifiers <- control$n.classifiers
    scores <- control$scores
    storage.mode(scores) <- "double"
    calcNodes.y.true <- control$calcNodes.y.true
    score.node <- control$score.node
    calcNodes.all <- control$calcNodes.all
  },
  run = function(){
    z <- model$z
    y.true <- model$y.true
    ID <- model$ID
    z.on <- which(z==1)
    N.on <- length(z.on)
    if(n.groups<1 | N.on<2){
      return()
    }
    pm <- model$pi.match.use
    head <- rep(0,M)
    next.group <- rep(0,n.groups)
    prev.group <- rep(0,n.groups)
    group.ID <- rep(0,n.groups)
    pos.on <- rep(0,M)
    for(h in 1:N.on){
      pos.on[z.on[h]] <- h
    }
    for(g in 1:n.groups){
      i <- ID[group.members[g,1]]
      group.ID[g] <- i
      next.group[g] <- head[i]
      if(head[i]>0){
        prev.group[head[i]] <- g
      }
      head[i] <- g
    }
    any.accept <- FALSE
    p.y <- model$p.y[1]
    lambda.y <- model$lambda.y[1]
    lp.for <- rep(0,N.on)
    lp.back <- rep(0,N.on)
    for(g in 1:n.groups){
      a <- group.ID[g]
      #Generalize the original hurdle proposal to all occasions in the focal component.
      for(h in 1:N.on){
        i <- z.on[h]
        lp.for[h] <- 0
        if(i==a){
          lp.for[h] <- -Inf
        }else{
          for(k in 1:K){
            if(group.y[g,k]>0){
              lp.for[h] <- lp.for[h]+hurdleLogDens(y.true[i,k]+group.y[g,k],p.y,lambda.y)
            }
          }
        }
      }
      prop.for <- exp(lp.for-max(lp.for))
      prop.for <- prop.for/sum(prop.for)
      pick.pos <- rcat(1,prob=prop.for)
      b <- z.on[pick.pos]
      exchange <- 0
      valid.move <- TRUE

      #Check all proposed recipient partners; group-internal links are unchanged.
      h <- head[b]
      while(h>0){
        if(h!=exchange){
          if(incompatible[g,h]>0){
            valid.move <- FALSE
          }
        }
        h <- next.group[h]
      }
      if(exchange>0){
        h <- head[a]
        while(h>0){
          if(h!=g){
            if(incompatible[exchange,h]>0){
              valid.move <- FALSE
            }
          }
          h <- next.group[h]
        }
      }
      if(valid.move){
        y.old.a <- y.true[a,1:K]
        y.old.b <- y.true[b,1:K]
        y.new.a <- y.old.a-group.y[g,1:K]
        y.new.b <- y.old.b+group.y[g,1:K]
        if(exchange>0){
          y.new.a <- y.new.a+group.y[exchange,1:K]
          y.new.b <- y.new.b-group.y[exchange,1:K]
        }
        #Reverse weights evaluated in the proposed count state; invalid recipients
        #are not excluded from either proposal normalization (they are rejected).
        for(h in 1:N.on){
          i <- z.on[h]
          lp.back[h] <- 0
          if(i==b){
            lp.back[h] <- -Inf
          }else{
            for(k in 1:K){
              if(group.y[g,k]>0){
                count <- y.true[i,k]
                if(i==a){
                  count <- y.new.a[k]
                }
                lp.back[h] <- lp.back[h]+hurdleLogDens(count+group.y[g,k],p.y,lambda.y)
              }
            }
          }
        }
        prop.back <- exp(lp.back-max(lp.back))
        prop.back <- prop.back/sum(prop.back)
        log.q <- log(prop.back[pos.on[a]])-log(prop.for[pick.pos])
        log.alloc <- 0
        for(k in 1:K){
          log.alloc <- log.alloc+lgamma(y.new.a[k]+1)+lgamma(y.new.b[k]+1)-
            lgamma(y.old.a[k]+1)-lgamma(y.old.b[k]+1)
        }
        #Compute LLR differences by visiting only the two affected component lists.
        delta.scores <- 0
        h <- head[a]
        while(h>0){
          if(h!=g){
            delta.scores <- delta.scores-pairLLR(g,h,pm)
            if(exchange>0){
              delta.scores <- delta.scores+pairLLR(exchange,h,pm)
            }
          }
          h <- next.group[h]
        }
        h <- head[b]
        while(h>0){
          if(h!=exchange){
            delta.scores <- delta.scores+pairLLR(g,h,pm)
            if(exchange>0){
              delta.scores <- delta.scores-pairLLR(exchange,h,pm)
            }
          }
          h <- next.group[h]
        }
        swapped <- c(a,b)
        delta.y <- 0
        changed.y <- FALSE
        for(k in 1:K){
          if(y.new.a[k]!=y.old.a[k] | y.new.b[k]!=y.old.b[k]){
            changed.y <- TRUE
          }
        }
        if(changed.y){
          lp.old <- model$getLogProb(calcNodes.y.true[swapped])
          model$y.true[a,1:K] <<- y.new.a
          model$y.true[b,1:K] <<- y.new.b
          delta.y <- model$calculate(calcNodes.y.true[swapped])-lp.old
        }
        log.MH <- delta.y+delta.scores+log.q+log.alloc
        accept <- FALSE
        if(!is.nan(log.MH)){
          accept <- decide(log.MH)
        }
        if(accept){
          any.accept <- TRUE
          y.true[a,1:K] <- y.new.a
          y.true[b,1:K] <- y.new.b
          group.ID[g] <- b
          for(r in 1:group.size[g]){
            l <- group.members[g,r]
            ID[l] <- b
            model$ID[l] <<- b
          }
          if(exchange>0){
            group.ID[exchange] <- a
            for(r in 1:group.size[exchange]){
              l <- group.members[exchange,r]
              ID[l] <- a
              model$ID[l] <<- a
            }
          }
          #Replace the two linked-list entries, or transfer g to the head of b.
          prev.g <- prev.group[g]
          next.g <- next.group[g]
          if(exchange>0){
            prev.e <- prev.group[exchange]
            next.e <- next.group[exchange]
            if(prev.g>0){
              next.group[prev.g] <- exchange
            }else{
              head[a] <- exchange
            }
            if(next.g>0){
              prev.group[next.g] <- exchange
            }
            if(prev.e>0){
              next.group[prev.e] <- g
            }else{
              head[b] <- g
            }
            if(next.e>0){
              prev.group[next.e] <- g
            }
            prev.group[exchange] <- prev.g
            next.group[exchange] <- next.g
            prev.group[g] <- prev.e
            next.group[g] <- next.e
          }else{
            if(prev.g>0){
              next.group[prev.g] <- next.g
            }else{
              head[a] <- next.g
            }
            if(next.g>0){
              prev.group[next.g] <- prev.g
            }
            next.group[g] <- head[b]
            prev.group[g] <- 0
            if(head[b]>0){
              prev.group[head[b]] <- g
            }
            head[b] <- g
          }
        }else{
          if(changed.y){
            model$y.true[a,1:K] <<- y.old.a
            model$y.true[b,1:K] <<- y.old.b
            model$calculate(calcNodes.y.true[swapped])
          }
        }
      }
    }
    if(any.accept){
      model$calculate(score.node)
      capcounts <- Getcapcounts(model$y.true)
      model$capcounts <<- capcounts
      model$n[1] <<- Getncap(capcounts,ID)
      mvSaved["ID",1] <<- ID
      mvSaved["capcounts",1] <<- model$capcounts
      mvSaved["n",1][1] <<- model$n[1]
      copy(from=model,to=mvSaved,row=1,nodes=calcNodes.all,logProb=TRUE)
    }
  },
  methods = list(
    #Sum individual score log likelihood ratios between two components.
    pairLLR = function(l=double(0),r=double(0),pm=double(3)){
      returnType(double(0))
      out <- 0.0
      for(i in 1:group.size[l]){
        for(j in 1:group.size[r]){
          a <- min(group.members[l,i],group.members[r,j])
          b <- max(group.members[l,i],group.members[r,j])
          for(o in 1:n.classifiers){
            if(!is.na(scores[o,a,b])){
              out <- out+pairLogDens(scores[o,a,b],1,o,pm)-pairLogDens(scores[o,a,b],2,o,pm)
            }
          }
        }
      }
      return(out)
    },
    reset=function(){}
  )
)

#Joint birth-split / death-merge sampler over indivisible components.
IDSamplerSM <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model, mvSaved, target, control) {
    M <- control$M
    K <- control$K
    n.samples <- control$n.samples
    n.groups <- control$n.groups
    group.size <- control$group.size
    group.members <- control$group.members
    group.y <- control$group.y
    incompatible <- control$incompatible
    n.classifiers <- control$n.classifiers
    scores <- control$scores
    storage.mode(scores) <- "double"
    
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
    if(n.groups<2 | sm.ups<1){
      return()
    }
    ID <- model$ID
    z <- model$z
    N <- model$N[1]
    #Build linked lists and excluded-ID list once per call.
    head <- rep(0,M)
    next.group <- rep(0,n.groups)
    group.ID <- rep(0,n.groups)
    z.off <- rep(0,M)
    noff <- 0
    for(i in 1:M){
      if(z[i]==0){
        noff <- noff+1
        z.off[noff] <- i
      }
    }
    for(l in 1:n.groups){
      i <- ID[group.members[l,1]]
      group.ID[l] <- i
      next.group[l] <- head[i]
      head[i] <- l
    }
    group <- rep(0,n.groups)
    side <- rep(0,n.groups)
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
      a <- group.ID[l1]
      b <- group.ID[l2]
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
        #A merge must satisfy every cross-component constraint.
        #Bernoulli occasion overlap is included in incompatible.
        l <- head[a]
        while(l>0 & valid.move){
          r <- head[b]
          while(r>0 & valid.move){
            if(incompatible[l,r]>0){
              valid.move <- FALSE
            }
            r <- next.group[r]
          }
          l <- next.group[l]
        }
      }
      if(valid.move){
        if(split){
          pick.pos <- floor(runif(1,0,noff))+1
          b <- z.off[pick.pos]
        }
        #Anchors first; collect remaining components from the affected linked lists.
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
            l <- next.group[l]
          }
        }
        #Insertion sort only the non-anchor components: canonical order independent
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
              if(group.ID[l]==b){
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
          l <- group[t]
          for(k in 1:K){
            if(split & side[t]==2){
              y.new.b[k] <- y.new.b[k]+group.y[l,k]
            }else{
              y.new.a[k] <- y.new.a[k]+group.y[l,k]
            }
          }
        }
        log.alloc <- 0
        for(k in 1:K){
          log.alloc <- log.alloc+lgamma(y.new.a[k]+1)+lgamma(y.new.b[k]+1)-
            lgamma(y.old.a[k]+1)-lgamma(y.old.b[k]+1)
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
        lp.new <- model$calculate(calcNodes.y.true[swapped])+model$calculate(N.node)
        log.MH <- lp.new-lp.old+log.alloc+delta.scores+log.q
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
            group.ID[l] <- i
            for(r in 1:group.size[l]){
              sample.l <- group.members[l,r]
              ID[sample.l] <- i
              model$ID[sample.l] <<- i
            }
            next.group[l] <- head[i]
            head[i] <- l
          }
        }else{
          #Restore all changed state, then refresh the affected log probabilities.
          model$z[b] <<- z[b]
          model$N[1] <<- N
          model$y.true[a,1:K] <<- y.old.a
          model$y.true[b,1:K] <<- y.old.b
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
    #Sum individual score log likelihood ratios between two components.
    pairLLR = function(l=double(0),r=double(0),pm=double(3)){
      returnType(double(0))
      out <- 0.0
      for(i in 1:group.size[l]){
        for(j in 1:group.size[r]){
          a <- min(group.members[l,i],group.members[r,j])
          b <- max(group.members[l,i],group.members[r,j])
          for(o in 1:n.classifiers){
            if(!is.na(scores[o,a,b])){
              out <- out+pairLogDens(scores[o,a,b],1,o,pm)-pairLogDens(scores[o,a,b],2,o,pm)
            }
          }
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
  pairs <- which(nimbuild$validation>0,arr.ind=TRUE)
  if(nrow(pairs)>0){
    q <- 1+as.integer(ID[pairs[,1]]!=ID[pairs[,2]])
    stopifnot(all(q==nimbuild$validation[pairs]))
  }
  stored <- model$getLogProb()
  recalc <- model$calculate()
  stopifnot(is.finite(stored),isTRUE(all.equal(stored,recalc,tolerance=tolerance)))
  return(invisible(c(stored=stored,recalculated=recalc)))
}
