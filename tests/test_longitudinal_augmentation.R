#!/usr/bin/env Rscript
# R CMD check feeds scripts through stdin; Rscript supplies --file.
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
entry <- if (length(file_arg)) gsub("~+~", " ", sub("^--file=", "", file_arg[1L]), fixed = TRUE) else ""
tests_dir <- if (nzchar(entry) && file.exists(entry)) dirname(normalizePath(entry)) else getwd()
if (!file.exists(file.path(tests_dir, "helpers.R"))) stop("Run this suite from its tests directory or with Rscript")
source(file.path(tests_dir, "helpers.R"))
module_dir <- module <- repo <- system.file(package = "sequentialDTRmatching")
if (!nzchar(module_dir)) stop("Install sequentialDTRmatching before running its tests")
api <- load_module(module_dir)
count_tests <- 0L
test <- function(name, code) {
  force(code); count_tests <<- count_tests + 1L; cat("PASS:", name, "\n")
}
fixture_aug <- function(K = 3L) {
  paths <- as.matrix(expand.grid(rep(list(0:1), K)))
  A <- paths[rep(seq_len(nrow(paths)), each = 20L), , drop = FALSE]
  n <- nrow(A); h <- rep(1:20, nrow(paths))
  set.seed(906)
  X <- lapply(seq_len(K), function(k) cbind(x = rnorm(n), z = rnorm(n)))
  rules <- list(one = matrix(1L, n, K),
                dynamic = matrix(rep(as.integer(h > 10), K), n, K))
  Y <- 2 + X[[1]][, 1] + rowSums(A) + rnorm(n)
  list(X = X, A = A, Y = Y, rules = rules, strata = 1L + (h %% 2L),
       fold = 1L + ((h - 1L) %% 5L), n = n, K = K)
}
f <- fixture_aug()
test("Zero working predictions reduce to stratified Hajek for K=1,2,3", {
  for (K in 1:3) {
    z <- fixture_aug(K)
    zeros <- lapply(z$rules, function(rule) matrix(0, z$n, K))
    aug <- api$estimate_augmented_longitudinal(z$Y,z$A,z$strata,z$rules,zeros,
                                              q_ref=seq(.35,.65,length.out=K))
    h <- api$estimate_hajek_longitudinal(z$Y,z$A,z$strata,z$rules,
          q_ref=seq(.35,.65,length.out=K),variance=FALSE)
    equal(aug$estimates$estimate,h$estimates$estimate,"Zero-Q reduction failed")
  }
})
test("Independent three-stage unequal-q normalized augmentation formula", {
  q <- c(.3,.6,.7)
  m <- lapply(seq_along(f$rules), function(g)
    cbind(f$X[[1]][,1]+g, f$X[[2]][,1]-g, f$X[[3]][,1]+2*g))
  names(m) <- names(f$rules)
  result <- api$estimate_augmented_longitudinal(f$Y,f$A,f$strata,f$rules,m,q)
  truth <- vapply(names(f$rules), function(g) {
    means <- vapply(sort(unique(f$strata)), function(s) {
      ii <- which(f$strata == s); num <- rep(1,length(ii)); prob <- rep(1,length(ii))
      ans <- mean(m[[g]][ii,1])
      for (k in 1:3) {
        num <- num * as.numeric(f$A[ii,k] == f$rules[[g]][ii,k])
        prob <- prob * ifelse(f$rules[[g]][ii,k] == 1,q[k],1-q[k])
        w <- num/prob
        next_value <- if (k == 3) f$Y[ii] else m[[g]][ii,k+1]
        ans <- ans + sum(w*(next_value-m[[g]][ii,k]))/sum(w)
      }
      ans
    },numeric(1))
    sum(means * as.numeric(table(f$strata))/f$n)
  },numeric(1))
  equal(result$estimates$estimate,unname(truth),"Manual recursion differs")
  assert(nrow(result$corrections)==12,"Lost stage diagnostics")
})
test("Prediction alignment and absent follower support are explicit failures", {
  m <- lapply(f$rules,function(rule) matrix(0,f$n,3))
  bad <- m; bad[[1]][1,1] <- NA_real_
  expect_error(api$estimate_augmented_longitudinal(f$Y,f$A,f$strata,f$rules,bad),"finite")
  names(m) <- c("wrong","dynamic")
  expect_error(api$estimate_augmented_longitudinal(f$Y,f$A,f$strata,f$rules,m),"regime names")
  A <- matrix(0L,10,1); rules <- list(one=matrix(1L,10,1))
  expect_error(api$estimate_augmented_longitudinal(1:10,A,rep(1,10),rules,
               list(one=matrix(0,10,1))),"support")
})
test("Off-support zero terms do not evaluate overflowing finite extensions", {
  # The exact path frequencies are immaterial: a complete 00 follower exists.
  A <- as.matrix(expand.grid(0:1,0:1))
  rules <- list(zero=matrix(0L,4,2))
  m <- matrix(0,4,2); m[A[,1]==1,1] <- -1e308; m[A[,1]==1,2] <- 1e308
  fit <- api$estimate_augmented_longitudinal(rep(0,4),A,rep(1,4),rules,list(zero=m))
  equal(fit$estimates$estimate,-5e307,"Zero-weight off-support arithmetic overflowed")
})
test("All K residuals remain after stopping; neutral weights telescope", {
  A <- cbind(rep(0:1,each=10),rep(0L,20),rep(0L,20))
  active <- cbind(rep(TRUE,20),rep(FALSE,20),rep(FALSE,20))
  rules <- list(stop=cbind(rep(1L,20),0L,0L))
  m <- list(stop=cbind(rep(7,20),1:20,3*(1:20)))
  Y <- seq_len(20)^2
  r <- api$estimate_augmented_longitudinal(Y,A,rep(1,20),rules,m,active=active)
  want <- 7 + mean(Y[A[,1]==1]-7)
  equal(r$estimates$estimate,want,"Stopped residuals did not telescope")
  assert(all(r$corrections$weight_sum==20),"Stopped weight was not neutral")
})
test("Real linear regression is outer-cross-fitted with preserved prediction order", {
  fit <- api$fit_longitudinal_outcomes(f$X,f$A,f$Y,f$rules,f$strata,
                                      fold_id=f$fold,folds=5)
  assert(identical(dim(fit$predictions$one),c(f$n,3L)),"Prediction dimensions changed")
  assert(all(is.finite(fit$predictions$dynamic)),"Missing predictions")
  changed <- f$Y; changed[f$fold==2] <- changed[f$fold==2]+10000
  fit2 <- api$fit_longitudinal_outcomes(f$X,f$A,changed,f$rules,f$strata,
                                       fold_id=f$fold,folds=5)
  for (g in names(f$rules))
    equal(fit$predictions[[g]][f$fold==2,],fit2$predictions[[g]][f$fold==2,],
          "Held-out outcomes leaked into working regressions")
  assert(nrow(fit$diagnostics$models)==30,"Not every fold/regime/stage fitted")
})
test("Callbacks see pre-decision histories and recursive training responses only", {
  seen <- list(); calls <- list()
  learner <- function(x,y,context) {
    seen[[paste(context$fold,context$regime,context$stage,sep=":")]] <<- list(y=y,context=context,x=x)
    list(value=mean(y),rank=1L,converged=TRUE)
  }
  predictor <- function(model,newx,context) rep(model$value+context$stage,nrow(newx))
  builder <- function(history,action,context) {
    calls[[length(calls)+1L]] <<- list(history=history,action=action,context=context)
    api$longitudinal_default_features(history,action,context)
  }
  fit <- api$fit_longitudinal_outcomes(f$X,f$A,f$Y,f$rules,f$strata,
    fold_id=f$fold,folds=5,learner=learner,predictor=predictor,feature_builder=builder)
  for (fold in 1:5) for (g in names(f$rules)) {
    tr <- which(f$fold!=fold)
    equal(seen[[paste(fold,g,3,sep=":")]]$y,f$Y[tr],"Terminal training response differs")
    equal(seen[[paste(fold,g,2,sep=":")]]$y,rep(mean(f$Y[tr])+3,length(tr)),
          "Earlier response was not later policy prediction")
    equal(seen[[paste(fold,g,1,sep=":")]]$y,rep(mean(f$Y[tr])+5,length(tr)),
          "Backward recursion broke")
  }
  for (call in calls) {
    k <- call$context$stage; ii <- call$context$row_index
    assert(ncol(call$history)==2*k+k-1,"Future raw history entered model")
    expected <- if(call$context$purpose %in% c("train", "observed_test")) f$A[ii,k] else f$rules[[call$context$regime]][ii,k]
    equal(call$action,expected,"Current policy action changed incorrectly")
    if(k>1) equal(call$history[,paste0("past_A",1:(k-1)),drop=FALSE],
       `colnames<-`(f$A[ii,1:(k-1),drop=FALSE],paste0("past_A",1:(k-1))),
       "Observed past treatment was replaced by policy history")
  }
})
test("Duplicated source IDs cannot cross folds; custom callbacks must be paired", {
  ids <- seq_len(f$n); ids[2] <- ids[1]
  expect_error(api$fit_longitudinal_outcomes(f$X,f$A,f$Y,f$rules,f$strata,
     fold_id=f$fold,folds=5,source_id=ids),"same fold")
  expect_error(api$fit_longitudinal_outcomes(f$X,f$A,f$Y,f$rules,f$strata,
     fold_id=f$fold,folds=5,learner=function(...)list()),"together")
})
test("Rank-deficient predictions allowed only in estimable rowspace", {
  x <- cbind(1,1:10,2*(1:10),rep(0,10))
  context <- list(fold=1,stage=1,regime="g")
  model <- api$longitudinal_linear_learner(x,3+2*(1:10),context)
  equal(api$longitudinal_linear_predictor(model,x,context),3+2*(1:10),"Valid alias prediction rejected")
  zero <- matrix(0,10,2)
  zero_model <- api$longitudinal_linear_learner(zero,1:10,context)
  equal(api$longitudinal_linear_predictor(zero_model,zero,context),rep(0,10),
        "Rank-zero estimable design failed")
  bad <- x; bad[,4] <- 1
  expect_error(api$longitudinal_linear_predictor(model,bad,context),"not estimable")
})
test("Automatic regression handles padded stopped stages without skipping them", {
  z <- fixture_aug(1); A <- cbind(z$A,0L,0L)
  active <- cbind(rep(TRUE,z$n),FALSE,FALSE)
  X <- rep(z$X,3)
  rules <- lapply(z$rules,function(rule)cbind(rule,0L,0L))
  fit <- api$fit_longitudinal_outcomes(X,A,z$Y,rules,z$strata,
    fold_id=z$fold,folds=5,active=active)
  assert(all(is.finite(fit$predictions$one)),"Stopped regression missing predictions")
  assert(nrow(fit$diagnostics$models)==30,"Stopped regressions skipped")
})
cat("Completed",count_tests,"longitudinal augmentation checks.\n")
