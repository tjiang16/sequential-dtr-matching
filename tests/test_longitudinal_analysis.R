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
count <- 0L
test <- function(name, code) { force(code); count <<- count + 1L; cat("PASS:",name,"\n") }
ex <- new.env(parent=globalenv())
source(file.path(module_dir,"examples","three_stage.R"), local=ex)
f <- ex$three_stage_example()$inputs
# A wider original cohort with a saved selection. Every original example row
# occurs twice, but the retained original IDs are the even rows only.
original_A <- f$A[rep(seq_len(nrow(f$A)), each=2L),,drop=FALSE]
original_X <- lapply(f$X,function(z)z[rep(seq_len(nrow(z)),each=2L),,drop=FALSE])
original_rules <- lapply(f$rules,function(z)z[rep(seq_len(nrow(z)),each=2L),,drop=FALSE])
original <- api$prepare_longitudinal_design(original_X, original_A, rules=original_rules)
idx <- seq.int(2L,original$n,2L)
d <- api$prepare_longitudinal_design(f$X,f$A,rules=f$rules)
s <- rep(1:2,each=32L)
design_fit <- list(matching=list(design=original),matched_index=idx,
                  partitions=list(`2`=list(design=d,stratum=s)))
Y <- 3 + original_X[[1]][,1] + .3 * original_X[[1]][,2] + rowSums(original_A) + sin(seq_len(original$n))

test("Saved-design inference uses the original matched row IDs and reference ratios",{
 a <- api$analyze_longitudinal_design(design_fit,Y)
 b <- api$estimate_hajek_longitudinal(Y[idx],d$A,s,d$rules,q_ref=d$q)
 equal(a$estimates,b$estimates,"Wrapper changed the analytic estimator")
 equal(a$design_link$matched_index,idx,"Lost original IDs")
 changed <- Y; changed[-idx] <- changed[-idx] + 10000
 c <- api$analyze_longitudinal_design(design_fit,changed)
 equal(a$estimates,c$estimates,"Excluded outcomes affected inference")
})
test("Saved-design augmented wrapper agrees with the same standalone cross-fit",{
 a <- api$analyze_longitudinal_design(design_fit,Y,method="augmented_crossfit",control=list(folds=2L,seed=4L))
 q <- api$fit_longitudinal_outcomes(d$X,d$A,Y[idx],d$rules,strata=s,source_id=idx,folds=2L,seed=4L)
 b <- api$estimate_augmented_longitudinal(Y[idx],d$A,s,d$rules,q$predictions,q_ref=d$q)
 equal(a$estimates,b$estimates,"Wrapper changed augmentation")
})
test("Saved-design bootstrap retains pairing and original IDs",{
 C <- matrix(c(1,-1),1L,dimnames=list("always_minus_rule",names(d$rules)))
 a <- api$analyze_longitudinal_design(design_fit,Y,method="bootstrap",
   control=list(estimator="hajek",B=8L,seed=8L,contrasts=C))
 b <- api$bootstrap_longitudinal(Y[idx],d$A,s,d$rules,estimator="hajek",
   q_ref=d$q,plan=a$plan,source_id=idx,contrasts=C)
 equal(a$draws,b$draws,"Wrapper lost paired draw values")
 equal(a$plan$source_id,as.character(idx),"Plan replaced original subject IDs")
 equal(unname(a$contrasts$draws),unname(a$draws[,1,drop=FALSE]-a$draws[,2]),"Contrast pairing changed")
})
test("Saved-design wrapper rejects ambiguity and misaligned inputs",{
 expect_error(api$analyze_longitudinal_design(design_fit,Y[idx]))
 bad <- design_fit; bad$partitions$`3` <- bad$partitions$`2`
 expect_error(api$analyze_longitudinal_design(bad,Y),"Specify S")
 equal(api$analyze_longitudinal_design(bad,Y,S=2)$estimates,
       api$analyze_longitudinal_design(design_fit,Y)$estimates,"S selection changed estimate")
 bad <- design_fit; bad$partitions$`2`$design$A[1,1] <- 1 - bad$partitions$`2`$design$A[1,1]
 expect_error(api$analyze_longitudinal_design(bad,Y),"not aligned")
 expect_error(api$analyze_longitudinal_design(design_fit,Y,control=list(q_ref=c(.3,.3,.3))),"dedicated arguments")
})
cat(count,"saved-design analysis checks passed. No real Gurobi solve was run.\n")
