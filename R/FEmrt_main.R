#' Fixed effect meta-regression tree
#'
#' A function to fit fixed effect meta-regression trees to meta-analytic data.
#' The model is assuming a fixed effect within subgroups and between subgroups.
#' The tree growing process is equivalent to the approach described in Li et al. (2017) using fixed effect weights in the function \pkg{rpart()} developed by Therneau, Atkinson & Ripley (2014).
#' @name FEmrt
#' @aliases FEmrt
#' @param formula a formula, with an outcome variable (usually the effect size) and the potential moderator variables but no interaction terms.
#' @param vi the sampling variance of the effect size.
#' @param data a data frame of a meta-analytic data set, including the study effect sizes, sampling variance, and the potential moderators.
#' @param subset an optional expression that selects only a subset of the rows of the data.
#' @param c.pruning a non-negative scalar.The pruning parameter to prune the initial tree by the "c*standard-error" rule.
#' @param perm the number of data sets to permute for the permutation test. If set as NULL, then perumuation test will not be performed
#' @param cp the complexity parameter as in rpart.
#' @param maxdepth set the maximum depth of any node of the final tree, with the root node counted as depth 0
#' @param minsplit the minimum number of observations that must exist in a node in order for a split to be attempted.
#' @param xval the number of cross-validations.
#' @param minbucket the minimum number of observations in any terminal <leaf> node.
#' @param alpha.endcut the parameter used in the splitting algorithm to avoid the endcut preference problem.
#' @param multi.start a boolean indicating whether multiple starts must be used
#' @param n.starts the number of multiple starts
#' @param ... additional arguments passed to the tree growing algorithm based on \pkg{rpart}.
#' @return \strong{If (a) moderator effect(s) is(are) detected, the function will return a \code{FEmrt} object including the following components:}
#' @return tree: the pruned tree that represents the moderator effect(s) and interaction effect(s) between them.
#' @return n: the number of the studies in each subgroup
#' @return Qb: the between-subgroups Q-statistic
#' @return df: the degree of freedoms of the between-subgroups Q test
#' @return pval.Qb: the p-value of the between-subgroups Q test
#' @return Qw: the within-subgroup Q-statistic in each subgroup
#' @return est: the subgroup summary effect size.
#' @return se: the standard error of the subgroup summary effect size
#' @return zval: the test statistic of the subgroup summary effect size
#' @return pval: the p-value for the test statistics of the subgroup summary effect size
#' @return ci.lb: the lower bound of the confidence interval
#' @return ci.ub: the upper bound of the confidence interval
#' @return call: the matched call
#' @return \strong{If no moderator effect is detected, the function will return a \code{FEmrt} object including the following components:}
#' @return n: the total number of the studies
#' @return Q: the Q-statistic of the heterogeneity test
#' @return df: the degrees of freedom of the heterogeneity test
#' @return pval.Q: the p-value of the heterogeneity test
#' @return est: the summary effect size for all studies
#' @return se: the standard error of the summary effect size
#' @return zval: the test statistic of the summary effect size
#' @return pval: the p-value of the test statistic of the summary effect size
#' @return ci.lb: the lower bound of the confidence interval for the summary effect size
#' @return ci.ub: the upper bound of the confidence interval for the summary effect size
#' @return formula: the formula provided as input.
#' @return call: the matched call
#' @return initial.tree: the initial tree obtained before pruning.
#' @examples
#' set.seed(12345)
#' data(dat.BCT2009)
#' library(Rcpp)
#' FEtree <- FEmrt(g ~ T1 + T2+ T4 + T25, vi = vi, data = dat.BCT2009, c.pruning = 0.5)
#' print(FEtree)
#' summary(FEtree)
#' #plot(FEtree)
#' @references Dusseldorp, E., van Genugten, L., van Buuren, S., Verheijden, M. W., & van Empelen, P. (2014). Combinations of techniques that effectively change health behavior: Evidence from meta-cart analysis.  \emph{Health Psychology, 33(12)}, 1530-1540. doi:
#'      10.1037/hea0000018.
#' @references Li, X., Dusseldorp, E., & Meulman, J. J. (2017). Meta-CART: A tool to identify interactions between moderators in meta-analysis. \emph{ British Journal of Mathematical and Statistical Psychology, 70(1)}, 118-136. doi: 10.1111/bmsp.12088.
#'
#' @references Therneau, T., Atkinson, B., & Ripley, B. (2014) rpart: Recursive partitioning and regression trees. R package version, 4-1.
#' @seealso  \code{\link{summary.FEmrt}}, \code{\link{plot.FEmrt}}, \code{\link[rpart]{rpart}},\code{\link[rpart]{rpart.control}}
#' @importFrom rpart rpart.control
#' @importFrom rpart rpart
#' @importFrom rpart prune.rpart
#' @importFrom stats model.response pchisq pnorm qnorm setNames sd quantile optimize runif optim constrOptim
#' @import Rcpp
#' @export
FEmrt <- function(formula, data, vi, subset, c.pruning = 0.5,
                  perm = NULL,
#                  sss = FALSE, lookahead = FALSE,
                  cp = 0.0001, maxdepth = 10L, minsplit = 6, xval = 10, minbucket = 3,
                  # a = 50,
                  alpha.endcut = 0.02, multi.start=TRUE, n.starts=3,
                  ...) {

  Call <- match.call()
  wts.metacart <- NULL  # the weights to be used
  indx <- match(c("formula", "data", "vi", "subset"),
                names(Call), nomatch = 0L)
  if (indx[1] == 0L)
    stop("a 'formula' argument is required")
  if (indx[3] == 0L)
    stop("The sampling variances need to be specified")
  # if (sss == FALSE & lookahead == TRUE)
  #   stop("The lookahead option of FEmrt is available only when using SSS")
  temp <- Call[c(1L, indx)]
  temp[[1L]] <- quote(stats::model.frame)
  mf <- eval.parent(temp)
  # if (sss == TRUE) {
  #   res <- FEmrt_SSS(mf, cp = cp, maxdepth = maxdepth, minsplit = minsplit,
  #                    c.pruning = c.pruning, n.fold = xval, lookahead = lookahead,
  #                    a = a, alpha.endcut = alpha.endcut,
  #                    multi.start = multi.start, n.starts = n.starts, sss = sss)
  #   res$formula <- formula
  #   res$call <- Call
  #   init.tree<-list()
  #   init.tree$tree <- res$tree
  #   init.tree$data <- mf
  #   init.tree$se <- res$se
  #   names(init.tree$se) <- rownames(init.tree$tree$frame)[as.numeric(names(init.tree$se))]
  #   init.tree$Qb <- init.tree$tree$frame[1,4] - sum(init.tree$tree$frame[init.tree$tree$frame$var == "<leaf>", 4])
  #   #init.tree<-res$tree
  #   # init.tree<-as.list(init.tree)
  #   # init.tree$initial<-tapply(y, res$node.split[[NCOL(res$node.split)]], length)
  #   # init.tree$tree<-as.data.frame(res$tree)
  #   # init.tree$call<-Call
  #   # init.tree$pruned<-FALSE
  #   class(init.tree)<-"FEmrt"
  #   res$initial.tree<-init.tree
  #
  #
  # } else {
    mf$wts.metacart <- c(t(1/mf["(vi)"]))
    control = rpart.control(maxdepth = maxdepth, xval = xval, minbucket = minbucket, minsplit = minsplit, cp = cp)
    tree <- rpart(formula, weights = wts.metacart, data = mf, control = control, ...)
    prunedtree <- treepruner(tree, c.pruning*sqrt(mean(mf$wts.metacart)))
    tree$cptable[ ,5] <- tree$cptable[ ,5]*sqrt(mean(mf$wts.metacart))  # adjust the scale change due to the weights
    if (length(unique(prunedtree$where)) < 2) {
      warning("no moderator effect was detected")
      y <- model.response(mf)
      v <- c(t(mf["(vi)"]))
      n <- length(y)
      est <- sum(y/v)/sum(1/v)
      Q <- sum((y-est)^2/v)
      df <- n - 1
      pval.Q <- pchisq(Q, df, lower.tail = FALSE)
      se <- 1/sqrt(sum(1/v))
      zval <- est/se
      pval <- pnorm(abs(zval), lower.tail=FALSE)*2
      ci.lb <- est - qnorm(0.975)*se
      ci.ub <- est + qnorm(0.975)*se


      init.tree<-list()
      init.tree$tree <- tree
      init.tree$data <- mf
      init.tree$se <- tapply(v, tree$where, function(x) sqrt(1/sum(1/x)))
      names(init.tree$se) <- rownames(init.tree$tree$frame)[as.numeric(names(init.tree$se))]
      init.tree$Qb <- init.tree$tree$frame[1,4] - sum(init.tree$tree$frame[init.tree$tree$frame$var == "<leaf>", 4])
      #init.tree<-as.list(init.tree)
      # init.tree$initial<-n
      # init.tree$tree<-tree #as.data.frame(tree)
      init.tree$pruned<-FALSE
      class(init.tree)<-"FEmrt"
      res <- list(n = n ,  Q = Q,
                  df = df, pval.Q = pval.Q, est = est, se = se, zval = zval,
                  pval = pval, ci.lb = ci.lb, ci.ub = ci.ub, call = Call, cptable = tree$cptable, data = mf, initial.tree = init.tree, formula = formula)
    } else {
      y <- model.response(mf)
      v <- c(t(mf["(vi)"]))
      treeframe <- prunedtree$frame
      n <- treeframe[treeframe$var == "<leaf>", 2]
      Qw <- treeframe[treeframe$var == "<leaf>", 4]
      est <- treeframe[treeframe$var == "<leaf>", 5]
      Qb <- treeframe[1,4] - sum(Qw)
      df <- length(unique(prunedtree$where))-1
      pval.Qb <- pchisq(Qb, df, lower.tail = FALSE)
      se <- tapply(v, prunedtree$where, function(x) sqrt(1/sum(1/x)))
      names(se) <- rownames(treeframe)[as.numeric(names(se))]
      zval <- est/se
      pval <- pnorm(abs(zval),lower.tail=FALSE)*2
      ci.lb <- est - qnorm(0.975)*se
      ci.ub <- est + qnorm(0.975)*se
      mod.names <- unique(prunedtree$frame$var[prunedtree$frame$var != "<leaf>"])

      init.tree<-list()
      init.tree$tree <- tree
      init.tree$data <- mf
      init.tree$se <- tapply(v, tree$where, function(x) sqrt(1/sum(1/x)))
      names(init.tree$se) <- rownames(init.tree$tree$frame)[as.numeric(names(init.tree$se))]
      init.tree$Qb <- init.tree$tree$frame[1,4] - sum(init.tree$tree$frame[init.tree$tree$frame$var == "<leaf>", 4])
      #init.tree<-as.list(init.tree)
      # init.tree$initial<-tapply(y, tree$node.split[[NCOL(tree$node.split)]], length)
      # init.tree$tree<-as.data.frame(tree$tree)
      init.tree$call<-Call
      init.tree$pruned<-FALSE
      class(init.tree)<-"FEmrt"
      res <- list(tree =  prunedtree, n = n, moderators =  mod.names, Qb = Qb, df = df, pval.Qb = pval.Qb,
                  Qw = Qw, est = est, se = se, zval = zval, pval = pval, ci.lb = ci.lb,
                  ci.ub = ci.ub, call = Call, cptable = tree$cptable, data = mf,
                  #sss = sss,
                  initial.tree = init.tree, formula = formula)

    }

#  }

  nsplit <- length(res$n) - 1
  if(!is.null(perm) & nsplit >= 1) {
    if(!is.numeric(perm) | length(perm) > 1) stop("perm needs to be a possitive integer")
    Qps <- permuteFE(mf, Call, nsplit, P = perm,
                     #sss, lookahead,
                     minbucket = minbucket, minsplit = minsplit, cp = cp,
                     maxdepth = maxdepth, alpha.endcut = alpha.endcut,
                     #a = a,
                     multi.start = multi.start, n.starts = n.starts)
    pval.perm <- mean(Qps >= res$Qb)
    res$pval.perm <- pval.perm
  }
  class(res) <- "FEmrt"
  res
}


