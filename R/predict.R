#' Predictions from a fitted FE metacart object
#'
#' Returns a data frame of predicted effect sizes and moderators from a fitted metacart object
#'
#' @param object fitted model object of class "FEmrt".
#' @param newdata data frame containing the values for which predictions are required.
#' @param ... Arguments that pass to other methods.
#' @return  A data frame containing the predicted effect size, the moderators, and the corresponding node labels in the fitted tree.
#'
#' @examples
#' set.seed(12345)
#' data(dat.BCT2009)
#' trainData<- dat.BCT2009[1:76,]
#' testData<- dat.BCT2009[77:106,]
#' FEtree <- FEmrt(g ~ T1 + T2+ T4 + T25, vi = vi, data = trainData, c.pruning = 0.5)
#' predict(FEtree, newdata = testData)
#'
#' @importFrom stats as.formula delete.response model.frame model.response terms predict
#' @export
predict.FEmrt <- function(object, newdata, ...){
  if (!inherits(object, "FEmrt"))
    warning("calling predict.FEmrt(<fake-FEmrt-object>) ...")
  if (length(object$n) < 2) {
    warning("No tree was detected, all effect sizes are predicted as overall effect size")
    data.frame(est = rep(object$est, nrow(newdata)))
  } else {
    mf <- as.formula(object$call)
    tt <- terms(mf)
    ms <- model.frame(delete.response(tt), newdata)
    tree <- object$tree
    pred.efk <- predict(tree, newdata, type = "vector", ...)
    inx <- match(pred.efk, object$est)
    ci.lb <- object$ci.lb[inx]
    ci.ub <- object$ci.ub[inx]
    res <- data.frame(est = pred.efk, ci.lb = ci.lb, ci.ub = ci.ub, ms)
    row.names(res) <- NULL
    res
  }

}

#' Predictions from a fitted RE metacart object
#'
#' Returns a data frame of predicted effect sizes and moderators from a fitted metacart object
#'
#' @param object fitted model object of class "REmrt".
#' @param newdata data frame containing the values for which predictions are required.
#' @param ... Arguments that pass to other methods.
#' @return  A data frame containing the predicted effect size, the moderators, and the corresponding node labels in the fitted tree.
#'
#' @examples
#' set.seed(12345)
#' data(dat.BCT2009)
#' trainData<- dat.BCT2009[1:76,]
#' testData<- dat.BCT2009[77:106,]
#' REtree <- REmrt(g ~ T1 + T2+ T4 +T25, vi = vi, data = trainData, c.pruning = 0)
#' predict(REtree, newdata = testData)
#'
#' @importFrom stats as.formula delete.response model.frame model.response terms predict
#' @export
predict.REmrt <- function(object, newdata, ...){
  if (length(object$n) < 2) {
    warning("No tree was detected, all effect sizes are predicted as overall effect size")
    data.frame(est = rep(object$est, nrow(newdata)))
  } else {
    allNodes <- prednode_cpp(object, newdata)
    TNodes <- allNodes[, ncol(allNodes)]
    pred.est <- object$est[as.character(TNodes)]
    ci.lb <- object$ci.lb[as.character(TNodes)]
    ci.ub <- object$ci.ub[as.character(TNodes)]
    res <- data.frame(est = pred.est, ci.lb = ci.lb, ci.ub = ci.ub, TNodes = TNodes, newdata)
    row.names(res) <- NULL
    res

  }

  }
