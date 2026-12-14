#' tdsb_gwr Top-Down Scaling approach of GWR
#'
#' This function performs a Geographically Weighted Regression (GWR) using
#' a top-down scaling approach, adjusting GWR coefficients with a progressively
#' decreasing bandwidth as long as the AICc criterion improves.
#'
#' Starting from the OLS fit, the current residual is fitted at each bandwidth
#' of a decreasing grid by a GWR on the covariates of the formula, and the
#' coefficients are updated (L2 boosting, hat matrix
#' \code{S <- S + eta (H - H S)}). The state with the smallest AICc is
#' returned. The function is meant for a model with a single spatially varying
#' coefficient (one covariate without intercept, or the intercept alone, which
#' gives a smoother of the response); with several covariates they share the
#' bandwidth of each step, without any selection of the coefficients (see
#' \code{\link{tdsb_mgwr}} and \code{TDS_MGWR} for multiscale models).
#'
#' It is also the second stage of \code{TDS_MGWR(Model = 'atds_mgwr')}. Called
#' directly, the grid of bandwidths is built when \code{control_tds$V} is not
#' supplied: geometric in numbers of neighbours, with \code{control_tds$nns}
#' steps (default 30) down to \code{control_tds$minv} (default: number of
#' coefficients plus one, 2 for a Gaussian kernel). With a fixed (distance)
#' kernel, \code{control = list(adaptive = FALSE)}, these numbers of neighbours
#' are converted into distances (median distance to the v-th point), as in
#' \code{TDS_MGWR}.
#'
#' \code{atds_gwr()} is the former name of \code{tdsb_gwr()} and is kept as an
#' alias. The fitted object has \code{Model = 'tdsb_gwr'}; objects fitted
#' under the former model name \code{'atds_gwr'} are still accepted by
#' \code{predict} and \code{summary}.
#'
#' @aliases atds_gwr
#' @usage tdsb_gwr(formula,data,coords,kernels='triangle',fixed_vars=NULL,
#' control_tds=list(nns=30),control=list(adaptive=TRUE,verbose=FALSE))
#' @param formula  a formula.
#' @param data a dataframe.
#' @param coords default NULL, a dataframe or a matrix with coordinates
#' @param kernels A vector containing the kernel types. Possible types:
#' triangle ("triangle"), bisquare ("bisq"), tricube ("tcub"), epanechnikov ("epane").
#' @param fixed_vars a vector with the names of spatiallay constant
#' coefficient for mixed model. All other variables present in formula
#' are supposed to be spatially varying. If empty or NULL (default),
#' all variables in formula are supposed to be spatially varying.
#' @param control list of extra control arguments for MGWRSAR wrapper - see MGWRSAR Help
#' @param control_tds list of extra control arguments for TDS_MGWR model - see TDS_MGWR Help.
#' \code{control_tds$boost_order} sets the learning rate of the descent from a target
#' order \code{p} of the smoother: \code{eta = 1 - rho^p}, where \code{rho}
#' is the mean ratio of two successive bandwidths of the grid \code{V} (taken
#' to the power 1/2 for an adaptive kernel, bandwidths being numbers of
#' neighbours in the plane). With a rate \code{eta < 1} the bias left at low
#' frequencies decays as a power \code{p} of the frequency, whatever the number
#' of bandwidths of the grid. \code{Inf} or \code{NULL} (default) gives
#' \code{eta = 1}, the original algorithm. A vector of orders runs one descent
#' per order and returns the fit with the smallest AICc. When an order is
#' used, slot \code{V} carries the attributes \code{order} and \code{eta}
#' (and \code{order_AICc}, the AICc of every candidate order).
#' @return An object of class \code{mgwrsar}; slot \code{Betav} holds the
#' coefficients, \code{Shat}, \code{tS} and \code{AICc} the hat matrix, its
#' trace and the criterion of the returned state, \code{H} the bandwidth of
#' that state, \code{V} the grid, \code{HBETA} the coefficients along the
#' path.
#' @seealso  TDS_MGWR, tdsb_mgwr, gwr_multiscale, MGWRSAR, golden_search_bandwidth.
#' @examples
#' \donttest{
#' library(mgwrsar)
#' simu <- simu_multiscale(300, myseed = 1)
#' d <- simu$mydata
#' d$y1 <- d$Beta3 * d$X2 + rnorm(300, sd = 0.5)
#' # one spatially varying coefficient, default descent (learning rate 1)
#' m <- tdsb_gwr(y1 ~ X2 - 1, data = d, coords = simu$coords, kernels = "bisq")
#' # learning rate deduced from a target order of the smoother
#' m6 <- tdsb_gwr(y1 ~ X2 - 1, data = d, coords = simu$coords, kernels = "bisq",
#'                control_tds = list(nns = 30, boost_order = 6))
#' c(m@AICc, m6@AICc)
#' }
#' @export
tdsb_gwr<-function(formula,data,coords,kernels='triangle',fixed_vars=NULL,control_tds=list(nns=30),control=list(adaptive=TRUE,verbose=FALSE)){
  Model='tdsb_gwr'
  #criteria='autre'
  start<-proc.time()
  recal_beta_minchange_subset <- function(X, BETA, yhat, cols, eps=1e-12){
    X <- as.matrix(X)
    yhat <- as.numeric(yhat)
    cols <- intersect(cols, colnames(X))
    if(length(cols) == 0) return(BETA)
    
    y0 <- rowSums(X * BETA)
    r  <- yhat - y0
    
    Xc <- X[, cols, drop=FALSE]
    denom <- rowSums(Xc^2) + eps
    BETA[, cols] <- BETA[, cols, drop=FALSE] + Xc * (r / denom)
    
    BETA
  }
  #init_param_tds() #done ?
  ## direct call: defaults that the second stage of TDS_MGWR always supplies
  if (is.null(control$adaptive)) control$adaptive <- TRUE
  if (is.null(control$isgcv)) control$isgcv <- FALSE
  if (is.null(control$Type)) control$Type <- "GD"
  if (is.null(control_tds[["V"]])) {
    n0 <- nrow(data); K0 <- ncol(model.matrix(formula, data))
    nns0 <- if (is.null(control_tds[["nns"]])) 30 else control_tds[["nns"]]
    minv0 <- if (is.null(control_tds[["minv"]])) (if (kernels[1] == "gauss") 2 else K0 + 1) else control_tds[["minv"]]
    V0 <- sort(unique(round(n0 * exp(log(minv0 / n0) / (nns0 + 1))^(1:(nns0 + 1)))), decreasing = TRUE)
    V0 <- V0[V0 > minv0 & V0 < n0 - 2]
    if (length(V0) < 2L) stop("tdsb_gwr: empty bandwidth grid.", call. = FALSE)
    if (!isTRUE(control$adaptive[1])) {
      ## fixed (distance) kernel: the neighbour counts of the grid are converted
      ## into distances, the median distance to the v-th point, as in TDS_MGWR
      Ds0 <- t(apply(as.matrix(stats::dist(as.matrix(coords)[, 1:min(2L, NCOL(coords)), drop = FALSE])), 1, sort))
      V0 <- unique(vapply(V0, function(v) stats::median(Ds0[, v]), numeric(1)))
      V0 <- V0[V0 > 0]
      if (length(V0) < 2L) stop("tdsb_gwr: empty bandwidth grid.", call. = FALSE)
    }
    control_tds$V <- V0
  }
  V=control_tds$V
  ## learning rate driven by the target order of the smoother
  orders <- control_tds[["boost_order"]]   # exact name: `$` would partially match `ordering`
  if (is.null(orders)) orders <- Inf
  if (!is.numeric(orders) || anyNA(orders) || any(orders <= 0))
    stop("control_tds$boost_order must be NULL or positive numbers (Inf for a learning rate of 1).", call. = FALSE)
  if (length(orders) > 1L) {
    ## one descent per candidate order, the smallest AICc is returned
    fits <- lapply(orders, function(p) {
      ct <- control_tds; ct[["boost_order"]] <- p
      tdsb_gwr(formula = formula, data = data, coords = coords, kernels = kernels,
               fixed_vars = fixed_vars, control_tds = ct, control = control)
    })
    aic <- vapply(fits, function(m) if (isS4(m) && length(m@AICc) == 1L) as.numeric(m@AICc) else NA_real_, numeric(1))
    if (all(is.na(aic))) return(fits[[1L]])
    best <- fits[[which.min(aic)]]
    attr(best@V, "order") <- orders[which.min(aic)]
    attr(best@V, "order_AICc") <- stats::setNames(aic, orders)
    return(best)
  }
  eta <- 1
  if (is.finite(orders) && length(V) > 1L) {
    rho <- exp(-abs(mean(diff(log(V)))))
    if (isTRUE(control$adaptive[1])) rho <- rho^(1 / min(2L, NCOL(coords)))
    eta <- 1 - rho^orders
  }
  if(is.null(control$verbose)) verbose<-control$verbose<-FALSE else verbose<-control$verbose
  H=NULL
  tol=0.0001
  HBETA<-list()
  n<-nrow(data)
  #if(is.null(control_tds$V)) built_Vseq() #done ?
  #if(!is.null(TRUEBETA)) init_RMSE_history()   #done ?

  ### INIT ALGO

  model_lm0=lm(formula,data)
  e0=residuals(model_lm0)
  mf <- model.frame(formula,data)
  X <- model.matrix(model_lm0)
  ## direct call: working residual column, and a syntactic name for the intercept
  if (!("e0" %in% names(data))) data$e0 <- as.numeric(e0)
  if ("(Intercept)" %in% colnames(X)) {
    colnames(X)[colnames(X) == "(Intercept)"] <- "Intercept"
    data$Intercept <- 1
  }
  Y<- model.extract(mf, "response")
  BETA=matrix(coef(model_lm0),ncol=ncol(X),byrow=TRUE,nrow=nrow(X))
  colnames(BETA)<-varying<-colnames(X)
  XXtX <- solve(crossprod(X), t(X))
  rownames(XXtX) <- colnames(X)
  S =  .mgwrsar_matprod(X, XXtX)
  ds0=diag(S)

  HOPT=rep(NA,length(varying))
  names(HOPT)=varying

  i=1
  ts=1
  #ndown=1
  tocorrect<-1:n
  BestCrit<-lastCrit <-lastCrit2<-10^6
  if(verbose) cat('\n i=',i,' Starting model \n')#
  CONTINUE=TRUE
  lvarying=length(varying)
  if(length(varying)==0) {
    returned_model<- model_lm0

  } else {

    ### LOOP ALGO
    while( (CONTINUE && i<length(V))){ # | (any(H<=V[i] & control$isgcv))
      varyingT<-varying
      if(length(varying)>1 && !is.null(H)) for(k in varying){
          if(H[k]>V[i]) {
            varyingT<-setdiff(varyingT,k)
          }
      }
      vk=V[i]

      if(i>1) vkm1=V[i-1] else {
        if(control$adaptive[1])  vkm1=control$NN-2 else {
          imin<-which.min(coords[,1]+coords[,2])
          imax<-which.max(coords[,1]+coords[,2])
          max_dist=sqrt((coords[imin,1]-coords[imax,1])^2+(coords[imin,2]-coords[imax,2])^2)
          vkm1=max_dist
        }

      }
      myformula_b=as.formula(paste0('e0~-1+',paste0(varyingT,collapse = '+')))
      controlv<-control
      if(control$adaptive[1]) controlv$NN<-vk+2 else controlv$NN=nrow(coords)
      controlv$get_s=TRUE
      if(verbose) cat('\n GWR Correction of varying coefficients with v=',vk, ' for varyings coefficients: ', paste(varyingT,collapse=' '))
      modelGWR<-MGWRSAR(formula = myformula_b, data = data,coords=coords, fixed_vars=NULL,kernels=kernels,H=c(vk,control_tds$Ht),Model = 'GWR',control=controlv)
      
      ##### diagnostic
      e1=residuals(modelGWR)
      if (eta == 1) S1<-S+modelGWR@Shat-.mgwrsar_matprod(modelGWR@Shat,S) else
        S1 <- S + eta * (modelGWR@Shat - .mgwrsar_matprod(modelGWR@Shat, S))
      ds1=diag(S1)
      df_true=sum(diag(ds1))
      tocorrect<-1:n
      S[tocorrect,]=S1[tocorrect,]
      ds0[tocorrect]=ds1[tocorrect]
      if (eta == 1) BETA[tocorrect,colnames(modelGWR@Betav)]=BETA[tocorrect,colnames(modelGWR@Betav)]+modelGWR@Betav[tocorrect,] else
        BETA[tocorrect, colnames(modelGWR@Betav)] <- BETA[tocorrect, colnames(modelGWR@Betav)] + eta * modelGWR@Betav[tocorrect, ]
      fit <- as.numeric(S %*% Y)
      BETA <- recal_beta_minchange_subset(X, BETA, yhat=fit, cols=colnames(modelGWR@Betav))
      
      e0 <- data$e0 <- Y - rowSums(X * BETA)   

      if(length(fixed_vars)>0) {
        if(verbose) cat('\n LM Correction of non varying coefficients: ', paste(fixed_vars,collapse=' '))
        formula_constant=as.formula(paste0('e0~-1+',paste0(fixed_vars,collapse = '+')))
        model_cor_constant=lm(formula_constant,data=data)
        for(k in fixed_vars) {
          BETA[,k]=BETA[,k]+coef(model_cor_constant)[k]
        }
        fit=rowSums(BETA*X)
        data$e0<-Y-fit
      }
        global_ts<-df_true
        local_ts<-sum(ds0)
      lastCrit<-AICc<-aicc_f(data$e0, global_ts)
      if(verbose) cat('\n i=',i,' v=',vk,' AICc = ',AICc,' df_true = ',df_true,'\n')

      if((BestCrit-lastCrit)/abs(BestCrit) >=tol ) {
        if(sum(tocorrect)<=round(n*0.333) && i>1) CONTINUE=FALSE else {
        mybestBETA=BETA
        ## best diagnostic
        S_best=S
        TS_best=diag(S)
        tS_best=sum(TS_best)
        AIC_opt<-AICc
        HOPT[varyingT]<-vk
        BestCrit=lastCrit
        }

      }
      if(length(varying)==0) CONTINUE=FALSE
      HBETA[[i+1]]<-BETA
      # if(!is.null(TRUEBETA) ){
      #   for(k in 1:K) HRMSE[i+1,k]=sqrt(mean((TRUEBETA[,k]-BETA[,k])^2))
      #   HRMSE[i+1,K+1]<-mean(HRMSE[i+1,1:K])
      #   HRMSE[i+1,K+2]<-vk
      #   HRMSE[i+1,K+3]<-AICc
      #   HRMSE[i+1,K+4]<-sum(data$e0^2)
      #   HRMSE[i+1,K+5]<-global_ts
      # }
      i=i+1
    }
    ### RETURN MODEL
    if(verbose)  cat(' Time = ',(proc.time()- start)[3],'\n')
    modelGWR@Model='tdsb_gwr'
    modelGWR@fixed_vars<-as.character(fixed_vars)
    if(control$isgcv) {
      modelGWR@Betav=BETA
      modelGWR@H=H
      modelGWR@AICc <- AICc
      } else  {
        modelGWR@H=HOPT
        modelGWR@Betav=mybestBETA
        modelGWR@AICc <- AIC_opt
      }
    modelGWR@fit=rowSums(modelGWR@Betav*X)
    modelGWR@residuals=Y-modelGWR@fit
    modelGWR@RMSE=rmse(modelGWR@residuals)
    modelGWR@V=c(n,V)
    if (is.finite(orders)) {
      attr(modelGWR@V, "order") <- orders
      attr(modelGWR@V, "eta") <- eta
    }
    modelGWR@X=X
    modelGWR@Y=Y
    modelGWR@ctime <- (proc.time()- start)[3]
    modelGWR@HBETA<-HBETA
    # if(!is.null(TRUEBETA)) {
    #   colnames(HRMSE)<-c(paste0('RMSE_',namesX),'meanRMSE','v','AICc','SSR','TS')
    #   modelGWR@HRMSE <- HRMSE[!is.na(HRMSE[,1]),]
    # }

    # modelGWR@G<-list(indexG= control$indexG,dists=control$dists)
    modelGWR@Shat<-S_best
    modelGWR@TS<-TS_best
    modelGWR@tS<-tS_best
    modelGWR@edf <- n-tS_best
    returned_model<-modelGWR
  }
  returned_model
}

# Former name of tdsb_gwr(), kept as an alias (documented with tdsb_gwr).
atds_gwr <- tdsb_gwr

# Model names: 'atds_gwr' is the former name of 'tdsb_gwr'. TDS_MGWR() maps it
# to the new one; predict() and summary() accept both, for objects fitted
# before the renaming.
.mgwrsar_model_name <- function(Model) {
  if (identical(Model, 'atds_gwr')) 'tdsb_gwr' else Model
}
