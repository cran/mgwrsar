#' Estimation of linear and local linear model with spatial autocorrelation model (mgwrsar).
#'
#' MGWRSAR is is a wrapper function for estimating linear and local linear models
#' with spatial autocorrelation (SAR models with spatially varying coefficients).
#'
#' @usage MGWRSAR(formula, data, coords, fixed_vars = NULL, kernels, H,
#' Model = "GWR", control = list())
#'
#' @param formula  a formula.
#' @param fixed_vars a vector with the names of spatiallay constant coefficient for
#' mixed model. All other variables present in formula are supposed to be spatially
#' varying. If empty or NULL (default), all variables in formula are supposed to be
#' spatially varying.
#' @param data a dataframe or a spatial dataframe (sp package).
#' @param coords default NULL, a dataframe or a matrix with coordinates, not
#' required if data is a spatial dataframe.
#' @param Model character containing the type of model: Possible values are "OLS",
#' "SAR", "GWR" (default), "MGWR" , "MGWRSAR_0_0_kv","MGWRSAR_1_0_kv",
#' "MGWRSAR_0_kc_kv", "MGWRSAR_1_kc_kv", "MGWRSAR_1_kc_0". See Details for more
#' explanation.
#' @param kernels A vector containing the kernel types. Possible types:
#' rectangle ("rectangle"), bisquare ("bisq"), tricube ("tcub"), epanechnikov ("epane"), gaussian
#' ("gauss")) .
#' @param H vector containing the bandwidth parameters for the kernel functions.
#' @param control list of extra control arguments for MGWRSAR wrapper - see Details below
#' @export
#' @details
#' \describe{
#' \item{Z}{A matrix of variables for genralized kernel product, default NULL.}
#' \item{W}{A row-standardized spatial weight matrix for Spatial
#'  Aurocorrelation, default NULL.}
#' \item{Type}{Verbose mode, default FALSE.}
#' \item{adaptive}{A vector of boolean to choose adaptive version for
#'  each kernel.}
#' \item{kernel_w}{The type of kernel for computing W, default NULL.}
#' \item{h_w}{The bandwidth value for computing W, default 0.}
#' \item{Method}{Estimation method for computing the models with Spatial
#' Dependence. '2SLS' or 'B2SLS', default '2SLS'.}
#' \item{TP}{A vector of indices of target points, default NULL (every
#' location is a target point). With a subset of target points the local
#' coefficients are estimated at the target points and interpolated at the
#' other locations, with the weights of the estimation kernel (kernels without
#' compact support) or a Shepard kernel. The slots \code{tS}, \code{edf},
#' \code{AIC}, \code{AICc} and \code{BIC} then describe the smoother actually
#' fitted (local fits and interpolation), \code{AICctp} and \code{RMSEtp} the
#' target points alone, and with \code{isgcv = TRUE} the leave-one-out score
#' \code{CV} is computed over the target points.}
#' \item{ncore}{Number of CPU core for parallel computation, default 1}
#' \item{isgcv}{If TRUE, compute a LOOCV criteria, default FALSE.}
#' \item{verbose}{Verbose mode, default FALSE.}
#'}
#' @return MGWRSAR returns an object of class mgwrsar with at least the following components:
#' \describe{
#' \item{Betav}{ matrix of coefficients of dim(n,kv) x kv.}
#' \item{Betac}{ vector of coefficients of length kc.}
#' \item{Model}{ The sum of square residuals.}
#' \item{Y}{ The dependent variable.}
#' \item{XC}{ The explanatory variables with constant coefficients.}
#' \item{XV}{ The explanatory variables with varying coefficients.}
#' \item{X}{ The explanatory variables.}
#' \item{W}{ The spatial weight matrix for spatial dependence.}
#' \item{isgcv}{ if gcv has been computed.}
#' \item{edf}{ The estimated degrees of freedom.}
#' \item{formula}{The formula.}
#' \item{data}{ The dataframe used for computation.}
#' \item{Method}{ The type of model.}
#' \item{coords}{ The spatial coordinates of observations.}
#' \item{H}{ The bandwidth vector.}
#' \item{fixed_vars}{The names of constant coefficients.}
#' \item{kernels}{ The kernel vector.}
#' \item{SSR}{ The sum of square residuals.}
#' \item{residuals}{ The vector of residuals.}
#' \item{fit}{ the vector of fitted values.}
#' \item{sev}{ local standard error of parameters: the variance of each local weighted fit, given the local residual variance.}
#' \item{get_ts}{Boolean, if trace of hat matrix Tr(S) should be stored.}
#' \item{NN}{ Maximum number of neighbors for weights computation}
#'}
#' MGWRSAR is is a wrapper function for estimating linear and local linear model
#' with spatial autocorrelation that  allows to estimate the following models :
#' \eqn{y=\beta_c X_c+\,\epsilon_i} (OLS)
#'
#' \eqn{y=\beta_v(u_i,v_i) X_v+\,\epsilon_i} (GWR)
#'
#' \eqn{y=\beta_c X_c+\beta_v(u_i,v_i) X_v+\,\epsilon_i} (MGWR)
#'
#' \eqn{y=\lambda Wy+\beta_c X_c+\,\epsilon_i} (MGWR-SAR(0,k,0))
#'
#' \eqn{y=\lambda Wy+\beta_v(u_i,v_i)X_v+\,\epsilon_i} (MGWR-SAR(0,0,k))
#'
#' \eqn{y=\lambda Wy+\beta_c X_c+\beta_v(u_i,v_i)X_v+\,\epsilon_i} (MGWR-SAR(0,k_c,k_v))
#'
#' \eqn{y=\lambda(u_i,v_i) Wy+\beta_c X_c+\,\epsilon_i} (MGWR-SAR(1,k,0))
#'
#' \eqn{y=\lambda(u_i,v_i)Wy+\beta_v(u_i,v_i)X_v+\,\epsilon_i} (MGWR-SAR(1,0,k))
#'
#' \eqn{y=\lambda(u_i,v_i)Wy+\beta_cX_c+\beta_v(u_i,v_i)X_v+\,\epsilon_i} (MGWR-SAR(1,k_c,k_v))
#'
#' When model imply spatial autocorrelation, a row normalized spatial weight matrix must be provided.
#'2SLS and Best 2SLS method can be used.
#' When model imply local regression, a bandwidth and a kernel type must be provided. Optimal bandwidth can be estimated
#' using goldens_search_bandwid function.
#' When model imply mixed local regression, the names of stationary covariates must be provided.
#'
#' #' In addition to the ability of considering spatial autocorrelation in GWR/MGWR like models,
#' MGWRSAR function introduces several useful technics for estimating local regression with space coordinates:
#' \itemize{
#' \item{it uses RCCP and RCCPeigen code that speed up computation and allows parallel computings;}
#' \item{it allows to drop out variables with not enough local variance in local regression, which allows to consider dummies in GWR/MGWR framework without trouble.}
#' \item{it allows to drop out local outliers in local regression.}
#' \item{it allows to consider additional variable for kernel, including  time (asymetric kernel) and categorical variables (see Li and Racine 2010). Experimental version.}
#' }
#'
#' @references
#'
#' Geniaux, G. and Martinetti, D. (2017). A new method for dealing simultaneously with spatial autocorrelation and spatial heterogeneity in regression models. Regional Science and Urban Economics. (https://doi.org/10.1016/j.regsciurbeco.2017.04.001)
#'
#' McMillen, D. and Soppelsa, M. E. (2015). A conditionally parametric probit model of
#' microdata land use in chicago. Journal of Regional Science, 55(3):391-415.
#'
#' Loader, C. (1999). Local regression and likelihood, volume 47. springer New York.
#'
#' Franke, R. and Nielson, G. (1980). Smooth interpolation of large sets of scattered data.
#' International journal for numerical methods in engineering, 15(11):1691-1704.
#' @seealso  golden_search_bandwidth, summary, plot, predict, kernel_matW
#' @examples
#' \donttest{
#'  library(mgwrsar)
#'  ## loading data example
#'  data(mydata)
#'  coords=as.matrix(mydata[,c("x","y")])
#'  ## Creating a spatial weight matrix (sparce dgCMatrix)
#'  ## of 4 nearest neighbors with 0 in diagonal
#'  W=kernel_matW(H=4,kernels='rectangle',coords=coords,NN=4,adaptive=TRUE,
#'  diagnull=TRUE)
#'  mgwrsar_0_kc_kv<-MGWRSAR(formula = 'Y_mgwrsar_0_kc_kv~X1+X2+X3', data = mydata,
#'  coords=coords, fixed_vars='X2',kernels=c('gauss'),H=20, Model = 'MGWRSAR_0_kc_kv',
#'  control=list(SE=FALSE,adaptive=TRUE,W=W,ncore=1))
#'  summary(mgwrsar_0_kc_kv)
#' }
MGWRSAR <- function(formula, data, coords, fixed_vars = NULL, kernels, H,Model = "GWR", control = list()){
  rng_state <- .mgwrsar_rng_save(); on.exit(.mgwrsar_rng_restore(rng_state), add = TRUE)
  set.seed(123, kind = "L'Ecuyer-CMRG", normal.kind = "Inversion")
  coords_o<-coords

  control <- .mgwrsar_normalize_parallel_control(control, context = "MGWRSAR")
  get_SFdata()

  mf <- model.frame(formula, data)
  data<-data[,names(mf)]
  if(is.null(control$Type)) control$Type='GD'
  .mgwrsar_check_inputs(data, coords, kernels, H, Model, control, n = nrow(data))
  if(Model!='OLS'){
  if(control$Type %in% c('GD','GDT')) coords<-make_unique_by_structure(coords)
  if(control$Type %in% c('GDT','T')) control$Z<-make_unique_by_structure(control$Z)
  }

  # if(control$Type=='GDT'){
  #   if(kernels[1]!='gauss' | unlist(str_split(kernels[2], '_'))[1]!='gauss' ) stop('For Type=GDT only gauss kernel should be used')
  # }
    #colnames(coords)<-c('x','y')
  if (is.null(coords)) stop("coords must be provided")
  if (is.null(control$Type)) control$Type='GD'

    type_local <- if (!is.null(control$Type)) control$Type else "GD"

    if (type_local == "T") {
      if (is.null(colnames(coords))) colnames(coords) <- "t"
    } else {
      if (ncol(coords) == 2 && is.null(colnames(coords))) {
        colnames(coords) <- c("x", "y")
      } else if (ncol(coords) > 2) {
        colnames(coords)[1:2] <- c("x", "y")
      }
    }
    ptm<-proc.time()
    formula<-formula(lm(formula,data))
    mycall <- match.call()
    n <-nrow(data)
    assign_control(control,n)
    .mgwrsar_set_native_threads(ncore)
    if (!is.null(NN)) {
      NN <- suppressWarnings(as.integer(NN))
      if (is.na(NN) || NN < 1L) NN <- n
      NN <- min(NN, n)
    }
    # an adaptive bandwidth is a number of neighbours: it cannot exceed the
    # sample (the kernels read the (H + 1)-th or (H + 2)-th neighbour and
    # failed with an index error)
    if (!isTRUE(get0("searchB", inherits = FALSE)) && !is.null(H) && length(adaptive) >= 1L) {
      ad <- rep_len(as.logical(adaptive), length(H))
      if (any(ad & !is.na(H) & H > n))
        stop(sprintf("adaptive bandwidth H = %s is a number of neighbours and exceeds the sample size n = %d.",
                     paste(H[ad & !is.na(H) & H > n], collapse = ", "), n), call. = FALSE)
    }
    if(is.null(control$family)){
      control$family<-family<-gaussian(link = "identity")
    }
    gwrenv=environment()
    prep_var(gwrenv)
    if (Model == "OLS") {
      model<-list()
      lml <- lm.fit(as.matrix(X), as.matrix(Y))
      model$Betac <- lml$coefficients
      if(sum(is.na(model$Betac))>0) stop(paste0(names(model$Betac)[is.na(model$Betac)],' are fully collinear, remove these terms from formula'))
      if (SE) {
        rss <- sum(lml$residuals^2)
        rdf <- length(Y) - ncol(X)
        resvar <- rss/rdf
        R <- chol2inv(lml$qr$qr)
        diagR=diag(R)
        model$se =  sqrt(diagR * resvar)
        model$edf = rdf
      }

      model$XC = X
      model$tS=ncol(X)
      model$TS=lm.influence(lml)$hat
      if(get_s) {
        XXtX<-solve(crossprod(X), t(X))
        model$Shat=X%*% XXtX
        }
      model$XV = NULL
    }
    else if (Model == "SAR") {
      qrX <- qr(X)
      if (qrX$rank < ncol(X))
        stop(sprintf("%s fully collinear, remove these terms from the formula.",
                     paste(colnames(X)[qrX$pivot[-seq_len(qrX$rank)]], collapse = ", ")), call. = FALSE)
      model<-list()
      if (Method %in% c("B2SLS", "2SLS")) {
        keep = which(!is.na(coefficients(lm.fit(X, Y))))
        mymodel <- mod(as.matrix(Y), as.matrix(X[, keep]),
                       W, as.matrix(X), as.matrix(Y), rep(1, n), "L0",
                       (Method == "B2SLS"), FALSE, SE)

        Betac = mymodel$Betav
        if (SE)
          se = mymodel$se
        else se = NULL
        model$Betac[c(keep, ncol(X) + 1)] <- Betac
        if (SE) {
          model$se <- rep(0, ncol(X) + 1)
          model$se[c(keep, ncol(X) + 1)] <- se
          names(model$se)<-names_betac[-length(names_betac)]
        }
      }
      model$edf = n - ncol(X) - 1
      model$XC = as.matrix(cbind(X, as.matrix(W %*% Y)))
      model$XV = NULL
      model$Betav = NULL
      model$Y = Y
      names(model$Betac)<-names_betac
    }
    else if (Model %in%  c("GWR","multiscale_gwr","GWR_glm","GWR_glmboost",'GWR_gamboost_linearized',"MGWRSAR_1_0_kv","GWR_multiscale") ){
      if(Model=="MGWRSAR_1_0_kv") Wx=W else Wx=NULL
      model = GWR(Y=Y,XV=XV,ALL_X=X,S=S,H=H,NN=NN,W=Wx, kernels=MykernelS,adaptive=adaptive, Type = Type,SE=SE, isgcv=isgcv,TP=TP,ncore=ncore,dists=dists,indexG=indexG,Wd=Wd,Model=Model,TP_estim_as_extrapol=TP_estim_as_extrapol,get_ts=get_ts,get_s=get_s,get_Rk=get_Rk,mstop=mstop,nu=nu,family=family,alpha=alpha)

      ## MODEL cases
      model$Betac = NULL
      model$XC = NULL
      model$XV=XV
      if(Model=="MGWRSAR_1_0_kv") {
        if(is.null(new_data)) model$XV = cbind(XV, as.numeric(W %*% Y))
        model$edf = model$edf - 1
      }  #else if(!is.null(TP_estim_as_extrapol)) model$XV = XV else model$XV = XV[TP,]
    } else {
      if(Model=="MGWR") Wx=NULL else Wx=W
      model<- MGWR(Y=Y,XC=XC,XV=XV,S=S,H=H,NN=NN, kernels=kernels,adaptive=adaptive, Type = Type,SE=SE, isgcv=isgcv,W=W,TP=TP,Model=Model,dists=dists,indexG=indexG,Wd=Wd,TP_estim_as_extrapol=TP_estim_as_extrapol,ncore=ncore,get_ts=get_ts,get_s=get_s,get_Rk=get_Rk,alpha=alpha)
      model$Y = Y
      if(!is.null(XC)) model$XC=XC
      if(Model =="MGWRSAR_1_kc_kv") {
        if(is.null(new_data)) model$XV = cbind(XV, as.matrix(W %*% Y,ncol=1))
        model$edf = model$edf - 1
      } else if (Model =="MGWRSAR_1_kc_0") {
        if(is.null(new_data)) model$XV = as.matrix(W %*% Y,ncol=1)
      } else model$XV = XV
      if(Model=="MGWRSAR_0_kc_kv") {
        if(is.null(new_data)) model$XC = cbind(XC, as.matrix(W %*% Y,ncol=1))
        model$edf = model$edf - 1
      } else if(Model=="MGWRSAR_0_0_kv") {
        if(is.null(new_data)) model$XC = as.matrix(W %*% Y,ncol=1)
      }
    }

    # Subset of target points (TP != 1:n). tS_tp is the trace summed over the
    # target points, used by the criteria restricted to them (AICctp);
    # model$tS becomes the trace of the smoother actually fitted (local fits at
    # the target points, then interpolation of the coefficients elsewhere).
    tS_tp <- NULL
    # a global model has no local coefficient to interpolate: the target points
    # only restrict the TP diagnostics
    if(length(TP)<length(Y) & !TP_estim_as_extrapol & is.null(model$Betav) & !is.null(model$TS)) tS_tp <- sum(model$TS[TP])
    if(length(TP)<length(Y) & !TP_estim_as_extrapol & !is.null(model$Betav) & !sum(is.na(model$Betav)>0)){
      ## version Wtp
      if(!(kernels[1] %in% c('epane','bisq','triangle','tcub'))) {
      #Wtp=kernel_matW(H=H,kernels=kernels,coords=S[c(TP,(1:n)[-TP]),],NN=NN,TP=(1:length(TP)),Type=Type,adaptive=adaptive,diagnull=FALSE,alpha=alpha,dists=NULL,indexG=NULL,extrapol=FALSE,QP=NULL)[,-(1:length(TP))]
      Wtp=kernel_matW(H=H,kernels=kernels,coords=S,NN=NN,TP=TP,Type=Type,adaptive=adaptive,diagnull=FALSE,alpha=alpha,dists=NULL,indexG=NULL,extrapol=FALSE,QP=NULL)[,-TP]
      Wtp<- normW(Matrix::t(Wtp))
      } else {
      ## version shepard
      Wtp=kernel_matW(H=8,kernels='shepard',coords=S,NN=8+2,TP=(1:n)[-TP],Type=Type,adaptive=FALSE,diagnull=FALSE,extrapol=TRUE,QP=TP)
      }

      model$Betav[-TP,]=as.matrix(Wtp%*% model$Betav[TP,])
      # Trace and rows of the smoother at the locations that are not target
      # points. Convention of the engines: tS and Shat describe the smoother of
      # the local (varying) part, in terms of the local design.
      tp_rows <- NULL
      if(!is.null(model$tS)){
        tS_tp <- model$tS
        tr_non <- NULL
        is_boost <- Model %in% c('GWR_glmboost','GWR_gamboost_linearized')
        is_glm <- !is_boost && Model %in% c('GWR','GWR_glm','multiscale_gwr','GWR_multiscale') && family$family %in% c('binomial','quasibinomial')
        if(!is_boost){
          sm <- tryCatch({
            Wd_tp <- prep_w(H=H,kernels=MykernelS,Type=Type,adaptive=adaptive,dists=dists,indexG=indexG,alpha=alpha)$Wd
            if(is_glm) {
              # local likelihood fits: the engine returns the contributions x_j'A_i e_j
              if(is.null(model$CZ)) NULL else .tp_smoother_nonTP(D=NULL,TP=TP,Wtp=Wtp,Wd=Wd_tp,indexG=indexG,CZ=model$CZ)
            } else .tp_smoother_nonTP(D=.tp_local_design(Model,XV,X,Y,W),TP=TP,Wtp=Wtp,Wd=Wd_tp,indexG=indexG,loo=isgcv,
                                      rows=get_s && !is.null(model$Shat) && NROW(model$Shat)==length(TP))
          }, error=function(e) NULL)
          if(!is.null(sm)) { tr_non <- sm$trace; tp_rows <- sm$rows }
        }
        # fallbacks: boosting engines return a conventional trace, kept as is;
        # otherwise the trace over the target points scaled by n / length(TP)
        model$tS <- if(!is.null(tr_non)) tS_tp + tr_non else if(is_boost) tS_tp else tS_tp*n/length(TP)
        if(!is.null(model$TS)){
          # leverages shown for the other locations: those of the global fit
          TPTS_approx<-lm.influence(lm.fit(X,Y))$hat
          model$TS[-TP]<-TPTS_approx[-TP]
        }
      }
      if(SE) model$SEV[-TP,]=as.matrix(Wtp%*% model$SEV[TP,])
      if(get_s && !is.null(model$Shat) && NROW(model$Shat)==length(TP)){
        # rows of the target points from the engine, the others interpolated:
        # x_j' sum_i wtilde_ji A_i (NA when they could not be computed)
        S<-matrix(NA_real_,nrow=n,ncol=n)
        S[TP,]<-as.matrix(model$Shat)
        if(!is.null(tp_rows)) S[-TP,]<-tp_rows
        model$Shat=S
      }

    }

    ### output
    mymodel<-new('mgwrsar')
    if(!is.null(model$TS)) mymodel@TS=as.numeric(model$TS)
    mymodel@Y = as.numeric(Y)
    mymodel@X = X
    if(!is.null(model$XC)) mymodel@XC = model$XC
    if(!is.null(model$XV)) mymodel@XV = model$XV
    mymodel@Model = Model
    if(!is.null(model$XC)) mymodel@XC = as.matrix(model$XC)
    if(!is.null(model$XV)) mymodel@XV =  as.matrix(model$XV)
    if(!is.null(W)) if(!is.null(dim(W))) mymodel@W = W

    mymodel@formula = as.formula(formula)
    mymodel@data = data[,names(mf)]
    mymodel@Method = Method
    mymodel@coords = coords_o
    if(!is.null(control$Z)) mymodel@Z=control$Z
    if(!is.null(fixed_vars)) mymodel@fixed_vars=fixed_vars
    if(!is.null(kernels)) mymodel@kernels=kernels
    mymodel@adaptive=adaptive
    mymodel@Type=Type
    if(Type=='GDT') {
      mymodel@alpha=alpha
      mymodel@Ht=H[2]
      if(adaptive[1]) mymodel@max_dist=min(NN,n) else mymodel@max_dist=.mgwrsar_dist_max(dists[['dist_s']])
      if(adaptive[2]) mymodel@max_dist_t=min(NN,n) else mymodel@max_dist_t=.mgwrsar_dist_max(dists[['dist_t']])
    }
    if(Type=='T') {
      mymodel@alpha=alpha
      mymodel@Ht=H[1]
      if(adaptive[1]) mymodel@max_dist=min(NN,n) else mymodel@max_dist_t=.mgwrsar_dist_max(dists[['dist_t']])
    } else  {
      mymodel@H=H[1]
      if(adaptive[1] | Model=='OLS') mymodel@max_dist=min(NN,n) else mymodel@max_dist=.mgwrsar_dist_max(dists[['dist_s']])
    }

    if(!is.null(NN)) mymodel@NN = NN
    mymodel@TP=TP
    mymodel@ncore=ncore
    mymodel@mycall=mycall
    mymodel@ctime=(proc.time()-ptm)[3]

    gwrenv=environment()
    mymodel<-format_and_diagno(e=gwrenv)

    invisible(mymodel)
  }

# Local design of the varying part, as the engines build it: the smoother
# described by tS and Shat is the one of this design.
#' @noRd
#' @keywords internal
.tp_local_design <- function(Model, XV, X, Y, W){
  if(Model == "MGWRSAR_1_0_kv") cbind(XV, PhWY_R(as.matrix(Y), as.matrix(X), W, rep(1, length(Y))))
  else if(Model == "MGWRSAR_1_kc_0") as.matrix(W %*% Y)
  else if(Model == "MGWRSAR_1_kc_kv") cbind(XV, as.numeric(W %*% Y))
  else as.matrix(XV)
}

# Smoother at the locations that are not target points, when the local
# coefficients are estimated at the target points TP and interpolated elsewhere
# with the row-standardised weights Wtp ((n - length(TP)) x length(TP)). The
# row of location j is x_j' sum_i Wtp[j, i] A_i, with A_i = (D'W_iD)^{-1} D'W_i
# the local solver of target point i (Wd, indexG: its weights and neighbours,
# one row per target point). Returns the trace of these rows,
# sum_j sum_i Wtp[j, i] x_j' A_i e_j, and the rows themselves when rows = TRUE.
# One p x p system per target point; observations outside the support of W_i
# contribute nothing. CZ (one row per target point, aligned with indexG) gives
# the terms x_j' A_i e_j when the engine has computed them (local likelihood);
# loo drops the target point from its own fit, as the engines do for
# leave-one-out.
#' @noRd
#' @keywords internal
.tp_smoother_nonTP <- function(D, TP, Wtp, Wd, indexG, CZ = NULL, loo = FALSE, rows = FALSE){
  n <- if(is.null(D)) max(indexG) else nrow(D)
  notTP <- (1:n)[-TP]
  Wtp <- methods::as(methods::as(methods::as(Wtp, "dMatrix"), "generalMatrix"), "CsparseMatrix")
  tr <- 0
  S <- if(rows) matrix(0, length(notTP), n) else NULL
  for(z in seq_along(TP)){
    nz <- Wtp@p[z] + seq_len(Wtp@p[z + 1L] - Wtp@p[z])   # non-target locations fed by target point z
    if(length(nz) == 0L) next
    fed <- Wtp@i[nz] + 1L                                 # their rank among the non-target locations
    wt <- Wtp@x[nz]
    w <- Wd[z,]
    if(loo) w[1L] <- 0
    keep <- which(w>0)
    index <- indexG[z,keep]
    if(!is.null(CZ)) {
      cz <- CZ[z,keep]
    } else {
      wd <- sqrt(w[keep])
      Xw <- D[index,,drop=FALSE]*wd
      Zwi <- tryCatch(solve(crossprod(Xw), t(Xw)), error=function(e) NULL)   # p x k, weighted coordinates
      if(is.null(Zwi)) next
      cz <- rowSums(Xw*t(Zwi))                                                # x_j' A_z e_j for the neighbours j of z
      if(rows) S[fed,index] <- S[fed,index] + (D[notTP[fed],,drop=FALSE]*wt) %*% (Zwi*rep(wd,each=nrow(Zwi)))
    }
    pos <- match(notTP[fed], index)
    ok <- !is.na(pos)
    if(any(ok)) tr <- tr + sum(wt[ok]*cz[pos[ok]])
  }
  list(trace=tr, rows=S)
}
