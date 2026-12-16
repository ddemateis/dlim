#' Model Comparison
#' @description Compare models to test for interaction 
#' @seealso Type \code{vignette('dlimOverview')} for a detailed description.
#' @seealso \link[dlim]{dlim}
#' @export
#' @import dlnm
#' @import mgcv
#' @importFrom stats rpois
#' @importFrom stats logLik
#' @importFrom stats quantile
#' @importFrom lifecycle deprecate_warn
#' @param fit dlim object (must be fit with REML and without random intercepts, i.e., \code{ID = NULL})
#' @param null specify the type of interaction in the null model, "none" for no interaction (standard DLM), "linear" for linear interaction (DLIM-linear), or "quadratic" for quadratic interaction
#' @param x exposure
#' @param B number of bootstrap samples
#' @param conf.level The confidence level (class "\code{numeric}")
#' @return The function returns a decision to either reject or fail to reject the null model. The object returned has an attribute "pval" that is the empirical bootstrap p-value

model_comparison <- function(fit, null = "none", x, B, conf.level = 0.95){
  
  if(null == "DLM"){
    lifecycle::deprecate_warn("0.2.1", I("null = 'DLM'"), I("null = 'none'"))
    null <- "none"
  }
  
  #make sure family is supported
  family <- fit$fit$family #full family object, so non-default links are kept
  if(!(family$family=="gaussian" | family$family=="poisson")){
    stop("Family not supported. Only Gaussian and Poisson currently supported")
  }
  
  #make sure method is supported
  method <- fit$fit$method
  if(method != "REML"){
    stop("Method not supported. Only REML is currently supported")
  }
  
  #make sure model does not include random intercepts
  if(any(sapply(fit$fit$smooth, inherits, "random.effect"))){
    stop("Method not supported. Model comparison does not work for mixed models with random intercepts")
  }
  
  #get the arguments used to fit the dlim object
  settings <- fit$settings
  if(is.null(settings)){
    stop("This dlim object does not store its fitting arguments. Refit the model with the current version of dlim() before using model_comparison()")
  }
  model_type <- attr(fit, "model_type")
  y <- fit$fit$model$y
  
  #make sure x matches the data used to fit the model, then drop any rows
  #that were removed from the fit because of missing values
  x <- as.matrix(x)
  if(nrow(x) != nrow(fit$cb$cb)){
    stop("x must be the exposure matrix used to fit the dlim object")
  }
  omit <- attr(fit$fit$model, "na.action")
  if(!is.null(omit)){
    x <- x[-omit, , drop = FALSE]
  }
  
  #arguments passed to the fitting function through ... (e.g., weights, offset),
  #with rows dropped to match the fitted data
  dots <- settings$dots
  dots$family <- family
  if(!is.null(omit)){
    n_all <- nrow(fit$cb$cb)
    dots <- lapply(dots, function(a){
      if(is.atomic(a) && NROW(a) == n_all){
        if(is.matrix(a)) a[-omit, , drop = FALSE] else a[-omit]
      }else{
        a
      }
    })
  }
  
  #modifier values used in the fit
  modifiers <- c(fit$modifiers)
  if(!is.null(omit)){
    modifiers <- modifiers[-omit]
  }
  
  #covariates used in the fit: the columns of Z after the intercept and,
  #if it was included, the linear main effect of the modifier
  modmain <- if(is.null(settings$modmain)) TRUE else settings$modmain
  Z_fit <- fit$fit$model$Z
  first_z <- ifelse(modmain, 3, 2)
  if(ncol(Z_fit) >= first_z){
    z <- Z_fit[, first_z:ncol(Z_fit), drop = FALSE]
  }else{
    z <- NULL
  }
  
  #refit a DLIM to a response, using the same arguments as the original fit
  refit_dlim <- function(resp, type){
    do.call(dlim, c(list(y = resp,
                         x = x,
                         z = z,
                         modifiers = modifiers,
                         df_m = settings$df_m,
                         df_l = settings$df_l,
                         penalize = TRUE,
                         pen_fn = settings$pen_fn,
                         mod_args = settings$mod_args,
                         lag_args = settings$lag_args,
                         fit_fn = settings$fit_fn,
                         model_type = type,
                         modmain = modmain),
                    dots))$fit
  }
  
  #Step 1: fit initial null model
  if(null=="none"){
    cb_dlm <- crossbasis(x=x,
                         argvar=list(fun="lin"),
                         arglag = c(list(fun=settings$pen_fn,
                                         df=settings$df_l),
                                    settings$lag_args))
    penalty <- cbPen(cb_dlm)
    if(modmain){
      covariates <- cbind(z, modifiers)
    }else{
      covariates <- z
    }
    if(is.null(covariates)){
      design2 <- matrix(1, nrow = length(y), ncol = 1) #intercept only
    }else{
      design2 <- model.matrix(~ .,
                              model.frame(~ ., as.data.frame(covariates), na.action=na.pass))
    }
    #refit a standard DLM to a response, using the same arguments as the original fit
    refit_dlm <- function(resp){
      do.call(settings$fit_fn, c(list(formula = resp~cb_dlm+design2,
                                      paraPen = list(cb_dlm = penalty),
                                      method = method),
                                 dots))
    }
    initial_null <- refit_dlm(y)
  }else{
    initial_null <- refit_dlim(y, null)
  }
  
  LLR <- c()
  for(i in 1:B){
    #Step 2: generate bootstrap sample using null model
    if(family$family == "gaussian"){
      #resample residuals standardized by the prior weights (all 1 if no weights)
      w <- initial_null$prior.weights
      res <- (initial_null$y - initial_null$fitted.values) * sqrt(w)
      res_sample <- sample(res, size = length(res), replace = TRUE)
      boot_y <- initial_null$fitted.values + res_sample / sqrt(w)
    }else if(family$family == "poisson"){
      boot_y <- rpois(length(y), initial_null$fitted.values)
    }
    
    #Step 3: Calculate bootstrap likelihood ratio using sample in step 2
    if(null=="none"){
      null_model <- refit_dlm(boot_y)
    }else{
      null_model <- refit_dlim(boot_y, null)
    }
    
    full_model <- refit_dlim(boot_y, model_type)
    LLR[i] <- as.numeric(logLik(full_model) - logLik(null_model))
  }
  
  
  #compute observed test statistic
  obs_LLR <- logLik(fit$fit) - logLik(initial_null)
  crit_LLR <- quantile(LLR, conf.level)
  
  #decision
  decision <- ifelse(obs_LLR > crit_LLR, "reject", "FTR")
  attr(decision, "pval") <- mean(LLR > obs_LLR)
  
  return(decision)
}
