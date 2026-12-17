#' Plot Distributed Lag Function
#' @description Plot estimated distributed lag function values from a DLIM object, can also compare those of a DLM
#' @seealso \link[dlim]{dlim}
#' @seealso Type \code{vignette('dlimOverview')} for a detailed description.
#' @export
#' @import ggplot2
#' @import viridis
#' @import dlnm
#' @param new_modifiers a vector of new modifier values for prediction (class "\code{numeric}")
#' @param mod_fit DLIM model object (class "\code{dlim}")
#' @param dlm_fit a list containing a \code{crossbasis} object from the \pkg{dlnm} package as the first element and a DLM model object as the second element (class "\code{list}")
#' @param mod_name modifier name (character)
#' @param mod_trans if modifiers are transformed, specify back transformation function (class "\code{character}")
#' @param link_trans back transformation for the estimates (class "\code{character}"). By default it is chosen from the link function of the model: \code{"exp"} for log and logit links, giving rate ratios or odds ratios, and none for the identity link. For other links the estimates stay on the link scale with a warning. Use \code{"identity"} to keep the link scale
#' @return This function returns a ggplot for cumulative effects, including for a DLM if specified

plot_cumulative <- function(
  new_modifiers,
  mod_fit,
  dlm_fit = NULL,
  mod_name = NULL,
  mod_trans = NULL,
  link_trans = NULL
) {
  #predict DLIM
  model_pred <- predict(object = mod_fit, newdata = new_modifiers, type = "CE")

  if (!is.null(dlm_fit)) {
    #predict DLM
    cb_dlm <- dlm_fit[[1]]
    model_dlm <- dlm_fit[[2]]
    nlag <- attr(cb_dlm, "lag")[2] + 1
    dlm_crosspred <- crosspred(
      cb_dlm,
      model_dlm,
      at = rep(1, nlag),
      cen = FALSE
    )
    cumul_betas <- dlm_crosspred$allfit
    z <- qnorm(1 - (1 - 0.95) / 2)
    cumul_lb <- dlm_crosspred$allfit - z * dlm_crosspred$allse #for some reason $alllow is gone
    cumul_ub <- dlm_crosspred$allfit + z * dlm_crosspred$allse #for some reason $allhigh is gone
  }

  #back transform modifiers if specified
  if (!is.null(mod_trans)) {
    new_modifiers <- do.call(mod_trans, list(new_modifiers))
  }

  #plot
  if (is.null(dlm_fit)) {
    df_cumul <- data.frame(
      Modifiers = c(new_modifiers),
      Cumul_Effect = c(model_pred$est_dlim$betas_cumul),
      LB = c(model_pred$est_dlim$cumul_LB),
      UB = c(model_pred$est_dlim$cumul_UB)
    )

    #back transform estimates, chosen from the link function unless link_trans is given
    tr <- link_transform(mod_fit, link_trans)
    ref_line <- tr$ref
    df_cumul[, 2:4] <- tr$fun(df_cumul[, 2:4])

    ggplot(df_cumul, aes(x = .data$Modifiers, y = .data$Cumul_Effect)) +
      geom_hline(yintercept = ref_line) +
      geom_ribbon(
        aes(ymin = .data$LB, ymax = .data$UB),
        alpha = 0.5,
        fill = "grey70"
      ) +
      geom_line() +
      xlab(ifelse(is.null(mod_name), "Modifier", mod_name)) +
      ylab(paste("Cumulative", tr$label)) +
      theme_classic() +
      scale_fill_viridis(discrete = TRUE) +
      scale_color_viridis(discrete = TRUE)
  } else {
    model_type <- attr(mod_fit, "model_type")
    if (model_type == "nonlinear") {
      model_name <- paste0("DLIM(", mod_fit$cb$df_m, ",", mod_fit$cb$df_l, ")")
    } else {
      model_name <- paste0("DLIM-", model_type, "(", mod_fit$cb$df_l, ")")
    }

    df_cumul <- data.frame(
      Modifiers = c(new_modifiers, new_modifiers),
      Cumul_Effect = c(
        model_pred$est_dlim$betas_cumul,
        rep(cumul_betas, length(new_modifiers))
      ),
      LB = c(
        model_pred$est_dlim$cumul_LB,
        rep(cumul_lb, length(new_modifiers))
      ),
      UB = c(
        model_pred$est_dlim$cumul_UB,
        rep(cumul_ub, length(new_modifiers))
      ),
      Model = factor(
        c(
          rep(model_name, length(new_modifiers)),
          rep("DLM", length(new_modifiers))
        ),
        levels = c(model_name, "DLM")
      )
    )

    #back transform estimates, chosen from the link function unless link_trans is given
    tr <- link_transform(mod_fit, link_trans)
    ref_line <- tr$ref
    df_cumul[, 2:4] <- tr$fun(df_cumul[, 2:4])

    ggplot(
      df_cumul,
      aes(
        x = .data$Modifiers,
        y = .data$Cumul_Effect,
        color = .data$Model,
        fill = .data$Model
      )
    ) +
      geom_hline(yintercept = ref_line) +
      geom_ribbon(
        aes(ymin = .data$LB, ymax = .data$UB),
        alpha = 0.2,
        color = NA
      ) +
      geom_line() +
      xlab(ifelse(is.null(mod_name), "Modifier", mod_name)) +
      ylab(paste("Cumulative", tr$label)) +
      theme_classic() +
      scale_fill_viridis(discrete = TRUE, begin = 0.6, end = 0) +
      scale_color_viridis(discrete = TRUE, begin = 0.6, end = 0)
  }
}
