# dlim 0.2.2

## New features

* New `modmain` argument in `dlim`. With `modmain = FALSE`, the linear main effect of the modifier is left out of the model, so a different form, such as a natural spline, can be supplied through `z`.
* `dlim` now stores its arguments, including any passed through `...`, in a new `settings` element of the returned object.
* `plot_DLF` and `plot_cumulative` now choose the back transformation from the link function of the model when `link_trans` is not given: log and logit links are shown as rate ratios or odds ratios, with the reference line at 1. Use `link_trans = "identity"` to keep the link scale.
* Warnings added for many situations with data or input errors. Improved checking of inputs throughout the package.

## Bug fixes

* `model_comparison`: now works for GLMs and other passed arguments. It has a message stating it does not work for models with random intercepts. Arguments are passed automaticaly from dlim. 

## Other changes

* `predict` warns when new modifier values are outside the range of the modifiers used to fit the model, because estimates there are extrapolated. This replaces a less clear warning from the spline basis.
* Replaced the deprecated `ggplot2::aes_string()` in the plotting functions.

# dlim 0.2.1

* The default method for penalization is set to REML.  
* For the `dlim` function, the argument `model_type = "standard"` is deprecated and replaced with `model_type = "nonlinear"`. This way, the `model_type` argument has options that describe the type of modification.  
* For the `model_comparison` function, the argument `null = "DLM"` is deprecated and replaced with `null = "none"`. This way, the `null` argument has options that describe the type of interaction in the null model.  
* Added empirical bootstrap p-value as an attribute of returned object from `model_comparison`
* Custom plotting examples added to the vignette.  
* Flexibility in the `plot_DLF` function to allow for changing the exposure-time values on the x-axis.  

# dlim 0.2.0

* Update to `dlim` function, removing the requirement to pass `df_m` for linear modification model

# dlim 0.1.0

* Added a `NEWS.md` file to track changes to the package.
