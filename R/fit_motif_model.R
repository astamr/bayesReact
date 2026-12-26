#' Fit model for motif activity prediction
#'
#' @description Function for predicting motif activity from ranked sequence data using a simple Bayesian model implemented in STAN.
#'
#' @param input path to input file (.rds format) or list object produced by bayesReact::prep_model_input().
#' @param model STAN model object to be used for motif activity inference. The stanmodel object is constructed by construct_motif_model().
#' @param model_type a character string specifying the type of stanmodel object constructed by construct_motif_model():
#' Either "bayesReact" (default) or "BF" (Bayes Factor; when comparing beta model against uniform null model).
#' @param output_type type of output to be returned; either "activity" (only outputs activity score); "activity_summary" (default; outputs activity score, posterior mean and sd for the underlying activity parameter 'a', log P(|a| <= 0 | data), credible intervals, and simple model diagnostics);
#' "full_posterior" (outputs all MCMC iterations after warm-up period); or "full_model" (returns full stanfit model object).
#' @param CI credible interval (CI) to be returned for activity estimates. Default is 80% CI: c(0.10, 0.90).
#' @param iterations number of iterations to be run by the MCMC sampler.
#' @param chains number of independent MCMC chains to be run.
#' @param warmup initial iterations to be discarded for each chain as warm-up.
#' @param cores number of cores, default is equal to the number of chains (which is the maximum number of cores that can be utilized by STAN's MCMC sampler). Alternatively, consider parallel::detectCores().
#' @param keep_warmup whether to keep the warm-up iterations or not.
#' @param posterior_approx algorithm for approximating the posterior distribution: "MCMC" (default) or "Laplace" (faster but slightly less accurate uncertainties).
#'
#' @return activity estimates in a format specified by output_type.
#' @export
#'
#' @examples
#' \dontrun{
#' my_activity <- fit_motif_model(my_data)
#' # returns dataframe with activity estimates, CIs, and simple diagnostics
#' }
#'
fit_motif_model <- function(input, model, model_type = "bayesReact", output_type = "activity_summary", CI = c(0.10, 0.90),
                            iterations = 3000, chains = 3, warmup = 500, cores = chains, keep_warmup = F, posterior_approx = "MCMC"){

  ## Load data if file_path is provided ##
  if (is.character(input)) {
    input <- readRDS(input)
  }

  ## Laplace approximation of posterior distribution ##
  if (posterior_approx == "Laplace"){
    two_param <- model_type == "bayesReact_2param"
    a_init <- if (two_param) {
      list(alpha = as.array(rep(1, input$C)), beta = as.array(rep(1, input$C))) # start at uniform Beta(1, 1)
    } else {stats::rnorm(1, 0, 1)} # avoid init at extreme values
    m <- rstan::optimizing(model,
                           data = input,
                           init = a_init,
                           hessian = !two_param)

    times <- 1
    while (is.null(m) || (two_param && !isTRUE(m$return_code == 0))) {
      if (times > 10) {
        stop("Laplace approx. failed 10 times. Consider using MCMC sampling instead.")
      }
      print("Laplace approx. failed. Trying again.")
      invisible(gc(reset = TRUE, full = TRUE))
      Sys.sleep(1)
      m <- rstan::optimizing(model,
                             data = input,
                             hessian = !two_param)
      times <- times + 1
    }

    # posterior mean and sd of activity parameter for each sample
    if (two_param) { # a = logit(tau) = log(alpha) - log(beta)
      alpha <- m$par[paste0("alpha[", 1:input$C, "]")]
      beta <- m$par[paste0("beta[", 1:input$C, "]")]

      # analytical hessian for (log alpha, log beta), samples are independent
      trigamma_sum <- trigamma(alpha + beta)
      hessian_alpha <- -input$K * alpha^2 * (trigamma(alpha) - trigamma_sum)
      hessian_beta <- -input$K * beta^2 * (trigamma(beta) - trigamma_sum)
      hessian_alpha_beta <- input$K * alpha * beta * trigamma_sum

      # variance of a (delta method)
      var_a <- -(hessian_alpha + hessian_beta + 2*hessian_alpha_beta) / (hessian_alpha*hessian_beta - hessian_alpha_beta^2)
      m_fit_stats <- data.frame(mean = log(alpha) - log(beta), sd = sqrt(var_a))
    } else {
      # construct covariance matrix
      hessian_matrix <- m$hessian
      cov_matrix <- solve(-hessian_matrix)
      m_fit_stats <- data.frame(mean = m$par, sd = sqrt(diag(cov_matrix)))
    }
    cat("Succesfull model fit. \n")

    ## Return model fit ##
    #m_fit_stats <- data.frame(mean = m$par, sd = sqrt(diag(cov_matrix)))
    m_fit_stats$post_prob <- -(stats::pnorm(0, mean = abs(m_fit_stats$mean), sd = m_fit_stats$sd, log.p = T) + log(2))
    m_fit_stats$activity <- m_fit_stats$post_prob*sign(m_fit_stats$mean)

    if (output_type == "activity"){
      return(m_fit_stats$activity)

    } else if (output_type == "full_model") { # only for single motif
      return(m) # returns list object

    } else {
      stop("Invalid output_type argument. Please choose from 'activity', or 'full_model' when performing Laplace approx.")
    }


#________________________________________________________________________________________________________________________


  } else { # HMC sampling

  ## Model fit (MCMC sampling) ##
  pars = c("a")

  m <- rstan::sampling(model,
                       data = input,
                       iter = iterations,
                       warmup = warmup,
                       chains = chains,
                       cores = cores,
                       pars = pars,
                       save_warmup = keep_warmup,
                       #seed = 42,
                       control = list(adapt_delta = 0.9, # 0.95 (consider, slower)
                                      max_treedepth = 10), # 12 (consider)
                       open_progress = FALSE,
                       show_messages = FALSE,
                       verbose = FALSE, refresh = 0)

  # handle Segfault issues generated from RSTAN's memory allocation problem by re-running the MCMC sampler
  times <- 1
  while (is.null(m)) {
    if (times > 10) {
      stop("MCMC sampling failed 10 times. Consider setting MCMC_cores = 1.")
    }
    print("MCMC sampling failed. Trying again.")
    invisible(gc(reset = TRUE, full = TRUE))
    Sys.sleep(1)
    m <- rstan::sampling(model,
                         data = input,
                         iter = iterations,
                         warmup = warmup,
                         chains = chains,
                         cores = cores,
                         pars = pars,
                         save_warmup = keep_warmup,
                         #seed = 42,
                         control = list(adapt_delta = 0.9, # 0.95 (slower)
                                        max_treedepth = 10), # 12 (slower)
                         open_progress = FALSE,
                         show_messages = FALSE,
                         verbose = FALSE, refresh = 0)
    times <- times + 1
  }

  if (model_type != "BF"){cat("Succesfull model fit. \n")}

  ## If "BF", use bridge sampling to obtain log-marginal likelihoods ##
  if (model_type == "BF") {
    m_logml <- bridgesampling::bridge_sampler(m, silent = T, use_neff = F)$logml
    uni_logml <- input$sum_log_l #- input$K*lbeta(1, 1) # note, there is no model parameters to marginalize and the beta(1, 1) density is utilized.
    lBF <- m_logml - uni_logml # log BF
  }

  ## Return model fit ##
  if (output_type == "activity_summary" | output_type == "activity") { # default
    m_fit_stats <- rstan::summary(m, probs = c(CI[1], CI[2]))$summary
    m_fit_stats <- as.data.frame(m_fit_stats)
    m_fit_stats <- m_fit_stats[-dim(m_fit_stats)[[1]],] # remove last row with lp__
    m_fit_stats$post_prob <- -(stats::pnorm(0, mean = abs(m_fit_stats$mean), sd = m_fit_stats$sd, log.p = T) + log(2))
    m_fit_stats$activity <- m_fit_stats$post_prob*sign(m_fit_stats$mean)

    if (model_type == "BF"){
      m_fit_stats$lBF <- lBF
      return(m_fit_stats[,c("mean", "activity", "post_prob", "sd", paste0(CI[1]*100, "%"), paste0(CI[2]*100, "%"), "n_eff", "Rhat", "lBF")]) # returns dataframe with mean posterior activity estimates, log BF, etc.
    }
    if (output_type == "activity"){
      return(m_fit_stats$activity)
    }
    return(m_fit_stats[,c("mean", "activity", "post_prob", "sd", paste0(CI[1]*100, "%"), paste0(CI[2]*100, "%"), "n_eff", "Rhat")]) # returns dataframe with mean posterior activity estimates and credible intervals

  } else if (output_type == "full_posterior") { # Only for single motif
    return(rstan::extract(m, permuted = TRUE, inc_warmup = FALSE, include = TRUE)) # returns list object with MCMC iterations for each parameter and log-likelihood (lp__)

    } else if (output_type == "full_model") { # only for single motif
    return(m) # returns S4 class stanfit object

  } else {
    stop("Invalid output_type argument. Please choose from 'activity', 'activity_summary', 'full_posterior', or 'full_model'.")
  }
}
}






