# internal: name parameter outputs by model and add an 'info_param' description
label_2param_output <- function(out, model, posterior_approx = "MCMC", CI = c(0.10, 0.90)){
  two_param <- model == "bayesReact_2param"
  if (two_param) names(out) <- sub("^motif_a_", "motif_logit_tau_", names(out))
  out$info_param <- list(
    model = model,
    posterior_approx = posterior_approx,
    parameter = if (two_param) "logit_tau" else "a",
    definition = if (two_param) "logit(tau) = log(alpha) - log(beta), with tau = alpha/(alpha + beta)" else
      "a: Beta(1 + a, 1) if a >= 0, Beta(1, 1 - a) if a < 0",
    no_activity = 0,
    inference = if (posterior_approx == "Laplace" && two_param) {
      "Laplace approximation at the (alpha, beta) posterior mode, with a delta-method transform to logit(tau)"
    } else if (posterior_approx == "Laplace") {
      "Laplace approximation at the posterior mode of a"
    } else {"MCMC (Stan)"},
    CI = CI)
  return(out)
}
