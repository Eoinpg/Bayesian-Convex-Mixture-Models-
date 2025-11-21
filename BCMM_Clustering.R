library(stats)
library(ggplot2)
library(gtools)
library(MCMCpack)
library(reshape2)

# ----------------------------
# Data and Similarity Matrix
# ----------------------------
calculateSimilarityMatrix <- function(data, beta) {
  dist_matrix <- as.matrix(dist(data))
  similarity_matrix <- exp(-beta * dist_matrix)
  return(similarity_matrix)
}

# ----------------------------
# Gamma update using ADSS moves
# ----------------------------
sample_gamma_ADSS <- function(gamma, pi, rho1, rho2, theta, n,
                              prob_add = 0.25, prob_delete = 0.25,
                              prob_swap = 0.25) {
  gamma_prop <- gamma
  u <- runif(1)
  
  if (u < prob_add) {
    idx <- which(gamma == 0)
    if (length(idx) > 0) {
      chosen <- sample(idx, 1)
      gamma_prop[chosen] <- 1
    }
  } else if (u < prob_add + prob_delete) {
    idx <- which(gamma == 1)
    if (length(idx) > 0) {
      chosen <- sample(idx, 1)
      gamma_prop[chosen] <- 0
    }
  } else if (u < prob_add + prob_delete + prob_swap) {
    idx1 <- which(gamma == 1)
    idx0 <- which(gamma == 0)
    if (length(idx1) > 0 && length(idx0) > 0) {
      chosen1 <- sample(idx1, 1)
      chosen0 <- sample(idx0, 1)
      gamma_prop[chosen1] <- 0
      gamma_prop[chosen0] <- 1
    }
  }
  
  posterior_gamma_full <- function(gamma, pi, rho1, rho2, theta, n) {
    s <- sum(gamma)
    term1 <- lgamma(rho1 * s + rho2 * (n - s))
    if (s > 0) term1 <- term1 - sum(lgamma(rep(rho1, s)))
    if (n - s > 0) term1 <- term1 - sum(lgamma(rep(rho2, n - s)))
    term2 <- sum((rho1 * gamma + rho2 * (1 - gamma)) * log(pmax(pi, 1e-10)))
    term3 <- sum(gamma * log(theta) + (1 - gamma) * log(1 - theta))
    return(term1 + term2 + term3)
  }
  
  log_post_current <- posterior_gamma_full(gamma, pi, rho1, rho2, theta, n)
  log_post_prop <- posterior_gamma_full(gamma_prop, pi, rho1, rho2, theta, n)
  log_r <- log_post_prop - log_post_current
  
  if (runif(1) < exp(log_r)) {
    return(list(gamma = gamma_prop, accepted = 1))
  } else {
    return(list(gamma = gamma, accepted = 0))
  }
}

# ----------------------------
# Proposal for A
# ----------------------------
sample_A <- function(A, gamma, sim, rho1, rho2, sigma_A) {
  A_safe <- pmax(A, 1e-10)
  L <- log(A_safe)
  L_prop <- L + rnorm(length(A), mean = 0, sd = sigma_A)
  A_prop <- exp(L_prop)
  
  r_vec <- rho1 * gamma + rho2 * (1 - gamma)
  
  log_target <- function(A) {
    A_use <- pmax(A, 1e-10)
    term_prior <- sum((r_vec - 1) * log(A_use) - A_use - lgamma(r_vec))
    pi_val <- A_use / sum(A_use)
    term_lik <- sum(log(pmax(as.numeric(pi_val %*% sim), 1e-10)))
    return(term_prior + term_lik)
  }
  
  h_current <- log_target(A_safe) + sum(L)
  h_prop <- log_target(A_prop) + sum(L_prop)
  
  log_r <- h_prop - h_current
  acc_prob <- exp(log_r)
  if (is.na(acc_prob)) acc_prob <- 0
  
  if (runif(1) < acc_prob) {
    return(list(A = A_prop, accepted = 1))
  } else {
    return(list(A = A_safe, accepted = 0))
  }
}

# ----------------------------------------
# Main function
# ----------------------------------------
metro <- function(iter, burn_in, thin, rho1, rho2, beta, data, C, a, b) {
  n <- nrow(data)
  
  beta <- n^2 * log(n) / sum(dist(data, "euclidean"))
  theta <- 0.02
  gamma <- rbinom(n, 1, theta)
  if (sum(gamma) == 0) gamma[sample(1:n, 1)] <- 1
  A <- rgamma(n, shape = rho1 * gamma + rho2 * (1 - gamma), rate = 1)
  if (sum(A) == 0) A <- A + 1e-50
  pi <- A / sum(A)
  
  sim <- calculateSimilarityMatrix(data, beta)
  
  pi_samples <- matrix(NA, nrow = iter, ncol = n)
  accept_count_gamma <- 0
  accept_count_A <- 0
  
  for (t in 1:iter) {
    
    out_gamma <- sample_gamma_ADSS(gamma, pi, rho1, rho2, theta, n)
    gamma <- out_gamma$gamma
    accept_count_gamma <- accept_count_gamma + out_gamma$accepted
    
    out_A <- sample_A(A, gamma, sim, rho1, rho2, sigma_A = 0.25)
    A <- out_A$A
    accept_count_A <- accept_count_A + out_A$accepted
    
    pi <- A / sum(A)
    pi_samples[t, ] <- pi
  }
  
  pi_samples <- pi_samples[seq(1, nrow(pi_samples), by = thin), ]
  
  cat("Gamma Acceptance Rate:", accept_count_gamma / iter, "\n")
  cat("A (and hence pi) Acceptance Rate:", accept_count_A / iter, "\n")
  
  return(list(final_pi = pi, pi_samples = pi_samples))
}

# ---------------------------------
# Plotting function for pi samples
# ---------------------------------
plot_pi_samples <- function(pi_samples) {
  iter <- nrow(pi_samples)
  pi_df <- as.data.frame(pi_samples)
  pi_df$Iteration <- 1:iter
  pi_melted <- melt(pi_df, id.vars = "Iteration",
                    variable.name = "Component", value.name = "Weight")
  
  ggplot(pi_melted, aes(x = Iteration, y = Weight, color = Component)) +
    geom_line(alpha = 0.8) +
    labs(title = "Evolution of Mixture Weights Over Iterations",
         x = "Iteration", y = "Weight", color = "Component") +
    theme_minimal() +
    theme(legend.position = "right",
          legend.title = element_text(size = 10),
          legend.text = element_text(size = 8))
}

# ----------------------------
# Sampler Settings and Run
# ----------------------------
a <- 2
b <- 0.5
iter <- 50000
rho1 <- 2
rho2 <- 0.8
burn_in <- 30000
thin <- 5

results <- metro(iter, burn_in, thin, rho1, rho2, beta, data, C, a, b)

# -------------------------------------------------
# Plots and Exemplar Selection
# -------------------------------------------------
plot_pi_samples(results$pi_samples)

mean_pi <- colMeans(results$pi_samples)
hist(mean_pi, main = "Histogram of Posterior Mean pi", xlab = "pi weight")

threshold <- 0.2
exemplars <- which(mean_pi > threshold)

selected_mean_pi <- mean_pi[exemplars]
normalised_exemplar_weights <- selected_mean_pi / sum(selected_mean_pi)

exemplar_weights_df <- data.frame(
  ExemplarIndex = exemplars,
  NormalisedWeight = normalised_exemplar_weights
)

data_points <- as.data.frame(data)
exemplars_df <- as.data.frame(exemplars)

write.csv(data_points, "data_points.csv", row.names = FALSE)
write.csv(exemplars_df, "exemplars.csv", row.names = FALSE)
write.csv(exemplar_weights_df, "selected_exemplar_weights.csv", row.names = FALSE)
