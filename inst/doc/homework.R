## ----setup, include=FALSE-----------------------------------------------------
library(SA26204141)
knitr::opts_chunk$set(error=FALSE,fig.width=7,fig.height=4.4,dpi=110,fig.align="center")
options(digits=7)
set.seed(4141)

## ----ex10-3-functions---------------------------------------------------------
cvm_rank_score <- function(rx, ry) {
  counts <- c(length(rx), length(ry))
  rank_parts <- list(sort(rx), sort(ry))
  discrepancy <- vapply(seq_along(rank_parts), function(group) {
    sum((rank_parts[[group]] - seq_len(counts[group]))^2)
  }, numeric(1))
  weighted_sum <- sum(counts * discrepancy)
  total_n <- sum(counts)
  pair_n <- prod(counts)
  weighted_sum / (pair_n * total_n) - (4 * pair_n - 1) / (6 * total_n)
}

cvm_sample_score <- function(x, y) {
  stopifnot(length(x) >= 2L, length(y) >= 2L,
            all(is.finite(c(x, y))))
  n <- length(x)
  ranks <- rank(c(x, y), ties.method = "average")
  cvm_rank_score(ranks[seq_len(n)], ranks[-seq_len(n)])
}

permutation_cvm <- function(x, y, B = 99999L) {
  n <- length(x)
  ranks <- rank(c(x, y), ties.method = "average")
  N <- length(ranks)
  observed <- cvm_sample_score(x, y)
  simulated <- replicate(B, {
    ind <- sample.int(N, n, replace = FALSE)
    cvm_rank_score(ranks[ind], ranks[-ind])
  })
  # 将数值舍入范围内的相等值一并纳入右尾计数。
  exceed <- sum(simulated >= observed - 1e-12)
  p_value <- (exceed + 1) / (B + 1)
  list(statistic = observed, p.value = p_value,
       mcse = sqrt(p_value * (1 - p_value) / B),
       exceed = exceed, B = B, simulated = simulated)
}

## ----ex10-3-application-------------------------------------------------------
x_chick <- c(158, 171, 193, 199, 230, 243, 248,
             248, 250, 267, 271, 316, 327, 329)
y_chick <- c(141, 148, 169, 181, 203, 213,
             229, 244, 257, 260, 271, 309)

data("chickwts", package = "datasets")
stopifnot(
  identical(sort(as.numeric(chickwts$weight[chickwts$feed == "soybean"])),
            sort(x_chick)),
  identical(sort(as.numeric(chickwts$weight[chickwts$feed == "linseed"])),
            sort(y_chick))
)

set.seed(1003)
cvm_result <- permutation_cvm(x_chick, y_chick)
pooled_chick <- sort(unique(c(x_chick, y_chick)))
ks_observed <- max(abs(ecdf(x_chick)(pooled_chick) -
                       ecdf(y_chick)(pooled_chick)))

cvm_table <- data.frame(
  n = length(x_chick), m = length(y_chick),
  W_squared = cvm_result$statistic,
  Permutations = cvm_result$B,
  P_value = cvm_result$p.value,
  MCSE = cvm_result$mcse
)
knitr::kable(cvm_table, digits = 6,
             caption = "例 10.1、10.2 的 CvM 置换检验")

## ----ex10-3-plot--------------------------------------------------------------
hist(cvm_result$simulated, breaks = 45, col = "#DCEAF2", border = "white",
     main = "CvM statistic under label reshuffling",
     xlab = expression(W^2))
abline(v = cvm_result$statistic, col = "#C46A32", lwd = 2)
legend("topright", "Sample statistic", col = "#C46A32", lwd = 2, bty = "n")

## ----ex10-7-functions---------------------------------------------------------
extreme_count_score <- function(x, y) {
  centered_x <- x - mean(x)
  centered_y <- y - mean(y)
  outside_count <- function(values, bounds) {
    sum(values < bounds[1L] | values > bounds[2L])
  }
  max(outside_count(centered_x, range(centered_y)),
      outside_count(centered_y, range(centered_x)))
}

permutation_extremes <- function(x, y, B = 999L) {
  n1 <- length(x)
  z <- c(x, y)
  observed <- extreme_count_score(x, y)
  simulated <- replicate(B, {
    ind <- sample.int(length(z), n1, replace = FALSE)
    extreme_count_score(z[ind], z[-ind])
  })
  list(statistic = observed,
       p.value = (1 + sum(simulated >= observed)) / (B + 1),
       simulated = simulated)
}

# 外层实验只记录判决；若累计次数已排除拒绝的可能，可停止当前重排。
# 当当前右尾次数给出的最终 p 值下界已超过最大的 alpha，
# 后续模拟不会改变不拒绝的结论，提前结束因而保留原判决。
extreme_rejection_flags <- function(x, y, B, alpha) {
  z <- c(x, y)
  n1 <- length(x)
  observed <- extreme_count_score(x, y)
  exceed <- 0L
  for (b in seq_len(B)) {
    ind <- sample.int(length(z), n1, replace = FALSE)
    exceed <- exceed + as.integer(
      extreme_count_score(z[ind], z[-ind]) >= observed)
    if ((1 + exceed) / (B + 1) > max(alpha)) {
      return(rep(FALSE, length(alpha)))
    }
  }
  (1 + exceed) / (B + 1) <= alpha
}

estimate_extreme_size <- function(n1, n2, M = 10000L, B = 999L,
                                  alpha = c(0.05, 0.0625)) {
  rejected <- matrix(FALSE, nrow = M, ncol = 1L + length(alpha))
  for (i in seq_len(M)) {
    x <- rnorm(n1)
    y <- rnorm(n2)
    rejected[i, 1L] <- extreme_count_score(x, y) > 5L
    rejected[i, -1L] <- extreme_rejection_flags(x, y, B, alpha)
  }
  rate <- colMeans(rejected)
  se <- sqrt(rate * (1 - rate) / M)
  data.frame(
    n1 = n1, n2 = n2,
    Method = c("Count Five: T > 5", paste0("Permutation: alpha=", alpha)),
    Type_I_error = rate, MCSE = se,
    CI_low = pmax(0, rate - 1.96 * se),
    CI_high = pmin(1, rate + 1.96 * se),
    row.names = NULL
  )
}

## ----ex10-7-simulation, eval=getOption("SA26204141.full",FALSE)---------------
# set.seed(100730)
# size_20_30 <- estimate_extreme_size(20L, 30L)
# set.seed(100750)
# size_20_50 <- estimate_extreme_size(20L, 50L)

## ----counts, eval=!getOption("SA26204141.full",FALSE)-------------------------
rebuild <- function(n2, counts) {
  rate <- counts / 10000
  se <- sqrt(rate*(1-rate)/10000)
  data.frame(n1=20, n2=n2, Method=c("Count Five: T > 5",
    "Permutation: alpha=0.05", "Permutation: alpha=0.0625"),
    Type_I_error=rate, MCSE=se, CI_low=rate-1.96*se, CI_high=rate+1.96*se)
}
size_20_30 <- rebuild(30, c(1041,346,457))
size_20_50 <- rebuild(50, c(2886,416,501))

## ----size-table---------------------------------------------------------------
size_result <- rbind(size_20_30, size_20_50)
knitr::kable(size_result, digits = 4,
             caption = "不等样本量下的经验第一类错误率及近似 95% 模拟区间")

## ----energy-test-functions----------------------------------------------------
energy_distance_score <- function(D, index_x) {
  total_n <- nrow(D)
  index_y <- setdiff(seq_len(total_n), index_x)
  group_sizes <- c(length(index_x), length(index_y))
  cross_distance <- mean(D[index_x, index_y, drop = FALSE])
  within_x <- mean(D[index_x, index_x, drop = FALSE])
  within_y <- mean(D[index_y, index_y, drop = FALSE])
  prod(group_sizes) / total_n * (2 * cross_distance - within_x - within_y)
}

permutation_energy <- function(x, y, B = 99999L) {
  stopifnot(is.numeric(x), is.numeric(y),
            is.null(dim(x)), is.null(dim(y)),
            length(x) >= 2L, length(y) >= 2L,
            all(is.finite(c(x, y))),
            length(B) == 1L, is.finite(B), B >= 1, B == as.integer(B))
  n <- length(x)
  m <- length(y)
  z <- c(x, y)
  N <- n + m
  D <- abs(outer(z, z, FUN = "-"))
  observed <- energy_distance_score(D, seq_len(n))
  permuted <- replicate(B, {
    index_x <- sample.int(N, size = n, replace = FALSE)
    energy_distance_score(D, index_x)
  })
  tolerance <- 1e-10 * max(1, abs(observed))
  exceed <- sum(permuted >= observed - tolerance)
  p_value <- (1 + exceed) / (B + 1)
  list(statistic = observed,
       energy_difference = observed * N / (n * m),
       p.value = p_value,
       mcse = sqrt(p_value * (1 - p_value) / B),
       B = B, exceed = exceed, permuted = permuted)
}

## ----energy-test-chickwts-----------------------------------------------------
data("chickwts", package = "datasets")
x_energy <- as.vector(with(chickwts, weight[feed == "soybean"]))
y_energy <- as.vector(with(chickwts, weight[feed == "linseed"]))
z_energy <- c(x_energy, y_energy)

set.seed(1003107)
energy_result <- permutation_energy(x_energy, y_energy, B = 99999L)
energy_table <- data.frame(
  n_soybean = length(x_energy),
  m_linseed = length(y_energy),
  Energy_difference = energy_result$energy_difference,
  T_E = energy_result$statistic,
  P_value = energy_result$p.value,
  MCSE = energy_result$mcse,
  Permutations = energy_result$B
)
knitr::kable(energy_table, digits = 6,
             caption = "大豆与亚麻籽喂养组的两样本能量检验")

## ----energy-test-plot---------------------------------------------------------
hist(energy_result$permuted, breaks = 45, col = "#DCEAF2", border = "white",
     main = "Energy statistic under label reshuffling",
     xlab = expression(T[E]))
abline(v = energy_result$statistic, col = "#C46A32", lwd = 2)
legend("topright", "Sample statistic", col = "#C46A32", lwd = 2, bty = "n")

## ----mcmc-shared-functions----------------------------------------------------
classic_rhat <- function(z) {
  z <- as.matrix(z)
  time_n <- nrow(z)
  chain_n <- ncol(z)
  stopifnot(time_n >= 2L, chain_n >= 2L, all(is.finite(z)))
  within <- mean(apply(z, 2L, var))
  if (within <= 0) return(Inf)
  between <- time_n * var(colMeans(z))
  variance_estimate <- (time_n - 1) / time_n * within + between / time_n
  sqrt(variance_estimate / within)
}

halved_rhat <- function(z) {
  half <- floor(nrow(z) / 2)
  stopifnot(half >= 2L)
  # 前后各取相同长度；原轨迹为奇数时不使用正中的状态。
  classic_rhat(cbind(z[seq_len(half), , drop = FALSE],
                    z[(nrow(z) - half + 1L):nrow(z), , drop = FALSE]))
}

summarize_rhat <- function(draws, monitored) {
  quantities <- monitored(draws)
  data.frame(
    Quantity = names(quantities),
    Rhat = vapply(quantities, classic_rhat, numeric(1)),
    Split_Rhat = vapply(quantities, halved_rhat, numeric(1)),
    row.names = NULL
  )
}

sample_until_diagnosed <- function(transition, initial, monitored,
                                 batch = 1000L, min_total = 40000L,
                                 max_total = 200000L, threshold = 1.2) {
  state <- as.matrix(initial)       # 状态矩阵按链排列行，按分量排列列
  K <- nrow(state)
  d <- ncol(state)
  stopifnot(K >= 2L, batch >= 8L, min_total <= max_total,
            max_total %% batch == 0L)
  draws <- array(NA_real_, dim = c(max_total, K, d))
  accepted <- matrix(FALSE, nrow = max_total, ncol = K)
  history <- data.frame(Iteration = integer(), Burn_in = integer(),
                        Retained = integer(), Max_Rhat = numeric())
  first_pass <- NA_integer_
  total <- 0L
  repeat {
    for (i in seq_len(batch)) {
      move <- transition(state)
      state <- move$state
      total <- total + 1L
      draws[total, , ] <- state
      accepted[total, ] <- move$accepted
    }
    burn <- total %/% 2L
    post <- draws[(burn + 1L):total, , , drop = FALSE]
    diag <- summarize_rhat(post, monitored)
    max_rhat <- max(diag$Rhat, diag$Split_Rhat)
    history <- rbind(history, data.frame(
      Iteration = total, Burn_in = burn, Retained = total - burn,
      Max_Rhat = max_rhat))
    if (is.na(first_pass) && is.finite(max_rhat) && max_rhat < threshold) {
      first_pass <- total
    }
    if (total >= min_total && is.finite(max_rhat) && max_rhat < threshold) {
      break
    }
    if (total >= max_total) stop("MCMC has not passed the Rhat threshold")
  }
  list(draws = draws[seq_len(total), , , drop = FALSE], post = post,
       acceptance = colMeans(accepted[(burn + 1L):total, , drop = FALSE]),
       total = total, burn = burn, retained = total - burn,
       first_pass = first_pass, diagnostics = diag, history = history)
}

# 先以各链自相关的初始正单调序列估计 ESS，再加总以比较混合效率。
estimate_chain_ess <- function(x) {
  n <- length(x)
  lag_max <- min(5000L, n - 1L)
  rho <- as.numeric(acf(x, lag.max = lag_max, plot = FALSE)$acf)
  number_pairs <- length(rho) %/% 2L
  pairs <- rho[2L * seq_len(number_pairs) - 1L] +
           rho[2L * seq_len(number_pairs)]
  first_nonpositive <- which(pairs <= 0)[1L]
  if (!is.na(first_nonpositive)) {
    pairs <- pairs[seq_len(first_nonpositive - 1L)]
  }
  tau <- max(1, -1 + 2 * sum(cummin(pairs)))
  min(n, n / tau)
}

sum_chain_ess <- function(z) sum(apply(z, 2L, estimate_chain_ess))

## ----ex11-6-simulation--------------------------------------------------------
make_laplace_update <- function(tau) {
  force(tau)
  function(state) {
    current <- state[, 1L]
    proposed <- current + rnorm(nrow(state), sd = tau)
    accepted <- log(runif(nrow(state))) <= pmin(0, abs(current) - abs(proposed))
    state[accepted, 1L] <- proposed[accepted]
    list(state = state, accepted = accepted)
  }
}

laplace_quantities <- function(draws) {
  list(X = draws[, , 1L], X_squared = draws[, , 1L]^2)
}

tau_grid <- c(0.1, 0.5, 2, 10)
laplace_runs <- lapply(seq_along(tau_grid), function(j) {
  set.seed(110600 + j)
  sample_until_diagnosed(make_laplace_update(tau_grid[j]),
                       matrix(c(-10, -3, 3, 10), ncol = 1L),
                       laplace_quantities)
})

laplace_convergence <- do.call(rbind, lapply(seq_along(tau_grid), function(j) {
  fit <- laplace_runs[[j]]
  data.frame(SD = tau_grid[j], Proposal_variance = tau_grid[j]^2,
             First_pass = fit$first_pass, Iterations = fit$total,
             Retained_per_chain = fit$retained,
             Max_Rhat = max(fit$diagnostics$Rhat, fit$diagnostics$Split_Rhat))
}))
knitr::kable(laplace_convergence, digits = 5,
             caption = "Laplace 链的 Gelman--Rubin 监控结果")

laplace_acceptance <- data.frame(
  SD = tau_grid,
  do.call(rbind, lapply(laplace_runs, function(fit) fit$acceptance))
)
names(laplace_acceptance)[-1L] <- paste0("Chain_", 1:4)
laplace_acceptance$Pooled <- rowMeans(laplace_acceptance[, -1L])
knitr::kable(laplace_acceptance, digits = 4,
             caption = "每条保留链的接受率（接受次数 / 建议次数）")

laplace_moments <- do.call(rbind, lapply(seq_along(tau_grid), function(j) {
  z <- laplace_runs[[j]]$post[, , 1L]
  data.frame(SD = tau_grid[j], Mean = mean(z), Variance = var(as.vector(z)),
             Lag_1_ACF = mean(apply(z, 2L, function(v) {
               as.numeric(acf(v, lag.max = 1L, plot = FALSE)$acf)[2L]
             })), ESS = sum_chain_ess(z))
}))
knitr::kable(laplace_moments, digits = 4,
             caption = "Laplace 保留样本的矩、自相关与近似有效样本量")

## ----ex11-6-rhat--------------------------------------------------------------
colors_mcmc <- c("#D55E00", "#009E73", "#0072B2", "#CC79A7")
rhat_range <- range(c(1, 1.2, unlist(lapply(laplace_runs, function(fit) {
  fit$history$Max_Rhat
}))))
plot(NA, xlim = c(0, max(laplace_convergence$Iterations)), ylim = rhat_range,
     xlab = "Iterations per chain", ylab = "Maximum R-hat",
     main = "Gelman-Rubin monitoring: Laplace")
for (j in seq_along(tau_grid)) {
  lines(laplace_runs[[j]]$history$Iteration,
        laplace_runs[[j]]$history$Max_Rhat, col = colors_mcmc[j], lwd = 1.6)
}
abline(h = 1.2, col = "#C46A32", lty = 2)
legend("topright", paste0("proposal SD = ", tau_grid),
       col = colors_mcmc, lwd = 1.6, bty = "n")

## ----ex11-6-trace, fig.height=5.6---------------------------------------------
op <- par(mfrow = c(2, 2), mar = c(4.2, 4.2, 2.8, 1.1))
for (j in seq_along(tau_grid)) {
  fit <- laplace_runs[[j]]
  shown <- seq_len(min(5000L, fit$total))
  matplot(shown, fit$draws[shown, , 1L], type = "l", lty = 1,
          col = colors_mcmc, xlab = "Iteration", ylab = "X",
          main = paste0("Proposal SD = ", tau_grid[j]))
  abline(h = 0, col = "grey50", lty = 2)
}
par(op)

## ----ex11-6-density, fig.height=5.6-------------------------------------------
op <- par(mfrow = c(2, 2), mar = c(4.2, 4.2, 2.8, 1.1))
for (j in seq_along(tau_grid)) {
  z <- as.vector(laplace_runs[[j]]$post[, , 1L])
  hist(z, probability = TRUE, breaks = 70, xlim = c(-8, 8), ylim = c(0, 0.56),
       col = "#DCEAF2", border = "white", xlab = "X",
       main = paste0("Retained: proposal SD = ", tau_grid[j]))
  curve(0.5 * exp(-abs(x)), from = -8, to = 8, add = TRUE,
        col = "#C46A32", lwd = 2)
}
par(op)

## ----ex11-6-acf, fig.height=5.6-----------------------------------------------
op <- par(mfrow = c(2, 2), mar = c(4.2, 4.2, 2.8, 1.1))
for (j in seq_along(tau_grid)) {
  z <- laplace_runs[[j]]$post[, , 1L]
  mean_acf <- rowMeans(sapply(seq_len(ncol(z)), function(k) {
    as.numeric(acf(z[, k], lag.max = 100L, plot = FALSE)$acf)
  }))
  plot(0:100, mean_acf, type = "h", ylim = c(-0.1, 1),
       xlab = "Lag", ylab = "Mean ACF",
       main = paste0("Proposal SD = ", tau_grid[j]))
  abline(h = 0, col = "grey50")
}
par(op)

## ----ex11-10-gibbs------------------------------------------------------------
sample_beta_binomial <- function(n, a, b, initial_y = c(0.01, 0.25, 0.75, 0.99),
                                min_total = 40000L) {
  stopifnot(length(n) == 1L, is.finite(n), n >= 1, n == as.integer(n),
            length(a) == 1L, length(b) == 1L,
            is.finite(a), is.finite(b), a > 0, b > 0,
            length(initial_y) >= 2L,
            all(is.finite(initial_y)), all(initial_y >= 0 & initial_y <= 1))
  initial <- cbind(X = round(n * initial_y), Y = initial_y)
  transition <- function(state) {
    K <- nrow(state)
    x_new <- rbinom(K, size = n, prob = state[, 2L])
    y_new <- rbeta(K, shape1 = x_new + a, shape2 = n - x_new + b)
    list(state = cbind(X = x_new, Y = y_new), accepted = rep(TRUE, K))
  }
  monitored <- function(draws) {
    x <- draws[, , 1L]
    y <- draws[, , 2L]
    list(X = x, Y = y, X_squared = x^2, Y_squared = y^2, XY = x * y)
  }
  sample_until_diagnosed(transition, initial, monitored, min_total = min_total)
}

n_bb <- 20L
a_bb <- 2
b_bb <- 3
set.seed(1110)
gibbs_fit <- sample_beta_binomial(n_bb, a_bb, b_bb)
x_gibbs <- as.vector(gibbs_fit$post[, , 1L])
y_gibbs <- as.vector(gibbs_fit$post[, , 2L])
knitr::kable(gibbs_fit$diagnostics, digits = 6,
             caption = "Gibbs 保留链全部监控量的 Gelman--Rubin 诊断")

## ----ex11-10-moments----------------------------------------------------------
s_bb <- a_bb + b_bb
gibbs_moments <- data.frame(
  Statistic = c("E(X)", "Var(X)", "E(Y)", "Var(Y)", "Cov(X,Y)"),
  Empirical = c(mean(x_gibbs), var(x_gibbs), mean(y_gibbs),
                var(y_gibbs), cov(x_gibbs, y_gibbs)),
  Theoretical = c(n_bb * a_bb / s_bb,
                  n_bb * a_bb * b_bb * (s_bb + n_bb) / (s_bb^2 * (s_bb + 1)),
                  a_bb / s_bb, a_bb * b_bb / (s_bb^2 * (s_bb + 1)),
                  n_bb * a_bb * b_bb / (s_bb^2 * (s_bb + 1)))
)
knitr::kable(gibbs_moments, digits = 5,
             caption = "Gibbs 样本矩与联合分布理论矩的比较")

gibbs_efficiency <- data.frame(
  Variable = c("X", "Y"),
  Retained_draws = length(x_gibbs),
  Approximate_ESS = c(sum_chain_ess(gibbs_fit$post[, , 1L]),
                      sum_chain_ess(gibbs_fit$post[, , 2L]))
)
knitr::kable(gibbs_efficiency, digits = 1,
             caption = "Gibbs 样本的近似有效样本量")

## ----ex11-10-trace, fig.height=5.6--------------------------------------------
op <- par(mfrow = c(2, 1), mar = c(3.2, 4, 2, 1))
shown_gibbs <- seq_len(min(2000L, gibbs_fit$total))
matplot(shown_gibbs, gibbs_fit$draws[shown_gibbs, , 1L], type = "l",
        lty = 1, col = colors_mcmc, xlab = "Iteration", ylab = "X",
        main = "Gibbs sampler: four X chains")
matplot(shown_gibbs, gibbs_fit$draws[shown_gibbs, , 2L], type = "l",
        lty = 1, col = colors_mcmc, xlab = "Iteration", ylab = "Y",
        main = "Gibbs sampler: four Y chains")
par(op)

## ----ex11-10-marginals, fig.height=3.8----------------------------------------
op <- par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
x_grid <- 0:n_bb
pmf_bb <- exp(lchoose(n_bb, x_grid) +
                lbeta(x_grid + a_bb, n_bb - x_grid + b_bb) - lbeta(a_bb, b_bb))
freq_bb <- as.numeric(table(factor(x_gibbs, levels = x_grid))) / length(x_gibbs)
plot(x_grid, freq_bb, type = "h", lwd = 3, col = "grey55",
     ylim = c(0, 1.1 * max(c(freq_bb, pmf_bb))),
     xlab = "X", ylab = "Probability", main = "Beta-binomial marginal")
points(x_grid, pmf_bb, col = "#C46A32", pch = 16)
legend("topright", c("Empirical", "Theoretical"),
       col = c("grey55", "red"), lty = c(1, NA), pch = c(NA, 16), bty = "n")
hist(y_gibbs, probability = TRUE, breaks = 40, xlim = c(0, 1),
     col = "#DCEAF2", border = "white", xlab = "Y", main = "Beta(2, 3) marginal")
curve(dbeta(x, a_bb, b_bb), from = 0, to = 1, add = TRUE, col = "#C46A32", lwd = 2)
par(op)

## ----ex11-10-joint-rhat, fig.height=3.8---------------------------------------
op <- par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
# 散点图最多显示等距抽取的 4000 对状态；数值汇总仍基于全部保留数据。
plot_ind <- unique(round(seq(1, length(x_gibbs), length.out = 4000L)))
plot(x_gibbs[plot_ind], y_gibbs[plot_ind], pch = 16, cex = 0.35,
     col = adjustcolor("#0072B2", alpha.f = 0.2),
     xlab = "X", ylab = "Y", main = "Retained joint sample")
hist_gr <- gibbs_fit$history
plot(hist_gr$Iteration, hist_gr$Max_Rhat, type = "l", lwd = 1.8,
     ylim = range(c(1, 1.2, hist_gr$Max_Rhat)),
     xlab = "Iterations per chain", ylab = "Maximum R-hat",
     main = "Gelman-Rubin monitoring")
abline(h = 1.2, col = "#C46A32", lty = 2)
par(op)

## ----ex13-1-comparison--------------------------------------------------------
x <- 0.1
composed <- c(log(exp(x)), exp(log(x)))
values <- c(x, composed)

check_table <- data.frame(
  Formula = c("x", "log(exp(x))", "exp(log(x))"),
  Number = sprintf("%.17g", values),
  Exact = values == x,
  Approx = vapply(values, function(v) {
    isTRUE(all.equal(v, x))
  }, logical(1))
)
knitr::kable(check_table, caption = "严格比较与容差比较的结果")

setNames(composed - x, c("log_exp_error", "exp_log_error"))

## ----ex13-1-overflow----------------------------------------------------------
large_x <- 1000
exp_value <- exp(large_x)
c(exp_x = exp_value,
  log_exp_x = log(exp_value),
  nearly_equal = isTRUE(all.equal(log(exp_value), large_x)))

## ----ex13-3-term--------------------------------------------------------------
term_value <- function(k, a, log_form = FALSE) {
  if (length(k) != 1L || !is.finite(k) ||
      k < 0 || k != trunc(k)) {
    stop("k should be a nonnegative integer")
  }
  if (!is.numeric(a) || !length(a) || any(!is.finite(a))) {
    stop("a should be a nonempty finite numeric vector")
  }

  dimension <- length(a)
  radius_sq <- sum(a * a)
  term_sign <- if (k %% 2L) -1 else 1
  log_size <- -Inf

  if (radius_sq > 0) {
    log_size <- (k + 1) * log(radius_sq) - lgamma(k + 1) -
      k * log(2) - log(2 * k + 1) - log(2 * k + 2) +
      lgamma((dimension + 1) / 2) + lgamma(k + 1.5) -
      lgamma(k + dimension / 2 + 1)
  }

  if (log_form) {
    return(c(sign = term_sign, log_abs = log_size))
  }
  term_sign * exp(log_size)
}

# 直接表示可能下溢时，仍可保留符号与对数大小。
term_value(1000, rep(0.05, 500), log_form = TRUE)

## ----ex13-3-sum---------------------------------------------------------------
sum_series <- function(a, tol = 1e-13, max_terms = 100000L) {
  if (!is.numeric(a) || !length(a) || any(!is.finite(a))) {
    stop("a should be a nonempty finite numeric vector")
  }
  if (!is.finite(tol) || tol <= 0 ||
      !is.finite(max_terms) || max_terms < 2) {
    stop("positive tolerance and at least two terms are required")
  }

  dimension <- length(a)
  radius_sq <- sum(a * a)
  if (radius_sq == 0) return(list(value = 0, terms = 1L))

  current <- term_value(0, a)
  accumulated <- current
  compensation <- 0
  if (!is.finite(current)) stop("the first term is not finite")

  for (j in seq_len(max_terms - 1L)) {
    k <- j - 1L
    multiplier <- -radius_sq / (2 * (k + 1)) *
      (2 * k + 1) / (2 * k + 3) *
      (2 * k + 2) / (2 * k + 4) *
      (k + 1.5) / (k + dimension / 2 + 1)
    current <- current * multiplier
    if (!is.finite(current)) stop("a generated term is not finite")

    adjusted <- current - compensation
    next_sum <- accumulated + adjusted
    compensation <- (next_sum - accumulated) - adjusted
    accumulated <- next_sum

    if (abs(current) <= tol * max(1, abs(accumulated))) {
      return(list(value = accumulated, terms = j + 1L))
    }
  }
  warning("the iteration limit has been reached")
  list(value = accumulated, terms = max_terms)
}

## ----ex13-3-evaluation--------------------------------------------------------
a_example <- c(1, 2)
series_result <- sum_series(a_example)
indices <- 0:8

first_terms <- data.frame(
  k = indices,
  Term = vapply(indices, term_value, numeric(1), a = a_example)
)
knitr::kable(first_terms, digits = 9,
             caption = "向量 a = (1, 2) 对应的前九项")

series_result

## ----ex13-4-roots-------------------------------------------------------------
t_cutoff <- function(a, df) {
  a * sqrt(df / (df + 1 - a * a))
}

tail_gap <- function(a, k) {
  dfs <- c(k - 1, k)
  probabilities <- pt(t_cutoff(a, dfs), df = dfs,
                      lower.tail = FALSE)
  probabilities[1] - probabilities[2]
}

tail_root <- function(k) {
  if (length(k) != 1L || !is.finite(k) ||
      k < 4 || k != trunc(k)) {
    stop("k should be an integer of at least 4")
  }
  uniroot(function(a) tail_gap(a, k),
          lower = 1, upper = 1.9, tol = 1e-12)$root
}

df_values <- c(seq.int(4, 25), 100, 500, 1000)
roots_pt <- vapply(df_values, tail_root, numeric(1))
root_table <- data.frame(k = df_values, A_k = roots_pt)
knitr::kable(root_table, digits = 6,
             caption = "由 t 分布右尾概率求得的正交点")

## ----ex13-4-plot, fig.width=7, fig.height=4.2---------------------------------
plot(df_values, roots_pt, type = "b", pch = 19,
     col = "steelblue", xlab = "Degrees of freedom k",
     ylab = "A(k)", main = "Intersections of t-tail curves")
abline(h = sqrt(3), col = "red", lty = 2)
legend("bottomright", c("Computed root", "sqrt(3)"),
       col = c("steelblue", "red"), lty = c(1, 2),
       pch = c(19, NA), bty = "n")

## ----ex13-5-integral----------------------------------------------------------
central_mass <- function(upper, df) {
  log_factor <- log(2) + lgamma((df + 1) / 2) -
    log(pi * df) / 2 - lgamma(df / 2)
  kernel <- function(u) {
    exp(-(df + 1) / 2 * log1p(u * u / df))
  }
  area <- integrate(kernel, lower = 0, upper = upper,
                    rel.tol = 1e-12, abs.tol = 1e-12,
                    subdivisions = 200L)$value
  exp(log_factor) * area
}

integral_gap <- function(a, k) {
  previous <- central_mass(t_cutoff(a, k - 1), k - 1)
  present <- central_mass(t_cutoff(a, k), k)
  previous - present
}

integral_root <- function(k) {
  uniroot(function(a) integral_gap(a, k),
          lower = 1, upper = 1.9, tol = 1e-9)$root
}

roots_quad <- vapply(df_values, integral_root, numeric(1))
method_table <- data.frame(
  k = df_values,
  Tail_root = roots_pt,
  Integral_root = roots_quad,
  Abs_error = abs(roots_quad - roots_pt)
)
knitr::kable(method_table, digits = 8,
             caption = "尾概率求根与直接积分求根的对照")

max(method_table$Abs_error)

## ----ex13-6-functions---------------------------------------------------------
cauchy_cdf <- function(q, location = 0, scale = 1) {
  if (length(location) != 1L || !is.finite(location) ||
      length(scale) != 1L || !is.finite(scale) || scale <= 0) {
    stop("use a finite location and a finite positive scale")
  }

  standardized <- (q - location) / scale
  cdf <- rep(NA_real_, length(standardized))
  low <- which(standardized < -1)
  high <- which(standardized > 1)
  center <- which(abs(standardized) <= 1)

  cdf[low] <- -atan(1 / standardized[low]) / pi
  cdf[high] <- 1 - atan(1 / standardized[high]) / pi
  cdf[center] <- 0.5 + atan(standardized[center]) / pi
  cdf
}

query <- c(-1e12, -100, -10, -2, -1, 0, 1, 2, 10, 100, 1e12)
eta <- 2
theta <- 3
custom_cdf <- cauchy_cdf(query, location = eta, scale = theta)
reference_cdf <- pcauchy(query, location = eta, scale = theta)

cdf_check <- data.frame(
  x = query,
  Custom = custom_cdf,
  R_pcauchy = reference_cdf,
  Abs_error = abs(custom_cdf - reference_cdf)
)
knitr::kable(cdf_check, digits = 12,
             caption = "分段公式与内置 pcauchy 的数值核对")

max(cdf_check$Abs_error)

## ----ex13-6-plot, fig.width=7, fig.height=3.8---------------------------------
grid_x <- seq(-12, 16, length.out = 500)
plot(grid_x, cauchy_cdf(grid_x, location = eta, scale = theta),
     type = "l", col = "blue", lwd = 2,
     xlab = "x", ylab = "F(x)",
     main = "Cauchy CDF: piecewise formula and R")
lines(grid_x, pcauchy(grid_x, location = eta, scale = theta),
      col = "red", lty = 2, lwd = 2)
legend("bottomright", c("Piecewise CDF", "R pcauchy"),
       col = c("blue", "red"), lty = c(1, 2), lwd = 2, bty = "n")

## ----gibbs-r------------------------------------------------------------------
gibbs_r <- function(steps, n, a, b, y0) {
  chain <- matrix(0, nrow = steps, ncol = 2L)
  y <- y0
  for (t in seq_len(steps)) {
    x <- rbinom(1L, size = n, prob = y)
    y <- rbeta(1L, shape1 = x + a, shape2 = n - x + b)
    chain[t, 1L] <- x
    chain[t, 2L] <- y
  }
  chain
}

## ----simulate-----------------------------------------------------------------
n <- 20L; a <- 2; b <- 3; y0 <- 0.5
steps <- 20000L; burn <- 1000L
keep <- seq.int(burn + 1L, steps)

set.seed(11010L, kind = "Mersenne-Twister")
reference <- gibbs_r(2000L, n, a, b, y0)
set.seed(11010L)
same_chain <- identical(reference, gibbs_cpp(2000L, n, a, b, y0))
stopifnot(same_chain)

set.seed(11011L)
draw_r <- gibbs_r(steps, n, a, b, y0)[keep, , drop = FALSE]
set.seed(11012L)
draw_cpp <- gibbs_cpp(steps, n, a, b, y0)[keep, , drop = FALSE]

## ----qq-plot, fig.width=6.65, fig.height=2.45, out.width="94%"----------------
par(mfrow = c(1, 2), mar = c(4.0, 4.1, 1.65, 0.65), mgp = c(2.4, 0.7, 0))
for (j in 1:2) {
  limits <- if (j == 1L) c(0, n) else c(0, 1)
  qqplot(draw_r[, j], draw_cpp[, j], xlim = limits, ylim = limits,
         xlab = "R quantiles", ylab = "Rcpp quantiles",
         main = c("X: discrete", "Y: continuous")[j],
         pch = 16, cex = 0.45, col = "#286883")
  abline(0, 1, col = "#AD542A", lty = 2, lwd = 1.5)
}

## ----marginal-summary, echo=FALSE---------------------------------------------
moments <- function(draws) c(mean(draws[, 1]), var(draws[, 1]),
                              mean(draws[, 2]), var(draws[, 2]))
s <- a + b
theory <- c(n * a / s, n * a * b * (n + s) / (s^2 * (s + 1)),
            a / s, a * b / (s^2 * (s + 1)))
moment_table <- rbind(theory, moments(draw_r), moments(draw_cpp))
knitr::kable(
  data.frame("来源" = c("理论", "R", "Rcpp"), moment_table, check.names = FALSE),
  col.names = c("来源", "X 均值", "X 方差", "Y 均值", "Y 方差"),
  digits = 4, row.names = FALSE
)

## ----benchmark, warning=FALSE-------------------------------------------------
invisible(gibbs_r(steps, n, a, b, y0))
invisible(gibbs_cpp(steps, n, a, b, y0))

set.seed(11013L)
timing <- microbenchmark::microbenchmark(
  R = gibbs_r(steps, n, a, b, y0),
  Rcpp = gibbs_cpp(steps, n, a, b, y0),
  times = 100L, unit = "ms", control = list(order = "random")
)
timing_stats <- summary(timing, unit = "ms")
median_ms <- setNames(timing_stats$median, timing_stats$expr)
speedup <- unname(median_ms["R"] / median_ms["Rcpp"])

## ----timing-table, echo=FALSE-------------------------------------------------
knitr::kable(
  timing_stats[, c("expr", "lq", "median", "uq", "neval")],
  col.names = c("实现", "第 25 百分位", "中位数", "第 75 百分位", "次数"),
  digits = 3, row.names = FALSE
)

