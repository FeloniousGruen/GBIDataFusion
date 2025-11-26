
# ============================================================
# GBI Cox Simulation — Shared-CV version
# Base, Pessimistic, One-SE tuning all from one CV run
# ATE_log = beta0 + beta1 since mean(C) = 1
# ============================================================

suppressPackageStartupMessages({
  library(survival)
  library(numDeriv)
  library(doParallel)
  library(foreach)
  library(dplyr)
  library(ggplot2)
  library(stringr)
  library(data.table)
})

# ---------------------- Cox utilities -----------------------

cox_negloglik <- function(time, status, eta, w = NULL) {
  n <- length(time)
  if (is.null(w)) w <- rep(1, n)
  
  ord <- order(time, decreasing = TRUE)
  d   <- status[ord]
  wl  <- w[ord]
  et  <- eta[ord]
  
  exp_eta_w <- wl * exp(et)
  logden    <- log(cumsum(exp_eta_w))
  
  -sum(d * (et - logden))
}

cox_row_losses <- function(time, status, eta, w = NULL) {
  n <- length(time)
  if (is.null(w)) w <- rep(1, n)
  
  ord <- order(time, decreasing = TRUE)
  d   <- status[ord]
  wl  <- w[ord]
  et  <- eta[ord]
  
  exp_eta_w <- wl * exp(et)
  logden    <- log(cumsum(exp_eta_w))
  
  r_ord <- -d * (et - logden)
  r     <- numeric(n)
  r[ord] <- r_ord
  r
}

iptw_stabilized <- function(X, C, Z) {
  ps_fit <- glm(X ~ C + Z, family = binomial())
  ps     <- pmin(.99, pmax(.01, ps_fit$fitted.values))
  pA     <- mean(X)
  
  ifelse(X == 1, pA / ps, (1 - pA) / (1 - ps))
}

# ---------------------- Block losses -----------------------

make_block_loss <- function(df, type = c("rct", "obs")) {
  type <- match.arg(type)
  
  w <- if (type == "rct") rep(1, nrow(df))
  else iptw_stabilized(df$X, df$C, df$Z)
  
  L <- function(beta) {
    eta <- df$X * (beta[1] + beta[2] * df$C)
    cox_negloglik(df$time, df$status, eta, w)
  }
  
  L_rows <- function(beta) {
    eta <- df$X * (beta[1] + beta[2] * df$C)
    cox_row_losses(df$time, df$status, eta, w)
  }
  
  list(L = L, L_rows = L_rows, n = nrow(df), data = df)
}

summarise_block <- function(block) {
  n <- block$n
  opt <- optim(c(0, 0), block$L, method = "BFGS",
               control = list(reltol = 1e-10))
  beta_hat <- opt$par
  
  r_i <- block$L_rows(beta_hat)
  c_k <- 1 / (2 * var(r_i))
  
  H     <- numDeriv::hessian(block$L, beta_hat)
  I_bar <- mean(diag(H))
  
  list(
    beta_hat = beta_hat,
    L_bar = opt$value / n,
    c_k = c_k,
    I_bar = I_bar
  )
}

make_J <- function(blocks, c_fac, lambda, eta) {
  nm <- names(blocks)
  function(beta) {
    val <- c_fac["rct"] * blocks[["rct"]]$L(beta)
    for (k in nm[nm != "rct"]) {
      val <- val + lambda[k] * eta[k] * c_fac[k] * blocks[[k]]$L(beta)
    }
    val
  }
}

build_train_objects <- function(rct_tr_df, full_blocks, obs_names) {
  
  train_blocks <- list(
    rct = make_block_loss(rct_tr_df, "rct")
  )
  for (k in obs_names) {
    train_blocks[[k]] <- full_blocks[[k]]
  }
  
  summ   <- lapply(train_blocks, summarise_block)
  L_bar  <- sapply(summ, `[[`, "L_bar")
  c_fac  <- sapply(summ, `[[`, "c_k")
  I_bar  <- sapply(summ, `[[`, "I_bar")
  
  ratio_star <- L_bar["rct"] / I_bar["rct"]
  lambda     <- ratio_star / (L_bar / I_bar)
  names(lambda) <- names(L_bar)
  lambda["rct"] <- 1
  
  list(
    train_blocks = train_blocks,
    c_fac = c_fac,
    lambda = lambda
  )
}

# ---------------------- Shared CV -----------------------

cross_validate_eta_shared <- function(blocks, folds = 5, grid = seq(0,1,0.05)) {
  
  set.seed(1)
  rct_df <- attr(blocks, "raw")$rct
  n_rct  <- nrow(rct_df)
  
  fold_id <- sample(rep(1:folds, length.out = n_rct))
  obs_names <- setdiff(names(blocks), "rct")
  
  if (length(obs_names) == 0)
    return(list(results = NULL, grid = grid, fold_id = fold_id))
  
  cand_mat <- as.matrix(expand.grid(
    replicate(length(obs_names), grid, simplify = FALSE)
  ))
  colnames(cand_mat) <- obs_names
  
  # Precompute per-fold objects
  objs_folds <- lapply(1:folds, function(f){
    tr <- which(fold_id != f)
    build_train_objects(rct_df[tr,], blocks, obs_names)
  })
  
  # Structure results storage
  results <- expand.grid(
    fold = 1:folds,
    eta_idx = seq_len(nrow(cand_mat))
  )
  results$eta_val <- cand_mat[results$eta_idx, 1]
  results$loss <- NA_real_
  
  # Loop candidates
  for (m in seq_len(nrow(cand_mat))) {
    
    eta_vec <- setNames(as.numeric(cand_mat[m,]), obs_names)
    eta_full <- c(rct = 1, eta_vec)
    
    for (f in 1:folds) {
      
      objs <- objs_folds[[f]]
      
      beta_hat <- optim(c(0,0),
                        make_J(objs$train_blocks,
                               objs$c_fac,
                               objs$lambda,
                               eta_full),
                        method = "BFGS")$par
      
      te <- which(fold_id == f)
      te_df <- rct_df[te,]
      
      results$loss[results$fold == f & results$eta_idx == m] <-
        cox_negloglik(
          te_df$time,
          te_df$status,
          te_df$X * (beta_hat[1] + beta_hat[2] * te_df$C)
        )
    }
  }
  
  list(
    results = results,
    grid = grid,
    fold_id = fold_id
  )
}

# ---------------------- η selection rules -----------------------

derive_eta_variants <- function(cv_out,
                                x_prob = 0.5,
                                y_fold = 0.5,
                                mean_margin = 0,
                                prefer_smallest = TRUE) {
  
  stopifnot(!is.null(cv_out$results))
  df_all <- cv_out$results
  
  K    <- length(unique(df_all$fold))
  etas <- sort(unique(df_all$eta_val))
  
  if (!any(abs(etas) < 1e-12))
    warning("Grid does not include eta=0 (RCT baseline).")
  
  rct_col <- if (any(abs(etas) < 1e-12)) {
    which.min(abs(etas))
  } else 1L
  
  # Loss matrix
  loss_mat <- matrix(NA_real_, nrow = K, ncol = length(etas))
  colnames(loss_mat) <- format(etas, trim = TRUE)
  
  for (f in seq_len(K)) {
    rowf <- df_all[df_all$fold == f, ]
    rowf <- rowf[match(etas, rowf$eta_val), ]
    loss_mat[f, ] <- rowf$loss
  }
  
  L_rct   <- loss_mat[, rct_col]
  mean_rct <- mean(L_rct)
  
  # (1) Base
  mean_by_eta <- colMeans(loss_mat)
  j_best <- which.min(mean_by_eta)
  eta_base <- etas[j_best]
  
  # (2) Pessimistic: require many foldwise wins
  wins_over_rct <- t(apply(loss_mat, 1,
                           function(v) v < v[rct_col]))
  n_wins <- colSums(wins_over_rct)
  
  ok_mean <- (mean_by_eta < (mean_rct - mean_margin))
  ok_fold <- (n_wins >= ceiling(y_fold * K))
  
  ok_pess <- which(ok_mean & ok_fold)
  eta_pess <- if (length(ok_pess) == 0) etas[rct_col]
  else min(etas[ok_pess])
  
  # (3) One-SE probabilistic rule
  diffs <- sweep(loss_mat, 1, L_rct, FUN = "-")
  mean_diff <- colMeans(diffs)
  sd_diff   <- apply(diffs, 2, sd)
  n_diff    <- apply(diffs, 2, function(v) sum(is.finite(v)))
  se_diff   <- sd_diff / sqrt(pmax(1, n_diff))
  
  p_improve <- pt((0 - mean_diff) / se_diff,
                  df = pmax(1, n_diff - 1),
                  lower.tail = TRUE)
  
  ok_prob <- which(p_improve >= x_prob)
  
  eta_oneS <- if (length(ok_prob) == 0) {
    etas[rct_col]
  } else if (prefer_smallest) {
    min(etas[ok_prob])
  } else {
    etas[ok_prob[which.min(abs(etas[ok_prob] - etas[j_best]))]]
  }
  
  # Diagnostics
  diag_tbl <- data.frame(
    eta = etas,
    mean_loss = mean_by_eta,
    wins_vs_rct = n_wins,
    ok_mean = ok_mean,
    ok_fold = ok_fold,
    ok_pess = seq_along(etas) %in% ok_pess,
    mean_diff = mean_diff,
    se_diff = se_diff,
    p_improve = p_improve,
    ok_prob = seq_along(etas) %in% ok_prob
  )
  
  list(
    base = eta_base,
    pess = eta_pess,
    oneSE = eta_oneS,
    table = diag_tbl
  )
}

# ---------------------- Final GBI fit -----------------------

gbi_cox_fit_sharedCV <- function(blocks_in,
                                 folds = 5,
                                 grid = seq(0,1,0.05),
                                 loss_quantile = 0.8) {
  
  nm <- names(blocks_in)
  
  block_losses <- lapply(nm, function(k)
    make_block_loss(blocks_in[[k]], if (k == "rct") "rct" else "obs")
  )
  names(block_losses) <- nm
  attr(block_losses, "raw") <- blocks_in
  
  summ  <- lapply(block_losses, summarise_block)
  L_bar <- sapply(summ, `[[`, "L_bar")
  c_fac <- sapply(summ, `[[`, "c_k")
  I_bar <- sapply(summ, `[[`, "I_bar")
  
  ratio_star <- L_bar["rct"] / I_bar["rct"]
  lambda <- ratio_star / (L_bar / I_bar)
  names(lambda) <- names(L_bar)
  lambda["rct"] <- 1
  
  cv_out <- cross_validate_eta_shared(block_losses,
                                      folds = 5,
                                      grid = seq(0,1,0.05))
  
  etas <- derive_eta_variants(cv_out, x_prob = 0.5, y_fold = 0.5)
  
  res <- list()
  for (mode in c("base", "pess", "oneSE")) {
    
    eta <- c(rct = 1, obs1 = etas[[mode]])
    J   <- make_J(block_losses, c_fac, lambda, eta)
    
    opt <- optim(c(0,0), J, method = "BFGS",
                 control = list(reltol = 1e-10))
    
    res[[mode]] <- list(
      beta_hat  = opt$par,
      eta_obs1  = etas[[mode]]
    )
  }
  
  res$cv_table <- etas$table
  res
}

# ---------------------- Data generator -----------------------

sim_blocks <- function(n_rct = 300,
                       n_obs = 500,
                       nu = 1.2,
                       lambda0 = 0.01,
                       beta0 = log(0.8),
                       beta1 = log(0.7),
                       beta_Z = log(1.2),
                       conf_U = 1,
                       target_pA = 0.5,
                       c_max = 8,
                       mean_C = 1,
                       sd_C = 1,
                       seed = NULL) {
  
  if (!is.null(seed)) set.seed(seed)
  
  a0_base <- -0.2
  aC_base <- 0.6
  aZ_base <- -0.5
  aU_base <- 0.8
  betaU_base <- log(1.3)
  
  rtime_weibull <- function(lp) {
    u <- runif(length(lp))
    (-log(u) / (lambda0 * exp(lp)))^(1 / nu)
  }
  
  calibrate_intercept <- function(C, Z, U, aC, aZ, aU, target) {
    g <- function(a0)
      mean(plogis(a0 + aC*C + aZ*Z + aU*U)) - target
    uniroot(g, lower = -5, upper = 5)$root
  }
  
  gen_block <- function(n, design = c("rct", "obs")) {
    
    design <- match.arg(design)
    
    Z <- rnorm(n)
    C <- rnorm(n, mean = mean_C, sd = sd_C)
    U <- rnorm(n)
    
    if (design == "rct") {
      X <- rbinom(n, 1, 0.5)
      
    } else {
      a0 <- calibrate_intercept(C, Z, U,
                                aC_base,
                                aZ_base,
                                aU_base * conf_U,
                                target_pA)
      p <- plogis(a0 + aC_base*C + aZ_base*Z + aU_base*conf_U*U)
      X <- rbinom(n, 1, p)
    }
    
    tau <- beta0 + beta1 * C
    
    lp <- X * tau + beta_Z * Z + (betaU_base * conf_U) * U
    
    T  <- rtime_weibull(lp)
    Cn <- runif(n, 0, c_max)
    
    time   <- pmin(T, Cn)
    status <- as.integer(T <= Cn)
    
    data.frame(time, status, X, C, Z)
  }
  
  rct  <- gen_block(n_rct, "rct")
  obs1 <- gen_block(n_obs, "obs")
  
  structure(
    list(rct = rct, obs1 = obs1),
    meta = list(ate_log_true = beta0 + beta1)
  )
}

# ---------------------- Fit RCT / OBS only -----------------------

fit_rct_only <- function(df) {
  co <- coef(coxph(Surv(time, status) ~ X + X:C, data = df))
  c(beta0 = unname(co["X"]),
    beta1 = unname(co["X:C"]))
}

fit_obs_only <- function(df) {
  sw <- iptw_stabilized(df$X, df$C, df$Z)
  co <- coef(coxph(Surv(time, status) ~ X + X:C,
                   data = df,
                   weights = sw,
                   robust = TRUE))
  c(beta0 = unname(co["X"]),
    beta1 = unname(co["X:C"]))
}

# ---------------------- One simulation run -----------------------
# ============================================================
# Diagnostic block for confounding & identifiability
# ============================================================

diagnose_block <- function(df, name="obs") {
  
  # 1. Propensity scores (estimated)
  ps_fit <- glm(X ~ C + Z, data=df, family=binomial())
  ps <- plogis(ps_fit$fitted.values)
  
  # 2. IPTW variance
  w <- iptw_stabilized(df$X, df$C, df$Z)
  
  # 3. Conditional distribution of C given X
  C_stats <- df %>%
    group_by(X) %>%
    summarise(
      mean_C = mean(C),
      sd_C = sd(C),
      n = n(),
      .groups = "drop"
    )
  
  # 4. C–X correlation, U–X correlation (structure of confounding)
  cor_CX <- cor(df$C, df$X)
  cor_UX <- if ("U" %in% names(df)) cor(df$U, df$X) else NA
  
  # 5. GLM separability diagnostic (large z-statistics)
  glm_sum <- summary(ps_fit)$coefficients
  
  # 6. Cox model signal structure
  cox_fit <- coxph(Surv(time, status) ~ X + C + X:C, data=df)
  cox_sum <- summary(cox_fit)$coefficients[,1:2]  # coefficients + exp(coef)
  
  list(
    name = name,
    ps = ps,
    weights = w,
    IPTW_var = var(w),
    C_stats = C_stats,
    cor_CX = cor_CX,
    cor_UX = cor_UX,
    ps_coef = glm_sum,
    cox_coef = cox_sum
  )
}

# ============================================================
# === 1. Add NAIVE POOLED + OBS-ONLY into sim_once() ==========
# ============================================================

sim_once <- function(conf_U, i,
                     n_rct=1500, n_obs=3000,
                     beta0=log(0.8), beta1=log(0.7),
                     beta_Z=log(1.2), nu=1.2,
                     lambda0=0.01, c_max=8,
                     base_seed=12345) {
  
  # --- simulate blocks ---
  blocks <- sim_blocks(
    n_rct, n_obs,
    nu, lambda0,
    beta0, beta1, beta_Z,
    conf_U = conf_U,
    target_pA = 0.5,
    c_max = c_max,
    mean_C = 1, sd_C = 1,
    seed = base_seed + i
  )
  
  # --- GBI fits ----
  fits <- gbi_cox_fit_sharedCV(
    blocks,
    folds = 5,
    grid = seq(0,1,0.01),
    loss_quantile = 0.8
  )
  
  # --- RCT-only Cox ---
  co_rct <- fit_rct_only(blocks$rct)
  
  # --- OBS-only Cox (IPTW) ---
  co_obs <- fit_obs_only(blocks$obs1)
  
  # --- Naive pooled Cox ---
  df_pool <- rbind(blocks$rct, blocks$obs1)
  co_pool <- coef(coxph(Surv(time,status) ~ X + X:C, data=df_pool))
  beta0_pool <- unname(co_pool["X"])
  beta1_pool <- unname(co_pool["X:C"])
  
  # --- return row ---
  data.frame(
    conf_U = conf_U,
    run_id = i,
    
    beta0_true = beta0,
    beta1_true = beta1,
    
    # RCT-only
    beta0_rct  = co_rct["beta0"],
    beta1_rct  = co_rct["beta1"],
    
    # OBS-only
    beta0_obs  = co_obs["beta0"],
    beta1_obs  = co_obs["beta1"],
    
    # Naive pooled
    beta0_pool = beta0_pool,
    beta1_pool = beta1_pool,
    
    # GBI Base
    beta0_base = fits$base$beta_hat[1],
    beta1_base = fits$base$beta_hat[2],
    eta_base   = fits$base$eta_obs1,
    
    # GBI Pessimistic
    beta0_pess = fits$pess$beta_hat[1],
    beta1_pess = fits$pess$beta_hat[2],
    eta_pess   = fits$pess$eta_obs1,
    
    # GBI One-SE
    beta0_oneSE = fits$oneSE$beta_hat[1],
    beta1_oneSE = fits$oneSE$beta_hat[2],
    eta_oneSE   = fits$oneSE$eta_obs1
  )
}




# ---------------------- Parallel sweep -----------------------

U_vals <- c(seq(0,1,0.1), seq(1.2,2,0.2), seq(2.5, 5, 0.5), seq(5,10,1))
n_boot <- 500

cl <- makeCluster(max(1, parallel::detectCores() - 1))
registerDoParallel(cl)

result_dfs <- list()

for (u in U_vals) {
  
  message(sprintf("Running conf_U = %.1f", u))
  
  test_row  <- sim_once(u, 1)
  col_names <- names(test_row)
  
  res_u <- foreach(i = 1:n_boot,
                   .combine = "rbind",
                   .packages = c("survival", "numDeriv", "dplyr")) %dopar% {
                     
                     tryCatch(
                       sim_once(u, i),
                       error = function(e) {
                         df <- data.frame(
                           matrix(NA_real_, nrow = 1, ncol = length(col_names))
                         )
                         names(df) <- col_names
                         df$conf_U <- u
                         df$run_id <- i
                         df
                       }
                     )
                   }
  
  result_dfs[[sprintf("U_%.1f", u)]] <- res_u
  fwrite(res_u, sprintf("GBI_sharedCV_U%.1f.csv", u))
}

stopCluster(cl)

df_all <- bind_rows(result_dfs, .id = "U_block")

# ---------------------- Summaries & plots -----------------------

# ============================================================
# === 2. Compute squared errors, mse, relative mse ============
# ============================================================

df_se <- df_all %>%
  mutate(
    ate_log_true = beta0_true + beta1_true,
    
    # squared errors
    se_b0_rct = (beta0_rct - beta0_true)^2,
    se_b1_rct = (beta1_rct - beta1_true)^2,
    se_ate_rct = ((beta0_rct + beta1_rct) - ate_log_true)^2,
    
    se_b0_base = (beta0_base - beta0_true)^2,
    se_b1_base = (beta1_base - beta1_true)^2,
    se_ate_base = ((beta0_base + beta1_base) - ate_log_true)^2,
    
    se_b0_oneS = (beta0_oneSE - beta0_true)^2,
    se_b1_oneS = (beta1_oneSE - beta1_true)^2,
    se_ate_oneS = ((beta0_oneSE + beta1_oneSE) - ate_log_true)^2,
    
    se_b0_pess = (beta0_pess - beta0_true)^2,
    se_b1_pess = (beta1_pess - beta1_true)^2,
    se_ate_pess = ((beta0_pess + beta1_pess) - ate_log_true)^2,
    
    # OBS-only
    se_b0_obs = (beta0_obs - beta0_true)^2,
    se_b1_obs = (beta1_obs - beta1_true)^2,
    se_ate_obs = ((beta0_obs + beta1_obs) - ate_log_true)^2,
    
    # naive pooled
    se_b0_pool = (beta0_pool - beta0_true)^2,
    se_b1_pool = (beta1_pool - beta1_true)^2,
    se_ate_pool = ((beta0_pool + beta1_pool) - ate_log_true)^2
  )

df_sum <- df_se %>%
  group_by(conf_U) %>%
  summarise(
    # Baseline
    mse_b0_rct  = mean(se_b0_rct,  na.rm=TRUE),
    mse_b1_rct  = mean(se_b1_rct,  na.rm=TRUE),
    mse_ate_rct = mean(se_ate_rct, na.rm=TRUE),
    
    # GBI
    mse_b0_base = mean(se_b0_base, na.rm=TRUE),
    mse_b1_base = mean(se_b1_base, na.rm=TRUE),
    mse_ate_base = mean(se_ate_base, na.rm=TRUE),
    
    mse_b0_oneS = mean(se_b0_oneS, na.rm=TRUE),
    mse_b1_oneS = mean(se_b1_oneS, na.rm=TRUE),
    mse_ate_oneS = mean(se_ate_oneS, na.rm=TRUE),
    
    mse_b0_pess = mean(se_b0_pess, na.rm=TRUE),
    mse_b1_pess = mean(se_b1_pess, na.rm=TRUE),
    mse_ate_pess = mean(se_ate_pess, na.rm=TRUE),
    
    # OBS-only
    mse_b0_obs = mean(se_b0_obs, na.rm=TRUE),
    mse_b1_obs = mean(se_b1_obs, na.rm=TRUE),
    mse_ate_obs = mean(se_ate_obs, na.rm=TRUE),
    
    # naive pooled
    mse_b0_pool = mean(se_b0_pool, na.rm=TRUE),
    mse_b1_pool = mean(se_b1_pool, na.rm=TRUE),
    mse_ate_pool = mean(se_ate_pool, na.rm=TRUE),
    
    eta_base = mean(eta_base, na.rm=TRUE),
    eta_pess = mean(eta_pess, na.rm=TRUE),
    eta_oneS = mean(eta_oneSE, na.rm=TRUE),
    .groups="drop"
  ) %>%
  mutate(
    rel_b0_base = mse_b0_base / mse_b0_rct,
    rel_b0_oneS = mse_b0_oneS / mse_b0_rct,
    rel_b0_pess = mse_b0_pess / mse_b0_rct,
    rel_b0_obs  = mse_b0_obs  / mse_b0_rct,
    rel_b0_pool = mse_b0_pool / mse_b0_rct,
    
    rel_b1_base = mse_b1_base / mse_b1_rct,
    rel_b1_oneS = mse_b1_oneS / mse_b1_rct,
    rel_b1_pess = mse_b1_pess / mse_b1_rct,
    rel_b1_obs  = mse_b1_obs  / mse_b1_rct,
    rel_b1_pool = mse_b1_pool / mse_b1_rct,
    
    rel_ate_base = mse_ate_base / mse_ate_rct,
    rel_ate_oneS = mse_ate_oneS / mse_ate_rct,
    rel_ate_pess = mse_ate_pess / mse_ate_rct,
    rel_ate_obs  = mse_ate_obs  / mse_ate_rct,
    rel_ate_pool = mse_ate_pool / mse_ate_rct
  )

# ============================================================
# === 3. PLOTS (ATE, β0, β1 with OBS & POOL) ==================
# ============================================================

palette6 <- c(
  "Base (mean-CV)" = "#0072B2",
  "One-SE CV"      = "#009E73",
  "Pessimistic CV" = "#D55E00",
  "Obs only"       = "#999999",
  "Naive pooled"   = "#CC79A7"
)

# === β0 ===
p_b0 <- ggplot(df_sum, aes(x=conf_U)) +
  geom_hline(yintercept=1, linetype="dashed", colour="grey40") +
  geom_line(aes(y=rel_b0_base, colour="Base (mean-CV)"), linewidth=1) +
  geom_line(aes(y=rel_b0_oneS, colour="One-SE CV"), linewidth=1, linetype="dotted") +
  geom_line(aes(y=rel_b0_pess, colour="Pessimistic CV"), linewidth=1, linetype="dashed") +
  geom_line(aes(y=rel_b0_obs,  colour="Obs only"), linewidth=1) +
  geom_line(aes(y=rel_b0_pool, colour="Naive pooled"), linewidth=1) +
  scale_colour_manual(values=palette6) +
  labs(title="Relative MSE of β₀ (GBI / RCT baseline)",
       x="Confounding strength (U)", y="Relative MSE") +
  theme_minimal(base_size=13)+ 
  scale_y_continuous(limits = c(0, 2), expand = c(0, 0))

# === β1 ===
p_b1 <- ggplot(df_sum, aes(x=conf_U)) +
  geom_hline(yintercept=1, linetype="dashed", colour="grey40") +
  geom_line(aes(y=rel_b1_base, colour="Base (mean-CV)"), linewidth=1) +
  geom_line(aes(y=rel_b1_oneS, colour="One-SE CV"), linewidth=1, linetype="dotted") +
  geom_line(aes(y=rel_b1_pess, colour="Pessimistic CV"), linewidth=1, linetype="dashed") +
  geom_line(aes(y=rel_b1_obs,  colour="Obs only"), linewidth=1) +
  geom_line(aes(y=rel_b1_pool, colour="Naive pooled"), linewidth=1) +
  scale_colour_manual(values=palette6) +
  labs(title="Relative MSE of β₁ (GBI / RCT baseline)",
       x="Confounding strength (U)", y="Relative MSE") +
  theme_minimal(base_size=13)+ 
  scale_y_continuous(limits = c(0, 2), expand = c(0, 0))

# === ATE ===
p_ate <- ggplot(df_sum, aes(x=conf_U)) +
  geom_hline(yintercept=1, linetype="dashed", colour="grey40") +
  geom_line(aes(y=rel_ate_base, colour="Base (mean-CV)"), linewidth=1) +
  geom_line(aes(y=rel_ate_oneS, colour="One-SE CV"), linewidth=1, linetype="dotted") +
  geom_line(aes(y=rel_ate_pess, colour="Pessimistic CV"), linewidth=1, linetype="dashed") +
  geom_line(aes(y=rel_ate_obs,  colour="Obs only"), linewidth=1) +
  geom_line(aes(y=rel_ate_pool, colour="Naive pooled"), linewidth=1) +
  scale_colour_manual(values=palette6) +
  labs(title="Relative MSE of ATE (log-hazard, GBI / RCT baseline)",
       x="Confounding strength (U)", y="Relative MSE") +
  theme_minimal(base_size=13) + 
  scale_y_continuous(limits = c(0, 2), expand = c(0, 0))

# === Print plots ===
print(p_b0)
print(p_b1)
print(p_ate)


mean(result_dfs[[1]]$beta0_true)
mean(result_dfs[[1]]$beta1_true)
mean(result_dfs[[1]]$beta0_obs) + mean(result_dfs[[1]]$beta1_obs)

mean(result_dfs[[2]]$beta0_obs) + mean(result_dfs[[2]]$beta1_obs)
mean(result_dfs[[3]]$beta0_obs) + mean(result_dfs[[3]]$beta1_obs)
mean(result_dfs[[4]]$beta0_obs) + mean(result_dfs[[4]]$beta1_obs)

mean(result_dfs[[1]]$beta0_obs)
mean(result_dfs[[2]]$beta0_obs)
mean(result_dfs[[3]]$beta0_obs) 
mean(result_dfs[[4]]$beta0_obs) 


mean(result_dfs[[1]]$beta0_rct) 
mean(result_dfs[[1]]$beta1_rct) 
mean(result_dfs[[2]]$beta0_rct) + mean(result_dfs[[2]]$beta1_rct)
mean(result_dfs[[3]]$beta0_rct) + mean(result_dfs[[3]]$beta1_rct)
mean(result_dfs[[5]]$beta0_rct) + mean(result_dfs[[5]]$beta1_rct)
# ============================================================
# === ETA PLOT (Base, One-SE, Pessimistic) ===================
# ============================================================

palette_eta <- c(
  "Base (mean-CV)" = "#0072B2",
  "Pessimistic CV" = "#D55E00",
  "One-SE CV"      = "#009E73"
)

p_eta <- ggplot(df_sum, aes(x = conf_U)) +
  geom_line(aes(y = eta_base, colour="Base (mean-CV)"), linewidth=1) +
  geom_line(aes(y = eta_pess, colour="Pessimistic CV"), linewidth=1, linetype="dashed") +
  geom_line(aes(y = eta_oneS, colour="One-SE CV"), linewidth=1, linetype="dotted") +
  scale_colour_manual(values = palette_eta) +
  labs(
    title = "Mean η vs Confounding Strength (U)",
    x = "Confounding strength (U)",
    y = "Mean η (weight on observational block)",
    colour = NULL
  ) +
  theme_minimal(base_size = 13)

print(p_eta)













library(survival)
library(dplyr)

# ===============================================================
#  Function: test_rct_finite_samples
#  - Tests RCT estimator for several sample sizes
#  - Computes mean(beta0), mean(beta1), mean(ATE)
#  - Compares to true values beta0, beta1, beta0+beta1
# ===============================================================

test_rct_finite_samples <- function(
    sample_sizes = c(200, 500, 1000, 2000, 5000),
    reps = 200,
    beta0 = log(0.8),
    beta1 = log(0.7),
    beta_Z = log(1.2),
    nu = 1.2, lambda0 = 0.01,
    c_max = 8, mean_C = 1, sd_C = 1,
    base_seed = 123
){
  
  results <- list()
  
  for (n in sample_sizes) {
    message("Running n_rct = ", n)
    
    b0 <- b1 <- ate <- numeric(reps)
    
    for (r in seq_len(reps)) {
      set.seed(base_seed + 1000*n + r)
      
      blocks <- sim_blocks(
        n_rct = n,
        n_obs = 100,                 # <<< IMPORTANT: no OBS block
        nu = nu,
        lambda0 = lambda0,
        beta0 = beta0,
        beta1 = beta1,
        beta_Z = beta_Z,
        conf_U = 1,                # irrelevant for RCT
        target_pA = 0.5,
        c_max = c_max,
        mean_C = mean_C,
        sd_C = sd_C
      )
      
      rct <- blocks$rct
      
      fit <- coxph(Surv(time, status) ~ X + I(X*C) + Z, data = rct)
      co  <- coef(fit)
      
      b0[r] <- unname(co["X"])
      b1[r] <- unname(co["I(X * C)"])
      ate[r] <- b0[r] + b1[r]      # ATE at C=1 in non-centred model
    }
    
    # summarise
    results[[paste0("n_", n)]] <- data.frame(
      n = n,
      beta0_hat_mean = mean(b0),
      beta1_hat_mean = mean(b1),
      ate_hat_mean   = mean(ate),
      beta0_true     = beta0,
      beta1_true     = beta1,
      ate_true       = beta0 + beta1,
      beta0_bias     = mean(b0) - beta0,
      beta1_bias     = mean(b1) - beta1,
      ate_bias       = mean(ate) - (beta0 + beta1),
      beta0_sd       = sd(b0),
      beta1_sd       = sd(b1),
      ate_sd         = sd(ate)
    )
  }
  
  bind_rows(results)
}

# ===============================================================
# Run it:
# ===============================================================

finite_res <- test_rct_finite_samples(
  sample_sizes = c(200, 500, 1000, 2000, 5000),
  reps = 300
)

finite_res
