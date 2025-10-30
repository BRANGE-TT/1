
# 竞争风险模拟与RMTL计算辅助函数
# ------------------------------------------------------------------------------
# 本脚本包含用于生成竞争风险模拟数据、估计删失率、
# 计算累积发生函数（CIF）以及截断平均生命损失（RMTL）的工具函数。
# 为方便理解，所有函数均附带中文注释，详细说明参数与主要算法步骤。

# ----------------------------------------------------------------------------
# simdata()：用于生成竞争风险模拟数据
# 参数说明：
#   n      —— 样本量，即需要模拟的受试者数量
#   gamma  —— 与事件1风险相关的形状参数
#   rho    —— 与事件1风险相关的衰减参数
#   beta11 —— 事件1风险模型中暴露指示变量的系数
#   beta21 —— 事件2风险模型中暴露指示变量的系数
#   cens   —— 随机删失时间的上界，取值越大，删失越少
# 返回：
#   包含组别、时间、事件类型及协变量等信息的数据框
simdata <- function(n, gamma, rho, beta11, beta21, cens) {
  # 事件1、事件2与删失时间的线性预测子系数
  beta1 <- c(beta11, log(0.8), log(0.7), log(0.6), log(0.5))
  beta2 <- c(beta21, 0, 0, 0, 0)
  beta3 <- c(log(0.67), log(0.5), log(0.6), log(0.7), log(0.8))

  # 生成四个协变量，随后拼接成设计矩阵
  z1 <- rnorm(n)
  z2 <- rnorm(n)
  z3 <- rnorm(n)
  z4 <- rnorm(n)
  z <- cbind(z1, z2, z3, z4)

  # 生成暴露指示变量 G_i，遵循 logistic 形式的概率模型
  alpha <- c(log(0.6), log(0.5), log(0.7), log(0.8))
  az <- z %*% alpha
  pg <- 1 / (1 + exp(-az))
  G_i <- rbinom(n, 1, pg)
  zz <- cbind(G_i, z1, z2, z3, z4)

  # 根据条件CIF构造事件类型：event=1 表示目标事件，event=2 为竞争事件
  p2 <- exp((gamma * exp(zz %*% beta1)) / (rho + zz %*% beta2))
  cause <- 1 + rbinom(n, 1, p2)
  ev1 <- 2 - cause

  # 使用逆变换法生成事件时间
  u <- runif(n, 0, 1)
  aa <- 1 - exp(gamma * exp(zz %*% beta1) / (rho + zz %*% beta2))
  bb <- (log(1 - u * aa) * (rho + zz %*% beta2)) / (gamma * exp(zz %*% beta1))
  t <- (ev1) * (log(1 - bb)) / (rho + zz %*% beta2) + (1 - ev1) * -(log(1 - u)) / exp(zz %*% beta3)

  # 生成随机删失时间，并合并事件/删失时间
  c <- runif(n, 0, cens)
  i.cens <- ifelse(t <= c, 0, 1)
  event <- cause * (1 - i.cens)
  x <- pmin(t, c)

  # 输出模拟数据，时间以“天”为单位，事件以因子形式存储
  data.frame(
    group = factor(G_i, levels = c(0, 1), labels = c("Control", "Exposure")),
    time = x * 365,
    event = factor(event, levels = c(0, 1, 2)),
    z1 = z1, z2 = z2, z3 = z3, z4 = z4,
    t_ori = t,
    censor_time = c,
    cens_status = i.cens,
    cause = cause
  )
}

# ----------------------------------------------------------------------------
# calc_cens()：利用二分法寻找目标删失率对应的删失上界
# 参数说明：
#   target_rate —— 目标删失率（0~1之间）
#   n, gamma, rho, beta11, beta21 —— 与 simdata() 一致的参数
#   seed        —— 为了结果稳定设定的随机数种子
# 返回：
#   满足目标删失率的删失上界数值
calc_cens <- function(target_rate,
                      n,
                      gamma,
                      rho,
                      beta11,
                      beta21,
                      seed = 123) {
  # 内部函数：给定删失上界时的删失率估计
  f <- function(c) {
    set.seed(seed)
    mean(simdata(n, gamma, rho, beta11, beta21, c)$cens_status)
  }
  # 使用二分法在 [0.01, 200] 之间查找合适的删失上界
  low <- 0.01
  high <- 200
  for (i in 1:200) {
    mid <- (low + high) / 2
    rate <- f(mid)
    if (is.nan(rate))
      break
    if (abs(rate - target_rate) < 1e-6)
      break
    if (rate < target_rate)
      high <- mid
    else
      low <- mid
  }
  round(mid, 3)
}

# ----------------------------------------------------------------------------
# calc_cif()：计算给定数据在指定 tau 下的累积发生函数（CIF）
# 参数说明：
#   data   —— 只包含单一组别的数据框，需含 time / event 列
#   cause  —— 感兴趣事件的编码（1 或 2）
#   tau    —— 计算 CIF 的截断时间，默认取数据中最大时间
#   weight —— 个体权重向量，默认均为 1
# 返回：
#   包含时间点与对应 CIF 值的数据框
calc_cif <- function(data, cause, tau = max(data$time), weight = NULL) {
  if (is.null(weight)) weight <- rep(1, nrow(data))
  # 将输入整理为数值型，便于后续排序与聚合
  df <- data.frame(time = as.numeric(data$time),
                  event = as.integer(as.character(data$event)),
                  weight = weight,
                  check.names = FALSE)

  max_tau <- tau
  event_idx <- which(df$event != 0 & df$time <= max_tau)
  if (!length(event_idx)) {
    return(data.frame(time = c(0, max_tau), cif = c(0, 0)))
  }

  # 仅在发生事件的时间点上进行计算，以节省复杂度
  tj <- sort(unique(df$time[event_idx]))

  # 事件总发生强度以及目标事件的发生强度
  total_event_weight <- tapply(df$weight[df$event != 0], df$time[df$event != 0], sum)
  total_event_weight <- total_event_weight[as.character(tj)]
  total_event_weight[is.na(total_event_weight)] <- 0

  cause_mask <- df$event == cause
  cause_weight <- tapply(df$weight[cause_mask], df$time[cause_mask], sum)
  cause_weight <- cause_weight[as.character(tj)]
  cause_weight[is.na(cause_weight)] <- 0

  # 借助累计和计算风险集大小，避免逐点全表扫描
  ord <- order(df$time, decreasing = TRUE)
  time_desc <- df$time[ord]
  cum_weights <- cumsum(df$weight[ord])
  atrisk_lookup <- tapply(cum_weights, time_desc, function(x) x[length(x)])
  num_at_risk <- atrisk_lookup[as.character(tj)]
  valid <- num_at_risk > 0
  tj <- tj[valid]
  total_event_weight <- total_event_weight[valid]
  cause_weight <- cause_weight[valid]
  num_at_risk <- num_at_risk[valid]

  if (!length(tj)) {
    return(data.frame(time = c(0, max_tau), cif = c(0, 0)))
  }

  # 计算风险率并累乘得到生存概率，再累加生成 CIF
  hazard_total <- total_event_weight / num_at_risk
  hazard_cause <- cause_weight / num_at_risk

  surv_prev <- cumprod(c(1, 1 - hazard_total))
  surv_prev <- surv_prev[-length(surv_prev)]
  theta <- surv_prev * hazard_cause
  cif_values <- cumsum(theta)

  # 拼接时间点，确保覆盖从0到 tau 的整个区间
  time_points <- c(0, tj)
  cif_points <- c(0, cif_values)

  if (max(tj) < max_tau) {
    time_points <- c(time_points, max_tau)
    cif_points <- c(cif_points, tail(cif_points, 1))
  } else if (max(tj) > max_tau) {
    keep <- time_points <= max_tau
    time_points <- time_points[keep]
    cif_points <- cif_points[keep]
    if (tail(time_points, 1) < max_tau) {
      time_points <- c(time_points, max_tau)
      cif_points <- c(cif_points, tail(cif_points, 1))
    }
  }

  data.frame(time = time_points, cif = cif_points)
}

# ----------------------------------------------------------------------------
# .extend_to_tau()：内部辅助函数，负责将 CIF 曲线截断/延展到指定 tau
# 参数说明：
#   data —— calc_cif() 的输出结果
#   tau  —— 目标截断时间
# 返回：
#   在 tau 处对齐后的 CIF 数据框
.extend_to_tau <- function(data, tau) {
  if (tail(data$time, 1) < tau) {
    rbind(data, data.frame(time = tau, cif = tail(data$cif, 1)))
  } else if (tail(data$time, 1) > tau) {
    idx <- which(data$time <= tau)
    if (!length(idx)) {
      data.frame(time = c(0, tau), cif = c(0, 0))
    } else {
      last_idx <- tail(idx, 1)
      extra <- data.frame(time = tau, cif = data$cif[last_idx])
      unique_times <- data$time <= tau
      rbind(data[unique_times, , drop = FALSE], extra)
    }
  } else {
    data
  }
}

# ----------------------------------------------------------------------------
# rmtl()：基于梯形法则计算给定 tau 下的 RMTL
# 参数说明：
#   data —— calc_cif() 输出的时间-风险曲线
#   tau  —— 截断时间
# 返回：
#   在 [0, tau] 区间上 CIF 曲线下面积对应的 RMTL
rmtl <- function(data, tau) {
  data <- .extend_to_tau(data, tau)
  idx <- data$time <= tau
  time_trim <- data$time[idx]
  cif_trim <- data$cif[idx]
  if (length(time_trim) < 2) return(0)
  time_diff <- diff(time_trim)
  avg_cif <- (cif_trim[-1] + cif_trim[-length(cif_trim)]) / 2
  sum(time_diff * avg_cif)
}

# ----------------------------------------------------------------------------
# calc_true_values()：批量计算不同情景/截断时间下的 RMTL 真值
# 参数说明：
#   param_df —— 包含情境与模型参数的数据框
#   cause    —— 感兴趣事件的编号（默认1）
#   big_n    —— 估计真值时使用的大样本量
#   taus     —— 需要评估的多个截断时间
# 返回：
#   汇总各情景与 tau 对应 RMTL 差异的数据框
calc_true_values <- function(param_df,
                             cause = 1,
                             big_n = 1e5,
                             taus = c(182.5, 360, 730)) {
  combos <- unique(param_df[, c("scenario", "gamma", "rho", "beta11", "beta21")])
  max_tau <- max(taus)
  res <- vector("list", length = nrow(combos) * length(taus))
  idx <- 1
  for (r in seq_len(nrow(combos))) {
    scen <- combos$scenario[r]
    p_idx <- which(param_df$scenario == scen)[1]
    set.seed(2025 + r)
    big_dat <- simdata(
      n = big_n,
      gamma = param_df$gamma[p_idx],
      rho = param_df$rho[p_idx],
      beta11 = param_df$beta11[p_idx],
      beta21 = param_df$beta21[p_idx],
      cens = 9999
    )

    trt_cif_full <- calc_cif(big_dat[big_dat$group == "Exposure", ], cause = cause, tau = max_tau)
    ctrl_cif_full <- calc_cif(big_dat[big_dat$group == "Control", ], cause = cause, tau = max_tau)

    for (tau in taus) {
      trt <- rmtl(trt_cif_full, tau)
      ctrl <- rmtl(ctrl_cif_full, tau)
      res[[idx]] <- data.frame(
        scenario = scen,
        tau = tau,
        true_RMTLd = trt - ctrl,
        stringsAsFactors = FALSE
      )
      idx <- idx + 1
    }
  }
  do.call(rbind, res)
}
