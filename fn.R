detect_dim <- function(Xs) {
  x1 <- Xs[[1]]
  if (is.matrix(x1) && length(dim(x1)) == 2) return(2L)
  if (is.array(x1)  && length(dim(x1)) == 2) return(2L)
  1L
}

ridge_eps <- function() 1e-8

clamp <- function(x, lo, hi) pmin(pmax(x, lo), hi)

omega_signed <- function(n) {
  j <- 0:(n-1)
  ifelse(j <= floor(n/2), 2*pi*j/n, 2*pi*(j-n)/n)
}

build_W <- function(location, dia, gamma) {
  m <- nrow(location)
  D <- as.matrix(dist(location))
  W <- matrix(0, m, m)
  idx <- which(D <= dia & D > 0, arr.ind = TRUE)
  if (nrow(idx) > 0) {
    W[idx] <- exp(-(D[idx]^2) / (2*gamma^2))
  }
  diag(W) <- 0
  W
}

deg_vec <- function(W) rowSums(W)

############################################################
## 1) Periodograms: 1D time series / 2D lattice field
############################################################
periodogram_1d <- function(x) {
  x <- as.numeric(x)
  n <- length(x)
  x <- x - mean(x)
  D <- fft(x) / sqrt(n)
  jmax <- floor(n/2)
  # drop frequency 0
  Dpos <- D[2:(jmax+1)]
  omega <- 2*pi*(1:jmax)/n
  I <- (Mod(Dpos)^2)/(2*pi)
  I[I < .Machine$double.eps] <- .Machine$double.eps
  list(omega = omega, I = I)
}


############################################################
## 2) Basis B(omega) and roughness penalty R
############################################################
B_spline_1d <- function(omega, K = 30, degree = 3) {
  splines::bs(omega, df = K, degree = degree, intercept = TRUE)
}



R_diff_1d <- function(K, diff_order = 2) {
  if (diff_order <= 0) return(diag(K))
  Dm <- diff(diag(K), differences = diff_order)
  t(Dm) %*% Dm
}


############################################################
## 3) Objective + alternating updates (r fixed, default r=2)
############################################################
whittle_loss <- function(U, I_mat, Ucap = 30) {
  Uc <- clamp(U, -Ucap, Ucap)
  sum(Uc + I_mat * exp(-Uc))
}

pen1_val <- function(Theta, R, lambda1) lambda1 * sum(diag(t(Theta) %*% R %*% Theta))

pen2_val <- function(A, W, lambda2) {
  if (lambda2 <= 0) return(0)
  m <- nrow(A); val <- 0
  for (i in 1:m) {
    nbr <- which(W[i,] > 0)
    if (length(nbr) > 0) {
      dif <- sweep(A[nbr,,drop=FALSE], 2, A[i,], "-")
      val <- val + sum(W[i,nbr] * rowSums(dif^2))
    }
  }
  lambda2 * val
}

obj_srcse <- function(B, Theta, A, I_mat, R, W, lambda1, lambda2, Ucap = 30) {
  U <- B %*% Theta %*% t(A)
  whittle_loss(U, I_mat, Ucap = Ucap) +
    pen1_val(Theta, R, lambda1) +
    pen2_val(A, W, lambda2)
}

init_svd <- function(B, logI_mat, r) {
  BtB <- crossprod(B)
  Psi <- solve(BtB + ridge_eps()*diag(ncol(B))) %*% crossprod(B, logI_mat)
  sv <- svd(Psi)
  r_use <- min(r, length(sv$d))
  Theta0 <- sv$u[,1:r_use, drop=FALSE]
  A0 <- sv$v[,1:r_use, drop=FALSE] %*% diag(sv$d[1:r_use], r_use, r_use)
  list(Theta = Theta0, A = A0)
}

reidentify <- function(Theta, A) {
  M <- Theta %*% t(A)
  sv <- svd(M)
  r <- ncol(Theta)
  Theta_new <- sv$u[,1:r, drop=FALSE]
  A_new <- sv$v[,1:r, drop=FALSE] %*% diag(sv$d[1:r], r, r)
  sgn <- sign(Theta_new[1,]); sgn[sgn==0] <- 1
  Theta_new <- Theta_new %*% diag(sgn, r, r)
  A_new <- A_new %*% diag(sgn, r, r)
  list(Theta = Theta_new, A = A_new)
}

update_A <- function(B, Theta, A, I_mat, W, lambda2,
                     step_A = 1, n_inner = 1, Ucap = 30) {
  m <- nrow(A); r <- ncol(A)
  G <- B %*% Theta
  dvec <- deg_vec(W)
  
  for (inner in 1:n_inner) {
    for (i in 1:m) {
      ai <- A[i,]
      u <- as.vector(G %*% ai)
      u <- clamp(u, -Ucap, Ucap)
      s <- as.vector(I_mat[,i] * exp(-u))
      
      grad_w <- as.vector(crossprod(G, (1 - s)))
      
      nbr <- which(W[i,] > 0)
      if (lambda2 > 0 && length(nbr) > 0) {
        sum_w_ar <- colSums(A[nbr,,drop=FALSE] * W[i,nbr])
        grad_sp <- 4*lambda2*(dvec[i]*ai - sum_w_ar)
        H_sp <- (4*lambda2*dvec[i]) * diag(r)
      } else {
        grad_sp <- rep(0, r)
        H_sp <- matrix(0, r, r)
      }
      
      Gs <- G * sqrt(pmax(s, 0))
      H <- crossprod(Gs) + H_sp + ridge_eps()*diag(r)
      delta <- solve(H, grad_w + grad_sp)
      A_new <- ai - step_A * as.vector(delta)
      if (all(is.finite(A_new))) A[i,] <- A_new
    }
  }
  A
}

update_Theta <- function(B, Theta, A, I_mat, R, lambda1,
                         step_Theta = 1e-3, backtrack = 0.5, max_bt = 20,
                         Ucap = 30) {
  U <- B %*% Theta %*% t(A)
  Uc <- clamp(U, -Ucap, Ucap)
  S <- I_mat * exp(-Uc)
  Rmat <- 1 - S
  grad <- crossprod(B, Rmat %*% A) + 2*lambda1*(R %*% Theta)
  
  obj0 <- whittle_loss(U, I_mat, Ucap = Ucap) + pen1_val(Theta, R, lambda1)
  tstep <- step_Theta
  
  for (k in 1:max_bt) {
    Theta_new <- Theta - tstep * grad
    U_new <- B %*% Theta_new %*% t(A)
    obj_new <- whittle_loss(U_new, I_mat, Ucap = Ucap) + pen1_val(Theta_new, R, lambda1)
    if (is.finite(obj_new) && obj_new <= obj0) return(Theta_new)
    tstep <- tstep * backtrack
  }
  Theta
}

fit_core <- function(I_mat, B, R, W,
                     r = 2,
                     lambda1, lambda2,
                     n_iter = 30,
                     step_A = 1,
                     step_Theta = 1e-3,
                     reid_every = 5,
                     Ucap = 30,
                     verbose = FALSE) {
  logI <- log(I_mat)
  init <- init_svd(B, logI, r = r)
  Theta <- init$Theta
  A <- init$A
  
  obj_trace <- numeric(n_iter)
  for (it in 1:n_iter) {
    A <- update_A(B, Theta, A, I_mat, W, lambda2, step_A = step_A, n_inner = 1, Ucap = Ucap)
    Theta <- update_Theta(B, Theta, A, I_mat, R, lambda1, step_Theta = step_Theta, Ucap = Ucap)
    
    if (reid_every > 0 && it %% reid_every == 0) {
      tmp <- reidentify(Theta, A)
      Theta <- tmp$Theta; A <- tmp$A
    }
    
    obj_trace[it] <- obj_srcse(B, Theta, A, I_mat, R, W, lambda1, lambda2, Ucap = Ucap)
    if (verbose) cat(sprintf("iter=%d obj=%.6f\n", it, obj_trace[it]))
    if (!is.finite(obj_trace[it])) break
    if (it >= 2 && abs(obj_trace[it]-obj_trace[it-1])/(abs(obj_trace[it-1])+1e-8) < 1e-6) {
      obj_trace <- obj_trace[1:it]; break
    }
  }
  
  Uhat <- clamp(B %*% Theta %*% t(A), -Ucap, Ucap)
  sdfhat <- exp(Uhat)
  list(sdfhat = sdfhat, A = A, Theta = Theta, obj_trace = obj_trace)
}



############################################################
## 5) CV (replicate-holdout) to choose lambda1/lambda2
############################################################
fit_a_test <- function(I_vec, B, Theta_hat,
                       A_train, loc_train, loc_test,
                       dia, gamma, lambda2,
                       n_iter = 30, step = 1, Ucap = 30) {
  # neighbor weights from test point to train points
  d <- sqrt((loc_train[,1]-loc_test[1])^2 + (loc_train[,2]-loc_test[2])^2)
  w <- ifelse(d <= dia, exp(-(d^2)/(2*gamma^2)), 0)
  dsum <- sum(w)
  
  G <- B %*% Theta_hat
  r <- ncol(Theta_hat)
  
  a <- if (dsum > 0) colSums(A_train * w)/dsum else rep(0, r)
  
  for (it in 1:n_iter) {
    u <- clamp(as.vector(G %*% a), -Ucap, Ucap)
    s <- as.vector(I_vec * exp(-u))
    grad_w <- as.vector(crossprod(G, (1 - s)))
    
    if (lambda2 > 0 && dsum > 0) {
      sum_w_A <- colSums(A_train * w)
      grad_sp <- 4*lambda2*(dsum*a - sum_w_A)
      H_sp <- (4*lambda2*dsum) * diag(r)
    } else {
      grad_sp <- rep(0, r)
      H_sp <- matrix(0, r, r)
    }
    
    Gs <- G * sqrt(pmax(s, 0))
    H <- crossprod(Gs) + H_sp + ridge_eps()*diag(r)
    delta <- solve(H, grad_w + grad_sp)
    a_new <- a - step*as.vector(delta)
    if (any(!is.finite(a_new))) break
    a <- a_new
  }
  a
}

cv_score <- function(I_mat, B, R, location,
                     folds, fold_id,
                     r, dia, gamma,
                     lambda1, lambda2,
                     n_iter_fit, step_A, step_Theta, Ucap) {
  test_idx <- which(folds == fold_id)
  train_idx <- setdiff(seq_len(ncol(I_mat)), test_idx)
  
  I_train <- I_mat[,train_idx, drop=FALSE]
  loc_train <- location[train_idx,, drop=FALSE]
  loc_test  <- location[test_idx,, drop=FALSE]
  
  W_train <- build_W(loc_train, dia = dia, gamma = gamma)
  
  fit <- fit_core(I_train, B, R, W_train,
                  r = r,
                  lambda1 = lambda1, lambda2 = lambda2,
                  n_iter = n_iter_fit,
                  step_A = step_A,
                  step_Theta = step_Theta,
                  Ucap = Ucap,
                  verbose = FALSE)
  
  Theta_hat <- fit$Theta
  A_train_hat <- fit$A
  G <- B %*% Theta_hat
  
  score <- 0
  for (k in seq_along(test_idx)) {
    idx <- test_idx[k]
    Ivec <- I_mat[, idx]
    a_hat <- fit_a_test(Ivec, B, Theta_hat,
                        A_train_hat, loc_train, loc_test[k,],
                        dia = dia, gamma = gamma, lambda2 = lambda2,
                        n_iter = 30, step = 1, Ucap = Ucap)
    u <- clamp(as.vector(G %*% a_hat), -Ucap, Ucap)
    score <- score + sum(u + Ivec * exp(-u))
  }
  score
}

choose_lambda_cv <- function(I_mat, B, R, location,
                             r, dia, gamma,
                             lambda1_range, lambda2_range,
                             n_folds = 5,
                             cd_maxit = 5, cd_tol = 1e-2,
                             n_iter_fit = 25, step_A = 1, step_Theta = 1e-3,
                             Ucap = 30, verbose = TRUE) {
  
  
  m <- ncol(I_mat)
  folds <- sample(rep(1:n_folds, length.out = m))
  
  cv_mean <- function(lambda1, lambda2) {
    lambda1 <- max(lambda1_range[1], min(lambda1, lambda1_range[2]))
    lambda2 <- max(lambda2_range[1], min(lambda2, lambda2_range[2]))
    mean(sapply(1:n_folds, function(k)
      cv_score(I_mat, B, R, location, folds, k,
               r=r, dia=dia, gamma=gamma,
               lambda1=lambda1, lambda2=lambda2,
               n_iter_fit=n_iter_fit, step_A=step_A, step_Theta=step_Theta, Ucap=Ucap)
    ))
  }
  
  # coordinate descent with 1D optimize in transformed scale
  eps0 <- 1e-12
  lambda1 <- sqrt(lambda1_range[1]*lambda1_range[2])
  lambda2 <- sqrt(max(lambda2_range[1],0)+eps0) * sqrt(lambda2_range[2]+eps0) - eps0
  trace <- data.frame(iter=integer(), lambda1=double(), lambda2=double(), cv=double())
  
  opt_lambda1 <- function(l2) {
    f <- function(t) cv_mean(10^t, l2)
    optimize(f, interval = c(log10(lambda1_range[1]), log10(lambda1_range[2])))
  }
  opt_lambda2 <- function(l1) {
    f <- function(t) cv_mean(l1, exp(t)-eps0)
    optimize(f, interval = c(log(lambda2_range[1]+eps0), log(lambda2_range[2]+eps0)))
  }
  
  for (it in 1:cd_maxit) {
    r1 <- opt_lambda1(lambda2); l1_new <- 10^(r1$minimum)
    r2 <- opt_lambda2(l1_new);  l2_new <- exp(r2$minimum) - eps0
    l2_new <- max(lambda2_range[1], min(l2_new, lambda2_range[2]))
    cvv <- cv_mean(l1_new, l2_new)
    
    trace <- rbind(trace, data.frame(iter=it, lambda1=l1_new, lambda2=l2_new, cv=cvv))
    if (verbose) cat(sprintf("[CV] it=%d lambda1=%.3e lambda2=%.3e CV=%.6f\n", it, l1_new, l2_new, cvv))
    
    rel <- max(abs(log(l1_new+eps0)-log(lambda1+eps0)), abs(log(l2_new+eps0)-log(lambda2+eps0)))
    lambda1 <- l1_new; lambda2 <- l2_new
    if (rel < cd_tol) break
  }
  list(lambda1=lambda1, lambda2=lambda2, cv_trace=trace)
}

############################################################
## 6) FIT: auto 1d/2d + CV switch + plotA switch
############################################################
fit_sdf <- function(II, location, freq,
                    r = 2,
                    # basis params
                    K = 30, K1 = 12, K2 = 12,
                    degree = 3, diff_order = 2,
                    # spatial weights
                    dia = 3, gamma = 1,
                    # optimization controls
                    n_iter = 30, step_A = 1, step_Theta = 1e-3, Ucap = 30,
                    # lambda selection
                    cv = TRUE,
                    lambda1_range = c(1e-6, 1e0),
                    lambda2_range = c(0,   1e1),
                    lambda1 = 1e-3, lambda2 = 1,
                    n_folds = 5,
                    # plotting A
                    plotA = TRUE,
                    interp_lambda = NULL,
                    verbose = TRUE) {
  omega = freq
  I_mat = II
  B <- B_spline_1d(omega, K = K, degree = degree)
  R <- R_diff_1d(ncol(B), diff_order = diff_order)
  W <- build_W(location, dia = dia, gamma = gamma)
  
  # choose lambdas
  cv_trace <- NULL
  if (cv) {
    if (verbose) cat("[fit_sdf] CV=TRUE: choosing lambda1/lambda2 by replicate-holdout CV...\n")
    sel <- choose_lambda_cv(I_mat, B, R, location,
                            r=r, dia=dia, gamma=gamma,
                            lambda1_range=lambda1_range,
                            lambda2_range=lambda2_range,
                            n_folds=n_folds,
                            n_iter_fit=max(10, round(n_iter*0.8)),
                            step_A=step_A, step_Theta=step_Theta,
                            Ucap=Ucap, verbose=verbose)
    lambda1 <- sel$lambda1
    lambda2 <- sel$lambda2
    cv_trace <- sel$cv_trace
  } else {
    if (verbose) cat(sprintf("[fit_sdf] CV=FALSE: using lambda1=%.3e lambda2=%.3e\n", lambda1, lambda2))
  }
  
  # final fit on full
  fit <- fit_core(I_mat, B, R, W,
                  r=r, lambda1=lambda1, lambda2=lambda2,
                  n_iter=n_iter, step_A=step_A, step_Theta=step_Theta,
                  Ucap=Ucap, verbose=FALSE)
  
  
  list(
    omega = omega,
    location = location,
    sdfhat = fit$sdfhat,
    A = fit$A,
    Theta = fit$Theta,
    lambda1 = lambda1,
    lambda2 = lambda2,
    cv_trace = cv_trace,
    B = B,
    I = I_mat
  )
}

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(stringr)
  library(purrr)
  library(lubridate)
  library(tidyr)
})

read_count_xlsx <- function(xlsx_path, mode = c("no_date", "fill_date")) {
  mode <- match.arg(mode)
  sheets <- excel_sheets(xlsx_path)
  
  safe_parse_date <- function(x) {
    # 永远不报错：无法解析就返回 NA
    x <- as.character(x)
    x <- str_trim(x)
    x[x == "" | is.na(x)] <- NA_character_
    
    # 常见脏值直接置 NA
    x[str_detect(x, "合计|日期|星期|天气")] <- NA_character_
    
    # 允许 2024/1/2, 2024-1-2, 2024.1.2
    x2 <- str_replace_all(x, "[./]", "-")
    
    # 只在像日期的情况下尝试解析
    is_like_date <- str_detect(x2, "^\\d{4}-\\d{1,2}-\\d{1,2}$") |
      str_detect(x2, "^\\d{1,2}-\\d{1,2}$")
    
    out <- rep(as.Date(NA), length(x2))
    if (any(is_like_date, na.rm = TRUE)) {
      # 先尝试 ymd
      tmp <- suppressWarnings(ymd(x2))
      # 若是 "m-d" 形式（没有年份），ymd 会失败；留给外层用 year+month+day 拼
      out <- as.Date(tmp)
    }
    out
  }
  
  parse_one_sheet <- function(sh) {
    year <- suppressWarnings(as.integer(str_extract(sh, "\\d{4}")))
    
    raw <- read_excel(xlsx_path, sheet = sh, col_names = FALSE)
    if (nrow(raw) == 0) return(tibble())
    
    # 强制列名，避免 NA/"" 列名导致 mutate 崩
    names(raw) <- paste0("V", seq_len(ncol(raw)))
    
    raw_chr <- raw %>% mutate(across(everything(), ~ as.character(.)))
    
    # 表头行：优先找“人数”
    header_row <- which(apply(raw_chr, 1, function(r) any(str_detect(r, "人数"))))
    header_row <- if (length(header_row) > 0) header_row[1] else 1
    header <- raw_chr[header_row, , drop = FALSE]
    
    # 人数列
    col_count <- which(str_detect(as.matrix(header), "人数"))
    col_count <- if (length(col_count) > 0) col_count[1] else ncol(raw_chr)
    
    # 日期列（若存在）
    col_date <- which(str_detect(as.matrix(header), "日期"))
    col_date <- if (length(col_date) > 0) col_date[1] else NA_integer_
    
    # 月/日列（若存在）
    col_month <- which(str_detect(as.matrix(header), "月"))
    col_day   <- which(str_detect(as.matrix(header), "日"))
    col_month <- if (length(col_month) > 0) col_month[1] else NA_integer_
    col_day   <- if (length(col_day) > 0) col_day[1] else NA_integer_
    
    if (header_row >= nrow(raw_chr)) return(tibble())
    dat <- raw_chr %>% slice((header_row + 1):n())
    
    # 删除“合计”行：任一列出现“合计”即删除
    dat <- dat %>% filter(!apply(., 1, function(r) any(str_detect(r, "合计"))))
    if (nrow(dat) == 0) return(tibble())
    
    # 人数：去逗号 -> 数值；无法解析会变 NA，但不会报错
    count <- suppressWarnings(as.numeric(str_replace_all(dat[[col_count]], ",", "")))
    
    # ---- 输出：mode 控制是否生成 date ----
    if (mode == "no_date") {
      # 不读日期，避免任何日期错误
      return(tibble(
        sheet = sh,
        year  = year,
        count = count
      ) %>% filter(!is.na(count)))
    }
    
    # mode == "fill_date": 尽力生成 date，并对坏日期保持 NA，不允许报错
    
    date <- rep(as.Date(NA), nrow(dat))
    
    # 1) 若有“日期”列，先尽力解析；解析失败为 NA
    if (!is.na(col_date)) {
      date <- safe_parse_date(dat[[col_date]])
    }
    
    # 2) 若仍为空，且有 月+日，用 year 拼
    if (!is.na(col_month) && !is.na(col_day) && !is.na(year)) {
      m <- suppressWarnings(as.integer(str_replace_all(dat[[col_month]], ",", "")))
      d <- suppressWarnings(as.integer(str_replace_all(dat[[col_day]], ",", "")))
      date2 <- suppressWarnings(as.Date(sprintf("%04d-%02d-%02d", year, m, d)))
      date <- coalesce(date, date2)
    }
    
    # 3) 若只有“日”，尝试用“月”列上下行补全（前向填充 month）
    if (is.na(col_date) && is.na(col_month) == FALSE && is.na(col_day) == FALSE && !is.na(year)) {
      # 上面已处理，这里只是兜底
    } else if (is.na(col_date) && is.na(col_month) == TRUE && !is.na(col_day) && !is.na(year)) {
      d <- suppressWarnings(as.integer(str_replace_all(dat[[col_day]], ",", "")))
      # 没有月就无法补，这里保持 NA
      date <- date
    }
    
    tibble(
      sheet = sh,
      year  = year,
      date  = date,
      count = count
    ) %>%
      filter(!is.na(count)) %>%
      arrange(date)
  }
  
  bind_rows(map(sheets, parse_one_sheet))
}




readym <- function(xlsx_path) {
  
  sheets <- excel_sheets(xlsx_path)
  
  # 从 sheet 名提取 4 位年份（必须能提取到，否则报错，避免排序错误）
  years <- suppressWarnings(as.integer(str_extract(sheets, "\\d{4}")))
  if (any(is.na(years))) {
    stop("有些 sheet 名无法提取4位年份，请把 sheet 命名为包含年份（如 2013、2014...）。无法提取的sheet：",
         paste(sheets[is.na(years)], collapse = ", "))
  }
  
  # 按年份升序排序
  ord <- order(years)
  sheets_sorted <- sheets[ord]
  years_sorted  <- years[ord]
  
  parse_one_sheet_counts <- function(sh) {
    raw <- read_excel(xlsx_path, sheet = sh, col_names = FALSE)
    if (nrow(raw) == 0) return(numeric(0))
    names(raw) <- paste0("V", seq_len(ncol(raw)))
    
    raw_chr <- raw %>% mutate(across(everything(), as.character))
    
    # 表头行：优先找包含“人数”的行；否则默认第1行
    header_row <- which(apply(raw_chr, 1, function(r) any(str_detect(r, "人数"))))
    header_row <- if (length(header_row) > 0) header_row[1] else 1
    header <- raw_chr[header_row, , drop = FALSE]
    
    # 人数列：找不到则默认最后一列
    col_count <- which(str_detect(as.matrix(header), "人数"))
    col_count <- if (length(col_count) > 0) col_count[1] else ncol(raw_chr)
    
    # 数据区：表头行之后
    if (header_row >= nrow(raw_chr)) return(numeric(0))
    dat <- raw_chr %>% slice((header_row + 1):n())
    
    # 转数值（去千分位逗号），去 NA
    count <- suppressWarnings(as.numeric(str_replace_all(dat[[col_count]], ",", "")))
    count <- count[!is.na(count)]
    count
  }
  
  # 逐年读取
  counts_list <- map(sheets_sorted, parse_one_sheet_counts)
  
  # 拼接
  count_all <- unlist(counts_list, use.names = FALSE)
  year_all  <- unlist(map2(years_sorted, counts_list, ~ rep(.x, length(.y))), use.names = FALSE)
  
  data <- data.frame(
    count = as.numeric(count_all),
    year  = as.integer(year_all)
  )
  
  data
}


estimate_density <- function(x,
                             bw = c("nrd0", "nrd", "SJ", "ucv", "bcv"),
                             kernel = c("gaussian", "epanechnikov", "rectangular",
                                        "triangular", "biweight", "cosine", "optcosine"),
                             n = 512,
                             from = NULL,
                             to = NULL,
                             na.rm = TRUE,
                             nonnegative = FALSE,
                             boundary_correct = c("none", "reflect")) {
  
  bw <- match.arg(bw)
  kernel <- match.arg(kernel)
  boundary_correct <- match.arg(boundary_correct)
  
  if (!is.numeric(x)) x <- as.numeric(x)
  if (na.rm) x <- x[!is.na(x)]
  if (length(x) < 2) stop("x 的有效长度必须 >= 2")
  
  # 非负数据的简单边界修正：反射法（常用于支持集为[0,∞)）
  x_use <- x
  if (nonnegative && boundary_correct == "reflect") {
    x_use <- c(x, -x)   # 对 0 处反射
    if (is.null(from)) from <- 0
  }
  
  dens <- stats::density(
    x_use,
    bw = bw,
    kernel = kernel,
    n = n,
    from = from,
    to = to
  )
  
  # 如果做了反射修正，需要把负半轴的密度折回到正半轴
  if (nonnegative && boundary_correct == "reflect") {
    keep <- dens$x >= 0
    xg <- dens$x[keep]
    yg <- dens$y[keep]
    
    # 把负半轴对应点加回（近似处理：假设网格对称）
    # 若网格不完全对称，这里用插值把 f(-t) 加到 f(t)
    yneg <- approx(dens$x, dens$y, xout = -xg, rule = 2)$y
    dens$x <- xg
    dens$y <- yg + yneg
  }
  
  dens
}


qspec_sar = function(y, tau, method){
  if(method =='ar'){res = qspec.ar(y, tau)}
  if(method =='sar'){res = qspec.sar(y, tau=tau, order.max=99)}
  spe = res$spec
  spe = Re(spe)
  spe = spe[1:(0.5*dim(spe)[1]),]
  return(spe)
}


readym <- function(file,
                   years = 2013:2023,
                   count_col = "人数",
                   sheet_map = NULL) {
  stopifnot(is.character(file), length(file) == 1)
  if (!file.exists(file)) stop("File not found: ", file)
  
  if (!requireNamespace("readxl", quietly = TRUE)) {
    stop("Package 'readxl' is required. Install via install.packages('readxl').")
  }
  
  # 1) 获取所有sheet名
  sheets <- readxl::excel_sheets(file)
  
  # 2) 生成 year -> sheet 的映射
  #    默认规则：优先匹配“恰好包含年份”的sheet名；若不唯一/不存在可用 sheet_map 指定
  if (is.null(sheet_map)) {
    sheet_map <- setNames(rep(NA_character_, length(years)), as.character(years))
    for (y in years) {
      ychr <- as.character(y)
      hits <- sheets[grepl(ychr, sheets, fixed = TRUE)]
      if (length(hits) == 1) {
        sheet_map[ychr] <- hits
      } else if (ychr %in% sheets) {
        sheet_map[ychr] <- ychr
      } else if (length(hits) > 1) {
        # 多个命中时，优先完全等于，否则取第一个
        sheet_map[ychr] <- if (ychr %in% hits) ychr else hits[1]
      } else {
        sheet_map[ychr] <- NA_character_
      }
    }
  } else {
    # sheet_map 必须是 命名向量：names=年份，values=sheet名
    if (is.null(names(sheet_map)) || any(names(sheet_map) == "")) {
      stop("sheet_map must be a named character vector: names are years, values are sheet names.")
    }
  }
  
  # 3) 逐sheet读取“人数”列并拼接
  count_all <- c()
  year_all  <- c()
  
  for (y in years) {
    ychr <- as.character(y)
    sh <- sheet_map[ychr]
    
    if (is.na(sh) || !(sh %in% sheets)) {
      stop("Cannot find a sheet for year ", y, ". Available sheets: ",
           paste(sheets, collapse = ", "),
           if (!is.null(sheet_map)) paste0(". Current mapping for ", y, ": ", sh) else "")
    }
    
    dat <- readxl::read_excel(file, sheet = sh)
    dat <- as.data.frame(dat)
    
    if (!(count_col %in% names(dat))) {
      # 宽松匹配：去空格后匹配
      nm2 <- gsub("\\s+", "", names(dat))
      idx <- which(nm2 == gsub("\\s+", "", count_col))
      if (length(idx) == 1) {
        col_use <- names(dat)[idx]
      } else {
        stop("Column '", count_col, "' not found in sheet '", sh, "'. Columns are: ",
             paste(names(dat), collapse = ", "))
      }
    } else {
      col_use <- count_col
    }
    
    cnt <- dat[[col_use]]
    
    # 尽量转为数值；如果是字符/带逗号，做清理
    if (!is.numeric(cnt)) {
      cnt_chr <- as.character(cnt)
      cnt_chr <- gsub(",", "", cnt_chr, fixed = TRUE)
      cnt_num <- suppressWarnings(as.numeric(cnt_chr))
      cnt <- cnt_num
    }
    
    count_all <- c(count_all, cnt)
    year_all  <- c(year_all, rep(y, length(cnt)))
  }
  
  # 4) 输出
  out <- data.frame(
    year  = year_all,
    count = count_all
  )
  out
}

mse_mat2 <- function(A, B, na.rm = FALSE) {
  A <- as.matrix(A)
  B <- as.matrix(B)
  if (!all(dim(A) == dim(B))) {
    stop("A and B must have the same dimensions.")
  }
  diff <- A - B
  if (na.rm) {
    mean(diff^2, na.rm = TRUE)
  } else {
    mean(diff^2)
  }
}



mse_mat <- function(A, B, na.rm = FALSE) {
  A <- as.matrix(A)
  B <- as.matrix(B)
  if (!all(dim(A) == dim(B))) {
    stop("A and B must have the same dimensions.")
  }
  diff <- A - B
  sqrt( mean(diff^2, na.rm = TRUE))
}



type1 = function(yt,out){
  yt[floor(runif(1,length(yt),n=1))] = out
  return(yt)}

type2 = function(yt,out,len){
  ind = floor(runif(1,length(yt)-len,n=1))
  yt[ind:(ind+len-1)] = yt[ind:(ind+len-1)]+ out
  return(yt)}


type3 = function(xt, amp){
  x = xt[1:(length(xt)/2)]
  len = length(x)
  
  c = floor(0.031*len):(floor(0.27*len))/(0.15*len)
  ga = gamma(c)-gamma(1.8)
  ga_1 = 1.5*amp*ga[length(ga):1]
  ga_2 = -amp*ga
  ga_3 = c(ga_1,ga_2)
  inter = seq(from=ga_3[floor(length(ga_3)/2)], to = ga_3[floor(length(ga_3)/2)+1], 
              by =  (ga_3[floor(length(ga_3)/2)+1] - ga_3[floor(length(ga_3)/2)]) / floor(0.032*len))
  
  gam = c()
  gam[1:length(ga_1)] = ga_1
  gam[(length(ga_1)+1):(length(ga_1)+length(inter)-2)] = inter[2:(length(inter)-1)]
  gam[(length(ga_1)+length(inter)-1):((length(ga_1)+length(inter))+length(ga_2)-2)] = ga_2
  
  
  x[(floor(0.25*len)+1):(floor(0.25*len)+length(gam))] = 
    x[(floor(0.25*len)+1):(floor(0.25*len)+length(gam))] + gam
  xt[1:(length(xt)/2)] = x
  return(xt)
}



qar1 <- function(n) {
  u <- runif(n)
  y <- numeric(n)
  for (t in 2:n) {
    y[t] <- 0.1 * qnorm(u[t]) + 1.9 * (u[t] - 0.5) * y[t - 1]
  }
  y
}