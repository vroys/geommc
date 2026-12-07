#' @keywords internal
#' @noRd
get_opt <- function(lst, name) {
if (name %in% names(lst)) lst[[name]] else NULL
}
check_positive_integer <- function(x, name) {
  if (!is.numeric(x) ||
      length(x) != 1 ||
      is.na(x) ||
      is.infinite(x) ||
      x <= 0 ||
      x != as.integer(x)) {
    stop(sprintf("%s must be a positive finite integer", name))
  }
}
check_fraction_01 <- function(x, name) {
  if (!is.numeric(x) ||
      length(x) != 1 ||
      is.na(x) ||
      !is.finite(x) ||
      x < 0 ||
      x > 1) {
    stop(sprintf("%s must be a finite numeric scalar in [0, 1]", name))
  }
}
## Cholesky factors of the last few distinct matrices seen (compared with identical()).
make_chol_cache <- function(size = 8L) {
  keys <- vector("list", size); vals <- vector("list", size); pos <- 0L
  function(S) {
    S <- as.matrix(S)
    for (i in seq_len(size)) if (!is.null(keys[[i]]) && identical(keys[[i]], S)) return(vals[[i]][[1]])
    R <- tryCatch(chol(S), error = function(e) NULL)
    pos <<- pos %% size + 1L
    keys[[pos]] <<- S; vals[[pos]] <<- list(R)
    R
  }
}

## log N(y; mu, S) with S's Cholesky factor taken from the cache
ldens_gauss <- function(y, mu, S, cache) {
  R <- cache(S)
  if (is.null(R)) return(-Inf)
  ldens_mvnormchol(y, mu, R)
}

## Bhattacharyya coefficient, caching the parts that
## depend only on the two covariance matrices.
make_bc_cache <- function(size = 8L) {
  k1 <- vector("list", size); k2 <- vector("list", size); vals <- vector("list", size); pos <- 0L
  function(mu1, mu2, sig1, sig2, diag_var) {
    mu1 <- as.numeric(mu1); mu2 <- as.numeric(mu2)
    if (length(mu1) == 1L) {
      s1 <- as.numeric(sig1)[1]; s2 <- as.numeric(sig2)[1]
      d <- mu1 - mu2; ss <- s1 + s2
      prod <- exp(-d * d / (4 * ss) - 0.5 * (log(ss) - log(2 * sqrt(s1 * s2))))
    } else if (diag_var) {
      d1 <- diag(as.matrix(sig1)); d2 <- diag(as.matrix(sig2)); s <- 0.5 * (d1 + d2)
      prod <- exp(-sum((mu1 - mu2)^2 / s) / 8 - 0.5 * (sum(log(s)) - 0.5 * sum(log(d1) + log(d2))))
    } else {
      sig1 <- as.matrix(sig1); sig2 <- as.matrix(sig2); hit <- 0L
      for (i in seq_len(size)) if (!is.null(k1[[i]]) && identical(k1[[i]], sig1) && identical(k2[[i]], sig2)) { hit <- i; break }
      if (hit == 0L) {
        R <- chol(0.5 * (sig1 + sig2))
        cst <- sum(log(diag(R))) - 0.5 * (sum(log(diag(chol(sig1)))) + sum(log(diag(chol(sig2)))))
        pos <<- pos %% size + 1L; hit <- pos
        k1[[hit]] <<- sig1; k2[[hit]] <<- sig2; vals[[hit]] <<- list(R = R, cst = cst)
      }
      v <- vals[[hit]]
      z <- backsolve(v$R, mu1 - mu2, transpose = TRUE)
      prod <- exp(-sum(z * z) / 8 - v$cst)
    }
    c(prod, acos(max(.Machine$double.eps, min(prod, 1 - 1e-16))))
  }
}


## log h_j(y | x) for all components, from lf = log f(y|x), lg = log g_j(y|x)
##   h_j = (sqrt(g_j) - p_j sqrt(f))^2 / (1 - p_j^2)
log_h <- function(lf, lg, prod) {
  out <- rep(-Inf, length(prod))
  j <- which(prod < 1)
  if (length(j)) {
    A <- 0.5 * lg[j]; B <- log(prod[j]) + 0.5 * lf
    m <- pmax(A, B)
    v <- 2 * (m + log1p(-exp(-abs(A - B)))) - log(1 - prod[j]^2)
    v[m == -Inf] <- -Inf
    out[j] <- v
  }
  out
}

## log phi(y | x) from the log densities at y
log_phi_fast <- function(a, lf, lg, prod, theta, eps) {
  coef <- if (eps == 1) prod^2 else cos(eps * theta)^2
  coef <- pmin(pmax(coef, 0), 1)                  # one weight per component
  lh <- log_h(lf, lg, prod)                       # length k
  log_c1 <- log(coef)                             # -Inf when coef == 0
  log_c2 <- log(1 - coef)                         # -Inf when coef == 1
  u <- log_c1 + lf; v <- log_c2 + lh
  m <- pmax(u, v)
  lphi <- ifelse(m == -Inf, -Inf, m + log(exp(u - m) + exp(v - m)))   # log phi_i
  keep <- a > 0                                   # a_i = 0 contributes nothing
  w <- log(a[keep]) + lphi[keep]
  M <- max(w)
  if (M == -Inf) return(-Inf)
  M + log(sum(exp(w - M)))                        # log sum_i a_i phi_i
}
## rejection sampler for h; returns the draw together with its log densities
samp_h_fast <- function(curr, prod, kk, ldens.base, ldens.ap.tar, samp.base, samp.ap.tar) {
  p2 <- prod[kk]^2; lp2 <- log(p2); l1mp2 <- log1p(-p2)
  max.try <- max(200000, 2000 * (1 + p2) / (1 - p2))
  thr <- 1 / (1 + p2)
  attempts <- 0
  repeat {
    attempts <- attempts + 1
    if (attempts > max.try)
      stop("Rejection sampler for h is taking too long to generate a proposal.\n        Try reducing eps, and adjusting other input functions,\n         or use a different starting vector.")
    x <- if (runif(1L) <= thr) samp.ap.tar(curr, kk) else samp.base(curr)
    lf <- ldens.base(x, curr); lg <- ldens.ap.tar(x, curr)
    lh <- log_h(lf, lg[kk], prod[kk])
    m <- max(lg[kk], lp2 + lf)
    rhs <- lh + l1mp2 - (m + log(exp(lg[kk] - m) + exp(lp2 + lf - m)))
    if (!is.finite(rhs)) rhs <- -Inf
    if (log(runif(1)) < rhs) return(list(x = x, lf = lf, lg = lg))
  }
}

samp_phi_fast <- function(a, curr, prod, theta, eps, ldens.base, ldens.ap.tar, samp.base, samp.ap.tar) {
  kk <- length(a)
  s.a <- if (kk > 1) sample.int(kk, 1L, prob = a) else 1
  if (prod[s.a] >= 1) return(list(x = samp.base(curr)))
  weight <- if (eps == 1) prod[s.a]^2 else (cos(eps * theta[s.a]))^2
  if (runif(1L) <= weight) return(list(x = samp.base(curr)))
  samp_h_fast(curr, prod, s.a, ldens.base, ldens.ap.tar, samp.base, samp.ap.tar)
}

env_weights <- function(a, prod, theta, eps) {
  coef <- if (eps == 1) prod^2 else cos(eps * theta)^2
  coef <- pmin(pmax(coef, 0), 1)
  s2 <- 1 - coef
  pos <- prod < 1
  w.i <- numeric(length(a))
  w.i[pos] <- a[pos] * s2[pos] / (1 - prod[pos]^2)
  w.0 <- sum(a * coef) + sum(a[pos] * s2[pos] * prod[pos]^2 / (1 - prod[pos]^2))
  list(w0 = w.0, wi = w.i, E = w.0 + sum(w.i))
}

samp_phi_env <- function(a, curr, prod, theta, eps, ldens.base, ldens.ap.tar,
                         samp.base, samp.ap.tar, max.try = 1e6) {
  k <- length(a)
  w <- env_weights(a, prod, theta, eps)
  probs <- c(w$w0, w$wi) / w$E
  lw <- log(c(w$w0, w$wi))                        # -Inf for zero weights
  n.try <- 0L
  repeat {
    n.try <- n.try + 1L
    if (n.try > max.try)
      stop("The sampler for the proposal is taking too long to generate a draw.\n        
           Try reducing eps, and adjusting other input functions,\n         
           or use a different starting vector.")
    j <- sample.int(k + 1L, 1L, prob = probs) - 1L
    x <- if (j == 0L) samp.base(curr) else samp.ap.tar(curr, j)
    lf <- ldens.base(x, curr); lg <- ldens.ap.tar(x, curr)
    le.terms <- lw + c(lf, lg)                    # log of w0 f(x) and w_i g_i(x)
    m <- max(le.terms)
    le <- if (m == -Inf) -Inf else m + log(sum(exp(le.terms - m)))
    lphi <- log_phi_fast(a, lf, lg, prod, theta, eps)
    if (is.finite(lphi) && log(runif(1L)) <= lphi - le)
      return(list(x = x, lf = lf, lg = lg, lphi = lphi, T = n.try, E = w$E))
  }
}
###log of multivariate normal density for constant variance sig
ldens_mvnorm_diag=function(y,mean,sig){
  y    <- as.numeric(y)
  mean <- as.numeric(mean)
  d    <- length(y)
  if (!is.finite(sig) || sig <= 0) return(-Inf)
  sqdist <- sum((y - mean)^2)
  return(-0.5*sqdist/sig-0.5*d*log(2*pi*sig))
}
is_pd <- function(mat) {
  tryCatch({chol(mat); TRUE}, error = function(e) FALSE)
}
####calculate msjd for MC output## mat is npara times niter matrix
msejd<-function(mat){
  if (!is.matrix(mat)) {
    mat <- matrix(mat, ncol = 1)
  }
  niter <- nrow(mat)
  if (niter < 2) return(0) 
  diffs <- mat[2:niter, ,drop = FALSE] - mat[1:(niter - 1), ,drop = FALSE]
  return(sum(diffs * diffs) / (niter - 1))
}
#compute prod_curr = <sqrt(f(.|curr)), sqrt(g_j(.|curr))>, j = 1..k, by numerical integration, and theta_curr
thet=function(curr,k,imp,dens.base,dens.ap.tar,samp.base,samp.ap.tar){
  prod <- sapply(seq_len(k), function(j) {
    divonne(
      function(y) sqrt(dens.ap.tar(y, curr)[j] * dens.base(y, curr)),
      lowerLimit = rep(-Inf, length(curr)),
      upperLimit = rep(Inf,  length(curr)),
      absTol = 1e-2
    )$integral
  })
  angle <- acos(pmin(pmax(prod, .Machine$double.eps), 1 - 1e-16))
  return(unname(cbind(prod, angle)))
}

## thet() by importance sampling
thet_imp_fast <- function(curr, k, imp, dens.base, dens.ap.tar, samp.base, samp.ap.tar) {
  ns <- imp$n.samp; prod <- numeric(k)
  if (imp$samp.base) {
    ys <- lapply(seq_len(ns), function(i) samp.base(curr))
    w <- vapply(ys, function(y) sqrt(dens.ap.tar(y, curr) / dens.base(y, curr)), numeric(k))
    w[!is.finite(w)] <- 0
    prod <- if (k > 1) rowMeans(w) else mean(w)
  } else {
    for (j in seq_len(k)) {
      ys <- lapply(seq_len(ns), function(i) samp.ap.tar(curr, kk = j))
      w <- vapply(ys, function(y) sqrt(dens.base(y, curr) / dens.ap.tar(y, curr)[j]), numeric(1))
      w[!is.finite(w)] <- 0
      prod[j] <- mean(w)
    }
  }
  unname(cbind(prod, acos(pmin(pmax(prod, .Machine$double.eps), 1 - 1e-16))))
}
genfvar <- function(log.target, initial, dd) {
  n_pilot <- pmin(500, pmax(150, ceiling(5000 / dd)))
  
  sig.rw <- 2.38^2 / dd
  
  out <- rwm(log.target, initial, n_iter = n_pilot, sig = sig.rw)
  acc_rate <- out$acceptance_rate
  
  if (acc_rate >= 0.45 && acc_rate <= 0.7) {
    return(list(sd.base = sqrt(sig.rw), var.base = sig.rw))
  }
  
  base_sig <- 2.38^2 / dd
  
  if (acc_rate > 0.7) {
    mult_low <- 1
    mult_high <- 1024  # 2^10
    
    for (iter in 1:10) {
      mult <- exp((log(mult_low) + log(mult_high)) / 2)
      sig.rw <- mult * base_sig
      
      out <- rwm(log.target, initial, n_iter = n_pilot, sig = sig.rw)
      acc_rate <- out$acceptance_rate
      
      if (acc_rate >= 0.45 && acc_rate <= 0.7) break
      
      if (acc_rate > 0.7) {
        mult_low <- mult
      } else {
        mult_high <- mult
      }
    }
    
  } else {
    mult_low <- 1 / 1024  # 2^(-10)
    mult_high <- 1
    
    for (iter in 1:10) {
      mult <- exp((log(mult_low) + log(mult_high)) / 2)
      sig.rw <- mult * base_sig
      
      out <- rwm(log.target, initial, n_iter = n_pilot, sig = sig.rw)
      acc_rate <- out$acceptance_rate
      
      if (acc_rate >= 0.45 && acc_rate <= 0.7) break
      
      if (acc_rate < 0.45) {
        mult_high <- mult
      } else {
        mult_low <- mult
      }
    }
  }
  
  return(list(
    sd.base = sqrt(sig.rw), 
    var.base = sig.rw
  ))
}
genfvargmeanvar <- function(log.target, initial, dd) {
  n_pilot <- pmin(500, pmax(100, ceiling(5000 / dd)))
  
  sig.rw <- 2.38^2 / dd
  
  out <- rwm(log.target, initial, n_iter = n_pilot, sig = sig.rw)
  acc_rate <- out$acceptance_rate
  
  if (acc_rate < 0.45 || acc_rate > 0.7) {
    base_sig <- 2.38^2 / dd
    
    if (acc_rate > 0.7) {
      mult_low <- 1
      mult_high <- 1024
      
      for (iter in 1:10) {
        mult <- exp((log(mult_low) + log(mult_high)) / 2)
        sig.rw <- mult * base_sig
        
        out <- rwm(log.target, initial, n_iter = n_pilot, sig = sig.rw)
        acc_rate <- out$acceptance_rate
        
        if (acc_rate >= 0.45 && acc_rate <= 0.7) break
        
        if (acc_rate > 0.7) {
          mult_low <- mult
        } else {
          mult_high <- mult
        }
      }
    } else {
      mult_low <- 1 / 1024
      mult_high <- 1
      
      for (iter in 1:10) {
        mult <- exp((log(mult_low) + log(mult_high)) / 2)
        sig.rw <- mult * base_sig
        
        out <- rwm(log.target, initial, n_iter = n_pilot, sig = sig.rw)
        acc_rate <- out$acceptance_rate
        
        if (acc_rate >= 0.45 && acc_rate <= 0.7) break
        
        if (acc_rate < 0.45) {
          mult_high <- mult
        } else {
          mult_low <- mult
        }
      }
    }
  }
  
  var.base <- sig.rw
  sd.base <- sqrt(sig.rw)
  
  if (dd == 1L) {
    start_point <- if (!is.null(out$last_state)) out$last_state else initial
    
    opt <- try(
      optim(start_point, fn = log.target, method = "L-BFGS-B",
            control = list(fnscale = -1, maxit = 100),
            hessian = TRUE),
      silent = TRUE
    )
    
    if (!inherits(opt, "try-error") && opt$convergence == 0) {
      mean.ap.tar <- as.numeric(opt$par)
      H <- opt$hessian
      h <- if (is.matrix(H)) H[1, 1] else as.numeric(H)
      
      if (is.finite(h) && h < 0) {
        var.ap.tar <- matrix(-1 / h, 1L, 1L)
      } else {
        var.ap.tar <- matrix(400, 1L, 1L)
      }
    } else {
      mean.ap.tar <- as.numeric(start_point)
      var.ap.tar <- matrix(400, 1L, 1L)
    }
    
    return(list(
      sd.base = sd.base,
      var.base = var.base,
      mean.ap.tar = mean.ap.tar,
      var.ap.tar = var.ap.tar,
      diag.v.ap = TRUE
    ))
  }
  diag.v.ap <- FALSE
  
  start_point <- if (!is.null(out$last_state)) out$last_state else initial
  
  skip_optim <- dd > 100  
  
  if (!skip_optim) {
    opt <- try(
      optim(start_point, fn = log.target, method = "L-BFGS-B",
            control = list(fnscale = -1, maxit = 100 * dd), 
            hessian = TRUE),
      silent = TRUE
    )
    
    optim_success <- !(inherits(opt, "try-error") || opt$convergence != 0)
  } else {
    optim_success <- FALSE
  }
  
  if (optim_success) {
    mean.ap.tar <- opt$par
    H <- opt$hessian
    hess_ok <- !any(is.na(H)) && all(is.finite(H))
    
    if (!hess_ok && dd <= 50) {
      H <- try(numDeriv::hessian(log.target, mean.ap.tar), silent = TRUE)
      hess_ok <- !(inherits(H, "try-error") || any(is.na(H)) || any(!is.finite(H)))
    } else if (!hess_ok) {
      hess_ok <- FALSE  
    }
    
    if (hess_ok) {
      var.ap.tar <- tryCatch({
        V <- -solve(H)
        V <- 0.5 * (V + t(V))
        diag(V) <- pmax(diag(V), 1e-4)
        
        if (dd > 20) {
          max_off_diag <- max(abs(V[row(V) != col(V)]))
          min_diag <- min(abs(diag(V)))
          if (max_off_diag < 0.1 * min_diag) {
            diag.v.ap <<- TRUE
            Vpd <- diag(diag(V))
          } else {
            is.pd <- tryCatch({chol(V); TRUE}, error = function(e) FALSE)
            
            if (is.pd) {
              Vpd <- V
            } else if (dd <= 50) {
              Vpd <- as.matrix(Matrix::nearPD(V, corr = FALSE)$mat)
            } else {
              diag.v.ap <<- TRUE
              Vpd <- diag(pmax(diag(V), 0.01 * mean(abs(diag(V)))))
            }
          }
        } else {
          is.pd <- tryCatch({chol(V); TRUE}, error = function(e) FALSE)
          
          if (is.pd) {
            Vpd <- V
          } else {
            Vpd <- as.matrix(Matrix::nearPD(V, corr = FALSE)$mat)
          }
        }
        Vpd
      }, error = function(e) {
        diag.v.ap <<- TRUE
        diag(rep(400, dd))
      })
    }else {
      diag.v.ap <<- TRUE
      var.ap.tar <- diag(rep(400, dd))
    }
    if (!diag.v.ap) {
      Vdiag <- diag(diag(var.ap.tar), nrow = dd, ncol = dd)
      if (all(var.ap.tar == Vdiag)) {
        diag.v.ap <- TRUE
      }
    }
      return(list(
        sd.base = sd.base,
        var.base = var.base,
        mean.ap.tar = mean.ap.tar,
        var.ap.tar = var.ap.tar,
        diag.v.ap = diag.v.ap
      ))
    }
  
  total_needed <- pmax(1000, pmin(5000, ceiling(50000 / dd)))
  remaining_iter <- total_needed - n_pilot
  
  if (remaining_iter > 0) {
    out1 <- rwm(log.target, out$last_state, 
                      n_iter = remaining_iter, sig = sig.rw)
    
    mean.ap.tar <- (out$mean * n_pilot + out1$mean * remaining_iter) / total_needed
  } else {
    mean.ap.tar <- out$mean
  }
  
  var.ap.tar <- diag(rep(400, dd))
  diag.v.ap <- TRUE
  
  return(list(
    sd.base = sd.base,
    var.base = var.base,
    mean.ap.tar = mean.ap.tar,
    var.ap.tar = var.ap.tar,
    diag.v.ap = diag.v.ap
  ))
}