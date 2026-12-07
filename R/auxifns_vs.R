#' @noRd
#' @keywords internal
make_crows_t <- function(X, D, xbar, max.cols = max(50L, as.integer(getOption("geommc.crows.mem", 5e7) / ncol(X)))) {
# about 400 MB.
  p <- ncol(X); store <- new.env(hash = TRUE); nstored <- 0L
  function(model) {
    out <- matrix(0, p, length(model))
    for (j in seq_along(model)) {
      k <- model[j]; key <- as.character(k)
      r <- store[[key]]
      if (is.null(r)) {
        xk <- (as.numeric(X[, k]) - xbar[k]) * D[k]
        r <- as.numeric(crossprod(xk, X)) * D
        if (nstored >= max.cols) { rm(list = ls(store), envir = store); nstored <<- 0L }
        assign(key, r, envir = store); nstored <<- nstored + 1L
      }
      out[, j] <- r
    }
    out
  }
}

model_state_cpp <- function(model, nn, X, yty, Xty, mult.c, add.c, lam, logw, symm, move.prob, crows) {
  Ct <- if (length(model)) crows(model) else matrix(0, length(Xty), 0L)
  st <- nbr_state_cpp(Ct, as.integer(model), Xty, as.integer(nn), yty, mult.c, add.c, lam, logw,
                      symm, as.numeric(move.prob), geommc_threads())
  list(nb = list(add = st$add, del = st$del, swap = st$swap, logp = st$logp),
       best = st$best, cc = st$cc, w = st$w, prod = st$prod, theta = st$theta, logp = st$logp)
}

## Samplers for the CURRENT model only: built lazily on first use and dropped
## when the chain moves (smp is an environment created per current model).
get_sampler <- function(smp, which, nb) {
  s <- smp[[which]]
  if (is.null(s)) { s <- prep_sampler(as.vector(nb[[which]])); assign(which, s, envir = smp) }
  s
}

samp_g_vs3 <- function(model, ncovar, st, smp) {
  p0 <- length(model); p <- ncovar; nb <- st$nb
  if (p0 == 0L) return(draw_sampler(get_sampler(smp, "add", nb)))
  if (p0 == p) return(samp_g_vs(model, ncovar, nb$add, nb$del, nb$swap, st$best))
  move <- sample.int(3L, 1L, prob = st$w)
  if (move == 1L) return(sort.int(c(model, draw_sampler(get_sampler(smp, "add", nb)))))
  if (move == 2L) return(setdiff(model, draw_sampler(get_sampler(smp, "del", nb))))
  idx <- draw_sampler(get_sampler(smp, "swap", nb))
  model[((idx - 1L) %/% p) + 1L] <- ((idx - 1L) %% p) + 1L
  sort.int(model)
}

samp_h_vs3 <- function(curr, st, smp, ncovar, symm, move.prob) {
  prod <- st$prod; p2 <- prod * prod
  one_m_p2 <- 1 - p2; log_one_m_p2 <- log(one_m_p2)
  max.try <- max(200000, 2000 * (1 + p2) / one_m_p2)
  thr <- 1 / (1 + p2)
  attempts <- 0
  repeat {
    attempts <- attempts + 1
    if (attempts > max.try) stop("Rejection sampler for h is taking too long to generate a valid proposal.
         Try reducing eps or adjusting other tuning parameters (lam, w, move.prob),
         or use a different starting model.")
    prop <- if (runif(1L) <= thr) samp_g_vs3(curr, ncovar, st, smp) else samp_f_vs(curr, ncovar, symm, move.prob)
    dg <- exp(lookup_logp_vs(prop, curr, st$nb) - st$best - st$cc)
    df <- dens_f_vs(prop, curr, ncovar, symm, move.prob)
    if (log(runif(1L)) < log(dens_h_val(dg, df, prod)) + log_one_m_p2 - log(dg + p2 * df)) return(prop)
  }
}

samp_phi_vs3 <- function(model, st, smp, ncovar, symm, move.prob, eps) {
  p2 <- st$prod^2
  if (p2 == 1) return(samp_f_vs(model, ncovar, symm, move.prob))
  u <- runif(1L)
  coef <- if (eps == 1) p2 else cos(eps * st$theta)^2
  if (u <= coef) samp_f_vs(model, ncovar, symm, move.prob)
  else samp_h_vs3(model, st, smp, ncovar, symm, move.prob)
}

## threads used by the C++ kernels (CRAN policy: at most 2 by default)
geommc_threads <- function() as.integer(getOption("geommc.threads", 2L))

## log posterior of a neighbour `prop` of `curr`, looked up from curr's tables
## (every proposal and every reverse move in geomc.vs is a neighbour).
lookup_logp_vs <- function(prop, curr, nb) {
  l1 <- length(prop); l0 <- length(curr)
  inprop <- prop %in% curr
  if (l1 == l0 + 1L) return(nb$add[prop[!inprop]])
  incurr <- curr %in% prop
  if (l1 == l0 - 1L) return(nb$del[curr[!incurr]])
  if (l1 == l0 && l0 > 0L && sum(!inprop) == 1L)
    return(nb$swap[prop[!inprop], which(!incurr)])
  NA_real_
}

## h(prop|curr) given g(prop|curr) and f(prop|curr) already in hand
dens_h_val <- function(dg, df, prod) {
  if (prod == 1) return(0)
  (sqrt(dg) - prod * sqrt(df))^2 / (1 - prod^2)
}

## log phi(prop | curr); logp.prop = log posterior of prop (already known)
log_phi_vs2 <- function(prop, curr, logp.prop, prod, theta, ncovar, logp.best, log.cc, symm, move.prob, eps) {
  coef <- if (eps == 1) prod^2 else cos(eps * theta)^2
  df <- dens_f_vs(prop, curr, ncovar, symm, move.prob)
  dg <- exp(logp.prop - logp.best - log.cc)
  log(coef * df + (1 - coef) * dens_h_val(dg, df, prod))
}
#model is the indices of \gamma==1
#' @noRd
samp_f_vs <- function(model, ncovar, symm, move.prob) {
  dimgam <- length(model)
  p <- ncovar
  
  if (dimgam > p)
    stop("model size must be smaller than the no. of covariates")
  
  # Boundary cases
  if (dimgam == 0L) {
    return(sample.int(p, 1L))
  }
  
  if (dimgam == p) {
    return(model[-sample.int(p, 1L)])
  }
  
  # Interior case
  if (symm) {
    move.prob <- c(0.5 * (p - dimgam) / p,
                   0.5 * dimgam / p,
                   0.5)
  }
  
  move <- sample.int(3L, 1L, prob = move.prob)
  
  if (move == 1L) {            # add
    out <- sample.int(p, 1L)
    while (out %in% model)
      out <- sample.int(p, 1L)
    model <- sort.int(c(model, out))
    
  } else if (move == 2L) {     # delete
    model <- model[-sample.int(dimgam, 1L)]
    
  } else {                     # swap
    in_pos <- sample.int(dimgam, 1L)
    out <- sample.int(p, 1L)
    while (out %in% model)
      out <- sample.int(p, 1L)
    model[in_pos] <- out
    model <- sort.int(model)
  }
  
  return(model=model)
}
dens_f_vs <- function(proposed, curr, ncovar, symm, move.prob) {
  p0 <- length(curr)
  p1 <- length(proposed)
  
  if (abs(p1 - p0) > 1L)
    return(0)
  
  # Determine move type by size difference
  if (p1 == p0) {
    # could be swap or identical
    # check symmetric difference size == 2
    if (p0 == 0L || p0 == ncovar)
      return(0)
    
    # count mismatches
    n_diff <- sum(!curr %in% proposed) + sum(!proposed %in% curr)
    if (n_diff != 2L)
      return(0)
    
    if (symm) {
      move.prob <- c(0.5 * (ncovar - p0) / ncovar,
                     0.5 * p0 / ncovar,
                     0.5)
    }
    return(move.prob[3L] / (p0 * (ncovar - p0)))
  }
  
  n_diff <- sum(!curr %in% proposed) + sum(!proposed %in% curr)
  if (n_diff != 1L)
    return(0)
  
  if (p1 == p0 + 1L) {         # add
    if (p0 == 0L) return(1 / ncovar)
    if (symm) {
      move.prob <- c(0.5 * (ncovar - p0) / ncovar,
                     0.5 * p0 / ncovar,
                     0.5)
    }
    return(move.prob[1L] / (ncovar - p0))
  }
  
  if (p1 == p0 - 1L) {         # delete
    if (p0 == ncovar) return(1 / ncovar)
    if (symm) {
      move.prob <- c(0.5 * (ncovar - p0) / ncovar,
                     0.5 * p0 / ncovar,
                     0.5)
    }
    return(move.prob[2L] / p0)
  }
  
  return(0)
}
samp_g_vs <- function(model, ncovar, logp.add, logp.del, logp.swap, logp.best)
{
  p0 <- length(model)
  p  <- ncovar
  if (p0 > p)
    stop("model size must be smaller than the no. of covariates")
  
  if (p0 == 0L) {
    lp  <- logp.add - max(logp.add)
    idx <- sample.int(p, 1L, prob = exp(lp))
    return(idx)
  }
  
  if (p0 == p) {
    lp  <- logp.del - max(logp.del)
    pos <- sample.int(p0, 1L, prob = exp(lp))
    return(model[-pos])
  }
  
  
  # Weights of add, del, swap
  w_add  <- sum(exp(logp.add-logp.best))
  w_del  <- sum(exp(logp.del-logp.best))
  w_swap <- sum(exp(logp.swap-logp.best))
  
  move <- sample.int(3L, 1L, prob = c(w_add, w_del, w_swap))
  
  # ---------- ADD ----------
  if (move == 1L) {
    lp  <- logp.add - max(logp.add)
    idx <- sample.int(p, 1L, prob = exp(lp))
    return(sort.int(c(model, idx)))
  }
  
  # ---------- DELETE ----------
  if (move == 2L) {
    #logp.del<-logp.del[logp.del!=-Inf]
    lp  <- logp.del - max(logp.del)
    idx <- sample.int(p, 1L, prob = exp(lp))
    #idx <- sample.int(p0, 1L, prob = exp(lp))
    #return(model[-idx])
    return(setdiff(model, idx))
  }
  
  # ---------- SWAP ----------
  lp <- logp.swap - max(logp.swap)
  idx    <- sample.int(p * p0, 1L, prob = exp(lp))
  
  
  swapin     <- ((idx - 1L) %% p) + 1L  
  swapout_pos  <- ((idx - 1L) %/% p) + 1L   
  
  model[swapout_pos] <- swapin
  
  return(sort.int(model))
}
