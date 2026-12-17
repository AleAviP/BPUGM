# Independent enumeration of the small latent-state mixtures. This validates
# components of the existing approximate E-step, not exact joint-posterior EM.
check_close <- function(actual, expected, label, tolerance = 1e-9) {
  if (length(actual) != length(expected) || any(!is.finite(actual)) ||
      any(!is.finite(expected)) ||
      max(abs(actual - expected)) > tolerance * max(1, max(abs(expected))))
    stop("Check failed: ", label)
}

enumerated_e_step <- function(beta, omega, previous_r, l0, l1, v0, v1,
                              p1, p2, p3, p4) {
  k <- length(omega); p <- nrow(omega[[1L]])
  states <- as.matrix(expand.grid(rep(list(0:1), k)))
  local_prior <- function(r, ti, tj) {
    if (ti == 1 && tj == 1) return(prod(ifelse(r == 1, p3, 1 - p3)))
    if (all(r == 1)) return(p4)
    if (all(r == 0)) return(1 - p4)
    0
  }
  w0 <- w1 <- g0 <- g1 <- matrix(0, p, p)
  h3 <- vector("list", k)
  shared0 <- shared1 <- matrix(1, p, p)
  for (g in seq_len(k)) {
    f0 <- exp(-abs(omega[[g]]) / v0) / (2 * v0)
    f1 <- exp(-abs(omega[[g]]) / v1) / (2 * v1)
    h3[[g]] <- p3 * f1 / (p3 * f1 + (1 - p3) * f0)
    shared0 <- shared0 * f0
    shared1 <- shared1 * f1
  }
  for (i in seq_len(p)) for (j in seq_len(p)) {
    oi <- vapply(omega, function(z) z[i,j], numeric(1))
    bi <- vapply(beta, function(z) z[i,1], numeric(1))
    bj <- vapply(beta, function(z) z[j,1], numeric(1))
    f0 <- exp(-abs(oi) / v0) / (2 * v0)
    f1 <- exp(-abs(oi) / v1) / (2 * v1)
    for (s in seq_len(nrow(states))) {
      r <- states[s,]; density <- prod(ifelse(r == 1, f1, f0))
      for (ti in 0:1) for (tj in 0:1) {
        theta_prior <- (if (ti) p2 else 1 - p2) * (if (tj) p2 else 1 - p2)
        beta_density <- prod(dnorm(bi, sd = sqrt(if (ti) l1 else l0))) *
                        prod(dnorm(bj, sd = sqrt(if (tj) l1 else l0)))
        g1[i,j] <- g1[i,j] + density * beta_density * theta_prior * local_prior(r, ti, tj)
        if (all(r == 0)) g0[i,j] <- g0[i,j] + density * beta_density * theta_prior
      }
      for (tj in 0:1) for (gamma in 0:1) {
        prior <- (if (tj) p2 else 1 - p2) * (if (gamma) p1 else 1 - p1)
        w0[i,j] <- w0[i,j] + density * prior *
          (if (gamma) local_prior(r, 0, tj) else as.numeric(all(r == 0)))
        w1[i,j] <- w1[i,j] + density * prior *
          (if (gamma) local_prior(r, 1, tj) else as.numeric(all(r == 0)))
      }
    }
  }
  # Preserve the algorithm's documented local row-sum approximation here.
  b0 <- b1 <- rep(1, p)
  for (g in seq_len(k)) {
    b0 <- b0 * dnorm(beta[[g]][,1], sd = sqrt(l0))
    b1 <- b1 * dnorm(beta[[g]][,1], sd = sqrt(l1))
  }
  theta <- p2 * b1 * rowSums(w1) /
    (p2 * b1 * rowSums(w1) + (1 - p2) * b0 * rowSums(w0))
  gamma <- p1 * g1 / (p1 * g1 + (1 - p1) * g0)
  both <- tcrossprod(theta)
  shared <- p4 * shared1 / (p4 * shared1 + (1 - p4) * shared0)
  r <- lapply(seq_len(k), function(g) {
    gamma * (both * h3[[g]] + (1 - both) * shared)
  })
  list(stars = cbind(theta / l1 + (1 - theta) / l0, theta), r = r)
}

run_native_reference_tests <- function(corrected, original) {
  set.seed(1129)
  result <- list()
  for (k in 2:4) {
    p <- 3L
    omega <- lapply(seq_len(k), function(g) {
      x <- matrix(runif(p*p, -0.1, 0.1), p); (x + t(x)) / 2 + diag(p)
    })
    beta <- lapply(seq_len(k), function(g) matrix(rnorm(p, sd = .3), p, 1))
    previous <- lapply(seq_len(k), function(g) matrix(.2 + .1*g, p, p))
    pars <- list(l_0 = .15, l_1 = 2, v_0 = .08, v_1 = .7,
                 p_1 = .37, p_2 = .43, p_3 = .29, p_4 = .61)
    ref <- enumerated_e_step(beta, omega, previous, .15, 2, .08, .7, .37, .43, .29, .61)
    args <- c(list(Beta_l = beta, Omega_l = omega), pars)
    stars <- do.call(corrected$E_theta, args)
    check_close(stars, ref$stars, paste("E_theta enumeration, profiles", k))
    rargs <- c(args, list(Rx_l = previous, Theta = matrix(ref$stars[,2], p, 1)))
    r <- do.call(corrected$E_r_x, rargs)
    for (g in seq_len(k)) check_close(r[[g]], ref$r[[g]], paste("E_r_x enumeration", k, g))
    old_stars <- do.call(original$E_theta, args)
    old_r <- do.call(original$E_r_x, rargs)
    old_theta_error <- max(abs(old_stars - ref$stars))
    old_r_error <- max(vapply(seq_len(k), function(g) max(abs(old_r[[g]] - ref$r[[g]])), numeric(1)))
    check_close(old_stars, ref$stars, "mean-indicator update unchanged")
    if (old_r_error < 1e-8) stop("Reference example did not exercise the shared branch")
    rargs$Rx_l <- rep(list(matrix(.95, p, p)), k)
    alternative <- do.call(corrected$E_r_x, rargs)
    check_close(unlist(alternative), unlist(r), "shared update independent of previous probabilities")
    rargs$Theta[] <- 1
    check_close(unlist(do.call(corrected$E_r_x, rargs)),
                unlist(do.call(original$E_r_x, rargs)), "independent branch unchanged")
    result[[length(result) + 1L]] <- data.frame(Profiles = k,
      BaselineThetaError = old_theta_error, BaselineRError = old_r_error,
      CorrectedThetaError = max(abs(stars - ref$stars)),
      CorrectedRError = max(vapply(seq_len(k), function(g) max(abs(r[[g]] - ref$r[[g]])), numeric(1))))
  }
  # Both coefficient indicators decisively in the slab: edge probabilities
  # reduce to the independent-profile mixture (the GemBag probability formula).
  beta <- rep(list(matrix(1, 3, 1)), 4)
  beta[[1L]][] <- 0
  om <- rep(list(matrix(c(1,.08,0,.08,1,.04,0,.04,1),3,3)), 4)
  prior <- rep(list(matrix(.3,3,3)),4)
  answer <- corrected$E_r_x(om,beta,prior,matrix(1,3,1),.1,1.5,.0001,5,.37,.43,.29,.61)
  ratio <- lapply(om, function(z) (.1/1.5)*exp(abs(z)*(1/.1-1/1.5)))
  product <- Reduce(`*`,lapply(ratio,function(z) .29*z + .71))
  shared <- .37*product/(.37*product+.63)
  for (g in 1:4) check_close(answer[[g]],shared*.29*ratio[[g]]/(.29*ratio[[g]]+.71),"independent-profile limit")

  truth <- c(TRUE,FALSE,TRUE,FALSE)
  scores <- c(.9,.4,.4,.1)
  check_close(corrected$roc_auc(truth,scores),.875,"ordinary tied AUC")
  check_close(corrected$average_precision(truth,scores),5/6,"ordinary tied AP")
  near <- .005 + c(0,1,-1,2)*1e-18
  check_close(corrected$roc_auc(truth,near),.5,"machine-level tied AUC")
  check_close(corrected$average_precision(truth,near),.5,"machine-level tied AP")
  perm <- c(4,2,1,3)
  check_close(corrected$roc_auc(truth[perm],near[perm]),.5,"tie permutation invariance")
  groups <- corrected$ranking_score_groups(c(1e-12,.005,.005+1e-18))
  if (groups[1] == groups[2] || groups[2] != groups[3]) stop("Meaningful score contrast lost")
  if (!is.na(corrected$roc_auc(rep(TRUE,4),scores)) ||
      !is.na(corrected$average_precision(rep(FALSE,4),scores))) stop("Undefined-metric convention changed")
  message("PASS: native local-mixture enumeration, unchanged independent branch and numerical ties")
  do.call(rbind,result)
}


# A fixed-parameter regression example exercises the shared branch directly.
# It checks the retained approximate update, not an exact joint posterior.
run_shared_branch_tests <- function(corrected, original) {
  output <- list()
  for (k in 2:4) {
    omega <- rep(list(matrix(c(1,.3,.3,1),2,2)), k)
    beta <- rep(list(matrix(0,2,1)), k)
    previous <- rep(list(matrix(.5,2,2)), k)
    args <- list(Omega_l=omega,Beta_l=beta,Rx_l=previous,Theta=matrix(0,2,1),
                 v_0=.05,v_1=.5,l_0=.01,l_1=1,p_1=.5,p_2=.5,p_3=.5,p_4=.5)
    expected <- plogis(qlogis(.5) + k*(log(.05/.5)+.3*(1/.05-1/.5)))
    joint <- corrected$BPUGM_shared_slab_probability(omega,.5,.05,.5)[1,2]
    check_close(joint,expected,"shared conditional from joint Bayes factor",1e-12)
    answer <- do.call(corrected$E_r_x,args)
    for (i in 1:1000) {
      previous <- do.call(original$E_r_x,args)
      args$Rx_l <- previous
    }
    repaired <- answer[[1]][1,2]; recursive <- previous[[1]][1,2]
    if (repaired < .99 || recursive > 1e-12)
      stop("Fixed-parameter shared-branch regression failed")
    for (g in seq_len(k)) check_close(answer[[g]],answer[[1]],"common shared-branch weight")
    # Extreme log odds must remain finite; raw product densities underflow here.
    extreme <- rep(list(matrix(c(100,30,30,100),2,2)),k)
    strong <- corrected$BPUGM_shared_slab_probability(extreme,.5,.05,.5)
    weak <- corrected$BPUGM_shared_slab_probability(rep(list(diag(2)),k),.5,.05,.5)
    if (any(!is.finite(strong)) || any(strong < 0 | strong > 1) ||
        any(!is.finite(weak)) || any(weak < 0 | weak > 1)) stop("Invalid shared probabilities")
    check_close(strong[1,2],1,"large shared log odds",1e-12)
    check_close(weak[1,2],plogis(k*log(.05/.5)),"zero-edge shared log odds",1e-12)
    output[[length(output)+1L]] <- data.frame(Profiles=k,SharedConditional=joint,
      CorrectedR=repaired,BaselineRAfter1000Updates=recursive)
  }
  message("PASS: shared-edge regression, previous-state independence and extreme log odds")
  do.call(rbind,output)
}

# Deterministic numerical fixture, not a performance simulation.
run_shared_fit_tests <- function(corrected) {
  a <- rep(c(-1,1),100); b <- rep(c(-1,-1,1,1),50)
  y <- cbind(a,.6*a+.8*b)
  rows <- fits <- list()
  for (k in 2:4) {
    fit <- corrected$Bpugm(rep(list(y),k),rep(list(matrix(1,200,1)),k),
      rep(list(matrix(0,2,1)),k),rep(list(diag(2)),k),rep(200,k),
      v_0=.1,v_1=1,l_0=.01,l_1=5,maxiter=500L,
      p_1=.5,p_2=.5,p_3=.5,p_4=.5,tau=.1)
    corrected$assert_stable_fit(fit)
    weights <- vapply(fit$R,function(z) z[1,2],numeric(1))
    edges <- vapply(fit$Omega,function(z) abs(z[1,2]),numeric(1))
    if (max(fit$Theta) >= .01 || min(weights) <= .99 || min(edges) <= .1)
      stop("Synthetic full fit did not recover its strong shared edge")
    for (g in seq_len(k)) check_close(fit$Sigma[[g]] %*% fit$Omega[[g]],diag(2),
      "shared fixture inverse consistency",1e-6)
    rows[[length(rows)+1L]] <- data.frame(Profiles=k,MaxTheta=max(fit$Theta),
      MinR=min(weights),MinAbsoluteEdge=min(edges),Iterations=fit$diagnostics$iterations,
      MaxParameterChange=fit$diagnostics$max_parameter_change)
    fits[[as.character(k)]] <- fit
  }
  message("PASS: full native shared-edge fits for 2, 3 and 4 profiles")
  list(rows=do.call(rbind,rows),fits=fits)
}
