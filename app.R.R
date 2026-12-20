# Interactive MLE for ASEAN Climate Indicators - Nakhon Ratchasima (Korat), Thailand
# Single-file Shiny app. Put this file and cleaned_climate_data.csv in the same folder, then click "Run App".
library(shiny)
library(bslib)
library(plotly)
library(DT)
# also needs the packages: numDeriv, nleqslv (install.packages(c("numDeriv","nleqslv")))

# =========================================================================
# 1. CONFIGURATION (edit the data-source text here)
# =========================================================================

APP_CONFIG <- list(
  title    = "Interactive MLE for ASEAN Climate Indicators",
  subtitle = "Nakhon Ratchasima (Korat), Isan region, Thailand",
  course   = "STS3409 Computational Statistics – Group Assignment 1",
  location = "Nakhon Ratchasima (Korat), north-eastern Thailand (Isan)",
  lat = 14.98, lon = 102.10,
  data_file = if (file.exists("cleaned_climate_data.csv")) "cleaned_climate_data.csv" else "data/cleaned_climate_data.csv",
  # EDIT ME: exact provenance/citation of the downloaded data
  source_text = paste(
    "Daily climate series for the grid cell covering Korat. Variable names (T2M, RH2M, WS10M) follow the",
    "NASA POWER daily reanalysis convention; values are stored in imperial units (°F, mph) in the cleaned file."),
  source_url = "https://power.larc.nasa.gov/"
)


# =========================================================================
# 2. DATA HELPERS
# =========================================================================
# ---------------------------------------------------------------------------
# Data loading, unit conversion, sampling schemes and descriptive statistics
# ---------------------------------------------------------------------------
`%||%` <- function(a, b) if (is.null(a)) b else a

VARS <- list(
  T2M   = list(key = "T2M",   short = "Temperature",       label = "Air temperature at 2 m (daily mean)",
               unit_file = "°F", unit_si = "°C",
               conv = function(x) (x - 32) * 5 / 9, suggested = "normal",
               why = "Temperature is roughly symmetric and unbounded, so the Normal is the natural first candidate."),
  RH2M  = list(key = "RH2M",  short = "Relative humidity", label = "Relative humidity at 2 m (daily mean)",
               unit_file = "%", unit_si = "%", conv = identity, suggested = "beta",
               why = "Humidity is a proportion bounded between 0 and 100 %, which suggests a Beta on RH/100."),
  WS10M = list(key = "WS10M", short = "Wind speed",        label = "Wind speed at 10 m (daily mean)",
               unit_file = "mph", unit_si = "m/s", conv = function(x) x * 0.44704, suggested = "weibull",
               why = "Wind speed is positive and right-skewed; the Weibull is the standard wind-resource model.")
)
VAR_CHOICES <- setNames(names(VARS), vapply(VARS, function(v) paste0(v$short, " (", v$key, ")"), ""))

load_climate <- function(path) {
  d <- read.csv(path, stringsAsFactors = FALSE)
  d$date <- as.Date(sprintf("%04d-%02d-%02d", d$YEAR, d$MO, d$DY))
  d <- d[order(d$date), ]
  rownames(d) <- NULL
  d
}

convert_units <- function(d, si) {
  if (!si) return(d)
  for (v in names(VARS)) d[[v]] <- VARS[[v]]$conv(d[[v]])
  d
}
unit_of <- function(var, si) if (si) VARS[[var]]$unit_si else VARS[[var]]$unit_file
var_label <- function(var, si) paste0(VARS[[var]]$short, " (", unit_of(var, si), ")")

days_in_month <- function(y, m)
  as.integer(format(as.Date(sprintf("%04d-%02d-01", y + (m == 12), ifelse(m == 12, 1, m + 1))) - 1, "%d"))

SEASONS <- list(hot = 3:5, rainy = 6:10, cool = c(11, 12, 1, 2), full = 1:12)
SEASON_CHOICES <- c("Full year" = "full", "Hot season (Mar–May)" = "hot",
                    "Rainy / SW monsoon (Jun–Oct)" = "rainy",
                    "Cool / NE monsoon (Nov–Feb)" = "cool", "Custom months" = "custom")
SCHEME_CHOICES <- c("Daily values" = "daily", "Annual maxima" = "annual_max",
                    "Annual minima" = "annual_min", "Annual means" = "annual_mean")

# Build the sample that is handed to the MLE engine.
#   daily          : every day in the chosen months/years (serially dependent!)
#   annual_*       : one value per calendar year (max / min / mean over the chosen
#                    months); years with <90 % coverage are dropped.
build_sample <- function(d, var, scheme, months, yr) {
  k <- d$YEAR >= yr[1] & d$YEAR <= yr[2] & d$MO %in% months & !is.na(d[[var]])
  out <- data.frame(date = d$date[k], year = d$YEAR[k], x = d[[var]][k])
  if (scheme == "daily" || nrow(out) == 0) return(out)
  f <- switch(scheme, annual_max = max, annual_min = min, annual_mean = mean)
  rows <- lapply(split(out, out$year), function(z) {
    y <- z$year[1]; ex <- sum(vapply(months, function(m) days_in_month(y, m), 1L))
    if (nrow(z) / ex < 0.9) return(NULL)
    data.frame(date = as.Date(sprintf("%d-07-01", y)), year = y, x = f(z$x))
  })
  rows <- rows[!vapply(rows, is.null, TRUE)]
  if (length(rows) == 0) return(out[0, ])
  do.call(rbind, rows)
}

skew <- function(x) { x <- x[is.finite(x)]; m <- mean(x); mean((x - m)^3) / mean((x - m)^2)^1.5 }
exkurt <- function(x) { x <- x[is.finite(x)]; m <- mean(x); mean((x - m)^4) / mean((x - m)^2)^2 - 3 }

summary_table <- function(x) {
  x <- x[is.finite(x)]
  q <- quantile(x, c(0, .01, .25, .5, .75, .99, 1), names = FALSE)
  rho1 <- acf(x, lag.max = 1, plot = FALSE)$acf[2]
  data.frame(
    Statistic = c("n", "Mean", "Std. deviation", "Min", "1st percentile", "Q1", "Median", "Q3",
                  "99th percentile", "Max", "Skewness", "Excess kurtosis", "Lag-1 autocorrelation"),
    Value = c(length(x), mean(x), sd(x), q[1], q[2], q[3], q[4], q[5], q[6], q[7], skew(x), exkurt(x), rho1))
}

fmt <- function(x, digits = 5) ifelse(is.finite(x), formatC(x, digits = digits, format = "g"), "NA")

CLIM <- load_climate(APP_CONFIG$data_file)

# =========================================================================
# 3. DISTRIBUTIONS (log-likelihood, score, starts)
# =========================================================================
# ---------------------------------------------------------------------------
# Distribution registry: log-likelihood, analytic score, starting values,
# density/CDF/quantile functions and (where available) expected Fisher info.
# Every distribution here has TWO parameters so that the likelihood surface
# can be drawn in 2D.  Parameters flagged `pos = TRUE` are optimised on the
# log scale so the search can never leave the parameter space.
# ---------------------------------------------------------------------------

DISTS <- list(
  normal = list(
    key = "normal", label = "Normal",
    params = c("mu", "sigma"), plabels = c("μ (mean)", "σ (std. dev.)"),
    pos = c(FALSE, TRUE),
    support = function(x) all(is.finite(x)),
    support_msg = "",
    ll = function(th, x) sum(dnorm(x, th[1], th[2], log = TRUE)),
    score = function(th, x) {
      n <- length(x); m <- th[1]; s <- th[2]
      c(sum(x - m) / s^2, -n / s + sum((x - m)^2) / s^3)
    },
    start = function(x) c(mean(x), sd(x)),
    d = function(x, th) dnorm(x, th[1], th[2]),
    p = function(q, th) pnorm(q, th[1], th[2]),
    q = function(p, th) qnorm(p, th[1], th[2]),
    r = function(n, th) rnorm(n, th[1], th[2]),
    expinfo = function(th, n) diag(c(n / th[2]^2, 2 * n / th[2]^2)),
    tex_ll = "\\ell(\\mu,\\sigma)= -\\tfrac n2\\log(2\\pi)-n\\log\\sigma-\\frac{1}{2\\sigma^2}\\sum_i (x_i-\\mu)^2",
    tex_score = c("\\frac{\\partial\\ell}{\\partial\\mu}=\\frac{1}{\\sigma^2}\\sum_i (x_i-\\mu)",
                  "\\frac{\\partial\\ell}{\\partial\\sigma}=-\\frac n\\sigma+\\frac{1}{\\sigma^3}\\sum_i (x_i-\\mu)^2"),
    closed_form = "Closed form: μ̂ = x̄, σ̂² = (1/n)Σ(xᵢ − x̄)² (note the divisor n, not n−1)."
  ),
  gamma = list(
    key = "gamma", label = "Gamma",
    params = c("shape", "rate"), plabels = c("α (shape)", "β (rate)"),
    pos = c(TRUE, TRUE),
    support = function(x) all(is.finite(x)) && all(x > 0),
    support_msg = "Gamma needs strictly positive data.",
    ll = function(th, x) sum(dgamma(x, shape = th[1], rate = th[2], log = TRUE)),
    score = function(th, x) {
      n <- length(x); a <- th[1]; b <- th[2]
      c(n * log(b) - n * digamma(a) + sum(log(x)), n * a / b - sum(x))
    },
    start = function(x) { m <- mean(x); v <- var(x); c(m^2 / v, m / v) },
    d = function(x, th) dgamma(x, th[1], th[2]),
    p = function(q, th) pgamma(q, th[1], th[2]),
    q = function(p, th) qgamma(p, th[1], th[2]),
    r = function(n, th) rgamma(n, th[1], th[2]),
    expinfo = function(th, n) n * matrix(c(trigamma(th[1]), -1 / th[2], -1 / th[2], th[1] / th[2]^2), 2),
    tex_ll = "\\ell(\\alpha,\\beta)= n\\alpha\\log\\beta-n\\log\\Gamma(\\alpha)+(\\alpha-1)\\sum_i\\log x_i-\\beta\\sum_i x_i",
    tex_score = c("\\frac{\\partial\\ell}{\\partial\\alpha}=n\\log\\beta-n\\psi(\\alpha)+\\sum_i\\log x_i",
                  "\\frac{\\partial\\ell}{\\partial\\beta}=\\frac{n\\alpha}{\\beta}-\\sum_i x_i"),
    closed_form = "No closed form for α̂: the score equations reduce to log α − ψ(α) = log x̄ − mean(log x), with β̂ = α̂ / x̄ (a 1-D root problem)."
  ),
  weibull = list(
    key = "weibull", label = "Weibull",
    params = c("shape", "scale"), plabels = c("k (shape)", "λ (scale)"),
    pos = c(TRUE, TRUE),
    support = function(x) all(is.finite(x)) && all(x > 0),
    support_msg = "Weibull needs strictly positive data.",
    ll = function(th, x) sum(dweibull(x, shape = th[1], scale = th[2], log = TRUE)),
    score = function(th, x) {
      n <- length(x); k <- th[1]; l <- th[2]; z <- (x / l)^k
      c(n / k - n * log(l) + sum(log(x)) - sum(z * log(x / l)),
        (k / l) * (sum(z) - n))
    },
    start = function(x) {
      m <- mean(x); s <- sd(x); k <- (s / m)^(-1.086)
      c(k, m / gamma(1 + 1 / k))
    },
    d = function(x, th) dweibull(x, th[1], th[2]),
    p = function(q, th) pweibull(q, th[1], th[2]),
    q = function(p, th) qweibull(p, th[1], th[2]),
    r = function(n, th) rweibull(n, th[1], th[2]),
    expinfo = NULL,
    tex_ll = "\\ell(k,\\lambda)= n\\log k-nk\\log\\lambda+(k-1)\\sum_i\\log x_i-\\sum_i (x_i/\\lambda)^k",
    tex_score = c("\\frac{\\partial\\ell}{\\partial k}=\\frac nk-n\\log\\lambda+\\sum_i\\log x_i-\\sum_i (x_i/\\lambda)^k\\log(x_i/\\lambda)",
                  "\\frac{\\partial\\ell}{\\partial\\lambda}=\\frac{k}{\\lambda}\\Big(\\sum_i (x_i/\\lambda)^k-n\\Big)"),
    closed_form = "No closed form: λ̂ = (mean(x^k))^(1/k) given k, and k̂ solves a 1-D score equation."
  ),
  beta = list(
    key = "beta", label = "Beta",
    params = c("shape1", "shape2"), plabels = c("a (shape 1)", "b (shape 2)"),
    pos = c(TRUE, TRUE),
    support = function(x) all(is.finite(x)) && all(x > 0 & x < 1),
    support_msg = "Beta needs data strictly inside (0, 1).",
    ll = function(th, x) sum(dbeta(x, th[1], th[2], log = TRUE)),
    score = function(th, x) {
      n <- length(x); a <- th[1]; b <- th[2]
      c(n * (digamma(a + b) - digamma(a)) + sum(log(x)),
        n * (digamma(a + b) - digamma(b)) + sum(log1p(-x)))
    },
    start = function(x) {
      m <- mean(x); v <- var(x); cc <- m * (1 - m) / v - 1
      c(m * cc, (1 - m) * cc)
    },
    d = function(x, th) dbeta(x, th[1], th[2]),
    p = function(q, th) pbeta(q, th[1], th[2]),
    q = function(p, th) qbeta(p, th[1], th[2]),
    r = function(n, th) rbeta(n, th[1], th[2]),
    expinfo = function(th, n) {
      t <- trigamma(th[1] + th[2])
      n * matrix(c(trigamma(th[1]) - t, -t, -t, trigamma(th[2]) - t), 2)
    },
    tex_ll = "\\ell(a,b)= n\\log\\frac{\\Gamma(a+b)}{\\Gamma(a)\\Gamma(b)}+(a-1)\\sum_i\\log x_i+(b-1)\\sum_i\\log(1-x_i)",
    tex_score = c("\\frac{\\partial\\ell}{\\partial a}=n[\\psi(a+b)-\\psi(a)]+\\sum_i\\log x_i",
                  "\\frac{\\partial\\ell}{\\partial b}=n[\\psi(a+b)-\\psi(b)]+\\sum_i\\log(1-x_i)"),
    closed_form = "No closed form: two coupled digamma equations, solved numerically."
  )
)

DIST_CHOICES <- setNames(names(DISTS), vapply(DISTS, `[[`, "", "label"))

# Map data onto the support required by a distribution.  Only Beta needs it.
# Returns the transformed sample plus log|Jacobian| so that log-likelihoods
# from different distributions stay comparable on the ORIGINAL data scale.
transform_for_dist <- function(dist, x, var) {
  n <- length(x)
  if (dist != "beta") return(list(x = x, logJ = 0, note = NULL, clamped = 0L))
  eps <- 1e-4
  if (var == "RH2M") {
    scale <- 100; y <- x / 100
    note <- "Relative humidity is divided by 100 to live on (0,1)."
  } else {
    rg <- diff(range(x)); delta <- 0.001 * rg
    scale <- rg + 2 * delta; y <- (x - (min(x) - delta)) / scale
    note <- "Variable is not naturally bounded: it was min-max rescaled to (0,1) for the Beta fit."
  }
  clamped <- sum(y < eps | y > 1 - eps)
  y <- pmin(pmax(y, eps), 1 - eps)
  if (clamped > 0) note <- paste0(note, " ", clamped, " boundary value(s) were clamped to [", eps, ", ", 1 - eps, "].")
  list(x = y, logJ = -n * log(scale), note = note, clamped = clamped, scale = scale)
}

# =========================================================================
# 4. MLE ENGINE (optim, score roots, Fisher info, profile likelihood, GOF)
# =========================================================================
# ---------------------------------------------------------------------------
# MLE engine: optim() + score-equation roots (nleqslv), observed information,
# Wald and profile-likelihood confidence intervals, goodness-of-fit helpers.
# ---------------------------------------------------------------------------

to_work   <- function(th, pos) ifelse(pos, log(th), th)
from_work <- function(w, pos)  ifelse(pos, exp(w), w)

# Fit one distribution by maximum likelihood.
fit_mle <- function(dist, x, hessian = TRUE) {
  d <- DISTS[[dist]]; n <- length(x); pos <- d$pos
  th0 <- d$start(x)
  w0  <- to_work(th0, pos)
  chain <- function(th) ifelse(pos, th, 1)               # d theta / d w = theta (log scale)
  nll <- function(w) { v <- d$ll(from_work(w, pos), x); if (!is.finite(v)) 1e12 else -v / n }
  gr  <- function(w) { th <- from_work(w, pos); -d$score(th, x) * chain(th) / n }

  # (1) direct numerical maximisation of the log-likelihood
  opt <- tryCatch(optim(w0, nll, gr, method = "BFGS",
                        control = list(maxit = 2000, reltol = 1e-14)), error = function(e) NULL)
  if (is.null(opt)) {
    opt <- optim(w0, nll, method = "Nelder-Mead", control = list(maxit = 5000, reltol = 1e-14))
  }
  th_opt <- from_work(opt$par, pos)

  # (2) independent solve of the score equations U(theta) = 0 from the moment start
  G <- function(w) { th <- from_work(w, pos); d$score(th, x) * chain(th) / n }
  rt <- tryCatch(nleqslv::nleqslv(w0, G, control = list(xtol = 1e-12, ftol = 1e-12, maxit = 200)),
                 error = function(e) NULL)
  th_root <- if (!is.null(rt)) from_work(rt$x, pos) else rep(NA_real_, 2)
  root_ok <- !is.null(rt) && rt$termcd %in% c(1, 2) && all(is.finite(th_root))

  ll_opt  <- d$ll(th_opt, x)
  ll_root <- if (root_ok) d$ll(th_root, x) else -Inf
  est <- if (root_ok && ll_root >= ll_opt - 1e-8) th_root else th_opt
  ll  <- d$ll(est, x)
  names(est) <- names(th_opt) <- names(th_root) <- d$params

  out <- list(dist = dist, n = n, est = est, ll = ll, start = setNames(th0, d$params),
              optim_est = th_opt, optim_ll = ll_opt, optim_conv = opt$convergence,
              optim_counts = opt$counts,
              root_est = th_root, root_ok = root_ok,
              root_iter = if (!is.null(rt)) rt$iter else NA, root_msg = if (!is.null(rt)) rt$message else "failed",
              score = setNames(d$score(est, x), d$params),
              k = 2L, AIC = -2 * ll + 4, BIC = -2 * ll + 2 * log(n))
  if (hessian) {
    H <- numDeriv::jacobian(function(th) d$score(th, x), est)   # Hessian from analytic score
    H <- (H + t(H)) / 2
    J <- -H; dimnames(J) <- list(d$params, d$params)
    vc <- tryCatch(solve(J), error = function(e) matrix(NA_real_, 2, 2))
    dimnames(vc) <- dimnames(J)
    out$obs_info <- J; out$vcov <- vc; out$se <- sqrt(diag(vc))
    out$pd <- all(is.finite(vc)) && all(eigen(J, symmetric = TRUE, only.values = TRUE)$values > 0)
    if (!is.null(d$expinfo)) { E <- d$expinfo(est, n); dimnames(E) <- dimnames(J); out$exp_info <- E }
  }
  out
}

# ---- effective sample size under lag-1 autocorrelation (heuristic) ----------
ess_factor <- function(x_ordered) {
  if (length(x_ordered) < 5) return(list(rho = NA_real_, neff = length(x_ordered), factor = 1))
  rho <- suppressWarnings(acf(x_ordered, lag.max = 1, plot = FALSE, na.action = na.pass)$acf[2])
  n <- length(x_ordered)
  f <- if (is.finite(rho) && rho > 0) min(1, (1 - rho) / (1 + rho)) else 1
  list(rho = rho, neff = n * f, factor = f)
}

# ---- Wald intervals ---------------------------------------------------------
wald_table <- function(fit, vc, level = 0.95) {
  d <- DISTS[[fit$dist]]; z <- qnorm(1 - (1 - level) / 2)
  se <- sqrt(diag(vc)); est <- fit$est
  logl <- ifelse(d$pos, est * exp(-z * se / est), NA_real_)
  logu <- ifelse(d$pos, est * exp( z * se / est), NA_real_)
  data.frame(Parameter = d$plabels, MLE = est, SE = se,
             Wald_lower = est - z * se, Wald_upper = est + z * se,
             WaldLog_lower = logl, WaldLog_upper = logu, row.names = NULL)
}

# ---- Profile likelihood -----------------------------------------------------
# max over the nuisance parameter of the log-likelihood with theta_i fixed at v
profile_ll_at <- function(d, x, i, v, est, se, widen = 1) {
  j <- 3 - i
  f <- function(w) {
    th <- numeric(2); th[i] <- v; th[j] <- if (d$pos[j]) exp(w) else w
    val <- d$ll(th, x); if (is.finite(val)) val else -1e12
  }
  w0 <- if (d$pos[j]) log(est[j]) else est[j]
  s  <- (if (d$pos[j]) se[j] / est[j] else se[j]) * 12 * widen
  optimize(f, c(w0 - s, w0 + s), maximum = TRUE, tol = 1e-8)$objective
}

profile_analysis <- function(dist, x, fit, vc, level = 0.95, factor = 1, ngrid = 41) {
  d <- DISTS[[dist]]; est <- fit$est; se_fit <- fit$se; se <- sqrt(diag(vc))
  crit <- qchisq(level, 1); widen <- max(1, 1 / sqrt(factor))
  res <- lapply(1:2, function(i) {
    wt  <- if (d$pos[i]) log else identity
    iwt <- if (d$pos[i]) exp else identity
    s_w <- if (d$pos[i]) se[i] / est[i] else se[i]
    w0  <- wt(est[i])
    dev <- function(w) 2 * factor * (fit$ll - profile_ll_at(d, x, i, iwt(w), est, se_fit, widen))
    end <- function(sgn) {
      step <- 1.5 * s_w; val <- -1; w <- w0
      for (k in 1:15) {
        w <- w0 + sgn * step; val <- tryCatch(dev(w) - crit, error = function(e) NA_real_)
        if (is.finite(val) && val > 0) break
        step <- step * 1.6
      }
      if (!(is.finite(val) && val > 0)) return(NA_real_)
      iwt(uniroot(function(u) dev(u) - crit, sort(c(w0, w)), tol = 1e-9)$root)
    }
    lo <- end(-1); hi <- end(+1)
    wl <- if (is.na(lo)) w0 - 4 * s_w else wt(lo)
    wh <- if (is.na(hi)) w0 + 4 * s_w else wt(hi)
    pad <- 0.35 * (wh - wl)
    wg  <- seq(wl - pad, wh + pad, length.out = ngrid)
    curve <- data.frame(v = iwt(wg), dev = vapply(wg, dev, 0))
    list(lo = lo, hi = hi, curve = curve)
  })
  names(res) <- d$params
  ci <- data.frame(Parameter = d$plabels, MLE = est,
                   Profile_lower = vapply(res, `[[`, 0, "lo"),
                   Profile_upper = vapply(res, `[[`, 0, "hi"), row.names = NULL)
  ci$Asymmetry <- (ci$Profile_upper - ci$MLE) / (ci$MLE - ci$Profile_lower)
  list(ci = ci, curves = res, crit = crit, level = level)
}

# ---- Log-likelihood surface (2-D grid) --------------------------------------
ll_surface <- function(dist, x, fit, vc, zrange = 4, ng = 45) {
  d <- DISTS[[dist]]; est <- fit$est; se <- sqrt(diag(vc))
  rng <- lapply(1:2, function(i) {
    lo <- est[i] - zrange * se[i]; hi <- est[i] + zrange * se[i]
    if (d$pos[i]) lo <- max(lo, est[i] * 0.03)
    c(lo, hi)
  })
  gx <- seq(rng[[1]][1], rng[[1]][2], length.out = ng)
  gy <- seq(rng[[2]][1], rng[[2]][2], length.out = ng)
  Z <- matrix(NA_real_, ng, ng)                      # rows = y (param 2), cols = x (param 1)
  for (j in seq_len(ng)) for (i in seq_len(ng)) {
    v <- d$ll(c(gx[i], gy[j]), x); Z[j, i] <- if (is.finite(v)) v else NA
  }
  list(gx = gx, gy = gy, Z = Z, est = est, ll = fit$ll)
}

# ---- Goodness-of-fit helpers --------------------------------------------------
ks_stat <- function(u) {                              # u = F_hat(x) values
  u <- sort(u); n <- length(u); i <- seq_len(n)
  max(max(i / n - u), max(u - (i - 1) / n))
}
ad_stat <- function(u) {
  u <- pmin(pmax(sort(u), 1e-12), 1 - 1e-12); n <- length(u); i <- seq_len(n)
  -n - mean((2 * i - 1) * (log(u) + log(1 - rev(u))))
}
gof_stats <- function(dist, x, fit) {
  d <- DISTS[[dist]]; u <- d$p(x, fit$est); n <- length(x)
  D <- ks_stat(u)
  list(KS = D, KS_naive_p = suppressWarnings(1 - .kolmogorov_cdf(sqrt(n) * D)), AD = ad_stat(u))
}
.kolmogorov_cdf <- function(t) {                       # asymptotic Kolmogorov distribution
  if (t <= 0) return(0)
  k <- 1:100; 1 - 2 * sum((-1)^(k - 1) * exp(-2 * k^2 * t^2))
}
quantile_resid <- function(dist, x, fit) {
  u <- DISTS[[dist]]$p(x, fit$est); qnorm(pmin(pmax(u, 1e-12), 1 - 1e-12))
}
gof_bootstrap <- function(dist, x, fit, B = 100, progress = NULL) {
  d <- DISTS[[dist]]; n <- length(x); D0 <- ks_stat(d$p(x, fit$est)); Ds <- numeric(B)
  for (b in seq_len(B)) {
    xb <- d$r(n, fit$est)
    fb <- tryCatch(fit_mle(dist, xb, hessian = FALSE), error = function(e) NULL)
    Ds[b] <- if (is.null(fb)) NA_real_ else ks_stat(d$p(xb, fb$est))
    if (!is.null(progress)) progress(b / B)
  }
  list(D = D0, boot = Ds, p = (1 + sum(Ds >= D0, na.rm = TRUE)) / (1 + sum(is.finite(Ds))))
}

# =========================================================================
# 5. PLOTS
# =========================================================================
# ---------------------------------------------------------------------------
# Plot builders (plotly).  One accent colour per role, light grid, thin marks.
# ---------------------------------------------------------------------------
COL <- list(data = "#257de0", fit = "#f47230", alt = "#00b894", mle = "#ec4647",
            ink = "#191919", mute = "#666666", grid = "#e6e6e6", fill = "#cce3fd")

pl_style <- function(p, title = NULL, xlab = NULL, ylab = NULL, legend = TRUE) {
  p |> layout(
    title = if (!is.null(title)) list(text = title, x = 0, font = list(size = 14, color = COL$ink)) else NULL,
    xaxis = list(title = xlab, gridcolor = COL$grid, zeroline = FALSE, linecolor = COL$grid),
    yaxis = list(title = ylab, gridcolor = COL$grid, zeroline = FALSE, linecolor = COL$grid),
    legend = list(orientation = "h", x = 0, y = -0.22),
    showlegend = legend,
    font = list(color = COL$ink), paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "rgba(0,0,0,0)",
    margin = list(l = 60, r = 20, t = 45, b = 55), hovermode = "closest") |>
    config(displaylogo = FALSE)
}

# aggregate daily data to monthly / annual means (drops thinly-covered periods)
aggregate_series <- function(d, var, agg) {
  d <- d[!is.na(d[[var]]), ]
  if (agg == "daily") return(data.frame(t = d$date, v = d[[var]]))
  if (agg == "monthly") {
    key <- paste(d$YEAR, d$MO); g <- split(d, key)
    r <- lapply(g, function(z) if (nrow(z) >= 0.8 * days_in_month(z$YEAR[1], z$MO[1]))
      data.frame(t = as.Date(sprintf("%d-%02d-15", z$YEAR[1], z$MO[1])), v = mean(z[[var]])))
  } else {
    g <- split(d, d$YEAR)
    r <- lapply(g, function(z) if (nrow(z) >= 0.9 * 365)
      data.frame(t = as.Date(sprintf("%d-07-01", z$YEAR[1])), v = mean(z[[var]])))
  }
  r <- do.call(rbind, r[!vapply(r, is.null, TRUE)]); r[order(r$t), ]
}

p_timeseries <- function(d, var, agg, lab, win = 365) {
  s <- aggregate_series(d, var, agg)
  fit <- lm(v ~ I(as.numeric(t) / 3652.5), data = s); sl <- coef(fit)[2]
  ttl <- sprintf("%s — %s  |  linear trend %+.3f per decade", lab,
                 c(daily = "daily", monthly = "monthly mean", annual = "annual mean")[agg], sl)
  p <- plot_ly(s, x = ~t, y = ~v, type = "scatter", mode = "lines", name = "Observed",
               line = list(color = COL$data, width = if (agg == "daily") 0.7 else 1.4),
               hovertemplate = "%{x|%d %b %Y}<br>%{y:.2f}<extra></extra>")
  if (agg == "daily" && nrow(s) > win) {
    rm <- as.numeric(stats::filter(s$v, rep(1 / win, win), sides = 2))
    p <- p |> add_lines(x = s$t, y = rm, name = paste0(win, "-day rolling mean"),
                        line = list(color = COL$fit, width = 2), inherit = FALSE,
                        hovertemplate = "%{y:.2f}<extra>rolling mean</extra>")
  }
  p <- p |> add_lines(x = s$t, y = fitted(fit), name = "Linear trend", inherit = FALSE,
                      line = list(color = COL$ink, width = 1.5, dash = "dash"), hoverinfo = "skip")
  pl_style(p, ttl, "Date", lab)
}

p_hist <- function(x, bins, lab) {
  x <- x[is.finite(x)]; kd <- density(x)
  plot_ly(x = x, type = "histogram", nbinsx = bins, histnorm = "probability density", name = "Histogram",
          marker = list(color = COL$data, line = list(color = "white", width = 1)), opacity = 0.9) |>
    add_lines(x = kd$x, y = kd$y, name = "Kernel density", inherit = FALSE, line = list(color = COL$fit, width = 2)) |>
    layout(shapes = list(
      list(type = "line", x0 = mean(x), x1 = mean(x), y0 = 0, y1 = 1, yref = "paper", line = list(color = COL$ink, dash = "dash", width = 1.2)),
      list(type = "line", x0 = median(x), x1 = median(x), y0 = 0, y1 = 1, yref = "paper", line = list(color = COL$mute, dash = "dot", width = 1.2))),
      annotations = list(list(x = mean(x), y = 1, yref = "paper", text = "mean", showarrow = FALSE, xanchor = "left", font = list(size = 11)))) |>
    pl_style(paste("Distribution of", lab), lab, "Density")
}

p_seasonal <- function(d, var, kind, lab, yr) {
  d <- d[!is.na(d[[var]]) & d$YEAR >= yr[1] & d$YEAR <= yr[2], ]
  if (kind == "clim") {
    g <- aggregate(d[[var]], list(MO = d$MO), function(v) c(m = mean(v), s = sd(v)))
    df <- data.frame(MO = g$MO, m = g$x[, "m"], s = g$x[, "s"])
    plot_ly(df, x = ~MO) |>
      add_ribbons(ymin = ~m - s, ymax = ~m + s, name = "±1 SD", fillcolor = "rgba(37,125,224,0.18)", line = list(width = 0)) |>
      add_lines(y = ~m, name = "Monthly mean", line = list(color = COL$data, width = 2.5)) |>
      add_markers(y = ~m, name = "Monthly mean", showlegend = FALSE, marker = list(color = COL$data, size = 8, line = list(color = "white", width = 2)),
                  hovertemplate = "%{y:.2f}<extra></extra>") |>
      layout(xaxis = list(tickmode = "array", tickvals = 1:12, ticktext = month.abb)) |>
      pl_style(paste("Monthly climatology of", lab), "Month", lab)
  } else if (kind == "box") {
    d$m <- factor(month.abb[d$MO], levels = month.abb)
    plot_ly(d, x = ~m, y = d[[var]], type = "box", name = lab, marker = list(color = COL$data, size = 3, opacity = 0.35),
            line = list(color = COL$data), fillcolor = "rgba(37,125,224,0.25)") |>
      pl_style(paste("Distribution by calendar month:", lab), "Month", lab, legend = FALSE)
  } else if (kind == "heat") {
    g <- aggregate(d[[var]], list(YEAR = d$YEAR, MO = d$MO), mean)
    yrs <- sort(unique(g$YEAR)); Z <- matrix(NA_real_, 12, length(yrs))
    Z[cbind(g$MO, match(g$YEAR, yrs))] <- g$x
    plot_ly(x = yrs, y = month.abb, z = Z, type = "heatmap", colorscale = list(c(0, "#cce3fd"), c(1, "#0e3d7e")),
            colorbar = list(title = lab), hovertemplate = "%{x} %{y}<br>%{z:.2f}<extra></extra>") |>
      layout(yaxis = list(categoryorder = "array", categoryarray = rev(month.abb), autorange = "reversed")) |>
      pl_style(paste("Monthly means by year:", lab), "Year", NULL, legend = FALSE)
  } else {
    d$season <- ifelse(d$MO %in% 3:5, "Hot", ifelse(d$MO %in% 6:10, "Rainy", "Cool"))
    cols <- c(Hot = COL$fit, Rainy = COL$data, Cool = COL$alt)
    p <- plot_ly()
    for (s in c("Hot", "Rainy", "Cool")) {
      z <- d[d$season == s, ]
      g <- do.call(rbind, lapply(split(z, z$YEAR), function(w)
        if (nrow(w) >= 0.9 * sum(vapply(unique(w$MO), function(m) days_in_month(w$YEAR[1], m), 1L)) &&
            length(unique(w$MO)) == length(SEASONS[[tolower(s)]]))
          data.frame(year = w$YEAR[1], v = mean(w[[var]]))))
      if (is.null(g) || nrow(g) < 3) next
      f <- lm(v ~ year, g); sl <- coef(f)[2] * 10
      nm <- sprintf("%s (%+.2f / decade)", s, sl)
      p <- p |> add_lines(data = g, x = ~year, y = ~v, name = nm, line = list(color = cols[[s]], width = 1.3), legendgroup = s) |>
        add_lines(x = g$year, y = fitted(f), showlegend = FALSE, legendgroup = s, line = list(color = cols[[s]], width = 2, dash = "dash"), hoverinfo = "skip")
    }
    pl_style(p, paste("Seasonal means by year with linear trends:", lab), "Year", lab)
  }
}

# ---- likelihood surfaces ------------------------------------------------------
ellipse_pts <- function(est, vc, level = 0.95, n = 200) {
  R <- tryCatch(chol(vc), error = function(e) NULL); if (is.null(R)) return(NULL)
  t <- seq(0, 2 * pi, length.out = n)
  pts <- sqrt(qchisq(level, 2)) * t(R) %*% rbind(cos(t), sin(t))
  data.frame(x = est[1] + pts[1, ], y = est[2] + pts[2, ])
}

p_contour <- function(surf, dist, vc, level = 0.95, relative = TRUE, factor = 1) {
  d <- DISTS[[dist]]; Z <- surf$Z - surf$ll
  Zplot <- if (relative) Z else surf$Z
  cut <- -qchisq(level, 2) / (2 * factor)               # 95 % likelihood region (AR-adjusted)
  lines <- contourLines(surf$gx, surf$gy, t(Z), levels = cut)
  p <- plot_ly(x = surf$gx, y = surf$gy, z = Zplot, type = "contour", name = "log-likelihood",
               colorscale = list(c(0, "#0e3d7e"), c(0.5, "#84b9f3"), c(1, "#eef5fe")),
               contours = list(coloring = "fill", showlabels = TRUE, labelfont = list(size = 10, color = "#191919")),
               ncontours = 14, line = list(width = 0.6, color = "#ffffff"),
               colorbar = list(title = if (relative) "ℓ − ℓmax" else "ℓ"),
               hovertemplate = paste0(d$params[1], " = %{x:.4g}<br>", d$params[2], " = %{y:.4g}<br>value = %{z:.2f}<extra></extra>"))
  if (length(lines)) {
    xs <- unlist(lapply(lines, function(l) c(l$x, NA))); ys <- unlist(lapply(lines, function(l) c(l$y, NA)))
    p <- p |> add_lines(x = xs, y = ys, name = sprintf("%d%% likelihood region", round(100 * level)), inherit = FALSE,
                        line = list(color = COL$fit, width = 3), hoverinfo = "skip")
  }
  el <- ellipse_pts(surf$est, vc, level)
  if (!is.null(el)) p <- p |> add_lines(data = el, x = ~x, y = ~y, name = sprintf("%d%% Wald ellipse", round(100 * level)),
                                         inherit = FALSE, line = list(color = COL$ink, width = 2, dash = "dash"), hoverinfo = "skip")
  p |> add_markers(x = surf$est[1], y = surf$est[2], name = "MLE", inherit = FALSE,
                   marker = list(color = COL$mle, size = 12, symbol = "x", line = list(color = "white", width = 1.5)),
                   hovertemplate = sprintf("MLE<br>%s = %.5g<br>%s = %.5g<extra></extra>", d$params[1], surf$est[1], d$params[2], surf$est[2])) |>
    pl_style("Log-likelihood contours", d$plabels[1], d$plabels[2])
}

p_surface3d <- function(surf, dist) {
  d <- DISTS[[dist]]; Z <- pmax(surf$Z - surf$ll, -40)
  plot_ly(x = surf$gx, y = surf$gy, z = Z, type = "surface", showscale = FALSE,
          colorscale = list(c(0, "#0e3d7e"), c(0.5, "#519ced"), c(1, "#eef5fe")), opacity = 0.95,
          hovertemplate = paste0(d$params[1], " = %{x:.4g}<br>", d$params[2], " = %{y:.4g}<br>ℓ−ℓmax = %{z:.2f}<extra></extra>")) |>
    add_markers(x = surf$est[1], y = surf$est[2], z = 0, inherit = FALSE, name = "MLE",
                marker = list(color = COL$mle, size = 6)) |>
    layout(scene = list(xaxis = list(title = d$plabels[1]), yaxis = list(title = d$plabels[2]),
                        zaxis = list(title = "ℓ − ℓmax")),
           title = list(text = "Relative log-likelihood surface (clipped at −40)", x = 0, font = list(size = 14)),
           margin = list(l = 0, r = 0, t = 45, b = 0), paper_bgcolor = "rgba(0,0,0,0)") |>
    config(displaylogo = FALSE)
}

# score function along each parameter axis (other parameter fixed at MLE)
p_score_axes <- function(dist, x, fit, vc) {
  d <- DISTS[[dist]]; est <- fit$est; se <- sqrt(diag(vc))
  mk <- function(i) {
    lo <- est[i] - 4 * se[i]; if (d$pos[i]) lo <- max(lo, est[i] * 0.05)
    g <- seq(lo, est[i] + 4 * se[i], length.out = 80)
    u <- vapply(g, function(v) { th <- est; th[i] <- v; d$score(th, x)[i] }, 0)
    plot_ly(x = g, y = u, type = "scatter", mode = "lines", line = list(color = COL$data, width = 2.5),
            name = paste0("U(", d$params[i], ")"), showlegend = FALSE,
            hovertemplate = "%{x:.5g}<br>U = %{y:.4g}<extra></extra>") |>
      add_markers(x = est[i], y = 0, inherit = FALSE, name = "root",
                  marker = list(color = COL$mle, size = 11, line = list(color = "white", width = 2)), showlegend = FALSE) |>
      layout(shapes = list(list(type = "line", x0 = min(g), x1 = max(g), y0 = 0, y1 = 0, line = list(color = COL$mute, width = 1, dash = "dot"))),
             xaxis = list(title = d$plabels[i], gridcolor = COL$grid), yaxis = list(title = paste0("Score  ∂ℓ/∂", d$params[i]), gridcolor = COL$grid))
  }
  subplot(mk(1), mk(2), nrows = 1, titleX = TRUE, titleY = TRUE, margin = 0.07) |>
    layout(title = list(text = "Score functions (other parameter held at its MLE); red dot = root", x = 0, font = list(size = 14)),
           paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "rgba(0,0,0,0)", margin = list(t = 50)) |>
    config(displaylogo = FALSE)
}

# ---- profile likelihood -------------------------------------------------------
p_profile <- function(prof, fit, vc, factor = 1) {
  d <- DISTS[[fit$dist]]; est <- fit$est; se <- sqrt(diag(vc)); crit <- prof$crit
  mk <- function(i) {
    cv <- prof$curves[[i]]$curve; ci <- prof$ci[i, ]
    wald <- ((cv$v - est[i]) / se[i])^2
    zl <- qnorm(1 - (1 - prof$level) / 2) * se[i]
    plot_ly(cv, x = ~v, y = ~dev, type = "scatter", mode = "lines", name = "Profile deviance",
            line = list(color = COL$data, width = 2.5), showlegend = (i == 1),
            hovertemplate = "%{x:.5g}<br>deviance = %{y:.3f}<extra></extra>") |>
      add_lines(x = cv$v, y = wald, name = "Wald (quadratic)", inherit = FALSE, showlegend = (i == 1),
                line = list(color = COL$ink, width = 1.8, dash = "dash"), hoverinfo = "skip") |>
      layout(shapes = c(
        list(list(type = "line", x0 = min(cv$v), x1 = max(cv$v), y0 = crit, y1 = crit, line = list(color = COL$mle, width = 1.2, dash = "dot"))),
        lapply(c(ci$Profile_lower, ci$Profile_upper)[is.finite(c(ci$Profile_lower, ci$Profile_upper))], function(v)
          list(type = "line", x0 = v, x1 = v, y0 = 0, y1 = crit, line = list(color = COL$fit, width = 2)))),
        xaxis = list(title = d$plabels[i], gridcolor = COL$grid),
        yaxis = list(title = "2×(ℓmax − ℓprofile)", gridcolor = COL$grid, range = c(0, crit * 3)))
  }
  subplot(mk(1), mk(2), nrows = 1, titleX = TRUE, titleY = TRUE, margin = 0.07) |>
    layout(title = list(text = sprintf("Profile deviance; red dotted = χ²₁ cut-off (%.2f); orange = profile %d%% CI", crit, round(100 * prof$level)),
                        x = 0, font = list(size = 14)),
           legend = list(orientation = "h", x = 0, y = -0.25),
           paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "rgba(0,0,0,0)", margin = list(t = 50)) |>
    config(displaylogo = FALSE)
}

# ---- diagnostics --------------------------------------------------------------
thin_idx <- function(n, m = 1500) sort(unique(c(seq_len(min(40, n)), round(seq(1, n, length.out = min(n, m))), (n - min(40, n) + 1):n)))

p_diag_density <- function(x, dist, fit, lab, bins) {
  d <- DISTS[[dist]]; g <- seq(min(x), max(x), length.out = 400)
  plot_ly(x = x, type = "histogram", nbinsx = bins, histnorm = "probability density", name = "Empirical histogram",
          marker = list(color = COL$data, line = list(color = "white", width = 1)), opacity = 0.85) |>
    add_lines(x = g, y = d$d(g, fit$est), name = paste("Fitted", d$label), inherit = FALSE, line = list(color = COL$fit, width = 3)) |>
    pl_style("Histogram with fitted density", lab, "Density")
}

p_qq <- function(x, dist, fit, lab) {
  d <- DISTS[[dist]]; xs <- sort(x); n <- length(xs); pp <- ppoints(n); i <- thin_idx(n)
  tq <- d$q(pp[i], fit$est); r <- range(c(tq, xs[i]))
  plot_ly(x = tq, y = xs[i], type = "scatter", mode = "markers", name = "Sample quantiles",
          marker = list(color = COL$data, size = 5, opacity = 0.7), text = round(pp[i], 4),
          hovertemplate = "theoretical %{x:.4g}<br>empirical %{y:.4g}<br>p = %{text}<extra></extra>") |>
    add_lines(x = r, y = r, name = "y = x", inherit = FALSE, line = list(color = COL$fit, width = 2)) |>
    pl_style("Q–Q plot", paste("Theoretical quantiles,", DISTS[[dist]]$label), paste("Sample quantiles of", lab))
}

p_pp <- function(x, dist, fit) {
  d <- DISTS[[dist]]; xs <- sort(x); n <- length(xs); i <- thin_idx(n)
  plot_ly(x = d$p(xs[i], fit$est), y = ppoints(n)[i], type = "scatter", mode = "markers", name = "Empirical vs fitted",
          marker = list(color = COL$data, size = 5, opacity = 0.7)) |>
    add_lines(x = c(0, 1), y = c(0, 1), name = "y = x", inherit = FALSE, line = list(color = COL$fit, width = 2)) |>
    pl_style("P–P plot", "Fitted CDF", "Empirical CDF")
}

p_ecdf <- function(x, dist, fit, lab) {
  d <- DISTS[[dist]]; xs <- sort(x); n <- length(xs); i <- thin_idx(n, 2000)
  g <- seq(min(xs), max(xs), length.out = 400)
  plot_ly(x = xs[i], y = i / n, type = "scatter", mode = "lines", line = list(color = COL$data, width = 2, shape = "hv"), name = "Empirical CDF") |>
    add_lines(x = g, y = d$p(g, fit$est), name = paste("Fitted", d$label, "CDF"), inherit = FALSE, line = list(color = COL$fit, width = 2.5)) |>
    pl_style("Empirical vs theoretical CDF", lab, "Cumulative probability")
}

p_resid_qq <- function(r) {
  r <- r[is.finite(r)]; rs <- sort(r); n <- length(rs); i <- thin_idx(n); tq <- qnorm(ppoints(n))[i]
  plot_ly(x = tq, y = rs[i], type = "scatter", mode = "markers", name = "Quantile residuals",
          marker = list(color = COL$data, size = 5, opacity = 0.7)) |>
    add_lines(x = range(tq), y = range(tq), name = "y = x", inherit = FALSE, line = list(color = COL$fit, width = 2)) |>
    pl_style("Normal Q–Q of quantile residuals", "Standard normal quantiles", "Quantile residuals")
}

p_resid_acf <- function(r) {
  n <- length(r); lag <- min(40, max(5, floor(n / 4)))
  a <- acf(r, lag.max = lag, plot = FALSE)$acf[-1]; band <- 1.96 / sqrt(n)
  plot_ly(x = seq_along(a), y = a, type = "bar", name = "ACF", marker = list(color = COL$data),
          hovertemplate = "lag %{x}<br>acf %{y:.3f}<extra></extra>") |>
    layout(shapes = list(
      list(type = "line", x0 = 0.5, x1 = lag + 0.5, y0 = band, y1 = band, line = list(color = COL$mle, dash = "dot")),
      list(type = "line", x0 = 0.5, x1 = lag + 0.5, y0 = -band, y1 = -band, line = list(color = COL$mle, dash = "dot")))) |>
    pl_style("Autocorrelation of quantile residuals (red = ±95% white-noise band)", "Lag", "ACF", legend = FALSE)
}

# =========================================================================
# 6. SERVER LOGIC PER TAB
# =========================================================================
server_home <- function(input, output, session, dat) {
  output$vb_days  <- renderUI(value_box("Daily records", format(sum(!is.na(CLIM$T2M)), big.mark = ","), class = "vb", theme = "light"))
  output$vb_years <- renderUI(value_box("Period", paste(min(CLIM$YEAR), "–", max(CLIM$YEAR[!is.na(CLIM$T2M)])),
                                         paste(length(unique(CLIM$YEAR)), "calendar years"), class = "vb", theme = "light"))
  output$vb_vars  <- renderUI(value_box("Climate variables", length(VARS), "T2M · RH2M · WS10M", class = "vb", theme = "light"))
  output$vb_loc   <- renderUI(value_box("Location", "Korat, TH", sprintf("%.2f°N, %.2f°E", APP_CONFIG$lat, APP_CONFIG$lon), class = "vb", theme = "light"))
  output$loc_caption <- renderUI(tags$p(class = "small text-muted mb-0",
    sprintf("%s — approx. %.2f°N, %.2f°E.", APP_CONFIG$location, APP_CONFIG$lat, APP_CONFIG$lon)))
  output$home_map <- renderPlotly({
    plot_geo(data.frame(lat = APP_CONFIG$lat, lon = APP_CONFIG$lon, nm = "Nakhon Ratchasima (Korat)")) |>
      add_markers(x = ~lon, y = ~lat, text = ~nm, hoverinfo = "text",
                  marker = list(size = 13, color = COL$mle, line = list(color = "white", width = 2))) |>
      layout(geo = list(scope = "asia", projection = list(type = "mercator"), showland = TRUE, landcolor = "#eef5fe",
                        showcountries = TRUE, countrycolor = "#9c9c9c", showocean = TRUE, oceancolor = "#ffffff",
                        lonaxis = list(range = c(96, 108)), lataxis = list(range = c(4, 22))),
             margin = list(l = 0, r = 0, t = 0, b = 0), paper_bgcolor = "rgba(0,0,0,0)") |>
      config(displaylogo = FALSE)
  })
  output$vars_table <- renderTable({
    ok <- CLIM[!is.na(CLIM$T2M), ]
    do.call(rbind, lapply(VARS, function(v) data.frame(
      Variable = v$key, Description = v$label, `Unit in file` = v$unit_file, `SI unit` = v$unit_si,
      Mean = fmt(mean(ok[[v$key]]), 4), Min = fmt(min(ok[[v$key]]), 4), Max = fmt(max(ok[[v$key]]), 4),
      `Starting candidate` = DISTS[[v$suggested]]$label, check.names = FALSE)))
  })
}

server_explorer <- function(input, output, session, dat, si, vlab) {
  dsel <- reactive({ d <- dat(); d[d$YEAR >= input$yr[1] & d$YEAR <= input$yr[2], ] })
  xsel <- reactive({ req(input$var); x <- dsel()[[input$var]]; x[is.finite(x)] })

  output$preview <- renderDT({
    d <- dsel(); d <- d[, c("date", "YEAR", "MO", "DY", "T2M", "RH2M", "WS10M")]
    d[, 5:7] <- round(d[, 5:7], 2)
    datatable(d, rownames = FALSE, filter = "top", options = list(pageLength = 12, scrollX = TRUE))
  })
  output$dl_data <- downloadHandler("korat_climate_filtered.csv", function(file) write.csv(dsel(), file, row.names = FALSE))

  output$summ_one <- renderTable({
    s <- summary_table(xsel()); s$Value <- fmt(s$Value, 5); names(s)[2] <- vlab(); s
  }, striped = TRUE)
  output$summ_all <- renderTable({
    d <- dsel(); r <- lapply(names(VARS), function(v) { x <- d[[v]][is.finite(d[[v]])]
      data.frame(Variable = v, n = length(x), Mean = fmt(mean(x), 4), SD = fmt(sd(x), 4), Skew = fmt(skew(x), 3),
                 `Ex. kurt.` = fmt(exkurt(x), 3), `Lag-1 acf` = fmt(acf(x, 1, plot = FALSE)$acf[2], 3), check.names = FALSE) })
    do.call(rbind, r)
  })
  output$ts_plot   <- renderPlotly(p_timeseries(dsel(), input$var, input$ex_agg, vlab(), input$ex_win))
  output$hist_plot <- renderPlotly(p_hist(xsel(), input$ex_bins, vlab()))
  output$seas_plot <- renderPlotly(p_seasonal(dsel(), input$var, input$ex_seas, vlab(), input$yr))
}

# Reactive chain shared by the MLE / surface / inference tabs.
server_model <- function(input, output, session, dat, si, vlab) {
  months_sel <- reactive(if (input$season == "custom") as.integer(input$months) else SEASONS[[input$season]])

  observeEvent(input$var, updateSelectInput(session, "dist", selected = VARS[[input$var]]$suggested))
  output$dist_hint <- renderUI({
    v <- VARS[[input$var]]
    tags$p(class = "small text-muted", tags$b("Starting candidate: "), DISTS[[v$suggested]]$label, ". ", v$why,
           " A candidate is not an assumption — check the diagnostics.")
  })

  smp <- reactive({
    req(input$var, input$scheme, input$season, input$yr)
    m <- months_sel(); validate(need(length(m) > 0, "Select at least one month."))
    build_sample(dat(), input$var, input$scheme, m, input$yr)
  })
  md <- reactive({
    s <- smp(); validate(need(nrow(s) >= 20, "Fewer than 20 observations in this sample – widen the year range/season or use daily values."))
    tr <- transform_for_dist(input$dist, s$x, input$var); d <- DISTS[[input$dist]]
    validate(need(d$support(tr$x), d$support_msg))
    list(s = s, x = tr$x, tr = tr)
  })
  fit  <- reactive({ m <- md(); f <- fit_mle(input$dist, m$x); validate(need(all(is.finite(f$est)), "MLE did not converge.")); f })
  ess  <- reactive({ s <- md()$s; ess_factor(s$x[order(s$date)]) })
  fac  <- reactive(if (isTRUE(input$ar_adj)) ess()$factor else 1)
  vcadj <- reactive({ f <- fit(); validate(need(isTRUE(f$pd), "Information matrix is not positive definite – the likelihood is flat or the model is a poor fit.")); f$vcov / fac() })
  xlab <- reactive(if (input$dist == "beta" && input$var == "RH2M") "RH / 100" else if (input$dist == "beta") paste(vlab(), "(rescaled to 0–1)") else vlab())

  output$sample_box <- renderUI({
    s <- md()$s; e <- ess()
    div(class = "small text-muted", hr(),
        tags$b("Current sample: "), format(nrow(s), big.mark = ","), " values.", tags$br(),
        "Lag-1 autocorrelation: ", fmt(e$rho, 3), tags$br(), "Effective n ≈ ", format(round(e$neff), big.mark = ","))
  })
  list(md = md, fit = fit, ess = ess, fac = fac, vcadj = vcadj, xlab = xlab, months_sel = months_sel)
}

server_mle <- function(input, output, session, M) {
  output$mle_warnings <- renderUI({
    e <- M$ess(); m <- M$md(); msgs <- list()
    if (is.finite(e$rho) && e$rho > 0.3)
      msgs <- c(msgs, list(div(class = "alert alert-warning py-2",
        icon("triangle-exclamation"), sprintf(" Serial dependence: lag-1 autocorrelation = %.2f, so the effective sample size is about %s rather than %s. Point estimates remain meaningful, but the standard errors and intervals assume independence and are too narrow unless you tick the effective-n adjustment, or switch to annual block values.",
          e$rho, format(round(e$neff), big.mark = ","), format(e$n %||% nrow(m$s), big.mark = ",")))))
    if (!is.null(m$tr$note)) msgs <- c(msgs, list(div(class = "alert alert-info py-2", icon("circle-info"), " ", m$tr$note)))
    if (input$scheme != "daily" && input$dist %in% c("normal", "gamma", "weibull") && input$scheme %in% c("annual_max", "annual_min"))
      msgs <- c(msgs, list(div(class = "alert alert-secondary py-2", icon("circle-info"),
        " Annual extrema are classically modelled by the Generalized Extreme Value family; the distributions here are approximations for block extremes.")))
    tagList(msgs)
  })
  vb <- function(title, val, sub = NULL) value_box(title, val, sub, class = "vb", theme = "light")
  output$vb_ll  <- renderUI(vb("Maximum log-likelihood ℓ(θ̂)", formatC(M$fit()$ll, format = "f", digits = 3)))
  output$vb_aic <- renderUI({ f <- M$fit(); vb("AIC / BIC", sprintf("%.1f / %.1f", f$AIC, f$BIC), "on the fitted scale") })
  output$vb_n   <- renderUI(vb("Sample size n", format(M$fit()$n, big.mark = ","), paste(DISTS[[input$dist]]$label, "on", VARS[[input$var]]$short)))

  output$mle_table <- renderTable({
    f <- M$fit(); d <- DISTS[[input$dist]]
    data.frame(Parameter = d$plabels, `MLE (final)` = fmt(f$est, 7), `optim() BFGS` = fmt(f$optim_est, 7),
               `Start (moments)` = fmt(f$start, 5), check.names = FALSE)
  })
  output$mle_notes <- renderUI({
    f <- M$fit(); d <- DISTS[[input$dist]]
    tags$p(class = "small text-muted", d$closed_form, tags$br(), "optim(): convergence code ", f$optim_conv,
           " (0 = success), ", f$optim_counts[["function"]], " function / ", f$optim_counts[["gradient"]], " gradient evaluations.")
  })
  output$score_table <- renderTable({
    f <- M$fit(); d <- DISTS[[input$dist]]
    data.frame(Parameter = d$plabels, `Root of score eq.` = fmt(f$root_est, 7),
               `Score at final MLE` = formatC(f$score, format = "e", digits = 2),
               `|root − optim|` = formatC(abs(f$root_est - f$optim_est), format = "e", digits = 1), check.names = FALSE)
  })
  output$score_plot <- renderPlotly({ m <- M$md(); p_score_axes(input$dist, m$x, M$fit(), M$vcadj()) })
  output$math_block <- renderUI({
    d <- DISTS[[input$dist]]
    withMathJax(tagList(
      tags$p(paste0("$$", d$tex_ll, "$$")),
      tags$p(paste0("$$", d$tex_score[1], "\\qquad ", d$tex_score[2], "$$")),
      tags$p(class = "small text-muted", "The MLE is the solution of U(θ) = 0 with negative definite Hessian. Observed information is J(θ̂) = −∇²ℓ(θ̂), computed by numerical differentiation of the analytic score.")))
  })
}

server_surface <- function(input, output, session, M) {
  surf <- reactive({
    m <- M$md(); withProgress(message = "Evaluating log-likelihood grid…", value = 0.5,
      ll_surface(input$dist, m$x, M$fit(), M$vcadj(), input$s_z, input$s_ng))
  })
  output$contour_plot <- renderPlotly(p_contour(surf(), input$dist, M$vcadj(), input$level, input$s_rel == "rel", M$fac()))
  output$surface3d    <- renderPlotly(p_surface3d(surf(), input$dist))
}

mat_tab <- function(m, digits = 6) { o <- as.data.frame(apply(m, 2, function(v) formatC(v, digits = digits, format = "g"))); rownames(o) <- rownames(m); o }

server_infer <- function(input, output, session, M, vlab) {
  output$obs_info <- renderTable(mat_tab(M$fit()$obs_info), rownames = TRUE)
  output$exp_info <- renderTable({ e <- M$fit()$exp_info
    if (is.null(e)) data.frame(Note = "Not implemented for the Weibull; the observed information is used.") else mat_tab(e) }, rownames = TRUE)
  output$vcov_tab <- renderTable(mat_tab(M$vcadj()), rownames = TRUE)
  output$cor_tab  <- renderTable({ v <- M$vcadj(); mat_tab(cov2cor(v), 4) }, rownames = TRUE)
  output$se_table <- renderTable({
    f <- M$fit(); d <- DISTS[[input$dist]]; se <- sqrt(diag(M$vcadj()))
    data.frame(Parameter = d$plabels, MLE = fmt(f$est, 7), `SE = √diag(J⁻¹)` = fmt(sqrt(diag(f$vcov)), 4),
               `SE used (after adjustment)` = fmt(se, 4), `z = MLE/SE` = fmt(f$est / se, 4), check.names = FALSE)
  })
  output$infer_note <- renderUI({
    e <- M$ess()
    tags$p(class = "small text-muted", if (isTRUE(input$ar_adj))
      sprintf("SEs are inflated by 1/√(n_eff/n) = %.2f using lag-1 autocorrelation ρ = %.2f (heuristic AR(1) design effect).", 1 / sqrt(e$factor), e$rho)
      else "SEs assume independent observations. Tick the autocorrelation adjustment in the sidebar to see how dependence widens them.")
  })

  prof <- reactive({
    m <- M$md()
    withProgress(message = "Profiling the likelihood…", value = 0.5,
      profile_analysis(input$dist, m$x, M$fit(), M$vcadj(), input$level, M$fac()))
  })
  output$ci_table <- renderTable({
    f <- M$fit(); w <- wald_table(f, M$vcadj(), input$level); p <- prof()$ci
    d <- DISTS[[input$dist]]
    data.frame(Parameter = d$plabels, MLE = fmt(w$MLE, 6),
               `Wald lower` = fmt(w$Wald_lower, 6), `Wald upper` = fmt(w$Wald_upper, 6),
               `Wald (log) lower` = fmt(w$WaldLog_lower, 6), `Wald (log) upper` = fmt(w$WaldLog_upper, 6),
               `Profile lower` = fmt(p$Profile_lower, 6), `Profile upper` = fmt(p$Profile_upper, 6),
               `Width Wald` = fmt(w$Wald_upper - w$Wald_lower, 4), `Width profile` = fmt(p$Profile_upper - p$Profile_lower, 4),
               `Asymmetry (upper/lower arm)` = fmt(p$Asymmetry, 4), check.names = FALSE)
  })
  output$ci_note <- renderUI(tags$p(class = "small text-muted",
    "Wald: θ̂ ± z·SE (symmetric). Wald (log): same on the log scale for positive parameters. Profile: all θ with 2(ℓmax − ℓp(θ)) ≤ χ²₁, where ℓp maximises over the other parameter. An asymmetry ratio far from 1 means the likelihood is skewed and the symmetric Wald interval is misleading."))
  output$profile_plot <- renderPlotly(p_profile(prof(), M$fit(), M$vcadj(), M$fac()))

  x <- reactive(M$md()$x)
  output$diag_hist <- renderPlotly(p_diag_density(x(), input$dist, M$fit(), M$xlab(), input$d_bins))
  output$diag_ecdf <- renderPlotly(p_ecdf(x(), input$dist, M$fit(), M$xlab()))
  output$diag_qq   <- renderPlotly(p_qq(x(), input$dist, M$fit(), M$xlab()))
  output$diag_pp   <- renderPlotly(p_pp(x(), input$dist, M$fit()))

  resid <- reactive({ m <- M$md(); o <- order(m$s$date); quantile_resid(input$dist, m$x, M$fit())[o] })
  output$resid_qq  <- renderPlotly(p_resid_qq(resid()))
  output$resid_acf <- renderPlotly(p_resid_acf(resid()))
  gof <- reactive(gof_stats(input$dist, x(), M$fit()))
  output$gof_table <- renderTable({
    g <- gof(); r <- resid(); n <- length(r)
    lb <- Box.test(r, lag = min(20, floor(n / 5)), type = "Ljung-Box")
    data.frame(Statistic = c("KS distance D", "KS p-value (naive, parameters estimated)", "Anderson–Darling A²",
                              "Residual mean / SD", "Residual skewness", "Ljung–Box p (residual dependence)"),
               Value = c(fmt(g$KS, 4), fmt(g$KS_naive_p, 3), fmt(g$AD, 4), paste(fmt(mean(r), 3), "/", fmt(sd(r), 3)),
                         fmt(skew(r), 3), formatC(lb$p.value, format = "g", digits = 3)))
  })
  boot <- reactiveVal(NULL)
  observeEvent(input$boot_go, {
    withProgress(message = "Parametric bootstrap…", value = 0, {
      boot(gof_bootstrap(input$dist, x(), M$fit(), input$boot_B, function(v) setProgress(v)))
    })
  })
  observeEvent(list(input$dist, input$var, input$scheme, input$season, input$yr), boot(NULL), ignoreInit = TRUE)
  output$boot_out <- renderUI({ b <- boot(); if (is.null(b)) return(tags$p(class = "small text-muted mt-2", "Simulate from the fitted model, refit, and compare KS distances (valid p-value when parameters are estimated; assumes i.i.d.)."))
    tags$p(class = "mt-2", tags$b("Bootstrap KS p-value: "), formatC(b$p, format = "g", digits = 3), sprintf(" (D = %.4f, B = %d)", b$D, sum(is.finite(b$boot)))) })
  output$compare_table <- renderTable({
    m <- M$md(); rows <- lapply(names(DISTS), function(k) {
      tr <- transform_for_dist(k, m$s$x, input$var); d <- DISTS[[k]]
      if (!d$support(tr$x)) return(NULL)
      f <- tryCatch(fit_mle(k, tr$x, hessian = FALSE), error = function(e) NULL); if (is.null(f)) return(NULL)
      ll <- f$ll + tr$logJ; g <- gof_stats(k, tr$x, f)
      data.frame(Distribution = d$label, logLik = ll, AIC = -2 * ll + 4, BIC = -2 * ll + 2 * log(length(tr$x)), KS = g$KS, AD = g$AD)
    })
    r <- do.call(rbind, rows[!vapply(rows, is.null, TRUE)]); r$dAIC <- r$AIC - min(r$AIC); r <- r[order(r$AIC), ]
    r$logLik <- fmt(r$logLik, 8); r$AIC <- fmt(r$AIC, 8); r$BIC <- fmt(r$BIC, 8); r$KS <- fmt(r$KS, 3); r$AD <- fmt(r$AD, 4); r$dAIC <- fmt(r$dAIC, 4); r
  })
  output$gof_note <- renderUI({
    n <- length(x()); g <- gof(); r <- resid()
    lb <- Box.test(r, lag = min(20, floor(n / 5)), type = "Ljung-Box")$p.value
    msg <- c(if (n > 2000) sprintf("With n = %s, formal tests reject almost any parametric model for tiny departures; judge practical fit mainly from the Q–Q, P–P and CDF plots (KS D = %.3f is the largest CDF gap).", format(n, big.mark = ","), g$KS),
             if (lb < 0.05) "Quantile residuals are autocorrelated: the marginal fit may be fine, but the i.i.d. likelihood (and its SEs) is not. Consider season subsets, block maxima/means or the effective-n adjustment.")
    if (length(msg)) div(class = "alert alert-secondary py-2 mt-2", icon("circle-info"), " ", paste(msg, collapse = " "))
  })
}


# =========================================================================
# 7. USER INTERFACE
# =========================================================================
info_icon <- function(txt) tags$small(class = "text-muted", txt)

sidebar_ui <- sidebar(
  width = 310, open = "desktop",
  radioButtons("units", "Display units", inline = TRUE,
               choices = c("As in file (°F, mph)" = "file", "SI (°C, m/s)" = "si")),
  conditionalPanel("input.nav != 'home'",
    hr(),
    selectInput("var", "Climate variable", choices = VAR_CHOICES, selected = "T2M"),
    sliderInput("yr", "Year range", min = min(CLIM$YEAR), max = max(CLIM$YEAR),
                value = range(CLIM$YEAR), step = 1, sep = "")),
  conditionalPanel("['mle','surface','infer'].indexOf(input.nav) >= 0",
    hr(), tags$h6("Model settings"),
    selectInput("dist", "Distribution", choices = DIST_CHOICES, selected = "normal"),
    uiOutput("dist_hint"),
    selectInput("scheme", "Sampling scheme", choices = SCHEME_CHOICES),
    selectInput("season", "Season / months", choices = SEASON_CHOICES),
    conditionalPanel("input.season == 'custom'",
      selectizeInput("months", "Months", choices = setNames(1:12, month.name), selected = 6:10, multiple = TRUE)),
    checkboxInput("ar_adj", "Adjust SEs/CIs for lag-1 autocorrelation (effective n)", FALSE),
    sliderInput("level", "Confidence level", min = 0.80, max = 0.99, value = 0.95, step = 0.01),
    uiOutput("sample_box"))
)

home_tab <- nav_panel("Home", value = "home", icon = icon("house"),
  div(class = "py-2",
    tags$h2(APP_CONFIG$title), tags$p(class = "lead text-muted", APP_CONFIG$subtitle),
    layout_columns(col_widths = c(3, 3, 3, 3),
      uiOutput("vb_days"), uiOutput("vb_years"), uiOutput("vb_vars"), uiOutput("vb_loc")),
    layout_columns(col_widths = c(7, 5),
      card(card_header("Project introduction"),
        tags$p("Daily weather is not a clean textbook sample: it is skewed, bounded, seasonal and serially dependent.",
               "This dashboard treats it as a computational-statistics laboratory. For each climate variable you can fit a",
               "parametric distribution by", tags$b("maximum likelihood"), "and see every ingredient of the theory on screen:"),
        tags$ul(
          tags$li("the log-likelihood, its score function and the roots of the score equations;"),
          tags$li("the likelihood surface and the position of the MLE on it;"),
          tags$li("observed / expected Fisher information, standard errors and Wald intervals;"),
          tags$li(tags$b("profile-likelihood"), " intervals, compared with Wald to show asymmetric uncertainty;"),
          tags$li("goodness-of-fit diagnostics: fitted densities, Q–Q / P–P plots, CDF overlays, residual checks.")),
        tags$p(tags$b("Handling dependence: "), "daily data violate the i.i.d. assumption behind basic MLE. Use the sampling",
               "scheme and season controls (monsoon-season subsets, annual maxima/minima/means) and the optional effective-sample-size",
               "adjustment to see how conclusions change."),
        tags$p(class = "text-muted small", APP_CONFIG$course)),
      layout_columns(col_widths = 12,
        card(card_header("Data source"),
          tags$p(APP_CONFIG$source_text), tags$a(href = APP_CONFIG$source_url, target = "_blank", APP_CONFIG$source_url),
          tags$p(class = "small text-muted mt-2", "Cleaning: dates rebuilt from YEAR/MO/DY; trailing incomplete days dropped from analysis.")),
        card(card_header("Location of the selected climate data"), plotlyOutput("home_map", height = "260px"),
             uiOutput("loc_caption")))),
    card(card_header("Selected climate variables"), tableOutput("vars_table"))
  ))

explorer_tab <- nav_panel("Data Explorer", value = "explore", icon = icon("chart-line"),
  navset_card_tab(
    nav_panel("Dataset preview", DTOutput("preview"),
              downloadButton("dl_data", "Download filtered data (CSV)", class = "btn-sm mt-2")),
    nav_panel("Summary statistics",
      layout_columns(col_widths = c(5, 7),
        tableOutput("summ_one"),
        div(tags$h6("All variables"), tableOutput("summ_all"),
            tags$p(class = "small text-muted", "Skewness and excess kurtosis guide the choice of distribution; a large lag-1 autocorrelation warns against treating daily values as independent.")))),
    nav_panel("Time series",
      layout_columns(col_widths = c(4, 4, 4),
        selectInput("ex_agg", "Aggregation", c("Daily" = "daily", "Monthly mean" = "monthly", "Annual mean" = "annual"), selected = "monthly"),
        sliderInput("ex_win", "Rolling window (daily view, days)", 30, 730, 365, step = 5), div()),
      plotlyOutput("ts_plot", height = "430px")),
    nav_panel("Histogram",
      sliderInput("ex_bins", "Number of bins", 10, 100, 40, width = "300px"),
      plotlyOutput("hist_plot", height = "430px")),
    nav_panel("Seasonal trends",
      radioButtons("ex_seas", NULL, inline = TRUE, choices = c(
        "Monthly climatology" = "clim", "Boxplot by month" = "box", "Year × month heatmap" = "heat", "Season trends" = "trend")),
      plotlyOutput("seas_plot", height = "430px"),
      tags$p(class = "small text-muted", "Thai seasons are approximated by calendar months: hot Mar–May, rainy (SW monsoon) Jun–Oct, cool (NE monsoon) Nov–Feb; Nov–Feb is split across calendar years in the trend view."))
  ))

mle_tab <- nav_panel("MLE Estimation", value = "mle", icon = icon("calculator"),
  uiOutput("mle_warnings"),
  layout_columns(col_widths = c(4, 4, 4),
    uiOutput("vb_ll"), uiOutput("vb_aic"), uiOutput("vb_n")),
  layout_columns(col_widths = c(6, 6),
    card(card_header("Estimated distribution parameters"), tableOutput("mle_table"), uiOutput("mle_notes")),
    card(card_header("Score function roots  U(θ) = 0"), tableOutput("score_table"),
         tags$p(class = "small text-muted", "The score is solved independently with nleqslv() from a method-of-moments start and compared with the optim() BFGS maximiser. At the MLE every score component is zero up to numerical tolerance."))),
  card(card_header("Score functions along each parameter axis"), plotlyOutput("score_plot", height = "340px")),
  card(card_header("Model: log-likelihood and score equations"), uiOutput("math_block")))

surface_tab <- nav_panel("Likelihood Surface", value = "surface", icon = icon("mountain"),
  card(
    layout_columns(col_widths = c(4, 4, 4),
      sliderInput("s_z", "Plot range (± Wald SEs)", 1.5, 8, 4, step = 0.5),
      sliderInput("s_ng", "Grid resolution", 20, 80, 45, step = 5),
      radioButtons("s_rel", "Contour value", c("Relative (ℓ − ℓmax)" = "rel", "Absolute ℓ" = "abs"), inline = TRUE))),
  navset_card_tab(
    nav_panel("2D contour", plotlyOutput("contour_plot", height = "560px"),
      tags$p(class = "small text-muted", "Orange: the exact likelihood-ratio region {θ : 2(ℓmax − ℓ(θ)) ≤ χ²₂}. Dashed: the elliptical Wald region from the Fisher information. Differences show where the quadratic approximation breaks down.")),
    nav_panel("3D surface", plotlyOutput("surface3d", height = "560px"))))

infer_tab <- nav_panel("Inference & Diagnostics", value = "infer", icon = icon("magnifying-glass-chart"),
  navset_card_tab(
    nav_panel("Fisher information & SEs",
      layout_columns(col_widths = c(6, 6),
        div(tags$h6("Observed information  J(θ̂) = −∇²ℓ(θ̂)"), tableOutput("obs_info"),
            tags$h6("Expected information  I(θ̂)"), tableOutput("exp_info")),
        div(tags$h6("Covariance  J⁻¹  and correlation"), tableOutput("vcov_tab"), tableOutput("cor_tab"))),
      tags$h6("Standard errors"), tableOutput("se_table"), uiOutput("infer_note")),
    nav_panel("Confidence intervals",
      tableOutput("ci_table"), uiOutput("ci_note"), plotlyOutput("profile_plot", height = "400px")),
    nav_panel("Fit diagnostics",
      sliderInput("d_bins", "Histogram bins", 10, 100, 40, width = "300px"),
      layout_columns(col_widths = c(6, 6),
        plotlyOutput("diag_hist", height = "380px"), plotlyOutput("diag_ecdf", height = "380px"),
        plotlyOutput("diag_qq", height = "380px"), plotlyOutput("diag_pp", height = "380px"))),
    nav_panel("Goodness of fit",
      layout_columns(col_widths = c(5, 7),
        div(tags$h6("Test statistics"), tableOutput("gof_table"),
            sliderInput("boot_B", "Bootstrap replicates", 50, 500, 100, step = 50),
            actionButton("boot_go", "Run parametric-bootstrap KS test", class = "btn-primary btn-sm"),
            uiOutput("boot_out")),
        div(tags$h6("Candidate distributions for this variable & sample"), tableOutput("compare_table"),
            tags$p(class = "small text-muted", "Log-likelihoods are on the original data scale (Beta includes the Jacobian of the rescaling), so AIC/BIC are comparable. ΔAIC = 0 is the best."))),
      layout_columns(col_widths = c(6, 6),
        plotlyOutput("resid_qq", height = "340px"), plotlyOutput("resid_acf", height = "340px")),
      uiOutput("gof_note"))
  ))

ui <- page_navbar(
  id = "nav", title = tags$span(icon("cloud-sun-rain"), " Korat Climate MLE Lab"),
  theme = bs_theme(version = 5, primary = "#1757ac", "navbar-bg" = "#0e3d7e"),
  sidebar = sidebar_ui, fillable = FALSE,
  home_tab, explorer_tab, mle_tab, surface_tab, infer_tab,
  header = tags$head(tags$style(HTML("
    .navbar { --bs-navbar-color: #fff; } .card-header { font-weight: 600; }
    table.shiny-table { width: auto; min-width: 60%; } .shiny-table td, .shiny-table th { padding: 4px 14px !important; }
    .vb { border-left: 4px solid #257de0; }")))
)

# =========================================================================
# 8. SERVER
# =========================================================================
server <- function(input, output, session) {
  si   <- reactive(identical(input$units, "si"))
  dat  <- reactive(convert_units(CLIM, si()))
  vlab <- reactive({ req(input$var); var_label(input$var, si()) })

  server_home(input, output, session, dat)
  server_explorer(input, output, session, dat, si, vlab)
  M <- server_model(input, output, session, dat, si, vlab)
  server_mle(input, output, session, M)
  server_surface(input, output, session, M)
  server_infer(input, output, session, M, vlab)
}

# =========================================================================
# 9. RUN
# =========================================================================
shinyApp(ui = ui, server = server)
