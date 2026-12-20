# Does the choice of peers matter? Renewable energy use and carbon intensity across countries
# From this directory: Rscript --vanilla run.R [new_output_directory] [--figures]
# Input and design checks only: Rscript --vanilla run.R --check
# Output: tables in a new directory (default: results). Use --figures for seven EPS files.
# Table files retain their original numbering for compatibility with archived runs.
# In the paper, Tables 1, 2, 3, 4 and 5 use table_2.tsv through table_6.tsv.
# Figures 1 through 7 correspond to Figure_01.eps through Figure_07.eps.
# The reference analysis used LHWL 0.3.0. This repository's root package
# is 0.3.1 at the revision that supplies this script. Use the archived
# 0.3.0 source to match the reference environment exactly.
# rank_counts.tsv gives each rank separately. country_gaps.tsv reports all 128
# economies. higher_all_75.tsv lists the economies above GWR at all 16 LHWR ranks.
# No downloads. The optional EPS figures also require maps (reference version 3.4.3).
# With pdfLaTeX (TikZ and Latin Modern), kpsewhich and Poppler pdftops,
# Figure 1 uses the article artwork. Otherwise it uses the same data in a base R layout.
# Ghostscript (gs), if available, embeds fonts in the R-generated EPS files.
# Reference environment: R 4.6.0, LHWL 0.3.0, GWmodel 2.4-1, sp 2.2-1, digest 0.6.39.
#
# One row per economy in the complete 2021 cross section (128 of 164).
# The other 36 lacked at least one indicator. No imputation or additional exclusions.
# carbon: territorial CO2 excluding land-use change, kg per 2011 international dollar
# of GDP. Our World in Data, co2-intensity (Global Carbon Budget 2026 and Maddison 2023).
# https://archive.ourworldindata.org/20261110-075249/grapher/co2-intensity.html
# World Development Indicators and World Bank country metadata
# https://databank.worldbank.org/source/world-development-indicators
# renewable: share of final energy consumption (%)                 EG.FEC.RNEW.ZS
# intensity: primary energy intensity (MJ per 2021 PPP dollar)     EG.EGY.PRIM.PP.KD
# income: GDP per capita, PPP (current international dollars)      NY.GDP.PCAP.PP.CD
# industry: industry including construction (% of GDP)             NV.IND.TOTL.ZS
# fossil: fossil fuel consumption (% of energy use)                EG.USE.COMM.FO.ZS
# eimp: fuels (% of merchandise imports)                           TM.VAL.FUEL.ZS.UN
# longitude, latitude: geographic reference point, decimal degrees.
# fossil and eimp determine profile distances only. All four slopes use original units.
#
# Data attribution for energy_2021.csv (2021 observations joined by economy,
# restricted to complete records, with abbreviated column names).
# Carbon intensity: Our World in Data, Global Carbon Project and the Maddison
# Project Database (Jutta Bolt and Jan Luiten van Zanden).
# World Bank, World Development Indicators: IEA energy statistics, Tracking
# SDG 7, UN Comtrade/WITS, International Comparison Program and national accounts.
# WDI indicator pages list CC BY 4.0: https://creativecommons.org/licenses/by/4.0/
# See https://data.worldbank.org/indicator/EG.EGY.PRIM.PP.KD for the additional
# attribution and noncommercial notice for the underlying Tracking SDG 7 report.

model_formula <- carbon ~ renewable + intensity + income + industry
slopes <- attr(terms(model_formula), "term.labels")
rank_tol <- 1e-10
condition_limit <- 1e8
grid_k <- function(n) sort(unique(c(pmax(12L, ceiling(n * (1:19) / 20)), n - 2L)))
geo <- c("lorentz", "geographic", "tangent")
increments <- c(renewable = 10, intensity = 1, income = 1000, industry = 10)
focus <- c("OMN", "GBR", "USA", "IRL", "TTO", "MNG")

read_energy <- function(file) {
  # The fingerprint ignores differences between LF and CRLF line endings.
  lines <- readLines(file, encoding = "UTF-8")
  expected <- "8279b4bf95507e5695b5ed92f06a6014f561f3ecba9655298ee812115a9f2cc8"
  if (digest::digest(paste(lines, collapse = "\n"), algo = "sha256", serialize = FALSE) != expected)
    stop("The data differ from the archived 2021 cross section.")
  d <- read.csv(text = lines, stringsAsFactors = FALSE, check.names = FALSE, dec = ".")
  stopifnot(identical(names(d), c("iso3", "country", "year", "carbon", slopes,
                                 "fossil", "eimp", "longitude", "latitude")),
            nrow(d) == 128L, !anyNA(d), all(d$year == 2021),
            !anyDuplicated(d$country), !anyDuplicated(d$iso3), all(grepl("^[A-Z]{3}$", d$iso3)),
            all(is.finite(as.matrix(d[-(1:2)]))), !anyDuplicated(d[c("fossil", "eimp")]),
            !anyDuplicated(d[c("longitude", "latitude")]),
            all(abs(d$latitude) <= 90), all(abs(d$longitude) <= 180))
  rownames(d) <- d$country
  d
}

make_design <- function(d) {
  profile <- as.matrix(d[c("fossil", "eimp")])
  Z <- LHWL::make_lhwr_Z_features(profile, scale = TRUE)
  rownames(Z) <- d$country
  LHWL::check_lhwr_Z(Z)
  X <- model.matrix(model_formula, d)
  stopifnot(identical(rownames(X), rownames(Z)),
            identical(colnames(X), c("(Intercept)", slopes)), qr(X)$rank == ncol(X))
  list(Z = Z, X = X, center = colMeans(profile), spread = apply(profile, 2, sd))
}

distance_matrices <- function(d, design) {
  xy <- as.matrix(d[c("longitude", "latitude")])
  G <- GWmodel::gw.dist(xy, longlat = TRUE)
  stopifnot(max(abs(G - sp::spDists(xy, longlat = TRUE))) < 1e-6)
  Z <- design$Z
  distances <- list(lorentz = LHWL::hyperbolic_distance_matrix(Z), geographic = G,
                    tangent = LHWL::tangent_distance_matrix(Z, mu = LHWL::extrinsic_lorentz_mean(Z)))
  lapply(distances, function(D) {
    stopifnot(all(is.finite(D)), max(abs(diag(D))) < 1e-6, max(abs(D - t(D))) < 1e-7,
              all(D[row(D) != col(D)] > 0))
    diag(D) <- 0
    D
  })
}

# Diagnostics use exactly the distances and bisquare radii passed to the fit.
local_support <- function(k, D, X, d, verify_beta = NULL) {
  rows <- lapply(seq_len(nrow(X)), function(i) {
    distance <- D[, i]
    radius <- sort(distance[distance > 0])[k]
    w <- LHWL::hgwr_bisquare(distance, radius)
    singular <- svd(X * sqrt(w), nu = 0L, nv = 0L)$d
    mean_renewable <- weighted.mean(d$renewable, w)
    if (!is.null(verify_beta)) {
      reference <- lm.wfit(X, d$carbon, w, tol = rank_tol)$coefficients
      # Rescale coefficient discrepancies by their observed design-column ranges.
      impact <- abs(reference - verify_beta[i, ]) * apply(abs(X), 2, max)
      if (any(!is.finite(impact)) || max(impact) > 1e-6 * max(1, abs(d$carbon)))
        stop("Local weighted solution disagrees at ", d$country[i])
    }
    c(radius = radius, positive = sum(w > 0), neff = sum(w)^2 / sum(w^2),
      rank = sum(singular > singular[1] * rank_tol),
      condition = singular[1] / min(singular),
      renewable_sd_pp = sqrt(weighted.mean((d$renewable - mean_renewable)^2, w)))
  })
  data.frame(country = d$country, do.call(rbind, rows), row.names = NULL)
}

# GWR supplies the geographic distance matrix to the same weighted solver.
# All methods screen the same ranks before minimizing AICc on the admissible set.
fit_geometry <- function(geometry, d, design, D) {
  X <- design$X
  Z <- design$Z
  k_grid <- grid_k(nrow(d))
  screen <- do.call(rbind, lapply(k_grid, function(k) {
    s <- local_support(k, D, X, d)
    valid <- s$rank == ncol(X) & s$neff >= 2 * ncol(X) & s$condition <= condition_limit
    data.frame(geometry, k, min_rank = min(s$rank), min_neff = min(s$neff),
               max_condition = max(s$condition), failed_sites = sum(!valid))
  }))
  eligible <- screen$k[screen$failed_sites == 0L]
  if (!length(eligible)) stop("No admissible bandwidth for ", geometry)
  metric <- if (geometry == "tangent") "tangent" else "lorentz"
  args <- list(formula = model_formula, data = d, Z = Z, geometry = metric, dMat = D,
               kernel = "bisquare", adaptive = TRUE, bandwidth_type = "knn",
               engine = "dense", n_threads = 1L, family = "gaussian")
  selected <- do.call(LHWL::bw.lhwr, c(args, list(approach = "AICc", search = "grid",
                                                 bw_grid = eligible)))
  scores <- selected$selection.table
  screen$AICc <- scores$score[match(screen$k, scores$bw)]
  k <- selected$bw
  stopifnot(all(is.finite(screen$AICc[screen$failed_sites == 0])),
            k == screen$k[which.min(screen$AICc)])
  fit <- do.call(LHWL::lhwr, c(args, list(bw = k, diagnostics = "full", f_tests = FALSE)))
  beta <- coef(fit)
  stopifnot(identical(colnames(beta), c("Intercept", slopes)))
  colnames(beta)[1] <- "(Intercept)"  # Match the OLS and model.matrix schema.
  fitted_values <- as.numeric(fitted(fit))
  aicc <- LHWL::AICc.lhwr(fit)
  support <- local_support(k, D, X, d, verify_beta = beta)
  stopifnot(identical(colnames(beta), colnames(X)), identical(dim(beta), dim(X)),
            all(is.finite(beta)), all(is.finite(fitted_values)), is.finite(aicc),
            isTRUE(all.equal(aicc, selected$score, tolerance = 1e-6)),
            max(abs(fitted_values - rowSums(beta * X))) < 1e-7,
            max(abs(fit$bandwidth - support$radius)) < 1e-8)
  list(k = k, beta = beta, fitted = fitted_values, AICc = aicc, support = support,
       grid = screen, trace = fit$LHWR.diagnostic$tr.S)
}

summarize_model <- function(name, y, fitted_values, k, aicc, trace) {
  err <- y - fitted_values
  data.frame(model = name, n = length(y), k = k, trace = trace, AICc = aicc,
             RSS = sum(err^2), RMSE_in_sample = sqrt(mean(err^2)),
             MAE_in_sample = mean(abs(err)), R2_in_sample = 1 - sum(err^2) / sum((y - mean(y))^2))
}

fit_models <- function(d, design, distances) {
  p <- ncol(design$X)
  ols <- lm(model_formula, data = d, na.action = na.fail)
  stopifnot(ols$rank == p, all(is.finite(coef(ols))))
  q <- p + 1L
  ac <- AIC(ols) + 2 * q * (q + 1) / (nrow(d) - q - 1)
  models <- summarize_model("OLS", d$carbon, fitted(ols), NA_integer_, ac, p)
  pred <- data.frame(country = d$country, observed = d$carbon, OLS = fitted(ols))
  beta <- list(OLS = coef(ols))
  support <- list()
  grid <- data.frame()
  for (m in c("lorentz", "tangent", "geographic")) {
    fit <- fit_geometry(m, d, design, distances[[m]])
    models <- rbind(models, summarize_model(m, d$carbon, fit$fitted, fit$k, fit$AICc, fit$trace))
    pred[[m]] <- fit$fitted
    beta[[m]] <- fit$beta
    support[[m]] <- fit$support
    grid <- rbind(grid, fit$grid)
  }
  list(models = models, pred = pred, beta = beta, support = support, grid = grid)
}

# Reconstruct each fit independently. Inspect leverage, collinearity,
# peer overlap, residual Moran statistics and renewable-share support.
diagnostics <- function(d, design, distances, results) {
  X <- design$X
  n <- nrow(X)
  p <- ncol(X)
  beta <- results$beta
  fits <- results$pred
  models <- results$models
  # Independent SVD reconstruction on the original scale, plus descriptive diagnostics.
  weights_list <- list()
  diag_list <- list()
  independent <- list()
  for (g in models$model) {
    stats <- models[models$model == g, ]
    W <- matrix(1, n, n)
    if (g != "OLS") {
      dist <- distances[[g]]
      for (i in seq_len(n)) {
        radius <- sort(dist[, i][dist[, i] > 0])[stats$k]
        W[, i] <- LHWL::hgwr_bisquare(dist[, i], radius)
      }
      weights_list[[g]] <- W
    }
    a <- do.call(rbind, lapply(seq_len(n), function(i) {
      w <- W[, i]
      wX <- X * sqrt(w)
      q <- svd(wX)
      b <- drop(q$v %*% (crossprod(q$u, sqrt(w) * d$carbon) / q$d))
      reference <- if (g == "OLS") beta[[g]] else beta[[g]][i, ]
      corr <- cov.wt(X[, -1], wt = w, cor = TRUE)$cor
      c(estimate = sum(X[i, ] * b), leverage = sum(q$u[i, ]^2),
        rank = sum(q$d > max(q$d) * rank_tol), condition_scaled = sqrt(kappa(corr, exact = TRUE)),
        max_vif = max(diag(solve(corr))), neff = sum(w)^2 / sum(w^2),
        coefficient_check = max(abs(reference - b) * apply(abs(X), 2, max)))
    }))
    lim <- 1e-6 * max(1, abs(d$carbon))
    rss <- sum((d$carbon - a[, "estimate"])^2)
    tr <- sum(a[, "leverage"])
    aicc <- n * (log(2*pi*rss/n) + 1) + 2*n*(tr+1)/(n-tr-2)
    stopifnot(max(a[, "coefficient_check"]) < lim, all(a[, "rank"] == p),
              max(abs(a[, "estimate"] - fits[[g]])) < 1e-7,
              abs(tr - stats$trace) < 1e-6, abs(aicc - stats$AICc) < 1e-5,
              abs(1 - rss/sum((d$carbon-mean(d$carbon))^2) - stats$R2_in_sample) < 1e-7)
    diag_list[[g]] <- data.frame(model = g, country = d$country, a, check.names = FALSE)
    independent[[g]] <- data.frame(model = g, n, AICc_svd = aicc, trace_svd = tr,
                                   max_fit_difference = max(abs(a[,"estimate"] - fits[[g]])),
                                   max_scaled_coefficient_difference = max(a[, "coefficient_check"]))
  }
  local <- do.call(rbind, diag_list)
  external <- lapply(weights_list, function(W) {diag(W) <- 0; sweep(W, 2, colSums(W), "/")})
  overlap <- data.frame(country = d$country,
    lorentz_tangent = colSums(pmin(external$lorentz, external$tangent)),
    lorentz_geographic = colSums(pmin(external$lorentz, external$geographic)))
  residuals <- lapply(models$model, function(g) d$carbon - fits[[g]])
  moran <- function(r, W) {
    e <- r - mean(r)
    sum(e * drop(crossprod(W, e))) / sum(e^2)
  }
  spatial <- data.frame(model = models$model,
    I_profile = vapply(residuals, moran, numeric(1), W = external$lorentz),
    I_geographic = vapply(residuals, moran, numeric(1), W = external$geographic))
  focal <- which.min(results$support$lorentz$renewable_sd_pp)
  peers <- do.call(rbind, lapply(names(external), function(g) {
    w <- external[[g]][, focal]
    j <- head(order(-w, d$country), 3)
    data.frame(model = g, focal = d$country[focal], peer = d$country[j], weight = w[j],
               fossil = d$fossil[j], fuel_imports = d$eimp[j])
  }))
  # Invert the weighted empirical CDF; positive weights include the focal country.
  order_renewable <- order(d$renewable, d$country)
  distribution <- function(D, support) {
    summary <- t(vapply(seq_len(nrow(d)), function(i) {
      w <- LHWL::hgwr_bisquare(D[, i], support$radius[i])
      keep <- order_renewable[w[order_renewable] > 0]
      v <- d$renewable[keep]
      weights <- w[keep] / sum(w[keep])
      cdf <- cumsum(weights)
      quartiles <- vapply(c(.25, .50, .75), function(p) v[which(cdf >= p)[1]], numeric(1))
      deviation <- sqrt(sum(weights * (v - sum(weights * v))^2))
      stopifnot(abs(deviation - support$renewable_sd_pp[i]) < 1e-8,
                abs(1/sum(weights^2) - support$neff[i]) < 1e-8,
                w[i] == 1, all(diff(quartiles) >= 0))
      c(quartiles, support$renewable_sd_pp[i], support$neff[i])
    }, numeric(5)))
    colnames(summary) <- c("q25_pct", "median_pct", "q75_pct", "sd_pp", "neff")
    as.data.frame(summary)
  }
  lh <- distribution(distances$lorentz, results$support$lorentz)
  gw <- distribution(distances$geographic, results$support$geographic)
  names(lh) <- paste0("lhwr_", names(lh))
  names(gw) <- paste0("gwr_", names(gw))
  obs <- data.frame(country = d$country, iso3 = d$iso3, renewable_pct = d$renewable,
                        lhwr_per_10pp = 10 * beta$lorentz[, "renewable"], gwr_per_10pp = 10 * beta$geographic[, "renewable"],
                        tangent_per_10pp = 10 * beta$tangent[, "renewable"], lh, gw)
  list(local_checks = local, independent_checks = do.call(rbind, independent),
       peer_weight_overlap = overlap, residual_structure = spatial,
       external_peers = peers, comparison = obs)
}

# Conditional on the selected design and bandwidths. The shared response
# enters both slopes, so the variance of the difference includes covariance.
uncertainty <- function(d, design, distances, results, diagnostics) {
  n <- nrow(d)
  sites <- seq_len(n)
  iso <- d$iso3
  X <- design$X
  models <- results$models
  pred <- results$pred
  local <- diagnostics$local_checks
  obs <- diagnostics$comparison
  opt <- setNames(models$k[match(geo, models$model)], geo)
  valid <- subset(results$grid, failed_sites == 0L)
  stopifnot(identical(names(increments),colnames(X)[-1]))
  check <- new.env()
  check$errors <- c(linearity=0, qr=0, recovery=0, slope=0, paired_variance=0, fit=0, df=0)
  audit <- function(key,x,tol=1e-8) {
    err <- max(abs(x))
    if (!is.finite(err) || err>tol) stop(key,": ",err)
    check$errors[key] <- max(check$errors[key],err)
  }
  # SVD on raw columns. The independent QR route solves X_w B = diag(sqrt(w)).
  maps_at <- function(v,k) {
    r <- sort(v[v>0])[k]
    w <- LHWL::hgwr_bisquare(v,r)
    stopifnot(all(w>=0), all(w[v>=r]==0),sum(w)^2/sum(w^2)>=10)
    wx <- X * sqrt(w)
    z <- svd(wx)
    stopifnot(sum(z$d>rank_tol*max(z$d))==5, max(z$d)/min(z$d)<=condition_limit)
    A <- (z$v %*% (t(z$u)/z$d)) * rep(sqrt(w),each=ncol(X))
    B <- qr.coef(qr(wx,tol=rank_tol),diag(sqrt(w)))
    audit("linearity", A%*%X-diag(5))
    audit("qr",A-B)
    list(A=A,B=B,radius=r)
  }
  maps <- list()
  sds <- setNames(numeric(3),geo)
  scales <- data.frame()
  for (m in geo) {
    D <- distances[[m]]
    stopifnot(max(abs(diag(D)))<1e-6,max(abs(D-t(D)))<1e-7)
    diag(D) <- 0
    distances[[m]] <- D
    support <- results$support[[m]]
    beta <- results$beta[[m]]
    stopifnot(identical(colnames(beta),colnames(X)))
    S <- B0 <- matrix(0,n,n)
    stat <- models[models$model==m,]
    for(i in seq_len(n)) {
      info <- maps_at(D[,i],opt[m])
      stopifnot(abs(info$radius-support$radius[i])<1e-7)
      S[i,] <- X[i,]%*%info$A
      B0[i,] <- X[i,]%*%info$B
      audit("recovery",(drop(info$A%*%d$carbon)-beta[i,])*apply(abs(X),2,max),1e-6)
      maps[[paste(m,i)]] <- info
    }
    audit("fit",c(S%*%d$carbon-pred[[m]],sum(diag(S))-stat$trace,
                  diag(S)-local$leverage[local$model==m],S-B0))
    delta <- sum((diag(n)-S)^2)
    audit("df",delta-(n-2*sum(diag(B0))+sum(B0^2)))
    rss <- sum((pred$observed-pred[[m]])^2)
    stopifnot(abs(rss-stat$RSS)<1e-10,delta>0)
    sds[m] <- sqrt(rss/delta)
    scales <- rbind(scales,data.frame(method=m,k=unname(opt[m]),rss=rss,trace=sum(diag(S)),delta=delta,sigma=unname(sds[m])))
  }
  Arow <- function(m,i,h,key="A") maps[[paste(m,i)]][[key]][h+1,]*increments[h]
  marg <- pairs <- derivatives <- bands <- data.frame()
  for(i in sites) {
    for(h in seq_along(increments)) {
      term <- names(increments)[h]
      for(m in geo) {
        a <- Arow(m,i,h)
        audit("slope",a-Arow(m,i,h,"B"))
        est <- sum(a*d$carbon)
        marg <- rbind(marg,data.frame(iso3=iso[i],method=m,term=term,increment=unname(increments[h]),
                      estimate=est,unit_sd=sqrt(sum(a^2)),model_se=unname(sds[m])*sqrt(sum(a^2))))
      }
      a <- Arow("lorentz",i,h)
      for(m in geo[-1]) {
        b <- Arow(m,i,h)
        diff <- a-b
        aq <- Arow("lorentz",i,h,"B")
        bq <- Arow(m,i,h,"B")
        v2 <- sum(aq^2)+sum(bq^2)-2*sum(aq*bq)
        stopifnot(v2>0)
        audit("paired_variance",(sum(diff^2)-v2)/v2,1e-7)
        block <- data.frame(iso3=iso[i],comparator=m,term=term,increment=unname(increments[h]),
          delta=sum(diff*d$carbon),scale=geo,se_lhwr=unname(sds)*sqrt(sum(a^2)),
          se_reference=unname(sds)*sqrt(sum(b^2)),covariance=unname(sds)^2*sum(a*b),
          paired_se=unname(sds)*sqrt(sum(diff^2)))
        stopifnot(max(abs(block$paired_se^2-(block$se_lhwr^2+block$se_reference^2-2*block$covariance)))<1e-11)
        pairs <- rbind(pairs,block)
        if(h==1) derivatives <- rbind(derivatives,data.frame(iso3=iso[i],comparator=m,
          observation=iso,own=i==seq_len(n),lhwr=a,reference=b,paired=diff))
      }
    }
    for(k in valid$k[valid$geometry=="lorentz"]) {
      v <- distances$lorentz[,i]
      obj <- if(k==opt["lorentz"]) maps[[paste("lorentz",i)]] else maps_at(v,k)
      est <- 10*sum(obj$A[2,]*d$carbon)
      w <- pmax(0,1-(v/obj$radius)^2)^2
      beta_qr <- lm.wfit(X,d$carbon,w,tol=rank_tol)$coefficients[2]
      audit("slope",est-10*beta_qr)
      if(k==opt["lorentz"]) audit("slope",est-obs$lhwr_per_10pp[i],1e-10)
      bands <- rbind(bands,data.frame(iso3=iso[i],k=k,slope=est,selected=k==opt["lorentz"]))
    }
  }
  for(m in geo) {
    a <- marg$estimate[marg$method==m & marg$term=="renewable"]
    match_col <- c(lorentz="lhwr_per_10pp",geographic="gwr_per_10pp",tangent="tangent_per_10pp")[m]
    audit("slope",a-obs[[match_col]][sites],1e-10)
  }
  list(scales = scales, slopes = marg, paired = pairs, response_derivatives = derivatives,
       bandwidth = bands, checks = data.frame(check = names(check$errors), maximum = unname(check$errors)))
}

# Compare each unrounded LHWR slope with the same country's selected GWR slope.
# Rows are economies and columns are eligible LHWR neighbor ranks.
compare_ranks <- function(country, bands, retention) {
  id <- country$iso3
  k <- retention$k
  stopifnot(length(id) == 128L, length(k) == 16L, !anyDuplicated(id),
            !anyDuplicated(k), all(diff(k)>0), nrow(bands)==length(id)*length(k),
            !anyDuplicated(bands[c("iso3","k")]), all(bands$selected == (bands$k==77)),
            all(country$gwr71 < 0), all(is.finite(bands$slope)))
  h <- matrix(NA_real_, length(id), length(k), dimnames=list(id,k))
  ix <- cbind(match(bands$iso3,id),match(bands$k,k))
  stopifnot(!anyNA(ix))
  h[ix] <- bands$slope
  diff <- sweep(h, 1, country$gwr71, "-")
  common <- rowSums(diff > 0) == ncol(diff)
  original <- h[,"77"] > 0
  stopifnot(!anyNA(h), !any(diff==0), !any(h==0),
            max(abs(h[,"77"]-country$lhwr77))<1e-10,
            all(original==country$original_30),
            all(colSums(h[original,]>0)==retention$retained),
            all(colSums(h[!original,]>0)==retention$entrants),
            all(colSums(h>0)==retention$total_opposite))
  by_country <- data.frame(iso3=id, country=country$country, opposite_at_77=original,
                           ranks_higher=rowSums(diff>0), min_gap=apply(diff,1,min),
                           max_gap=apply(diff,1,max), higher_all_16=common)
  by_rank <- data.frame(k=k, higher=colSums(diff>0), opposite=colSums(h>0),
                        retained=retention$retained, entrants=retention$entrants,
                        median_gap=apply(diff,2,median))
  stopifnot(sum(common)==75L, sum(common & original)==29L,
            sum(common & !original)==46L, all(common==(by_country$min_gap>0)),
            all(by_rank$higher[match(c(71,77,96,126),k)] == c(114,112,105,77)),
            all(by_rank$opposite[k>=96]==0))
  list(rank_counts=by_rank, country_gaps=by_country)
}

country_results <- function(d, results, diagnostics, uncertainty) {
  n <- nrow(d)
  iso <- d$iso3
  obs <- diagnostics$comparison
  valid <- subset(results$grid, failed_sites == 0L)
  scales <- uncertainty$scales
  marg <- uncertainty$slopes
  pairs <- uncertainty$paired
  derivatives <- uncertainty$response_derivatives
  bands <- uncertainty$bandwidth
  stopifnot(nrow(scales)==3,nrow(marg)==1536,nrow(pairs)==3072,nrow(derivatives)==32768,nrow(bands)==2048,
            sum(bands$selected)==128,!anyDuplicated(bands[c("iso3","k")]),all(pairs$paired_se>0))
  v <- valid[valid$geometry=="lorentz",]
  v <- v[order(v$k),]
  K <- v$k
  M <- vapply(K,function(k) {
    z <- bands[bands$k==k,]
    stopifnot(identical(z$iso3,iso))
    z$slope
  },numeric(n))
  colnames(M) <- K
  P <- M>0
  base <- obs$lhwr_per_10pp>0
  stopifnot(all(obs$gwr_per_10pp<0),sum(base)==30L,all(base==P[,"77"]),length(K)==16L,
            all(K[match(77,K)+c(-1,1)]==c(71,84)),!any(M==0))
  ret <- colSums(P[base,])
  retention <- data.frame(k=K,delta_aicc=v$AICc-min(v$AICc),retained=ret,lost=sum(base)-ret,
                          entrants=colSums(P[!base,]),total_opposite=colSums(P),zero=colSums(M==0))
  stopifnot(all(retention$total_opposite==ret+retention$entrants))
  country <- data.frame(country=d$country,iso3=iso,original_30=base,
                        positive_both_neighbors=P[,"71"] & P[,"84"],positive_all=rowSums(P)==length(K),
                        positive_count=rowSums(P),gwr71=obs$gwr_per_10pp,tangent77=obs$tangent_per_10pp,
                        lhwr71=M[,"71"],lhwr77=M[,"77"],lhwr84=M[,"84"],lhwr90=M[,"90"],
                        lhwr96=M[,"96"])
  for (m in geo) {
    s <- subset(marg,term=="renewable" & method==m)
    stopifnot(identical(s$iso3,iso))
    tag <- switch(m,lorentz="lhwr",geographic="gwr",tangent="tangent")
    country[[paste0("se_",tag)]] <- s$model_se
    if(m=="lorentz") next
    q <- subset(pairs,term=="renewable" & comparator==m)
    stopifnot(identical(q$iso3,rep(iso,each=3)))
    se <- matrix(q$paired_se,nrow=n,byrow=TRUE)
    country[[paste0("lhwr_minus_",tag)]] <- q$delta[q$scale=="lorentz"]
    country[[paste0("se_diff_",tag,"_min")]] <- apply(se,1,min)
    country[[paste0("se_diff_",tag,"_max")]] <- apply(se,1,max)
    ext <- subset(derivatives,comparator==m & !own)
    country[[paste0("max_external_",tag)]] <- vapply(iso,function(id) {
      z <- ext[ext$iso3==id,]
      z$observation[which.max(abs(z$paired))]
    },"")
  }
  stopifnot(n == 128L, nrow(results$grid) == 60L, nrow(valid) == 48L,
            all(scales$k == c(77L, 71L, 77L)), all(country$lhwr96 < 0))
  obs$group <- ifelse(base, "opposite signs", "both negative")
  # Compute differences before rounding or taking medians.
  summary_row <- function(index, label) {
    x <- obs[index, ]
    delta <- x$lhwr_per_10pp - x$gwr_per_10pp
    data.frame(group = label, n = nrow(x), lhwr_higher = sum(delta > 0),
               lhwr_lower = sum(delta < 0), tie = sum(delta == 0), median_difference = median(delta),
               lhwr = median(x$lhwr_per_10pp), gwr = median(x$gwr_per_10pp),
               tangent_positive = sum(x$tangent_per_10pp > 0), renewable = median(x$renewable_pct),
               fossil = median(d$fossil[index]), lhwr_sd = median(x$lhwr_sd_pp),
               gwr_sd = median(x$gwr_sd_pp), lhwr_iqr = median(x$lhwr_q75_pct - x$lhwr_q25_pct),
               gwr_iqr = median(x$gwr_q75_pct - x$gwr_q25_pct),
               narrower_sd = sum(x$lhwr_sd_pp < x$gwr_sd_pp))
  }
  groups <- rbind(summary_row(rep(TRUE, n), "All"), summary_row(base, "Opposite signs"),
                  summary_row(!base, "Both negative"))
  stopifnot(all(groups$lhwr_higher == c(112, 30, 82)), all(groups$tie == 0),
            all(round(groups$median_difference, 4) == c(0.0187, 0.0371, 0.0132)),
            sum(country$lhwr77[base] < country$se_lhwr[base]) == 27L,
            sum(country$positive_both_neighbors[base]) == 20L,
            sum(country$lhwr77 * country$tangent77 < 0) == 5L,
            round(median(country$lhwr96[base] - country$gwr71[base]), 4) == 0.0257)
  comp <- compare_ranks(country, bands, retention)
  members <- comp$country_gaps[comp$country_gaps$higher_all_16, ]
  c(list(country = country, retention = retention, groups = groups, higher_all_75 = members), comp)
}

# Optional figures. Panel coordinates refer to the 2021 cross section.
draw_figures <- function(work, d, design, results, diagnostics, uncertainty, summaries) {
  n <- nrow(d)
  iso <- d$iso3
  idx <- match(focus, iso)
  coords <- d
  Z <- design$Z
  profile <- data.frame(disk_x = Z[, 2] / (1 + Z[, 1]), disk_y = Z[, 3] / (1 + Z[, 1]))
  obs <- diagnostics$comparison
  peers <- diagnostics$external_peers
  local <- diagnostics$local_checks
  valid <- subset(results$grid, failed_sites == 0L)
  opt <- setNames(results$models$k, results$models$model)
  paired <- subset(uncertainty$paired, term == "renewable")
  bands <- uncertainty$bandwidth
  summary128 <- summaries$country
  retention <- summaries$retention
  cases <- summary128[summary128$original_30, ]
  cases <- cases[order(-cases$lhwr77, cases$country), ]
  contrast_rows <- function(z, m) paired[paired$iso3 == z & paired$comparator == m, ]
  eps <- function(number, height, draw) {
    path <- file.path(work, sprintf("Figure_%02d.eps", number))
    postscript(path, width = 7.2, height = height / 100, family = "Helvetica",
               paper = "special", horizontal = FALSE, onefile = FALSE, pointsize = 11)
    tryCatch({
      par(mar = rep(0, 4), xaxs = "i", yaxs = "i", family = "Helvetica", xpd = NA, lend = "round")
      plot.new()
      plot.window(c(0, 720), c(height, 0))
      draw()
    }, finally = dev.off())
    # Match the manuscript's EPS font embedding where Ghostscript is available.
    if (nzchar(Sys.which("gs"))) {
      embedded <- tempfile(fileext = ".eps")
      args <- c("-q", "-dBATCH", "-dNOPAUSE", "-dSAFER", "-sDEVICE=eps2write",
                "-dEmbedAllFonts=true", "-dSubsetFonts=true", shQuote(paste0("-sOutputFile=", embedded)),
                "-c", shQuote("<</NeverEmbed []>> setdistillerparams"), "-f", shQuote(path))
      if (system2("gs", args) == 0L && isTRUE(file.size(embedded) > 0)) {
        stopifnot(file.copy(embedded, path, overwrite = TRUE))
      } else {
        message("Keeping standard PostScript fonts for ", basename(path))
      }
    }
  }
  # All panels use the same 720-unit canvas, native vector PostScript.
  ink <- "#183D51"; muted <- "#435A68"; gridcol <- "#D5DFE2"
  sea <- "#006E66"; rust <- "#A94320"; purple <- "#6D4A83"; blue <- "#195984"
  mint <- "#E5F3EF"; sand <- "#FCF0E7"; paper <- "#F0F5F7"
  slp <- c("#154875","#4888B4","#C3DDEC","#F5F6F2","#F7CCAD","#D17445","#963016")
  level <- c("#E1F2EF","#90CEC2","#348F87","#185765","#122E43")
  plane <- function(x,lo,hi,a,b) a+(b-a)*(x-lo)/(hi-lo)
  mark <- function(x,y,t,pt=9,col=ink,b=FALSE,adj=0,rot=0) {
    text(x,y,t,cex=pt/11,col=col,font=if(b)2 else 1,adj=c(adj,.5),srt=rot)
  }
  rule <- function(x,y,u,v,color=gridcol,lw=.8,style=1) segments(x,y,u,v,col=color,lwd=lw,lty=style)
  boxfill <- function(x,y,u,v,fill,bd=NA,lw=.7) rect(x,y,u,v,col=fill,border=bd,lwd=lw)
  dot <- function(x,y,fill,col="white",scale=.80,kind=21,lw=.7)
    points(x,y,pch=kind,bg=fill,col=col,cex=scale,lwd=lw)
  heading <- function(x,y,id,title) {
    boxfill(x,y-10,x+20,y+10,ink);mark(x+10,y,id,9.1,"white",TRUE,.5)
    mark(x+28,y,title,11,ink,TRUE)
  }
  axis_x <- function(x,y,lab,sz=8.2) {
    rule(min(x),y,max(x),y,"#1D252A",1)
    rule(x,y,x,y+4,"#1D252A")
    mark(x,y+14,lab,sz,"#1D252A",adj=.5)
  }
  ramp <- function(val,lim,pal=slp) {
    z <- pmax(0,pmin(1,(val-lim[1])/diff(lim)))
    colorRampPalette(pal)(301)[1+round(z*300)]
  }
  key <- function(a,b,y,lim,lab,at=seq(lim[1],lim[2],length.out=length(lab)),pal=slp,pt=8) {
    xx <- seq(a,b,length.out=121)
    boxfill(xx[-121],y,xx[-1]+.6,y+7,colorRampPalette(pal)(120))
    xp <- plane(at,lim[1],lim[2],a,b)
    rule(xp,y+7,xp,y+10,ink)
    mark(xp,y+19,lab,pt,ink,FALSE,.5)
  }
  leader <- function(x,y,u,v,label,color=ink,adj=0,pt=8.4) {
    rule(x,y,u,v,color,.8)
    rule(u,v,u+ifelse(adj==1,-5,5),v,color,.8)
    mark(u+ifelse(adj==1,-8,8),v,label,pt,color,TRUE,adj)
  }
  ring <- function(cx,cy,r,col=ink,fill=NA,lw=1,lty=1) {
    a <- seq(0,2*pi,length.out=200)
    polygon(cx+r*cos(a),cy+r*sin(a),border=col,col=fill,lwd=lw,lty=lty)
  }
  disk <- function(cx,cy,r,fill,size=.8) {
    ring(cx,cy,r,"#748F99","#F9FBFB",1)
    ring(cx,cy,r*.5,gridcol,NA,.7,3)
    rule(cx-r,cy,cx+r,cy,"#B7C9CF");rule(cx,cy-r,cx,cy+r,"#B7C9CF")
    x <- cx+r*profile$disk_x; y <- cy-r*profile$disk_y
    dot(x,y,fill,ink,size,21,.56)
    list(x=x,y=y)
  }

  # Natural Earth outlines via the installed maps database, with no external data requests.
  atlas <- function() {
    world <- maps::map("world",plot=FALSE,fill=TRUE)
    dots <- ramp(d$carbon,c(0,1),level)
    oman <- match("OMN",iso)
    geo_x <- function(x) plane(x,-180,180,4,425)
    geo_y <- function(y) plane(y,86,-60,59,230)
    heading(3,13,"A","Geographic reference points")
    heading(444,13,"B","Energy profiles")
    mark(3,39,"Longitude and latitude",8.7,muted)
    mark(444,39,"Fossil fuel and fuel import shares",8.7,muted)
    boxfill(4,59,425,230,"#F0F6F8")
    clip(4,425,59,230)
    for(y in c(-30,0,30,60)) rule(4,geo_y(y),425,geo_y(y),"#D3E2E8",.55)
    polygon(geo_x(world$x),geo_y(world$y),col="#D7E1E2",border="white",lwd=.38)
    clip(0,720,0,507)
    xx <- geo_x(coords$longitude);yy <- geo_y(coords$latitude)
    dot(xx,yy,dots,ink,.63,21,.5)
    leader(xx[oman],yy[oman],317,177,"Oman",rust)
    dot(xx[oman],yy[oman],rust,"white",1.15,23,1)
    p <- disk(574,156,105,dots,.67)
    leader(p$x[oman],p$y[oman],665,216,"Oman",rust)
    dot(p$x[oman],p$y[oman],rust,"white",1.15,23,1)
    mark(6,250,"Carbon intensity",8.5,ink,TRUE)
    mark(6,267,expression("kg CO"[2]*" per 2011 international dollar"),7.9,muted)
    key(210,466,243,c(0,1),c("0","0.25","0.50","0.75","1.00"),pal=level)
    rule(3,285,717,285,ink,1)
    heading(3,306,"C","Oman and its three leading external peers")
    mark(716,306,"Share of external weight",8.3,muted,FALSE,1)
    boxfill(3,326,355,502,sand)
    boxfill(365,326,717,502,mint)
    mark(15,342,"GWR",9.5,rust,TRUE)
    mark(343,342,"Gulf region",8.4,rust,FALSE,1)
    mark(377,342,"LHWR",9.5,sea,TRUE)
    mark(705,342,"Profile neighborhood",8.4,sea,FALSE,1)
    # Matched magnifications within each panel. Each point retains its own coordinates.
    px <- function(x) 180+(x-54.3)*26
    py <- function(y) 424-(y-24.85)*26
    clip(4,354,358,501)
    polygon(px(world$x),py(world$y),col="#F3DFC4",border="#E1C49F",lwd=.7)
    clip(0,720,0,507)
    dx <- function(x) 541+(x-.465)*1020
    dy <- function(y) 425-(y+.068)*1020
    for(m in c("geographic","lorentz")) {
      g <- m=="geographic"
      co <- if(g) rust else sea
      sel <- peers[peers$model==m,]
      ii <- match(sel$peer,d$country)
      xs <- if(g) px(coords$longitude) else dx(profile$disk_x)
      ys <- if(g) py(coords$latitude) else dy(profile$disk_y)
      lx <- if(g) c(179,69,70) else c(472,580,478)
      ly <- if(g) c(467,458,373) else c(390,373,471)
      al <- if(g) c(0,1,1) else c(1,0,1)
      lab <- if(g) c("UAE","Qatar","Bahrain") else c("Egypt","Malaysia","UAE")
      stopifnot(all(iso[ii]==if(g) c("ARE","QAT","BHR") else c("EGY","MYS","ARE")))
      rule(xs[oman],ys[oman],xs[ii],ys[ii],co,1.1,3)
      for(j in 1:3) {
        pos <- ii[j]
        rule(xs[pos],ys[pos],lx[j],ly[j],co,.95)
        u <- lx[j]+ifelse(al[j],-5,5)
        mark(u,ly[j]-4,lab[j],8.6,co,TRUE,al[j])
        mark(u,ly[j]+11,sprintf("%.2f%%",100*sel$weight[j]),8.4,ink,FALSE,al[j])
      }
      dot(xs[ii],ys[ii],co,"white",1.15,if(g)22 else 21,1.2)
      dot(xs[oman],ys[oman],ink,"white",1.45,23,1.1)
      mark(xs[oman]+if(g)0 else 13,ys[oman]+if(g)-17 else 0,"Oman",8.9,ink,TRUE,if(g).5 else 0)
    }
  }
  fields <- function() {
    vals <- results$beta$lorentz[, slopes]
    vals[,3] <- vals[,3]*1000
    vals[,c(1,4)] <- vals[,c(1,4)]*10
    for(j in 1:4) {
      a <- subset(uncertainty$slopes,method=="lorentz" & term==slopes[j])
      stopifnot(identical(a$iso3,iso),max(abs(a$estimate-vals[,j]))<1e-10)
    }
    titles <- c("Renewable share","Primary energy intensity","GDP per capita","Industry share")
    units <- c("10 percentage points","1 MJ per 2021 PPP dollar of GDP","1,000 current international dollars","10 percentage points")
    for(j in 1:4) {
      left <- if(j%%2==1) 4 else 369
      top <- if(j<3) 0 else 337
      v <- vals[,j]
      lim <- if(j==2) c(0,max(v)) else c(-1,1)*max(abs(v))
      pal <- if(j==2) level else slp
      heading(left+5,top+15,LETTERS[j],titles[j])
      mark(left+33,top+39,units[j],9.8,muted)
      count <- if(j==2) sum(v>0) else sum(v<0)
      boxfill(left+237,top+4,left+340,top+26,if(j==2)mint else "#E5F0F8")
      mark(left+288.5,top+15,paste(count,if(j==2)"positive" else "negative"),
           9.6,if(j==2)sea else blue,TRUE,.5)
      disk(left+172,top+168,113,ramp(v,lim,pal),1.05)
      tick <- c(lim[1],mean(lim),lim[2])
      lab <- if(j==2)sprintf("%.3f",tick) else c(sprintf("%.4f",lim[1]),"0",sprintf("+%.4f",lim[2]))
      key(left+52,left+292,top+291,lim,lab,pal=pal,pt=10)
    }
    rule(360,6,360,659)
    rule(6,326,714,326)
  }

  support_plot <- function() {
    heading(4,13,"A","Local variation in the renewable share")
    heading(401,13,"B","Estimated slopes and standard errors")
    mark(5,42,"Weighted SD of renewable shares (pp)",8.6,muted)
    x <- function(u) plane(u,36,54,39,369)
    y <- function(u) plane(u,7.3,27,292,63)
    for(j in seq(10,25,5)) {
      rule(39,y(j),369,y(j))
      mark(29,y(j),j,8.6,ink,FALSE,1)
    }
    rule(39,63,39,292,"black")
    axis_x(x(seq(36,54,3)),292,seq(36,54,3))
    mark(204,330,"Effective sample size",9,ink,TRUE,.5)
    lev <- local$leverage[local$model=="lorentz"]
    xx <- x(obs$lhwr_neff);yy <- y(obs$lhwr_sd_pp)
    size <- function(x) 1.95*sqrt(x)
    dot(xx,yy,"#A3C7C6",ink,size(lev),21,.7)

    # Lead to the six case labels in increasing order of effective size.
    for(j in seq_along(idx)) {
      i <- idx[j]
      xx1 <- c(202,241,354,314,157,276)[j]
      rule(xx[i],yy[i],xx1,268,ink,.76)
      mark(xx1,278,focus[j],7.7,ink,TRUE,.5)
    }
    dot(xx[idx],yy[idx],sea,"white",size(lev[idx]),21,.65)
    rule(388,1,388,346)
    mark(404,42,"LHWR slope per 10 pp",8.6,muted)
    s <- summary128[order(summary128$lhwr77),]
    ux <- function(t) plane(t,1,128,450,712)
    uy <- function(t) plane(t,-.055,.024,292,63)
    stopifnot(all(s$lhwr77+s$se_lhwr<.024),all(s$lhwr77-s$se_lhwr>-.055))
    t <- seq(-.05,.02,.01)
    for(w in t) rule(448,uy(w),714,uy(w),gridcol,.8)
    mark(437,uy(t),c("-.05","-.04","-.03","-.02","-.01","0",".01",".02"),8.3,ink,FALSE,1)
    cols <- ifelse(s$original_30,rust,sea)
    xt <- ux(seq_len(n))
    rule(xt,uy(s$lhwr77-s$se_lhwr),xt,uy(s$lhwr77+s$se_lhwr),
         ifelse(s$original_30,"#E1A47C","#8AC3BD"),1.35)
    rule(448,uy(0),714,uy(0),ink,1.05,2)
    dot(xt,uy(s$lhwr77),cols,cols,.36,21,.32)
    rule(447,63,447,292,ink)
    axis_x(ux(c(1,32,64,96,128)),292,c(1,32,64,96,128))
    mark(581,330,"Economies ranked by LHWR slope",9,ink,TRUE,.5)
    boxfill(3,351,717,383,paper)
    mark(13,367,"Own leverage",8.5,ink,TRUE)
    for(j in 1:3) {
      h <- c(.10,.30,.60)[j]; xx0 <- 120+61*(j-1)
      dot(xx0,367,"#A3C7C6",ink,size(h))
      mark(xx0+14,367,sprintf("%.1f",h),8.5)
    }
    rule(316,357,316,377,sea,1.4)
    dot(316,367,sea,"white",.97)
    mark(332,367,"Estimate and one SE",8.5)
    dot(487,367,sea,sea,.73)
    mark(499,367,paste(sum(s$lhwr77 < 0),"negative"),8.5,sea,TRUE)
    dot(608,367,rust,rust,.73)
    mark(620,367,paste(sum(s$lhwr77 > 0),"positive"),8.5,rust,TRUE)
  }
  agreement <- function() {
    for(j in 1:2) {
      start <- if(j==1)0 else 366
      title <- if(j==1)"Tangent-plane" else "GWR"
      heading(start+4,14,LETTERS[j],if(j==1)"LHWR vs. tangent plane" else "LHWR vs. GWR")
      v <- if(j==1) obs$tangent_per_10pp else obs$gwr_per_10pp
      u <- obs$lhwr_per_10pp
      dif <- sign(u)!=sign(v)
      mark(start+344,14,paste(sum(dif),"sign disagreements"),8.4,rust,TRUE,1)
      mark(start+7,44,paste(title,"slope"),8.7,muted)
      x <- function(t) plane(t,-.055,.015,start+49,start+336)
      y <- function(t) plane(t,-.055,.015,351,64)
      boxfill(x(-.055),y(.015),x(.015),y(-.055),"#F5F8F9")
      boxfill(x(0),y(-.055),x(.015),y(0),sand)
      boxfill(x(-.055),y(0),x(0),y(.015),sand)
      at <- seq(-.05,.01,.01)
      labs <- c("-.05","-.04","-.03","-.02","-.01","0",".01")
      for(k in seq_along(at)) {
        t <- at[k]; col <- if(k==6)ink else "#D7E0E3"
        rule(x(t),64,x(t),351,col,.65)
        rule(x(-.055),y(t),x(.015),y(t),col,.65)
        mark(start+41,y(t),labs[k],8,ink,FALSE,1)
      }
      rule(x(-.055),y(-.055),x(.015),y(.015),"#475965",1,2)
      rule(x(-.055),64,x(-.055),351,"black",.9)
      axis_x(x(at),351,labs,8.2)
      mark(start+193,391,"LHWR slope",9.2,ink,TRUE,.5)
      dot(x(u[!dif]),y(v[!dif]),"#65AAA4",ink,.74,21,.60)
      dot(x(u[dif]),y(v[dif]),"#DD6F3B","#832D16",.96,23,.65)
      # One example in each plot retains its observed location.
      k <- match(if(j==1)"USA" else "OMN",iso)
      if(j==1)leader(x(u[k]),y(v[k]),x(.006),y(-.012),"USA",rust)
      if(j==2) {
        rule(x(u[k]),y(v[k]),x(.011),y(-.046),rust,.9)
        mark(x(.011),y(-.0495),"Oman",8.2,rust,TRUE,.5)
      }
      dot(x(u[k]),y(v[k]),rust,"white",1.08,23,.8)
    }
    rule(359,3,359,392)
    boxfill(4,410,716,441,paper)
    dot(30,425,"#65AAA4",ink,.85);mark(43,425,"Same sign",8.7)
    dot(167,425,"#DD6F3B",rust,1,23);mark(180,425,"Opposite signs",8.7)
    rule(323,425,357,425,muted,1,2);mark(367,425,"Equal slopes",8.7)
    mark(703,425,"128 economies per panel",8.5,muted,FALSE,1)
  }

  paired_plot <- function() {
    f <- subset(obs,lhwr_per_10pp>0)
    f <- f[order(-f$lhwr_per_10pp,f$country),]
    stopifnot(nrow(f)==30,identical(f$iso3,cases$iso3))
    xx <- function(z)plane(z,-.055,.015,151,335)
    gx <- function(z)plane(z,0,.069,367,513)
    rx <- function(z)plane(z,0,85,553,710)
    heading(4,14,"A","Slopes for the renewable share")
    heading(354,14,"B","Paired difference")
    heading(540,14,"C","Renewable share")
    mark(5,43,"Economy",9.6,muted,TRUE)
    dot(165,43,"white",rust,.91,22,1.5);mark(177,43,"GWR",9.3,rust,TRUE)
    dot(253,43,sea,"white",1);mark(265,43,"LHWR",9.3,sea,TRUE)
    mark(438,43,"LHWR minus GWR",9.3,muted,FALSE,.5)
    # The key follows the upper and lower marks within each country row.
    rule(545,36,573,36,sea,1.8);dot(559,36,sea,sea,.64)
    mark(583,36,"LHWR",9.1,sea,TRUE)
    rule(545,52,573,52,rust,1.5);dot(559,52,"white",rust,.69,22,1.1)
    mark(583,52,"GWR",9.1,rust,TRUE)
    mark(680,36,"Median",8.6,muted,FALSE,.5)
    mark(680,52,"and IQR",8.6,muted,FALSE,.5)
    yy <- 74+21*(0:29)
    for(j in 1:30) {
      v <- yy[j]
      bg <- if(cases$lhwr84[j]>0) "#DFEEED" else if(j%%2) "#F1F5F7" else "white"
      boxfill(2,v-10.5,718,v+10.5,bg)
      if (cases$lhwr84[j]>0) boxfill(2,v-10.5,5,v+10.5,sea)
    }
    for(t in c(-.05,-.03,-.01,0,.01)) rule(xx(t),61,xx(t),692,if(t==0) ink else gridcol,.78,if(t==0)2 else 1)
    for(t in seq(0,.06,.02))rule(gx(t),61,gx(t),692,gridcol,.7)
    for(t in seq(0,80,20))rule(rx(t),61,rx(t),692,gridcol,.7)
    rule(348,59,348,696,"#ADC1C6",.8)
    rule(531,59,531,696,"#ADC1C6",.8)
    for(j in 1:30) {
      z <- f[j,]; v <- yy[j]
      nm <- switch(z$iso3, "EGY"="Egypt", "BIH"="Bosnia & Herzegovina", z$country)
      mark(10,v,nm,9.45,ink,cases$lhwr84[j]>0)
      rule(xx(z$gwr_per_10pp),v,xx(z$lhwr_per_10pp),v,"#7D949E",1.1)
      dot(xx(z$gwr_per_10pp),v,"white",rust,.79,22,1.2)
      dot(xx(z$lhwr_per_10pp),v,sea,"white",.86)
      dv <- z$lhwr_per_10pp-z$gwr_per_10pp
      stopifnot(dv>0,dv<.069)
      se <- contrast_rows(z$iso3,"geographic")$paired_se
      stopifnot(dv-max(se)>0,dv+max(se)<.069)
      rule(gx(dv-max(se)),v,gx(dv+max(se)),v,ink,1.15)
      ends <- gx(dv+c(-1,1)*max(se))
      rule(ends,v-2.7,ends,v+2.7,ink,1)
      rule(gx(dv-min(se)),v,gx(dv+min(se)),v,ink,2.8)
      dot(gx(dv),v,ink,"white",.85,23)
      rule(rx(z$lhwr_q25_pct),v-3.9,rx(z$lhwr_q75_pct),v-3.9,sea,1.6)
      rule(rx(z$gwr_q25_pct),v+3.9,rx(z$gwr_q75_pct),v+3.9,rust,1.4)
      dot(rx(z$lhwr_median_pct),v-3.9,sea,sea,.62)
      dot(rx(z$gwr_median_pct),v+3.9,"white",rust,.66,22,1)
    }
    axis_x(xx(c(-.05,-.03,-.01,0,.01)),694,c("-.05","-.03","-.01","0",".01"),9)
    axis_x(gx(seq(0,.06,.02)),694,c("0",".02",".04",".06"),9)
    axis_x(rx(seq(0,80,20)),694,seq(0,80,20),9)
    mark(243,731,"Slope per 10 pp",9.4,ink,TRUE,.5)
    mark(438,731,"Difference per 10 pp",9.4,ink,TRUE,.5)
    mark(632,731,"Renewable share (%)",9.4,ink,TRUE,.5)
    boxfill(3,747,717,779,paper)
    boxfill(11,755,31,771,"#DFEEED","#8CAFAF");boxfill(11,755,14,771,sea)
    mark(39,763,"Positive LHWR slope at k = 84",9,sea,TRUE)
    rule(269,763,316,763,ink,2.8);dot(292.5,763,ink,"white",.85,23)
    mark(326,763,"One SE, smallest scale",9)
    rule(498,763,552,763,ink,1.1);rule(c(498,552),760,c(498,552),766,ink,1)
    dot(525,763,ink,"white",.85,23)
    mark(562,763,"One SE, largest scale",9)
  }
  heat_plot <- function() {
    comp <- summaries
    z <- comp$rank_counts
    nr <- sum(comp$country_gaps$higher_all_16)
    xx <- 169 + (seq_len(nrow(z))-1)*33.8
    selected <- xx[z$k == 77]
    mark_col <- function(top, bottom, fill, border=NA) {
      boxfill(selected-16.9,top,selected+16.9,bottom,fill,border,1.3)
    }
    # The two lines count countries separately at each rank. The dashed
    # reference counts the intersection of the sets on the upper line.
    heading(4,14,"A","All 128 economies")
    mark(715,14,"GWR fixed at k = 71",9.7,ink,TRUE,1)
    sy <- function(v) plane(v,0,128,188,54)
    mark_col(32,230,mint)
    for (v in c(0,32,64,96,128)) {
      rule(152,sy(v),694,sy(v),gridcol,.7)
      mark(141,sy(v),v,8.5,muted,FALSE,1)
    }
    rule(152,sy(nr),694,sy(nr),purple,1.25,2)
    mark(8,sy(nr)-12,nr,21,purple,TRUE)
    mark(8,sy(nr)+9,"above GWR at",9,purple,TRUE)
    mark(8,sy(nr)+23,"all 16 ranks",9,purple,TRUE)
    mark(8,52,"Economies",9,ink,TRUE)
    lines(xx,sy(z$higher),col=sea,lwd=2.1)
    dot(xx,sy(z$higher),sea,"white",1.03,21,.85)
    boxfill(xx-11,sy(z$higher)-17,xx+11,sy(z$higher)-7,ifelse(xx==selected,mint,"white"))
    mark(xx,sy(z$higher)-12,z$higher,9.1,sea,TRUE,.5)
    lines(xx,sy(z$opposite),col=rust,lwd=1.9)
    dot(xx,sy(z$opposite),"white",rust,.92,22,1.4)
    boxfill(xx-8,sy(z$opposite)+7,xx+8,sy(z$opposite)+17,ifelse(xx==selected,mint,"white"))
    mark(xx,sy(z$opposite)+12,z$opposite,9.1,rust,TRUE,.5)
    dot(229,14,sea,"white",1.03,21,.85)
    mark(240,14,"LHWR slope above GWR",9.2,sea,TRUE)
    dot(422,14,"white",rust,.92,22,1.4)
    mark(434,14,"Opposite signs",9.2,rust,TRUE)
    mark(5,221,"LHWR neighbor rank k",8.1,ink,TRUE)
    mark(xx,221,z$k,9.1,ink,TRUE,.5)
    rule(4,234,713,234,gridcol,1)
    heading(4,253,"B","Bandwidth selection and positive LHWR slopes")
    g <- retention$delta_aicc
    yy <- function(v) plane(v,0,30,328,268)
    mark_col(267,337,mint)
    for (v in c(0,15,30)) {
      rule(152,yy(v),694,yy(v),gridcol,.7)
      mark(141,yy(v),v,8.4,muted,FALSE,1)
    }
    mark(5,290,"AICc above",9,ink,TRUE)
    mark(5,305,"the minimum",9,ink,TRUE)
    lines(xx,yy(g),col=ink,lwd=1.8)
    dot(xx,yy(g),"white",ink,.80,21,1.35)
    dot(selected,328,sea,"white",1.35,23)
    leader(selected,322,selected-15,279,"Selected k = 77",sea,1)
    leader(xx[z$k==84],yy(g[z$k==84])-4,xx[z$k==84]+16,288,
           sprintf("k = 84  (+%.2f)",g[z$k==84]),ink)
    for (j in 1:2) {
      y <- c(351,371)[j]
      boxfill(4,y-9.7,709,y+9.7,c(sand,paper)[j])
      mark(9,y,c("Positive among 30","Positive among 98")[j],8.7,ink,TRUE)
      mark(xx,y,if(j==1) z$retained else z$entrants,9,ink,TRUE,.5)
    }
    mark_col(341,381,NA,ink)
    mark(5,398,"LHWR neighbor rank k",8.1,ink,TRUE)
    mark(xx,398,z$k,9.1,ink,TRUE,.5)
    heading(4,425,"C","LHWR slopes for the 30 economies with opposite signs at k = 77")
    lim <- c(-.04,.04)
    for (j in seq_len(nrow(cases))) {
      site <- cases[j,]
      rows <- bands[bands$iso3==site$iso3,]
      rows <- rows[match(z$k,rows$k),]
      stopifnot(all(rows$k==z$k),all(abs(rows$slope)<lim[2]))
      y <- 453+(j-1)*14.35
      nm <- switch(site$iso3,"EGY"="Egypt","BIH"="Bosnia & Herzegovina",site$country)
      mark(5,y,nm,8.5,if(site$lhwr84>0)sea else ink,site$lhwr84>0)
      boxfill(xx-16.45,y-6.87,xx+16.45,y+6.87,ramp(rows$slope,lim))
      for (a in seq_along(xx)) {
        col <- if(abs(rows$slope[a])>.021) "white" else ink
        rule(xx[a]-3.5,y,xx[a]+3.5,y,col,1.28)
        if(rows$slope[a]>0)rule(xx[a],y-3.5,xx[a],y+3.5,col,1.28)
      }
    }
    mark_col(445,877,NA,ink)
    mark(xx,889,z$k,8.8,ink,TRUE,.5)
    mark(5,889,"LHWR neighbor rank k",8.1,ink,TRUE)
    key(167,675,902,lim,c("-.04","-.02","0","+.02","+.04"))
    mark(5,912,"Slope per 10 pp",8.8,ink,TRUE)
  }

  # Figure 1. Keep the typeset artwork inline so the CSV and this script suffice.
  oman <- match("OMN", iso)
  peer_names <- function(model) {
    code <- iso[match(peers$peer[peers$model == model], d$country)]
    labels <- c(ARE = "UAE", QAT = "Qatar", BHR = "Bahrain", EGY = "Egypt", MYS = "Malaysia")
    stopifnot(length(code) == 3L, all(code %in% names(labels)))
    paste(labels[code], collapse = ", ")
  }
  oman_row <- function(model, prefix) {
    q <- unlist(obs[oman, paste0(prefix, c("_q25_pct", "_median_pct", "_q75_pct"))])
    slope <- obs[[paste0(prefix, "_per_10pp")]][oman]
    sprintf("{%s}/%g/%g/%g/{%+.4f}", peer_names(model), q[1], q[2], q[3], slope)
  }
  typeset_workflow <- function() {
    if (any(!nzchar(Sys.which(c("pdflatex", "pdftops", "kpsewhich"))))) return(FALSE)
    for (sty in c("lmodern.sty", "tikz.sty", "geometry.sty", "pgflibraryarrows.meta.code.tex")) {
      if (system2("kpsewhich", sty, stdout = FALSE, stderr = FALSE) != 0L) return(FALSE)
    }
    tex <- r"---(\documentclass{article}
\usepackage[T1]{fontenc}
\usepackage{lmodern,tikz}
\usepackage[paperwidth=156mm,paperheight=137mm,margin=0mm]{geometry}
\usetikzlibrary{arrows.meta}
\definecolor{ink}{HTML}{183D51}
\definecolor{sea}{HTML}{00695F}
\definecolor{ochre}{HTML}{904522}
\definecolor{plane}{HTML}{67477A}
\definecolor{mute}{HTML}{415565}
\definecolor{paper}{HTML}{EFF4F7}
\definecolor{mint}{HTML}{EBF5F1}
\definecolor{sand}{HTML}{FCF3E7}
\definecolor{lilac}{HTML}{F3EFF7}
\pagestyle{empty}
\begin{document}
\noindent\begin{tikzpicture}[remember picture,overlay,shift={(current page.north west)},x=1mm,y=-1mm,
every node/.style={inner sep=0pt,outer sep=0pt,text=ink,font=\sffamily\fontsize{8.5}{10.5}\selectfont},
hd/.style={font=\sffamily\bfseries\fontsize{10.5}{11.6}\selectfont,text=white,anchor=west},
lab/.style={font=\sffamily\bfseries\fontsize{9.1}{10.5}\selectfont},
sub/.style={font=\sffamily\fontsize{7.8}{9.4}\selectfont,text=mute},
flow/.style={-Latex,line width=.48pt,draw=mute},line cap=round,line join=round]
\fill[ink] (0,0) rectangle (156,9);
\node[hd] at (3,4.5) {A\quad How energy profiles define peers};
% Energy-system silhouettes, drawn in TikZ.
\definecolor{aqua}{HTML}{8DD1C4}
\definecolor{sun}{HTML}{FFC66C}
\fill[sun] (104,4.5) circle (1.45mm);
\foreach \u in {0,45,...,315}{\draw[sun,thin] (104,4.5)++(\u:2mm) -- ++(\u:.65mm);}
\fill[aqua] (96,9) -- (102,7.2)--(109,8)--(121,6.8)--(132,8.1)--(141,7.3)--(141,9)--cycle;
\foreach \x/\y/\h in {111/3.8/2.9,118/4.6/2.1,124/3.4/2.65}{
  \draw[white,line width=.62pt] (\x,\y)--(\x,7.6);
  \foreach \u in {90,210,330}{
    \draw[white,line width=.68pt] (\x,\y)--++(\u:\h mm);}
  \fill[sun] (\x,\y) circle (.44mm);}
\foreach \x in {129,134}{
 \filldraw[draw=white,fill=sea,line width=.34pt] (\x,7.2)--++(1.1,-3)--++(4,0)--++(-1.1,3)--cycle;
 \draw[white,line width=.3pt] (\x+.55,5.7)--++(4,0) (\x+2,7.2)--++(1.1,-3);}
\node[anchor=east,text=white] at (153,4.5) {2021};
\fill[paper] (0,10) rectangle (156,23);
\foreach \xx/\nn/\what in {12/164/initial economies,60/36/incomplete records,107/128/complete records}{
\node[font=\sffamily\bfseries\fontsize{12}{13}\selectfont,anchor=east] at (\xx,16.5){\nn};
\node[anchor=west] at (\xx+1.7,16.5){\what};}
\node[font=\Large] at (48,16.5){$-$};
\node[font=\Large] at (93.7,16.5){$=$};
\node[anchor=west,lab] at (2,27) {Outcome};
\node[anchor=west] at (29,27) {Territorial CO$_2$ per unit of GDP};
\node[anchor=west,lab] at (2,32) {Regressors};
\node[anchor=west] at (29,32) {Renewable share, primary energy intensity, GDP per capita and industry share};
\draw[mute,thin] (16,39) -- (16,36.2) -- (114.5,36.2) -- (114.5,39);
\draw[flow] (16,36.2)--(16,40);
\draw[flow] (52,36.2)--(52,40);
\draw[flow] (114.5,36.2)--(114.5,40);
\draw[mute,thin] (78,34.5)--(78,36.2);
\fill[paper] (0,40) rectangle (32,77);
\fill[sand] (33,40) rectangle (71,77);
\fill[mint] (72,40) rectangle (156,57);
\fill[mint] (72,58) rectangle (113.5,77);
\fill[lilac] (114.5,58) rectangle (156,77);
\node[lab] at (16,44.5) {Global sample};
\node[lab,text=ochre] at (52,44.5) {Location};
\node[lab,text=sea] at (114,44.1) {Energy profile};
% A fuel drop and an incoming shipment identify the two distance coordinates.
\fill[sea] (81,42.5) .. controls (79.7,45.1) and (77.6,46.6) .. (77.6,48.9)
  arc(180:360:3.4mm) .. controls (84.4,46.6) and (82.3,45.1) .. (81,42.5);
\draw[white,line width=.65pt] (79,48.8) .. controls (79,50.1) and (80,50.7)..(81,50.7);
\fill[sea] (142,48)--(153,48)--(151.3,50.4)--(143.5,50.4)--cycle;
\draw[sea,line width=.55pt] (143.8,48) rectangle (146.4,45.3) (143.8,45.3)--(143.8,43.7)
(147.3,48) rectangle (149.4,46) (149.8,48) rectangle (151.9,46);
\draw[sea,thin] (142,51.4)--(144,51)--(146,51.4)--(148,51)--(150,51.4)--(152,51);
\draw[-Latex,sea,semithick] (152,43.5)--(147.6,43.5);
\node at (114,49.2) {FOSSIL and EIMP define profile distances};
\node[sub] at (114,54) {Both shares standardized over 128 economies};
% Schematic equal weights and geographic coordinates.
\foreach \x in {10,14,18,22}{\draw[ink,line width=1.6pt] (\x,56)--(\x,50);}
\draw[ink] (7.6,56.5)--(24.4,56.5);
\draw[ochre] (52,52.8) circle (4.6mm) (52,52.8) ellipse (2.25mm and 4.6mm) (47.4,52.8)--(56.6,52.8);
\fill[ochre] (54,51) circle (.9mm) (50,54.6) circle (.75mm);
\node[lab] at (16,61.8) {OLS};
\node[lab,text=ochre] at (52,61.8) {GWR};
\node[lab,text=sea] at (92.75,61.8) {LHWR};
\node[lab,text=plane] at (135.25,61.8) {Tangent plane};
\node at (16,67.6) {Equal weights};
\node at (52,67.6) {Surface distance};
\node at (92.75,67.6) {Hyperbolic distance};
\node at (135.25,67.6) {Euclidean distance};
\node[sub] at (16,73) {Common slopes};
\node[sub] at (52,73) {Selected $k=@GWR_K@$};
\node[sub] at (92.75,73) {Selected $k=@LHWR_K@$};
\node[sub] at (135.25,73) {Selected $k=@PLANE_K@$};
\draw[flow] (92.75,55.8)--(92.75,59.3);
\draw[flow] (135.25,55.8)--(135.25,59.3);
\draw[mute,thin] (52,78)--(52,79.5)--(135.25,79.5)--(135.25,78);
\draw[flow] (92.75,78)--(92.75,81.4);
\fill[paper] (0,81.5) rectangle (156,94);
\node[lab,anchor=west] at (2,85.1) {Local fits};
\node[anchor=west] at (23,85.1) {Apply bisquare weights and screen 20 bandwidths for each model.};
\node[anchor=west] at (23,90.3) {Select by AICc. Compare paired slopes across bandwidths for 128 economies.};
\fill[ink] (0,96) rectangle (156,105);
\node[hd] at (3,100.5) {B\quad Two benchmarks for Oman};
\node[anchor=east,text=white] at (153,100.5) {Observed renewable share \ @SHARE@\%};
\node[sub,anchor=west] at (2,109) {Model};
\node[sub,anchor=west] at (22,109) {Top three external peers};
\node[sub] at (97,109) {Renewable share (\%)};
\node[sub,anchor=east] at (154,109) {Slope per 10 pp};
% Weighted quartiles and medians, with the focal country included.
\foreach \yy/\method/\col/\bg/\peers/\lo/\midval/\hi/\slope in
{116/GWR/ochre/sand/@GWR_ROW@,
125/LHWR/sea/mint/@LHWR_ROW@}{
\fill[\bg] (0,\yy-4.1) rectangle (156,\yy+4.1);
\node[anchor=west,lab,text=\col] at (2,\yy) {\method};
\node[anchor=west] at (22,\yy) {\peers};
\draw[\col,line width=1.05pt] ({73+1.2*\lo},\yy)--({73+1.2*\hi},\yy);
\foreach \p in {\lo,\hi}{\draw[\col,line width=.8pt] ({73+1.2*\p},\yy-1.1)--({73+1.2*\p},\yy+1.1);}
\filldraw[fill=\col,draw=white,line width=.4pt] ({73+1.2*\midval},\yy) circle (1.25mm);
\node[anchor=east,text=\col,font=\fontsize{10.5}{11}\selectfont] at (153,\yy) {$\slope$};}
\draw[mute,thin] (73,130.4)--(121,130.4);
\foreach \p in {0,10,20,30,40}{
\draw[mute,thin] ({73+1.2*\p},130.4)--({73+1.2*\p},131.6);
\node[sub] at ({73+1.2*\p},134) {\p};}
\node[sub,anchor=west] at (2,134) {UAE = United Arab Emirates};
\end{tikzpicture}
\end{document})---"
    values <- c(GWR_K = unname(opt["geographic"]), LHWR_K = unname(opt["lorentz"]),
                PLANE_K = unname(opt["tangent"]), SHARE = sprintf("%.1f", d$renewable[oman]),
                GWR_ROW = oman_row("geographic", "gwr"), LHWR_ROW = oman_row("lorentz", "lhwr"))
    for (key in names(values)) tex <- sub(paste0("@", key, "@"), values[[key]], tex, fixed = TRUE)
    target <- file.path(normalizePath(work), "Figure_01.eps")
    tmp <- tempfile("workflow-")
    stopifnot(dir.create(tmp))
    old <- setwd(tmp)
    on.exit(setwd(old))
    writeLines(tex, "workflow.tex")
    # Two passes resolve the absolute TikZ page anchors.
    for (pass in 1:2) {
      args <- c("-no-shell-escape", "-interaction=batchmode", "-halt-on-error", "workflow.tex")
      if (system2("pdflatex", args, stdout = FALSE, stderr = FALSE) != 0L) return(FALSE)
    }
    if (system2("pdftops", c("-eps", "-level3", "workflow.pdf", "workflow.eps")) != 0L)
      return(FALSE)
    isTRUE(file.size("workflow.eps") > 0) && file.copy("workflow.eps", target)
  }

  # Portable base R layout for systems without the optional typesetting tools.
  workflow <- function() {
    heading(4, 16, "A", "How energy profiles define peers")
    band <- function(y, title, detail, fill) {
      boxfill(4, y, 716, y + 62, fill)
      mark(360, y + 21, title, 11, ink, TRUE, .5)
      mark(360, y + 43, detail, 9.5, ink, FALSE, .5)
    }
    band(43, sprintf("2021      164 initial economies  -  36 incomplete records  =  %d complete records", n),
         "Outcome: territorial carbon dioxide emissions per 2011 international dollar of GDP", paper)
    band(118, "Four common regressors",
         "Renewable share, primary energy intensity, GDP per capita and industry share", mint)
    methods <- c("OLS", "geographic", "lorentz", "tangent")
    for (j in seq_along(methods)) {
      x <- 4 + 179 * (j - 1)
      col <- c(ink, rust, sea, purple)[j]
      boxfill(x, 210, x + 174, 295, c(paper, sand, mint, "#EFEAF5")[j])
      mark(x + 87, 228, c("OLS", "GWR", "LHWR", "Tangent plane")[j], 11, col, TRUE, .5)
      mark(x + 87, 252, c("Equal weights", "Surface distance", "Hyperbolic distance",
                         "Euclidean distance")[j], 9.1, ink, FALSE, .5)
      label <- if (j == 1) "Common slopes" else sprintf("Selected k = %d", opt[methods[j]])
      mark(x + 87, 277, label, 9, col, TRUE, .5)
    }
    mark(360, 195, "FOSSIL and EIMP define profile distances. Both shares are standardized over 128 economies.",
         8.5, sea, TRUE, .5)
    band(309, "Local fits: apply bisquare weights and screen 20 bandwidths for each model.",
         "Select by AICc. Compare paired slopes across bandwidths for 128 economies.", paper)
    heading(4, 409, "B", "Two benchmarks for Oman")
    i <- match("OMN", iso)
    mark(714, 409, sprintf("Observed renewable share: %.1f%%", d$renewable[i]), 9, ink, FALSE, 1)
    mark(12, 443, "Model", 9, muted, TRUE)
    mark(95, 443, "Top three external peers", 9, muted, TRUE)
    mark(460, 443, "Renewable share (%)", 9, muted, TRUE, .5)
    mark(708, 443, "Slope per 10 pp", 9, muted, TRUE, 1)
    for (j in 1:2) {
      y <- 482 + 50 * (j - 1)
      prefix <- c("gwr", "lhwr")[j]
      col <- c(rust, sea)[j]
      model <- c("geographic", "lorentz")[j]
      q <- unlist(obs[i, paste0(prefix, c("_q25_pct", "_median_pct", "_q75_pct"))])
      x <- 340 + 6*q
      boxfill(4, y - 21, 716, y + 21, c(sand, mint)[j])
      mark(12, y, toupper(prefix), 10, col, TRUE)
      mark(95, y, peer_names(model), 10)
      rule(x[1], y, x[3], y, col, 2)
      rule(x[c(1,3)], y-6, x[c(1,3)], y+6, col, 1)
      dot(x[2], y, col, "white", 1.2)
      mark(708, y, sprintf("%+.4f", obs[[paste0(prefix, "_per_10pp")]][i]), 11, col, TRUE, 1)
    }
    axis_x(seq(340, 580, 60), 564, seq(0, 40, 10))
    mark(5, 575, "UAE = United Arab Emirates", 8.2, muted)
    mark(5, 609, "Peer rankings exclude Oman. Weighted quartiles and medians include Oman.", 9, ink)
  }
  if (!typeset_workflow()) {
    message("Using the base R workflow diagram for Figure 1.")
    eps(1, 628, workflow)
  }
  eps(2, 507, atlas)
  eps(3, 670, fields)
  eps(4, 388, support_plot)
  eps(5, 446, agreement)
  eps(6, 784, paired_plot)
  eps(7, 934, heat_plot)
}

# Entries in the coefficient files are per unit. The slope summaries and
# paired comparisons use the increments printed in the paper.
tables_for_paper <- function(d, results, diag_info, summaries) {
  b <- results$beta
  loc <- diag_info$local_checks
  moran <- diag_info$residual_structure
  methods <- c("OLS", "geographic", "tangent", "lorentz")
  fit <- results$models[match(methods, results$models$model), ]
  sl <- do.call(rbind, lapply(slopes, function(term) {
    inc <- unname(increments[term])
    x <- inc * b$lorentz[, term]
    data.frame(term, increment = inc, ols = inc * b$OLS[term],
               q25 = quantile(x, .25), median = median(x), q75 = quantile(x, .75),
               tangent_median = inc * median(b$tangent[, term]),
               geographic_median = inc * median(b$geographic[, term]))
  }))
  dg <- do.call(rbind, lapply(methods, function(m) {
    z <- loc[loc$model == m, ]
    r <- moran[moran$model == m, ]
    data.frame(model = m, min_neff = min(z$neff), max_neff = max(z$neff),
               max_vif = max(z$max_vif), max_leverage = max(z$leverage),
               I_profile = r$I_profile, I_geographic = r$I_geographic)
  }))
  cases <- summaries$country[match(focus, d$iso3),
    c("iso3", "lhwr_minus_gwr", "se_diff_gwr_min", "se_diff_gwr_max", "lhwr_minus_tangent",
      "se_diff_tangent_min", "se_diff_tangent_max", "max_external_gwr")]
  list(table_2 = fit, table_3 = sl, table_4 = dg, table_5 = summaries$groups[2:3, ], table_6 = cases)
}

save_study <- function(out, figures, d, design, results, diag_info, unc, summaries) {
  if (file.exists(out)) stop("Choose a new output directory.")
  work <- tempfile(pattern = "pending-", tmpdir = dirname(out))
  stopifnot(dir.create(work))
  tables <- c(list(models = results$models, fits = results$pred, bandwidth_grid = results$grid,
                   ols_coefficients = data.frame(term = names(results$beta$OLS), estimate = results$beta$OLS)),
              diag_info, unc, summaries, tables_for_paper(d, results, diag_info, summaries))
  for (m in geo) {
    tables[[paste0(m, "_support")]] <- results$support[[m]]
    tables[[paste0(m, "_coefficients")]] <- data.frame(country = d$country, results$beta[[m]], check.names = FALSE)
  }
  for (name in names(tables)) {
    tab <- tables[[name]]
    if (name == "bandwidth_grid") {
      stopifnot(all(is.na(tab$AICc) == (tab$failed_sites > 0)))
    } else if (name %in% c("models", "table_2")) {
      stopifnot(all(is.na(tab$k) == (tab$model == "OLS")))
    } else stopifnot(!anyNA(tab))
    stopifnot(all(vapply(tab, function(z) !is.numeric(z) || all(is.finite(z) | is.na(z)), TRUE)))
    write.table(tab, file.path(work, paste0(name, ".tsv")), row.names = FALSE,
                sep = "\t", fileEncoding = "UTF-8", na = "NA")
  }
  if (figures) draw_figures(work, d, design, results, diag_info, unc, summaries)
  files <- list.files(work)
  stopifnot(length(files) == length(tables) + 7L * figures, all(file.size(file.path(work, files)) > 0))
  hashes <- vapply(file.path(work, files), digest::digest, "", algo = "sha256", file = TRUE)
  writeLines(paste(hashes, files, sep = "  "), file.path(work, "SHA256SUMS"))
  stopifnot(!file.exists(out), file.rename(work, out))
  print(results$models, row.names = FALSE, digits = 6)
  print(summaries$groups[, 1:6], row.names = FALSE, digits = 5)
  message("LHWR slope above GWR at every eligible rank: ", nrow(summaries$higher_all_75), " of ", nrow(d))
  message("Verified ", length(files), " output files. Checksums are in SHA256SUMS.")
}

main <- function(script, args) {
  figures <- "--figures" %in% args
  check_only <- "--check" %in% args
  args <- args[!args %in% c("--figures", "--check")]
  if (length(args) > 1L || any(startsWith(args, "--")))
    stop("Usage: Rscript run.R [new_output_directory] [--check] [--figures]")
  out <- if (length(args)) args[1] else "results"
  out <- sub("/+$", "", out)
  if (!nzchar(out)) stop("Specify a directory name.")
  if (!check_only && (file.exists(out) || !dir.exists(dirname(out))))
    stop("Choose a new output directory with an existing parent.")
  packages <- c("LHWL", "GWmodel", "sp", "digest", if (figures) "maps")
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "))
  versions <- vapply(packages, function(pkg) as.character(utils::packageVersion(pkg)), "")
  message(paste(packages, versions, collapse = " | "))
  if (!versions[["LHWL"]] %in% c("0.3.0", "0.3.1"))
    warning("Untested LHWL version. The reference analysis used 0.3.0.")
  # Some Rscript builds escape spaces in --file.
  if (!file.exists(script)) script <- gsub("~+~", " ", script, fixed = TRUE)
  folder <- dirname(normalizePath(script, mustWork = TRUE))
  d <- read_energy(file.path(folder, "energy_2021.csv"))
  design <- make_design(d)
  distances <- distance_matrices(d, design)
  stopifnot(length(grid_k(nrow(d))) == 20L, all(focus %in% d$iso3))
  if (check_only) {
    message("Verified 128 observations, design, three distance matrices and bandwidth grid. No estimation.")
    return(invisible(NULL))
  }
  message("Fitting OLS, LHWR, tangent-plane regression and GWR.")
  results <- fit_models(d, design, distances)
  info <- diagnostics(d, design, distances, results)
  message("Checking paired uncertainty and bandwidth sensitivity.")
  unc <- uncertainty(d, design, distances, results, info)
  summaries <- country_results(d, results, info, unc)
  save_study(out, figures, d, design, results, info, unc, summaries)
}

# Locate the adjacent CSV independently of the caller's working directory.
if (sys.nframe() == 0L) {
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]
  main(sub("^--file=", "", file_arg), commandArgs(TRUE))
} else if (!is.null(sys.frame(1)$ofile)) {
  main(sys.frame(1)$ofile, character())
}
