# Negative binomial mixed model test (nb_mixed) for within-cell-type differential expression.
#
# A perturbation-vs-control test for one cell type, run on that cell type's cells (raw UMI counts, size factors,
# embryo of origin). Expression varies for three reasons that scale differently, and the test models each:
#
#   per cell, normalized x_i = y_i / s_i around its embryo's mean m_j:   Var(x_i | m_j) = m_j / s_i + phi_c m_j^2
#   per embryo, m_j = mu_group * eta_j:                                 Var(eta_j)     = phi_e
#
# This is a negative binomial mixed model (cell-level overdispersion phi_c within an embryo-level random effect phi_e, as
# in NEBULA, He et al. 2021, doi:10.1038/s42003-021-02146-6), fit by moments rather than by likelihood.
#
# Sequencing depth (s_i) only reduces the first (shot) term, more cells average down the second (cell-to-cell), and
# more embryos the third (embryo-to-embryo). phi_c and phi_e are moment estimates per gene, shrunk with ashr toward a
# trend in mean expression (20 quantile bins; a bin is used only when its delete-one-embryo jackknife SE is at most its
# estimate). phi_e is precision-weighted and each embryo's own shot noise is removed before it is estimated.
#
# Each group's mean is an inverse-variance weighted mean of embryo means: cells weighted by s_i / (1 + phi_c mu s_i)
# (depth buys weight only until cell-to-cell variance dominates), embryos by 1 / their variance from all three sources.
# The group with fewer cells is scored as an effective count (scaled so its shot variance equals its mean) against the pooled
# mean, using a negative binomial when the variance exceeds the mean and a binomial otherwise (continuous tails via the
# incomplete beta), two-sided mid-p. Finally, the embryo pushing hardest toward the effect in the smaller group and the
# one pushing hardest against it in the larger group are each tested against the rest of their own group; a gene whose
# candidate is an outlier (one-sided tail p < 0.01 / embryos in that group, or every other embryo has no UMIs) takes the
# larger p-value obtained without that embryo.
#
# nb_mixed_batch_test() (end of this file) adds a collection batch term.
#
# Self-contained (base R + Matrix + ashr) so pipelines can sys.source() this file without installing this branch of
# platt. Ported unchanged in arithmetic from the 2026-12-07 evaluation code.
# Requires at least 2 embryos in each group.

.nbm_trend_fit <- function(num, den, lmu, nb = 20, numj = NULL, denj = NULL) {
  # Pooled moment ratio num / den in nb quantile bins of log mean, linearly interpolated. numj / denj (genes x embryos
  # contributions): a bin is used only if its delete-one-embryo jackknife SE <= its estimate; undetermined bins (the
  # lowest counts, where the denominator is ~0) take the nearest determined bin's value.
  ok <- is.finite(lmu) & is.finite(num) & is.finite(den)
  glob <- function() rep(max(0, sum(num[ok]) / sum(den[ok])), length(lmu))
  br <- unique(stats::quantile(lmu[ok], seq(0, 1, length.out = nb + 1)))
  if (length(br) < 3) return(glob())
  b <- cut(lmu, br, include.lowest = TRUE)
  pooled <- tapply(num[ok], b[ok], sum) / tapply(den[ok], b[ok], sum); ctr <- tapply(lmu[ok], b[ok], stats::median)
  okb <- is.finite(pooled) & is.finite(ctr)
  if (!is.null(numj)) {
    bi <- as.integer(b); kg <- ok & !is.na(bi)
    Nb <- rowsum(numj[kg, , drop = FALSE], bi[kg]); Db <- rowsum(denj[kg, , drop = FALSE], bi[kg])
    th <- (rowSums(Nb) - Nb) / (rowSums(Db) - Db); th[!is.finite(th)] <- NA; Jn <- ncol(Nb)
    se <- sqrt((Jn - 1) / Jn * rowSums((th - rowMeans(th, na.rm = TRUE))^2, na.rm = TRUE)); est <- rowSums(Nb) / rowSums(Db)
    det <- rep(FALSE, nlevels(b)); det[as.integer(rownames(Nb))] <- is.finite(est) & is.finite(se) & est > 0 & se <= est
    okb <- okb & det
  }
  if (sum(okb) == 1) return(rep(max(0, pooled[okb]), length(lmu)))
  if (sum(okb) < 1) return(glob())
  pmax(stats::approx(ctr[okb], pmax(pooled[okb], 0), xout = lmu, rule = 2)$y, 0)
}

.nbm_nb2_mid <- function(Te, M, Vc) suppressWarnings({
  # Two-sided mid-p of an effective count Te against mean M and variance Vc: negative binomial when Vc > M, binomial
  # with matching moments otherwise; continuous extension through the incomplete beta.
  isnb <- Vc > M
  r <- M^2 / (Vc - M); pr <- r / (r + M); pib <- 1 - Vc / M; nb_ <- pmax(M / pib, Te + 1)
  le <- ifelse(isnb, stats::pbeta(pr, r, Te + 1), stats::pbeta(1 - pib, nb_ - Te, Te + 1))
  lt <- ifelse(Te <= 0, 0, ifelse(isnb, stats::pbeta(pr, r, Te), stats::pbeta(1 - pib, nb_ - Te + 1, Te)))
  m <- (le + lt) / 2; p <- pmin(1, 2 * pmin(m, 1 - m)); p[!is.finite(p)] <- 1; p })

.nbm_jack <- function(num_j, den_j) {
  # Delete-one-embryo jackknife of a ratio of sums; columns = contributing embryos.
  Nt <- rowSums(num_j); Dt <- rowSums(den_j); th <- (Nt - num_j) / (Dt - den_j); Jn <- ncol(num_j)
  th[!is.finite(th)] <- NA
  list(est = Nt / Dt, se = sqrt((Jn - 1) / Jn * rowSums((th - rowMeans(th, na.rm = TRUE))^2, na.rm = TRUE)))
}

.nbm_shrink_ash <- function(est, se, tr) {
  # ashr posterior mean of a dispersion, shrunk toward its trend; the trend alone below 50 usable genes.
  ok <- is.finite(est) & is.finite(se) & se > 0
  out <- tr
  if (sum(ok) >= 50) {
    a <- tryCatch(ashr::ash(est[ok] - tr[ok], se[ok], mixcompdist = "normal"), error = function(e) NULL)
    if (!is.null(a)) out[ok] <- tr[ok] + ashr::get_pm(a)
  }
  pmax(out, 0)
}

.nbm_fit <- function(Y, s, e, armE) {
  # Y: genes x cells raw counts (dgCMatrix, no all-zero rows); s: size factors; e: embryo factor per cell;
  # armE: TRUE = perturbation, one per level(e).
  A <- Matrix::sparseMatrix(i = seq_along(e), j = as.integer(e), x = 1, dims = c(length(e), nlevels(e)))
  n <- as.numeric(Matrix::colSums(A)); S1 <- as.numeric(Matrix::crossprod(A, 1 / s))
  X <- Y %*% Matrix::Diagonal(x = 1 / s); X2 <- X; X2@x <- X2@x^2
  P <- as.matrix(X %*% A); Q <- as.matrix(X2 %*% A)
  # each embryo's own shot variance, unbiased given its own mean: sum_i y_i / s_i^2 / n_j^2
  shot_own <- sweep(as.matrix((Y %*% Matrix::Diagonal(x = 1 / s^2)) %*% A), 2, n^2, "/")
  G <- nrow(P); J <- ncol(P); xb <- sweep(P, 2, n, "/")
  # 50 size-factor bins (over this cell type's cells) for sums of gene-specific cell weights
  lb <- droplevels(cut(rank(s, ties.method = "first") / length(s), seq(0, 1, length.out = 51), include.lowest = TRUE))
  Bm <- Matrix::sparseMatrix(i = seq_along(s), j = as.integer(lb), x = 1, dims = c(length(s), nlevels(lb)))
  sbin <- as.numeric(tapply(s, lb, mean)); NJB <- as.matrix(Matrix::crossprod(Bm, A))
  cell_of_x <- rep(seq_len(ncol(Y)), diff(Y@p))
  arms <- list(which(!armE), which(armE)); aj <- ifelse(armE, 2L, 1L); Ja <- lengths(arms)
  by_arm <- function(f) matrix(vapply(arms, f, numeric(G)), nrow = G)
  Na <- vapply(arms, function(ix) sum(n[ix]), 0)
  mu_a <- by_arm(function(ix) rowSums(P[, ix, drop = FALSE]) / sum(n[ix]))
  M2_a <- matrix(vapply(seq_along(arms), function(k) pmax(mu_a[, k]^2 - mu_a[, k] * sum(S1[arms[[k]]]) / Na[k]^2, 0), numeric(G)), nrow = G)
  MUj <- mu_a[, aj, drop = FALSE]; M2j <- M2_a[, aj, drop = FALSE]
  xbar_arm <- by_arm(function(ix) rowMeans(xb[, ix, drop = FALSE]))
  W <- Q - sweep(P^2, 2, n, "/")
  numc_j <- W - sweep(xb, 2, (n - 1) / n * S1, "*"); cj <- which(n >= 2)
  ej <- which(Ja[aj] >= 2)
  # joint moment estimates of phi_c (within embryos) and phi_e (between embryos), iterated
  pe <- rep(0, G)
  for (it in 1:25) {
    pep <- pmax(pe, 0); pep[!is.finite(pep)] <- 0
    denc_j <- sweep(M2j, 2, n - 1, "*") * (1 + pep)
    pc <- rowSums(numc_j[, cj, drop = FALSE]) / rowSums(denc_j[, cj, drop = FALSE])
    pcp <- pmax(pc, 0); pcp[!is.finite(pcp)] <- 0
    nume_j <- sweep((xb - xbar_arm[, aj, drop = FALSE])^2, 2, 1 - 1 / Ja[aj], "/") - shot_own - pcp * sweep(M2j, 2, n, "/")
    dene_j <- MUj^2 * (1 + outer(pcp, 1 / n))
    new <- rowSums(nume_j[, ej, drop = FALSE]) / rowSums(dene_j[, ej, drop = FALSE])
    done <- isTRUE(all.equal(new, pe, tolerance = 1e-6)); pe <- new; if (done) break
  }
  jc <- .nbm_jack(numc_j[, cj, drop = FALSE], denc_j[, cj, drop = FALSE])
  mu0 <- rowSums(P) / sum(n); lmu <- log(mu0)
  trc <- .nbm_trend_fit(rowSums(numc_j[, cj, drop = FALSE]), rowSums(denc_j[, cj, drop = FALSE]), lmu,
                       numj = numc_j[, cj, drop = FALSE], denj = denc_j[, cj, drop = FALSE])
  tre <- .nbm_trend_fit(rowSums(nume_j[, ej, drop = FALSE]), rowSums(dene_j[, ej, drop = FALSE]), lmu,
                       numj = nume_j[, ej, drop = FALSE], denj = dene_j[, ej, drop = FALSE])
  # precision-weighted phi_e: each embryo's squared deviation weighted by (M2 / V_j)^2, V_j its nb_mixed variance at
  # the trend (iterated); the cell part removed uses the shrunk phi_c
  shot_j <- sweep(MUj, 2, S1 / n^2, "*"); tw <- tre; fc_ash <- .nbm_shrink_ash(jc$est, jc$se, trc)
  nume_w <- nume_j + sweep(M2j, 2, n, "/") * (pcp - fc_ash); dene_w <- MUj^2 * (1 + outer(fc_ash, 1 / n))
  for (it in 1:4) {
    Vj0 <- shot_j + sweep(M2j, 2, n, "/") * fc_ash * (1 + tw) + tw * M2j
    Om_e <- (M2j / Vj0)^2; Om_e[!is.finite(Om_e)] <- 0
    numw <- Om_e[, ej, drop = FALSE] * nume_w[, ej, drop = FALSE]; denw <- Om_e[, ej, drop = FALSE] * dene_w[, ej, drop = FALSE]
    tw <- .nbm_trend_fit(rowSums(numw), rowSums(denw), lmu, numj = numw, denj = denw)
  }
  jew <- .nbm_jack(numw, denw)
  fc <- fc_ash; fe <- .nbm_shrink_ash(jew$est, jew$se, tw)
  thin <- if (Na[2] <= Na[1]) 2L else 1L; thick <- 3L - thin; it_ <- arms[[thin]]
  # efficient group means: cells weighted by s_i / (1 + phi_c mu s_i), embryos by 1 / their nb_mixed variance;
  # denominators summed over the 50 size-factor bins (exact for the counts)
  cg <- fc * mu0
  F1 <- 1 / (1 + outer(cg, sbin)); Om <- (F1 * rep(sbin, each = G)) %*% NJB
  S2s <- (F1^2 * rep(sbin, each = G)) %*% NJB; S2 <- (F1^2 * rep(sbin^2, each = G)) %*% NJB
  Yw <- Y; Yw@x <- Yw@x / (1 + cg[Y@i + 1L] * s[cell_of_x]); Yw <- as.matrix(Yw %*% A)
  xt <- Yw / Om
  Vcell <- (mu0 * S2s + fc * (1 + fe) * mu0^2 * S2) / Om^2; Vj2 <- Vcell + fe * mu0^2
  w2 <- 1 / Vj2; w2[!is.finite(w2)] <- 0; wx2 <- w2 * xt
  Wa2 <- by_arm(function(ix) rowSums(w2[, ix, drop = FALSE]))
  me <- by_arm(function(ix) rowSums(wx2[, ix, drop = FALSE])) / Wa2
  # smaller group on an effective-count scale against the pooled mean; variance of its deviation from the pooled mean
  me0 <- rowSums(wx2) / rowSums(w2)
  Vshot_t <- rowSums((w2[, it_, drop = FALSE]^2) * (mu0 * S2s[, it_, drop = FALSE] / Om[, it_, drop = FALSE]^2)) / Wa2[, thin]^2
  K <- mu0 / Vshot_t; Te <- K * me[, thin]
  lam <- Wa2[, thin] / (Wa2[, thin] + Wa2[, thick]); M <- K * me0; Vc <- K^2 * (1 - lam) / Wa2[, thin]
  p3 <- .nbm_nb2_mid(Te, M, Vc)
  # outlier embryo check: candidates = the smaller group's embryo pushing hardest toward the effect and the larger
  # group's embryo pushing hardest against it
  sg <- sign(me[, thin] - me0); sg[sg == 0] <- 1; ith <- arms[[thick]]
  jt <- it_[max.col(sg * (w2[, it_, drop = FALSE] * (xt[, it_, drop = FALSE] - me[, thin])), ties.method = "first")]
  jk <- ith[max.col(-sg * (w2[, ith, drop = FALSE] * (xt[, ith, drop = FALSE] - me0)), ties.method = "first")]
  ixt <- cbind(seq_len(G), jt); ixk <- cbind(seq_len(G), jk)
  vsh <- w2^2 * mu0 * S2s / Om^2; W0 <- rowSums(w2); X0 <- rowSums(wx2)
  Wt1 <- Wa2[, thin] - w2[ixt]; met1 <- (rowSums(wx2[, it_, drop = FALSE]) - wx2[ixt]) / Wt1
  K1 <- mu0 / ((rowSums(vsh[, it_, drop = FALSE]) - vsh[ixt]) / Wt1^2); lam1 <- Wt1 / (Wt1 + Wa2[, thick])
  Wk1 <- Wa2[, thick] - w2[ixk]; lam2 <- Wa2[, thin] / (Wa2[, thin] + Wk1)
  emb_tail <- function(ix, mref, vloo, up) suppressWarnings({
    Kj <- Om[ix]^2 / S2s[ix]; Tj <- Kj * xt[ix]; Mj <- Kj * mref
    Vt <- Kj^2 * ((mref * S2s[ix] + fc * (1 + fe) * mref^2 * S2[ix]) / Om[ix]^2 + fe * mref^2 + vloo)
    r <- Mj^2 / (Vt - Mj); pr <- r / (r + Mj)
    p <- ifelse(up, ifelse(Tj <= 0, 1, stats::pbeta(1 - pr, Tj, r)), stats::pbeta(pr, r, Tj + 1)); p[!is.finite(p)] <- 1; p })
  nJ <- function(ix) pmax(rowSums(w2[, ix, drop = FALSE] > 0), 1)
  pool_wo <- function(ixm) (X0 - wx2[ixm]) / (W0 - w2[ixm])
  ref_t <- ifelse(is.finite(met1) & met1 > 0, met1, pool_wo(ixt)); vl_t <- ifelse(is.finite(met1) & met1 > 0, 1 / Wt1, 1 / (W0 - w2[ixt]))
  fl_t <- (emb_tail(ixt, ref_t, vl_t, sg > 0) < 0.01 / nJ(it_)) | (pool_wo(ixt) <= 0 & xt[ixt] > 0)
  mek1 <- (rowSums(wx2[, ith, drop = FALSE]) - wx2[ixk]) / Wk1
  ref_k <- ifelse(is.finite(mek1) & mek1 > 0, mek1, pool_wo(ixk)); vl_k <- ifelse(is.finite(mek1) & mek1 > 0, 1 / Wk1, 1 / (W0 - w2[ixk]))
  fl_k <- (emb_tail(ixk, ref_k, vl_k, sg < 0) < 0.01 / nJ(ith)) | (pool_wo(ixk) <= 0 & xt[ixk] > 0)
  fl_t[is.na(fl_t)] <- FALSE; fl_k[is.na(fl_k)] <- FALSE
  Te_t1 <- K1 * met1; M_t1 <- K1 * (X0 - wx2[ixt]) / (W0 - w2[ixt]); Vc_t1 <- K1^2 * (1 - lam1) / Wt1
  M_k1 <- K * (X0 - wx2[ixk]) / (W0 - w2[ixk]); Vc_k1 <- K^2 * (1 - lam2) / Wa2[, thin]
  p3f <- p3; p3f[fl_t] <- pmax(p3f, .nbm_nb2_mid(Te_t1, M_t1, Vc_t1))[fl_t]; p3f[fl_k] <- pmax(p3f, .nbm_nb2_mid(Te, M_k1, Vc_k1))[fl_k]
  data.frame(mean_ctrl = mu_a[, 1], mean_perturbed = mu_a[, 2], log2fc = log2(me[, 2] / me[, 1]),
             p_value = p3f, p_value_unflagged = p3, outlier_flag = as.integer(fl_t) + 2L * as.integer(fl_k),
             phi_cell = fc, phi_embryo = fe, stringsAsFactors = FALSE)
}

#' Negative binomial mixed model test (nb_mixed) for one cell type
#'
#' Tests every gene of one cell type for a difference between perturbed and control embryos, from the cells' raw UMI
#' counts, size factors and embryos of origin. See the header of R/nb_mixed_test.R for the model.
#'
#' The dispersion trends and their shrinkage are fit across the genes passed in, so results depend on that set: pass
#' the genes the pipeline tests in this cell type, not a convenience subset.
#'
#' @param counts genes x cells raw UMI counts (coercible to a dgCMatrix); row names are gene ids.
#' @param size_factors size factor of each cell (the cds's Size_Factor).
#' @param embryo embryo of origin of each cell.
#' @param perturbed TRUE for cells from perturbed embryos, FALSE for control cells; constant within an embryo.
#' @return A data.frame with one row per gene of `counts`: id, mean_ctrl and mean_perturbed (cell-weighted means of
#'   normalized counts), log2fc (log2 ratio of the efficient group means; -Inf / Inf when a group has no UMIs),
#'   p_value (two-sided mid-p after the outlier-embryo check), p_value_unflagged (before it), outlier_flag (0 none;
#'   1 an embryo in the smaller group was flagged; 2 one in the larger group; 3 both), phi_cell, phi_embryo,
#'   umi_ctrl, umi_perturbed, and status ("tested", or why a gene was not). Genes with no UMIs are returned untested.
#'   The test needs at least 2 embryos in each group; otherwise every gene is returned untested. BH adjustment is
#'   left to the caller (within cell type). Attribute `groups` gives embryos and cells per group.
#' @keywords internal
nb_mixed_test <- function(counts, size_factors, embryo, perturbed) {
  Y <- methods::as(methods::as(methods::as(counts, "CsparseMatrix"), "generalMatrix"), "dMatrix")
  perturbed <- as.logical(perturbed)
  stopifnot(methods::is(Y, "dgCMatrix"), ncol(Y) == length(size_factors), ncol(Y) == length(embryo),
            ncol(Y) == length(perturbed), all(is.finite(size_factors) & size_factors > 0), !anyNA(perturbed))
  ids <- rownames(Y); if (is.null(ids)) ids <- as.character(seq_len(nrow(Y)))
  e <- factor(embryo)
  armE <- vapply(split(as.logical(perturbed), e), function(v) {
    if (length(unique(v)) != 1) stop("an embryo has both perturbed and control cells")
    v[1] }, logical(1))
  groups <- data.frame(group = c("control", "perturbed"), embryos = c(sum(!armE), sum(armE)),
                       cells = c(sum(!perturbed), sum(perturbed)))
  umi_c <- as.numeric(Matrix::rowSums(Y[, !perturbed, drop = FALSE]))
  umi_p <- as.numeric(Matrix::rowSums(Y[, perturbed, drop = FALSE]))
  out <- data.frame(id = ids, mean_ctrl = NA_real_, mean_perturbed = NA_real_, log2fc = NA_real_, p_value = NA_real_,
                    p_value_unflagged = NA_real_, outlier_flag = NA_integer_, phi_cell = NA_real_, phi_embryo = NA_real_,
                    umi_ctrl = umi_c, umi_perturbed = umi_p, status = "no UMIs", stringsAsFactors = FALSE)
  if (sum(armE) < 2 || sum(!armE) < 2) {
    out$status <- "fewer than 2 embryos in a group"
    attr(out, "groups") <- groups
    return(out)
  }
  g <- which(umi_c + umi_p > 0)
  if (length(g) > 0) {
    fit <- .nbm_fit(Y[g, , drop = FALSE], as.numeric(size_factors), e, unname(armE))
    out[g, names(fit)] <- fit
    out$status[g] <- "tested"
  }
  attr(out, "groups") <- groups
  out
}

# ---- nb_mixed with a collection batch term ------------------------------------------------------------------------
#
# Model: embryo mean m_j = mu_group * gamma_batch * eta_j, i.e. each collection batch scales both groups by its own
# factor. Same moments, shrinkage, weights, effective-count test and outlier-embryo check as nb_mixed; three changes:
#  1. Dispersions (phi_c, phi_e) use every embryo, but deviations are taken around the mean of the embryo's own group
#     AND batch, so differences between batches no longer count as embryo-to-embryo variance.
#  2. Only batches holding both groups say anything about the perturbation. In each, the smaller group is compared with
#     that batch's own pooled mean; batches are combined with the efficient (score) weights a_b = mu_b * W_b (mu_b the
#     batch's pooled mean, W_b the smaller group's summed embryo weights). Batches with controls only inform the
#     dispersions and their trends.
#  3. Fold change = sum_b h_b * perturbed_b / sum_b h_b * control_b, with h_b = mu_b * W_pert W_ctrl / (W_pert + W_ctrl).
# With a single batch every formula reduces to nb_mixed (tests/testthat/test-nb-mixed-test.R checks this).
# Ported unchanged in arithmetic from the 2026-12-16 evaluation code (nb_mixed_batch.R).

.nbm_fit_batch <- function(Y, s, e, armE, batE) {
  # Y, s, e, armE as .nbm_fit; batE: collection batch, one per level(e). At least one batch holds both groups.
  A <- Matrix::sparseMatrix(i = seq_along(e), j = as.integer(e), x = 1, dims = c(length(e), nlevels(e)))
  n <- as.numeric(Matrix::colSums(A)); S1 <- as.numeric(Matrix::crossprod(A, 1 / s))
  X <- Y %*% Matrix::Diagonal(x = 1 / s); X2 <- X; X2@x <- X2@x^2
  P <- as.matrix(X %*% A); Q <- as.matrix(X2 %*% A)
  shot_own <- sweep(as.matrix((Y %*% Matrix::Diagonal(x = 1 / s^2)) %*% A), 2, n^2, "/")
  G <- nrow(P); J <- ncol(P); xb <- sweep(P, 2, n, "/")
  lb <- droplevels(cut(rank(s, ties.method = "first") / length(s), seq(0, 1, length.out = 51), include.lowest = TRUE))
  Bm <- Matrix::sparseMatrix(i = seq_along(s), j = as.integer(lb), x = 1, dims = c(length(s), nlevels(lb)))
  sbin <- as.numeric(tapply(s, lb, mean)); NJB <- as.matrix(Matrix::crossprod(Bm, A))
  cell_of_x <- rep(seq_len(ncol(Y)), diff(Y@p))
  # --- dispersions: deviations around group x batch means
  key <- paste(ifelse(armE, "p", "c"), batE); ks <- unique(key); cells_ <- lapply(ks, function(k) which(key == k)); aj <- match(key, ks); Ja <- lengths(cells_)
  by_cell <- function(f) matrix(vapply(cells_, f, numeric(G)), nrow = G)
  Na <- vapply(cells_, function(ix) sum(n[ix]), 0)
  mu_a <- by_cell(function(ix) rowSums(P[, ix, drop = FALSE]) / sum(n[ix]))
  M2_a <- matrix(vapply(seq_along(cells_), function(k) pmax(mu_a[, k]^2 - mu_a[, k] * sum(S1[cells_[[k]]]) / Na[k]^2, 0), numeric(G)), nrow = G)
  MUj <- mu_a[, aj, drop = FALSE]; M2j <- M2_a[, aj, drop = FALSE]
  xbar <- by_cell(function(ix) rowMeans(xb[, ix, drop = FALSE]))
  numc_j <- Q - sweep(P^2, 2, n, "/") - sweep(xb, 2, (n - 1) / n * S1, "*"); cj <- which(n >= 2)
  ej <- which(Ja[aj] >= 2)
  pe <- rep(0, G); pc <- rep(0, G)
  for (it in 1:25) {
    pep <- pmax(pe, 0); pep[!is.finite(pep)] <- 0
    denc_j <- sweep(M2j, 2, n - 1, "*") * (1 + pep)
    pc <- rowSums(numc_j[, cj, drop = FALSE]) / rowSums(denc_j[, cj, drop = FALSE])
    pcp <- pmax(pc, 0); pcp[!is.finite(pcp)] <- 0
    nume_j <- sweep((xb - xbar[, aj, drop = FALSE])^2, 2, 1 - 1 / Ja[aj], "/") - shot_own - pcp * sweep(M2j, 2, n, "/")
    dene_j <- MUj^2 * (1 + outer(pcp, 1 / n))
    new <- rowSums(nume_j[, ej, drop = FALSE]) / rowSums(dene_j[, ej, drop = FALSE])
    done <- isTRUE(all.equal(new, pe, tolerance = 1e-6)); pe <- new; if (done) break
  }
  jc <- .nbm_jack(numc_j[, cj, drop = FALSE], denc_j[, cj, drop = FALSE])
  mu0 <- rowSums(P) / sum(n); lmu <- log(mu0)
  trc <- .nbm_trend_fit(rowSums(numc_j[, cj, drop = FALSE]), rowSums(denc_j[, cj, drop = FALSE]), lmu, numj = numc_j[, cj, drop = FALSE], denj = denc_j[, cj, drop = FALSE])
  tre <- .nbm_trend_fit(rowSums(nume_j[, ej, drop = FALSE]), rowSums(dene_j[, ej, drop = FALSE]), lmu, numj = nume_j[, ej, drop = FALSE], denj = dene_j[, ej, drop = FALSE])
  shot_j <- sweep(MUj, 2, S1 / n^2, "*"); tw <- tre; fc_ash <- .nbm_shrink_ash(jc$est, jc$se, trc)
  nume_w <- nume_j + sweep(M2j, 2, n, "/") * (pcp - fc_ash); dene_w <- MUj^2 * (1 + outer(fc_ash, 1 / n))
  for (it in 1:4) {
    Vj0 <- shot_j + sweep(M2j, 2, n, "/") * fc_ash * (1 + tw) + tw * M2j
    Om_e <- (M2j / Vj0)^2; Om_e[!is.finite(Om_e)] <- 0
    numw <- Om_e[, ej, drop = FALSE] * nume_w[, ej, drop = FALSE]; denw <- Om_e[, ej, drop = FALSE] * dene_w[, ej, drop = FALSE]
    tw <- .nbm_trend_fit(rowSums(numw), rowSums(denw), lmu, numj = numw, denj = denw)
  }
  jew <- .nbm_jack(numw, denw)
  fc <- fc_ash; fe <- .nbm_shrink_ash(jew$est, jew$se, tw)
  # --- test: batches holding both groups
  sb <- intersect(unique(batE[armE]), unique(batE[!armE])); inS <- batE %in% sb; nb <- length(sb)
  thin_p <- sum(n[inS & armE]) <= sum(n[inS & !armE])                          # is the perturbed group the smaller one?
  isthin <- if (thin_p) armE else !armE
  tb <- lapply(sb, function(b) which(batE == b & isthin)); kb <- lapply(sb, function(b) which(batE == b & !isthin))
  bi <- match(batE, sb)                                                         # NA for control-only batches
  muB <- matrix(vapply(seq_len(nb), function(b) { ix <- which(bi %in% b); rowSums(P[, ix, drop = FALSE]) / sum(n[ix]) }, numeric(G)), nrow = G)
  MU <- matrix(0, G, J); MU[, inS] <- muB[, bi[inS], drop = FALSE]
  cg <- fc * mu0; F1 <- 1 / (1 + outer(cg, sbin)); Om <- (F1 * rep(sbin, each = G)) %*% NJB
  S2s <- (F1^2 * rep(sbin, each = G)) %*% NJB; S2 <- (F1^2 * rep(sbin^2, each = G)) %*% NJB
  Yw <- Y; Yw@x <- Yw@x / (1 + cg[Y@i + 1L] * s[cell_of_x]); Yw <- as.matrix(Yw %*% A)
  xt <- Yw / Om
  Vj2 <- (MU * S2s + fc * (1 + fe) * MU^2 * S2) / Om^2 + fe * MU^2
  w2 <- 1 / Vj2; w2[!is.finite(w2)] <- 0; w2[, !inS] <- 0                       # a batch with no UMIs for a gene carries no weight
  wx2 <- w2 * xt; vsh <- w2^2 * MU * S2s / Om^2
  rs <- function(Z, ix) rowSums(Z[, ix, drop = FALSE])
  sums <- function(w, wx, v) {
    z <- function(Z, L) matrix(vapply(L, function(ix) rs(Z, ix), numeric(G)), nrow = G)
    list(Wt = z(w, tb), Wk = z(w, kb), Xt = z(wx, tb), Xk = z(wx, kb), Vt = z(v, tb)) }
  d0 <- function(a, b) { r <- a / b; r[!is.finite(r)] <- 0; r }
  score <- function(S) {
    # effective count Te of the smaller group, its expectation M under the batches' pooled means, variance Vc of the difference
    use <- S$Wt > 0 & S$Wk > 0; a <- muB * S$Wt * use
    pm <- d0(S$Xt + S$Xk, S$Wt + S$Wk); vshot <- d0(S$Vt, S$Wt^2)
    cc <- rowSums(a * muB) / rowSums(a^2 * vshot); K <- a * cc; lam <- d0(S$Wt, S$Wt + S$Wk)
    Te <- rowSums(K * d0(S$Xt, S$Wt)); M <- rowSums(K * pm); Vc <- rowSums(K^2 * (1 - lam) * d0(1, S$Wt))
    list(Te = Te, M = M, Vc = Vc, K = K, pm = pm, info = rowSums(use) > 0, p = .nbm_nb2_mid(Te, M, Vc)) }
  S0 <- sums(w2, wx2, vsh); f0 <- score(S0); p3 <- f0$p
  h <- muB * d0(S0$Wt * S0$Wk, S0$Wt + S0$Wk); rt <- rowSums(h * d0(S0$Xt, S0$Wt)); rk <- rowSums(h * d0(S0$Xk, S0$Wk))
  lfc <- if (thin_p) log2(rt / rk) else log2(rk / rt)
  # --- outlier embryo check, as nb_mixed: candidate = smaller group's embryo pushing hardest toward the effect, larger group's pushing hardest
  # against it; each judged against the rest of its own group in its own batch (if it is alone there, against its batch's pooled mean
  # without it times its group's ratio to the pooled means in the other batches; with neither, not flagged)
  it_ <- unlist(tb); ith <- unlist(kb); nt <- match(seq_len(J), unlist(tb)); sg <- sign(f0$Te - f0$M); sg[!is.finite(sg) | sg == 0] <- 1   # undefined for genes with no UMIs in the shared batches
  KW <- function(ix, S, W) { m <- d0(f0$K, W)[, bi[ix], drop = FALSE]; m }                        # influence of an embryo on the statistic
  mt <- d0(S0$Xt, S0$Wt)[, bi[it_], drop = FALSE]; pk <- f0$pm[, bi[ith], drop = FALSE]
  jt <- it_[max.col(sg * KW(it_, S0, S0$Wt) * w2[, it_, drop = FALSE] * (xt[, it_, drop = FALSE] - mt), ties.method = "first")]
  jk <- ith[max.col(-sg * KW(ith, S0, S0$Wt + S0$Wk) * w2[, ith, drop = FALSE] * (xt[, ith, drop = FALSE] - pk), ties.method = "first")]
  check <- function(jj, own, nown, up) {
    ix <- cbind(seq_len(G), jj); b <- bi[jj]; ib <- cbind(seq_len(G), b)
    w1 <- w2; wx1 <- wx2; v1 <- vsh; w1[ix] <- 0; wx1[ix] <- 0; v1[ix] <- 0; S1_ <- sums(w1, wx1, v1); f1 <- score(S1_)
    Wo <- if (own == "t") S1_$Wt else S1_$Wk; Xo <- if (own == "t") S1_$Xt else S1_$Xk
    pool <- d0(S1_$Xt + S1_$Xk, S1_$Wt + S1_$Wk); Wp <- S1_$Wt + S1_$Wk
    ref <- d0(Xo, Wo)[ib]; vl <- 1 / Wo[ib]
    oth <- S1_$Wt > 0 & S1_$Wk > 0; oth[ib] <- FALSE; ho <- muB * d0(S1_$Wt * S1_$Wk, Wp) * oth
    ratio <- rowSums(ho * d0(Xo, Wo)) / rowSums(ho * pool); alone <- !(Wo[ib] > 0) | is.na(Wo[ib])   # NA when no dispersion can be estimated (a handful of genes and cells)
    ref[alone] <- (pool[ib] * ratio)[alone]; vl[alone] <- (1 / Wp[ib])[alone]
    zero <- !alone & !(ref > 0); zero[is.na(zero)] <- FALSE; ref[zero] <- pool[ib][zero]; vl[zero] <- (1 / Wp[ib])[zero]       # rest of its group has no UMIs: the batch's pooled mean, as nb_mixed
    can <- is.finite(ref) & is.finite(vl)
    tailp <- suppressWarnings({ Kj <- Om[ix]^2 / S2s[ix]; Tj <- Kj * xt[ix]; Mj <- Kj * ref
      Vt <- Kj^2 * ((ref * S2s[ix] + fc * (1 + fe) * ref^2 * S2[ix]) / Om[ix]^2 + fe * ref^2 + vl)
      r <- Mj^2 / (Vt - Mj); pr <- r / (r + Mj)
      ifelse(up, ifelse(Tj <= 0, 1, stats::pbeta(1 - pr, Tj, r)), stats::pbeta(pr, r, Tj + 1)) })
    tailp[!is.finite(tailp)] <- 1
    fl <- can & ((tailp < 0.01 / pmax(nown, 1)) | (!alone & pool[ib] <= 0 & xt[ix] > 0)); fl[is.na(fl)] <- FALSE
    p1 <- f1$p; p1[!f1$info] <- 1                                                                  # nothing left to compare without it
    list(flag = fl, p = p1) }
  n_pos <- function(ix) rowSums(w2[, ix, drop = FALSE] > 0)
  ct_ <- check(jt, "t", n_pos(it_), sg > 0); ck_ <- check(jk, "k", n_pos(ith), sg < 0)
  p3f <- p3; p3f[ct_$flag] <- pmax(p3f, ct_$p)[ct_$flag]; p3f[ck_$flag] <- pmax(p3f, ck_$p)[ck_$flag]
  p3f[!f0$info] <- NA; p3[!f0$info] <- NA; lfc[!f0$info] <- NA
  data.frame(log2fc = lfc, p_value = p3f, p_value_unflagged = p3, outlier_flag = as.integer(ct_$flag) + 2L * as.integer(ck_$flag),
             phi_cell = fc, phi_embryo = fe, stringsAsFactors = FALSE)
}

#' Negative binomial mixed model test with a collection batch term (nb_mixed_batch) for one cell type
#'
#' As [nb_mixed_test()], with each embryo's collection batch. Each batch scales both groups by its own factor; only
#' batches holding both perturbed and control embryos are used to test the perturbation, and every embryo informs the
#' dispersions. See the header of R/nb_mixed_test.R. With one batch the result equals [nb_mixed_test()].
#'
#' Experimental: not used by the pipeline's default DEG test.
#'
#' @inheritParams nb_mixed_test
#' @param batch collection batch of each cell; constant within an embryo.
#' @return A data.frame with one row per gene of `counts`: id, log2fc, p_value, p_value_unflagged, outlier_flag,
#'   phi_cell, phi_embryo (as [nb_mixed_test()]), umi_ctrl, umi_perturbed (all batches), and status: "tested",
#'   "no UMIs", "no shared batch UMIs" (no UMIs in any batch holding both groups) or "fewer than 2 embryos of a group
#'   in shared batches" (then every gene). BH adjustment is left to the caller (within cell type). Attribute `groups`
#'   gives embryos and cells per group in the shared batches, and the number of shared batches.
#' @keywords internal
nb_mixed_batch_test <- function(counts, size_factors, embryo, perturbed, batch) {
  Y <- methods::as(methods::as(methods::as(counts, "CsparseMatrix"), "generalMatrix"), "dMatrix")
  perturbed <- as.logical(perturbed); batch <- as.character(batch)
  stopifnot(methods::is(Y, "dgCMatrix"), ncol(Y) == length(size_factors), ncol(Y) == length(embryo),
            ncol(Y) == length(perturbed), ncol(Y) == length(batch),
            all(is.finite(size_factors) & size_factors > 0), !anyNA(perturbed), !anyNA(batch))
  ids <- rownames(Y); if (is.null(ids)) ids <- as.character(seq_len(nrow(Y)))
  e <- factor(embryo)
  one <- function(v) { if (length(unique(v)) != 1) stop("an embryo spans two groups or batches"); v[1] }
  armE <- unname(vapply(split(perturbed, e), one, logical(1))); batE <- unname(vapply(split(batch, e), one, ""))
  sb <- intersect(unique(batE[armE]), unique(batE[!armE])); inS <- batE %in% sb
  inS_cell <- batch %in% sb
  groups <- data.frame(group = c("control", "perturbed"), embryos = c(sum(inS & !armE), sum(inS & armE)),
                       cells = c(sum(inS_cell & !perturbed), sum(inS_cell & perturbed)), shared_batches = length(sb))
  out <- data.frame(id = ids, log2fc = NA_real_, p_value = NA_real_, p_value_unflagged = NA_real_,
                    outlier_flag = NA_integer_, phi_cell = NA_real_, phi_embryo = NA_real_,
                    umi_ctrl = as.numeric(Matrix::rowSums(Y[, !perturbed, drop = FALSE])),
                    umi_perturbed = as.numeric(Matrix::rowSums(Y[, perturbed, drop = FALSE])),
                    status = "no UMIs", stringsAsFactors = FALSE)
  if (!length(sb) || sum(inS & armE) < 2 || sum(inS & !armE) < 2) {
    out$status <- "fewer than 2 embryos of a group in shared batches"
    attr(out, "groups") <- groups
    return(out)
  }
  g <- which(Matrix::rowSums(Y) > 0)
  if (length(g)) {
    fit <- .nbm_fit_batch(Y[g, , drop = FALSE], as.numeric(size_factors), e, armE, batE)
    out[g, names(fit)] <- fit
    out$status[g] <- ifelse(is.na(fit$p_value), "no shared batch UMIs", "tested")
  }
  attr(out, "groups") <- groups
  out
}
