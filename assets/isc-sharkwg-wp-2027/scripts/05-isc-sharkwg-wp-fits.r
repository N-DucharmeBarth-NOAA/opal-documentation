# Nicholas Ducharme-Barth
# 2026/12/12
# Fits for the ISC SHARKWG working paper ISC/27/SHARKWG-01/XX: index and
# length-composition fits of SS3 B2e and opal O1-mid, and selectivity by
# fleet of SS3 B2e and opal O2-mid (or, if O2-mid does not converge, the
# case study's cached O2). Writes small CSV tables beside this script; the
# figures are drawn from them by 04-isc-sharkwg-wp-figures.r.
#
#   O1-mid  the case study's O1 (SS3's selectivity-at-age fixed; B0,
#           recruitment deviations, initial age structure and the two
#           catchabilities estimated) with SS3's mid-year length-at-age in
#           place of opal's growth when the length compositions are
#           predicted. It needs ss3_patch_opal_external_laa(), a local edit
#           of opal's model function in this R session: a workaround, not
#           an opal feature.
#   O2-mid  the case study's O2 (opal's own length-based double normals,
#           started at SS3's curves, with the same maps and bounds) with the
#           same mid-year length-at-age, started from O1-mid's estimates.
#
# B2e's conversion, O1 and O1-mid are rebuilt by evaluating the case study's
# own script (case-studies/npo-bsh/scripts/03-convert-fit-npo-bsh-opal.r)
# up to its O1-mid fit, without O1-noLF and without writing its caches. O1
# and O2 are read from its stored fits; O1-mid is refitted and checked
# against the cached O1-mid. SS3 B2e's expected values are read from the
# committed SS3 output (model-files/ss3/02e-no-f-ballpark/, via r4ss).
#
# OUTPUTS (beside this script):
#   wp-fits-index.csv      indices: observed, SE, SS3 B2e and O1-mid predicted
#   wp-fits-comps.csv      length compositions aggregated over years per fleet
#                          (fleet-years without catch left out)
#   wp-fits-lensel-check.csv  per fleet: mean and SD of length of the
#                          aggregated compositions, observed, SS3 B2e, O1-mid
#                          and O1-mid with SS3's length selectivity applied
#                          within each age (post hoc, no refit)
#   wp-fits-selex.csv      selectivity-at-length by fleet, SS3 B2e and opal
#   wp-fits-numbers.csv    the O1-mid reproduction check, O2-mid diagnostics
#                          and every summary number the paper quotes from
#                          these fits
#   wp-fits-o2mid-multistart.csv  O2-mid refitted from O1-mid's estimates
#                          and from eight jittered starts (nine rows)
#
# RUNS FROM an opal-sandbox checkout (https://github.com/N-DucharmeBarth/opal-sandbox)
# with opal 0.2.0 and r4ss installed (sandbox CLAUDE.md, R set-up):
#   OPAL_SANDBOX_DIR  root of the checkout (required); its commit is recorded
#                     in wp-fits-numbers.csv.
# Example, from the opal-documentation root with opal-sandbox checked out
# beside it (a few minutes, mostly the O2-mid fit and its multistart):
#   OPAL_SANDBOX_DIR=../opal-sandbox Rscript --no-init-file \
#     assets/isc-sharkwg-wp-2027/scripts/05-isc-sharkwg-wp-fits.r
#
# Copyright (c) 2026 Nicholas Ducharme-Barth
# GPL-3.0

#_____________________________________________________________________________
# Paths
    sandbox_dir = normalizePath(Sys.getenv("OPAL_SANDBOX_DIR"), mustWork = FALSE)
    if (!nzchar(Sys.getenv("OPAL_SANDBOX_DIR")) || !dir.exists(sandbox_dir))
        stop("Set OPAL_SANDBOX_DIR to the root of an opal-sandbox checkout.")
    dir_script = dirname(this.path::this.path())
    script_03 = file.path(sandbox_dir, "case-studies", "npo-bsh", "scripts",
                          "03-convert-fit-npo-bsh-opal.r")
    sandbox_sha = system2("git", c("-C", shQuote(sandbox_dir), "rev-parse", "HEAD"), stdout = TRUE)
    sandbox_clean = length(system2("git", c("-C", shQuote(sandbox_dir), "status", "--porcelain",
                                            "--untracked-files=no"), stdout = TRUE)) == 0L

#_____________________________________________________________________________
# Script 03 up to its O1-mid fit
    # Its top-level expressions are evaluated in order in this session, with
    # three changes: the project root is the sandbox checkout (script 03 finds
    # it with this.path), O1-noLF is not fitted, and evaluation stops after
    # the O1-mid fit (before its result tables and cache). With
    # NPO_BSH_REFIT unset, O1 and O2 come from the stored fits and nothing is
    # written.
    Sys.setenv(NPO_BSH_REFIT = "false")
    ex = parse(script_03, keep.source = FALSE)
    lab = vapply(ex, function(e) paste(deparse(e, width.cutoff = 500L)[1L], collapse = ""), "")
    find1 = function(pattern) {
        i = grep(pattern, lab)
        if (length(i) != 1L) stop("Script 03 has changed: expected one statement matching '", pattern, "'.")
        i
    }
    # The run prints the warning "The model implementation checksum differs
    # from the saved object" several times (reading the stored O1 and O2 fits,
    # and reports and fits made after script 03 has applied
    # ss3_patch_opal_external_laa()). Expected: the patch edits opal_model()
    # in this R session. Only O2's par_sel is used from the stored fits, and
    # O1-mid is checked against the cache below.
    i_proj  = find1("^proj_dir = this.path::this.proj\\(\\)$")
    i_nolf  = c(find1("^o1_nolf = "), find1("^fit_o1_nolf = "))
    i_last  = find1("^fit_o1_mid = fit_opal\\(o1_mid\\)$")
    stopifnot(i_proj < min(i_nolf), max(i_nolf) < i_last)
    for (i in setdiff(seq_len(i_last), i_nolf)) {
        if (i == i_proj) { proj_dir = sandbox_dir; next }
        eval(ex[[i]], envir = globalenv())
    }

#_____________________________________________________________________________
# O1-mid reproduces the cached O1-mid
    cache = readRDS(file.path(dir_cache, "npo-bsh-opal-cache.rds"))
    n = converted$data$n_year
    fit_summary = function(x) {
        r = opal_report(x)
        c(objective = x$fit$opt$objective, B0 = exp(x$fit$opt$par[["log_B0"]]),
          depletion_2020 = r$static_depletion_y[n])
    }
    o1_mid_new = fit_summary(fit_o1_mid)
    o1_mid_old = unlist(cache$summary[model == "O1-mid", .(objective, B0, depletion_2020)])
    repro = data.table(quantity = names(o1_mid_new), cached = o1_mid_old[names(o1_mid_new)],
                       refit = o1_mid_new)
    repro[, rel_diff := (refit - cached) / abs(cached)]
    print(repro)
    stopifnot("The refitted O1-mid does not reproduce the cached O1-mid" =
                  all(abs(repro$rel_diff) < 1e-6))

#_____________________________________________________________________________
# O2-mid: O2's set-up with SS3's mid-year length-at-age, from O1-mid's estimates
    o2_mid = ss3_use_opal_selectivity(assessment, par_sel = seed$par_sel) %>%
        ss3_use_external_length_at_age(eg_mid$Len_Mid, eg_mid$SD_Mid)
    p2m = fit_o1_mid$fit$parameters
    p2m$par_sel = seed$par_sel
    o2_mid = opal_update(o2_mid, parameters = p2m)
    m2m = base_map(o2_mid)
    m2m$par_sel = sel_map(seed$par_sel)
    o2_mid = opal_update(o2_mid, map = m2m) %>% opal_build()
    b2m = o2_mid$bounds
    i_sel2 = which(names(opal_rtmb(o2_mid, fresh = TRUE)$par) == "par_sel")
    stopifnot(identical(i_sel2, i_sel))
    b2m$lower[i_sel2] = sb$lower
    b2m$upper[i_sel2] = sb$upper
    o2_mid = opal_update(o2_mid, bounds = list(lower = b2m$lower, upper = b2m$upper)) %>% opal_build()
    fit_o2_mid = fit_opal(o2_mid)

    # Convergence as the case study judges it: nlminb's code, the maximum
    # gradient after the Newton polish, opal_check() (positive-definite
    # Hessian, gradient below 1e-4) and parameters at a bound
    at_bound = function(x) {
        p = x$fit$opt$par
        b = x$bounds
        w = pmax(b$upper - b$lower, 1e-8)
        sum(pmin(p - b$lower, b$upper - p) / w < 1e-4, na.rm = TRUE)
    }
    diag_o2_mid = list(
        convergence      = fit_o2_mid$fit$opt$convergence,
        max_gradient     = attr(fit_o2_mid, "max_gradient"),
        positive_hessian = isTRUE(fit_o2_mid$validation$fit$metrics$positive_hessian),
        check_passes     = isTRUE(fit_o2_mid$validation$fit$passes),
        n_at_bound       = at_bound(fit_o2_mid))
    print(diag_o2_mid)
    cat(sprintf("O2-mid fit: %.0f s\n", attr(fit_o2_mid, "seconds")))

    # Jittered multistart, as the case study's O2 (eight starts, three passes)
    ms = opal_multistart(fit_o2_mid, opal_jitter(fit_o2_mid, n = 8L, scale = 0.1, seed = 1L, around = "start"),
                         n_passes = 3L, check = FALSE,
                         control = list(eval.max = 1e5, iter.max = 1e5), keep = "all")
    ms_table = as.data.table(ms$table)[, .(start, objective, convergence)]
    print(ms_table)
    # (its first row, "start", is the fit from O1-mid's estimates again)
    # Stable: every start within 0.01 of the fit's objective
    ms_stable = !any(is.na(ms_table$objective)) &&
        all(abs(ms_table$objective - fit_o2_mid$fit$opt$objective) < 0.01)
    o2_mid_converged = diag_o2_mid$convergence == 0L && diag_o2_mid$check_passes &&
        diag_o2_mid$positive_hessian && diag_o2_mid$n_at_bound == 0L && ms_stable
    sel_model = if (o2_mid_converged) "O2-mid" else "O2"
    fit_sel = if (o2_mid_converged) fit_o2_mid else fit_o2

#_____________________________________________________________________________
# Index fits
    rep_ss3 = converted$ss3$rep
    fl = data.table(fishery = seq_along(ss3_fleet_f), ss3_fleet = ss3_fleet_f,
                    name = converted$meta$dims$.fleet_names[ss3_fleet_f])
    idx_ss3 = as.data.table(rep_ss3$cpue)[Fleet %in% cfg$index$keep_ss3_fleets]
    idx_ss3 = idx_ss3[, .(index = match(Fleet, cfg$index$keep_ss3_fleets), year = Yr,
                          obs = Obs, se_ss3 = SE, pred_ss3 = Exp)]
    d_idx = as.data.table(fit_o1_mid$data$cpue_data)
    idx_o1m = d_idx[, .(index, year, obs_opal = value, se = se, pred_o1_mid = opal_report(fit_o1_mid)$cpue_pred)]
    idx = merge(idx_ss3, idx_o1m, by = c("index", "year"))
    stopifnot(nrow(idx) == nrow(idx_ss3), nrow(idx) == nrow(idx_o1m),
              max(abs(idx$obs - idx$obs_opal) / idx$obs) < 1e-6,
              max(abs(idx$se - idx$se_ss3)) < 1e-6)
    idx[, name := rep_ss3$FleetNames[cfg$index$keep_ss3_fleets][index]]
    idx = idx[, .(index, name, year, obs, se, pred_ss3, pred_o1_mid)]
    setorder(idx, index, year)
    fwrite(idx, file.path(dir_script, "wp-fits-index.csv"))

#_____________________________________________________________________________
# Length compositions, aggregated over years per fleet
    # Observed and predicted proportions are averaged over a fleet's years
    # with the sample sizes used in the likelihood as weights (as r4ss's
    # aggregated plots); SS3's from CompReport.sso, opal's from its data and
    # report. Fleet-years without catch are left out of the aggregation and
    # of every statistic, for all series: opal 0.2.0 predicts the
    # composition of a fleet that has catch in other years from its
    # predicted catch-at-age, which is zero in such a year, so the
    # prediction is uniform over the bins. The Pearson residual RMSE is over
    # the remaining years and all bins.
    dat = fit_o1_mid$data
    r1m = opal_report(fit_o1_mid)
    len_lower = dat$len_lower %||% (dat$len_mid - diff(dat$len_mid)[1L] / 2)
    bin_width = diff(len_lower)[1L]
    stopifnot(all(abs(diff(len_lower) - bin_width) < 1e-8))
    catch_fy = apply(dat$catch_obs_ysf, c(3L, 1L), sum)          # [fishery, year]
    stopifnot(all(apply(r1m$catch_pred_fya, c(1L, 2L), sum)[catch_fy <= 0] == 0))

    # The within-age length-selectivity check (post hoc, no refit): O1-mid's
    # fitted catch-at-age, spread over length by the mid-year length-at-age
    # distribution with SS3 B2e's length selectivity of the fleet applied
    # within each age (each age's length distribution multiplied by the
    # selectivity curve and renormalised), as SS3 forms a fishery's length
    # composition. Tails pooled and the small constant added as in opal's
    # get_length_like().
    sizeselex = as.data.table(rep_ss3$sizeselex)[Factor == "Lsel" & Yr == cfg$selectivity$reference_year]
    len_cols = setdiff(names(sizeselex), c("Factor", "Fleet", "Yr", "Sex", "Label"))
    stopifnot(length(len_cols) == length(len_lower),
              all(abs(as.numeric(len_cols) - dat$len_mid) < 1e-8))  # columns are bin mid-points
    pla_mid = opal:::get_pla(dat$len_lower, dat$len_upper, eg_mid$Len_Mid, eg_mid$SD_Mid)
    if (nrow(pla_mid) != length(len_lower)) pla_mid = t(pla_mid)  # [length, age]
    stopifnot(nrow(pla_mid) == length(len_lower), ncol(pla_mid) == dat$n_age)
    lf_add = dat$lf_addtocomp %||% 1e-8

    rows = list(); k = 0L; off = 0L
    for (j in seq_along(dat$lf_n_f)) {
        f = dat$lf_fishery_f[j]
        bins = dat$lf_minbin[f]:dat$lf_maxbin[f]
        sl = as.numeric(sizeselex[Fleet == fl$ss3_fleet[f], ..len_cols])
        pw = t(pla_mid) * rep(sl, each = ncol(pla_mid))           # [age, length]
        pw = pw / pmax(rowSums(pw), 1e-300)
        for (i in seq_len(dat$lf_n_f[j])) {
            k = k + 1L
            y = dat$lf_year_fi[[j]][i]
            obs = dat$lf_obs_flat[off + seq_along(bins)]
            off = off + length(bins)
            ls = c(r1m$catch_pred_fya[f, y, ] %*% pw)
            if (min(bins) > 1L) ls[min(bins)] = sum(ls[1:min(bins)])
            if (max(bins) < length(ls)) ls[max(bins)] = sum(ls[max(bins):length(ls)])
            ls = ls[bins] + lf_add
            rows[[k]] = data.table(fishery = f, year = y, n = dat$lf_n_fi[[j]][i],
                                   bin = len_lower[bins], obs = obs / sum(obs), pred = r1m$lf_pred_row[[k]],
                                   pred_lensel = ls / sum(ls))
        }
    }
    lf_o1m_all = rbindlist(rows)
    lf_ss3_all = as.data.table(rep_ss3$lendbase)[, .(ss3_fleet = Fleet, year = Yr, n = Nsamp_adj,
                                                      bin = Bin, obs = Obs, pred = Exp)]
    lf_ss3_all[, fishery := fl$fishery[match(ss3_fleet, fl$ss3_fleet)]]
    # opal's year index (1 = SS3's start year) of SS3's calendar years
    lf_ss3_all[, year_i := year - rep_ss3$startyr + 1L]
    stopifnot(all(lf_ss3_all$year_i %in% dat$years))
    no_catch = as.data.table(which(catch_fy <= 0, arr.ind = TRUE))
    setnames(no_catch, c("fishery", "year"))
    no_catch_lf = unique(lf_o1m_all[no_catch, on = .(fishery, year), nomatch = NULL][, .(fishery, year)])
    lf_o1m = lf_o1m_all[!no_catch_lf, on = .(fishery, year)]
    lf_ss3 = lf_ss3_all[!no_catch_lf, on = .(fishery, year_i = year)]
    stopifnot(uniqueN(lf_o1m[, .(fishery, year)]) == uniqueN(lf_ss3[, .(fishery, year)]))
    print(no_catch_lf)

    agg = function(d, col = "pred") d[, .(obs = sum(n * obs) / sum(n), pred = sum(n * get(col)) / sum(n)),
                                       by = .(fishery, bin)]
    pearson = function(d) d[, .(pearson_rmse = sqrt(mean(((obs - pred) / sqrt(pred * (1 - pred) / n))^2)),
                                n_years = uniqueN(year)), by = fishery]
    comps = merge(agg(lf_ss3)[, .(fishery, bin, obs_ss3 = obs, pred_ss3 = pred)],
                  agg(lf_o1m)[, .(fishery, bin, obs = obs, pred_o1_mid = pred)],
                  by = c("fishery", "bin"), all = TRUE)
    comps = merge(comps, agg(lf_o1m, "pred_lensel")[, .(fishery, bin, pred_o1_mid_lensel = pred)],
                  by = c("fishery", "bin"), all = TRUE)
    comps[, name := fl$name[fishery]]
    comps = comps[, .(fishery, name, bin, obs = round(obs, 7), obs_ss3 = round(obs_ss3, 7),
                      pred_ss3 = round(pred_ss3, 7), pred_o1_mid = round(pred_o1_mid, 7))]
    setorder(comps, fishery, bin)
    fwrite(comps, file.path(dir_script, "wp-fits-comps.csv"))
    comp_stats = merge(pearson(lf_ss3)[, .(fishery, n_years, pearson_rmse_ss3 = pearson_rmse)],
                       pearson(lf_o1m)[, .(fishery, n_years_opal = n_years, pearson_rmse_o1_mid = pearson_rmse)],
                       by = "fishery")
    print(comp_stats)

    # Mean and SD of length of the aggregated compositions (bin centres),
    # unrounded, for the text and the within-age length-selectivity check
    comps_full = merge(agg(lf_o1m)[, .(fishery, bin, obs, pred_o1_mid = pred)],
                       agg(lf_o1m, "pred_lensel")[, .(fishery, bin, pred_o1_mid_lensel = pred)],
                       by = c("fishery", "bin"))
    comps_full = merge(comps_full, agg(lf_ss3)[, .(fishery, bin, pred_ss3 = pred)], by = c("fishery", "bin"))
    m_sd = function(x, p) { m = sum(x * p); c(m, sqrt(sum(p * (x - m)^2))) }
    mean_len = comps_full[, {x = bin + bin_width / 2
                             a = m_sd(x, obs); b = m_sd(x, pred_ss3); c = m_sd(x, pred_o1_mid)
                             e = m_sd(x, pred_o1_mid_lensel)
                             .(mean_obs = a[1], mean_ss3 = b[1], mean_o1_mid = c[1], mean_o1_mid_lensel = e[1],
                               sd_obs = a[2], sd_ss3 = b[2], sd_o1_mid = c[2], sd_o1_mid_lensel = e[2])},
                          by = fishery]
    lensel = mean_len[, .(fishery, name = fl$name[fishery], n_years = comp_stats$n_years[match(fishery, comp_stats$fishery)],
                          mean_obs, mean_ss3, mean_o1_mid, mean_o1_mid_lensel,
                          sd_obs, sd_ss3, sd_o1_mid, sd_o1_mid_lensel,
                          mean_diff_ss3 = mean_ss3 - mean_obs, mean_diff_o1_mid = mean_o1_mid - mean_obs,
                          mean_diff_o1_mid_lensel = mean_o1_mid_lensel - mean_obs,
                          sd_ratio_ss3 = sd_ss3 / sd_obs, sd_ratio_o1_mid = sd_o1_mid / sd_obs,
                          sd_ratio_o1_mid_lensel = sd_o1_mid_lensel / sd_obs)]
    fwrite(lensel[, lapply(.SD, function(v) if (is.numeric(v) && !is.integer(v)) signif(v, 6) else v)],
           file.path(dir_script, "wp-fits-lensel-check.csv"))
    print(lensel)

#_____________________________________________________________________________
# Selectivity-at-length by fleet
    # Both models use length-based double normals (SS3 pattern 24 or a mirror)
    # (sizeselex and len_cols as in the length-composition section)
    par_sel_opal = fit_sel$fit$parameters$par_sel
    selex = rbindlist(lapply(seq_len(nrow(fl)), function(f) rbind(
        data.table(model = "SS3 B2e", fishery = f, length = dat$len_mid,
                   sel = as.numeric(sizeselex[Fleet == fl$ss3_fleet[f], ..len_cols])),
        data.table(model = sel_model, fishery = f, length = dat$len_mid,
                   sel = sel_double_normal(dat$len_mid, par_sel_opal[f, ])))))
    selex[, name := fl$name[fishery]]
    # Only the fleets whose selectivity is estimated (the others mirror one of
    # them or, F11, stay at SS3's curve)
    selex = selex[fishery %in% as.integer(cfg$selectivity$estimate)]
    selex = selex[, .(model, fishery, name, length, sel = round(sel, 6))]
    fwrite(selex, file.path(dir_script, "wp-fits-selex.csv"))

#_____________________________________________________________________________
# Numbers
    rmse_log = function(o, p) sqrt(mean(log(o / p)^2))
    sel_diff = dcast(selex, fishery + length ~ model, value.var = "sel")
    setnames(sel_diff, c("SS3 B2e", sel_model), c("ss3", "opal"))
    sel_stats = sel_diff[, .(max_abs_diff = max(abs(opal - ss3)),
                             peak_ss3 = length[which.max(ss3)], peak_opal = length[which.max(opal)]),
                         by = fishery]
    len_range = lensel[, .(
        quantity = c("mean_ss3_minus_obs_max_abs", "mean_o1_mid_minus_obs_min", "mean_o1_mid_minus_obs_max",
                     "sd_ratio_ss3_to_obs_min", "sd_ratio_ss3_to_obs_max",
                     "sd_ratio_o1_mid_to_obs_min", "sd_ratio_o1_mid_to_obs_max",
                     "mean_o1_mid_lensel_minus_obs_min", "mean_o1_mid_lensel_minus_obs_max",
                     "sd_ratio_o1_mid_lensel_to_obs_min", "sd_ratio_o1_mid_lensel_to_obs_max",
                     "n_fleets_o1_mid_mean_below_obs", "n_fleets", "n_fleet_years_without_catch_excluded"),
        value = c(max(abs(mean_diff_ss3)), min(mean_diff_o1_mid), max(mean_diff_o1_mid),
                  min(sd_ratio_ss3), max(sd_ratio_ss3), min(sd_ratio_o1_mid), max(sd_ratio_o1_mid),
                  min(mean_diff_o1_mid_lensel), max(mean_diff_o1_mid_lensel),
                  min(sd_ratio_o1_mid_lensel), max(sd_ratio_o1_mid_lensel),
                  sum(mean_diff_o1_mid < 0), .N, nrow(no_catch_lf)))]
    num = rbind(
        data.table(source = "run", model = "", quantity = c("sandbox_sha", "sandbox_clean", "opal_version",
                                                            "opal_sha", "r_version", "r4ss_version"),
                   value = c(sandbox_sha, sandbox_clean, as.character(packageVersion("opal")),
                             utils::packageDescription("opal")$RemoteSha %||% Sys.getenv("OPAL_SHA", NA_character_),
                             as.character(getRversion()), as.character(packageVersion("r4ss")))),
        repro[, .(source = "O1-mid reproduction", model = "O1-mid",
                  quantity = c(paste0(quantity, "_cached"), paste0(quantity, "_refit"), paste0(quantity, "_rel_diff")),
                  value = format(c(cached, refit, rel_diff), digits = 10))],
        data.table(source = "O2-mid diagnostics", model = "O2-mid", quantity = names(diag_o2_mid),
                   value = vapply(diag_o2_mid, function(v) format(v, digits = 6), "")),
        data.table(source = "O2-mid diagnostics", model = "O2-mid",
                   quantity = c("objective", "B0", "depletion_2020", "multistart_n_starts",
                                "multistart_n_distinct_objectives", "multistart_min_objective",
                                "multistart_max_objective", "multistart_stable", "converged",
                                "selectivity_model_shown"),
                   value = c(format(fit_summary(fit_o2_mid), digits = 8), nrow(ms_table),
                             length(unique(round(ms_table$objective))),
                             format(min(ms_table$objective), digits = 8),
                             format(max(ms_table$objective), digits = 8),
                             ms_stable, o2_mid_converged, sel_model)),
        idx[, .(source = "index fit", model = rep(c("SS3 B2e", "O1-mid"), each = 1L),
                quantity = "rmse_log_residual", value = format(c(rmse_log(obs, pred_ss3), rmse_log(obs, pred_o1_mid)), digits = 6)),
            by = name][, .(source, model, quantity = paste0(quantity, "_", name), value)],
        idx[, .(source = "index fit", model = "O1-mid vs SS3 B2e",
                quantity = paste0("max_abs_rel_diff_pred_", name),
                value = format(max(abs(pred_o1_mid / pred_ss3 - 1)), digits = 6)), by = name][, .(source, model, quantity, value)],
        melt(comp_stats, id.vars = "fishery")[, .(source = "length comps", model = fl$name[fishery],
                                                  quantity = variable, value = format(value, digits = 6))],
        melt(mean_len, id.vars = "fishery")[, .(source = "length comps aggregated", model = fl$name[fishery],
                                                quantity = variable, value = format(value, digits = 6))],
        no_catch_lf[, .(source = "length comps excluded (no catch)", model = fl$name[fishery],
                        quantity = "year", value = as.character(rep_ss3$startyr - 1L + year))],
        len_range[, .(source = "length comps aggregated, range over fleets", model = "",
                      quantity, value = format(value, digits = 4))],
        melt(sel_stats, id.vars = "fishery")[, .(source = paste("selectivity", sel_model, "vs SS3 B2e"),
                                                 model = fl$name[fishery], quantity = variable,
                                                 value = format(value, digits = 6))])
    fwrite(num, file.path(dir_script, "wp-fits-numbers.csv"))
    fwrite(ms_table, file.path(dir_script, "wp-fits-o2mid-multistart.csv"))
    print(num, nrows = 500)
