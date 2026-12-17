# Nicholas Ducharme-Barth
# 2026/12/11
# Figures for the ISC SHARKWG working paper ISC/27/SHARKWG-01/XX ("Parallel
# development of an opal model for the 2027 ISC North Pacific blue shark
# stock assessment"), made only from the cached results of the opal-sandbox
# NPO blue shark case study. Nothing is refitted and neither opal nor SS3 is
# run.
#
#   fig-bridge.png  spawning output and SSB/SSB0 along the SS3 bridge S6 -> B2e
#   fig-o0.png      O0 (opal at SS3 B2e's parameter values) against SS3 B2e
#   fig-fits.png    SS3 B2e and the opal models O0, O1, O1-noLF and O1-mid
#   fig-index.png   fits to the two indices, SS3 B2e and O1-mid
#   fig-comps.png   length compositions aggregated over years, SS3 B2e and O1-mid
#                   (fleet-years without catch left out by script 05)
#   fig-selex.png   selectivity-at-length by fleet, SS3 B2e and opal (O2-mid,
#                   or O2 if O2-mid did not converge)
#
# The last three are drawn from the CSV tables that 05-isc-sharkwg-wp-fits.r
# writes beside this script (wp-fits-*.csv); they need no sandbox cache.
#
# It also writes wp-numbers.csv, the cache values the paper's text quotes, so
# each number in the text can be traced to a cache, into this script's own
# folder.
#
# RUNS FROM an opal-sandbox checkout (https://github.com/N-DucharmeBarth/opal-sandbox):
#   OPAL_SANDBOX_DIR  root of the checkout (required). The caches read are
#                     case-studies/npo-bsh/vignettes/data/
#                       npo-bsh-ss3-bridge-cache.rds  (scripts/01-build-ss3-bridge.r)
#                       npo-bsh-opal-cache.rds        (scripts/03-convert-fit-npo-bsh-opal.r)
#                     The figures were made at sandbox commit
#                     7f940adbafca8e05a0ff368ea78b2a55e647377b (caches last
#                     changed in 114cdb5cbd854d1754a12401e18d05e80f1ba637;
#                     opal 0.2.0 02a0ad2, R 4.6.2; SS3 3.30.22.1).
#   WP_FIG_DIR        output directory (default: this script's ../static,
#                     i.e. assets/isc-sharkwg-wp-2027/static/ in
#                     opal-documentation).
# Example, from the opal-documentation root with opal-sandbox checked out
# beside it:
#   OPAL_SANDBOX_DIR=../opal-sandbox Rscript --no-init-file \
#     assets/isc-sharkwg-wp-2027/scripts/04-isc-sharkwg-wp-figures.r
#
# Copyright (c) 2026 Nicholas Ducharme-Barth
# GPL-3.0

#_____________________________________________________________________________
# Packages
    library(data.table)
    library(ggplot2)
    library(patchwork)

#_____________________________________________________________________________
# Paths
    sandbox_dir = Sys.getenv("OPAL_SANDBOX_DIR")
    if (!nzchar(sandbox_dir)) stop("Set OPAL_SANDBOX_DIR to the root of an opal-sandbox checkout.")
    dir_cache = file.path(sandbox_dir, "case-studies", "npo-bsh", "vignettes", "data")
    dir_script = dirname(this.path::this.path())
    dir_out   = Sys.getenv("WP_FIG_DIR", file.path(dir_script, "..", "static"))
    dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)

#_____________________________________________________________________________
# Caches
    bridge = readRDS(file.path(dir_cache, "npo-bsh-ss3-bridge-cache.rds"))
    opal_c = readRDS(file.path(dir_cache, "npo-bsh-opal-cache.rds"))
    B = bridge$summary
    S = opal_c$summary

#_____________________________________________________________________________
# Style (as the case-study vignette, white theme)
    theme_set(theme_bw(base_size = 11) +
              theme(legend.position = "bottom", panel.grid.minor = element_blank(),
                    strip.background = element_rect(fill = "white")))
    model_col = c("SS3 B2e" = "grey20", O0 = "#7D3C98", O1 = "#2471A3",
                  `O1-noLF` = "#CA6F1E", `O1-mid` = "#1E8449")
    save_png = function(p, name, height) {
        ggsave(file.path(dir_out, name), p, width = 8, height = height, dpi = 300, bg = "white")
    }

#_____________________________________________________________________________
# Figure 1: the SS3 bridge
    ts = copy(bridge$timeseries)
    ts[, label := factor(label, levels = bridge$labels)]
    long = melt(ts[, .(label, year, `Spawning output (1000s of pups)` = ssb, `SSB / SSB0` = depletion)],
                id.vars = c("label", "year"))
    p1 = ggplot(long, aes(year, value, colour = label)) +
        geom_line(linewidth = 0.7) +
        facet_wrap(~variable, ncol = 1, scales = "free_y") +
        scale_colour_viridis_d(option = "turbo", end = 0.95) +
        expand_limits(y = 0) + scale_y_continuous(labels = scales::comma) +
        labs(x = NULL, y = NULL, colour = NULL) +
        guides(colour = guide_legend(nrow = 2))
    save_png(p1, "fig-bridge.png", 6)

#_____________________________________________________________________________
# Figure 2: O0, opal at SS3 B2e's parameter values
    br = copy(opal_c$bridge)
    br[, year := 1970 + ts]
    o0_col = c("SS3 B2e" = "grey20", "opal O0" = "#7D3C98")
    bl = rbind(br[, .(year, series = "SS3 B2e", value = ss3)],
               br[, .(year, series = "opal O0", value = opal)])
    p2a = ggplot(bl, aes(year, value, colour = series)) + geom_line(linewidth = 0.7) +
        scale_colour_manual(values = o0_col) + expand_limits(y = 0) +
        scale_y_continuous(labels = scales::comma) +
        labs(x = NULL, y = "Spawning output\n(1000s of pups)", colour = NULL)
    p2b = ggplot(br, aes(year, rel_opal)) + geom_hline(yintercept = 0, colour = "grey50") +
        geom_line(linewidth = 0.7, colour = o0_col[["opal O0"]]) +
        scale_y_continuous(labels = scales::percent) +
        labs(x = NULL, y = "opal O0 relative\nto SS3 B2e")
    p2 = (p2a / p2b) + plot_layout(guides = "collect", heights = c(2, 1)) &
        theme(legend.position = "bottom")
    save_png(p2, "fig-o0.png", 5.5)

#_____________________________________________________________________________
# Figure 3: fits (O1's B0 is at its bound: shown in the SSB/B0 panel only)
    tr = copy(opal_c$trajectory)[model %in% names(model_col)]
    tr[, model := factor(model, levels = names(model_col))]
    tl = melt(tr[, .(model, year, `Spawning output (1000s of pups)` = ssb, `SSB / SSB0` = depletion)],
              id.vars = c("model", "year"))
    tl = tl[!(model == "O1" & variable != "SSB / SSB0")]
    p3 = ggplot(tl, aes(year, value, colour = model)) +
        geom_line(linewidth = 0.7) +
        facet_wrap(~variable, ncol = 1, scales = "free_y") +
        scale_colour_manual(values = model_col) +
        expand_limits(y = 0) + scale_y_continuous(labels = scales::comma) +
        labs(x = NULL, y = NULL, colour = NULL)
    save_png(p3, "fig-fits.png", 6)

#_____________________________________________________________________________
# Figures 4-6: fits of SS3 B2e and O1-mid, and selectivity (tables from script 05)
    fit_col = c("SS3 B2e" = "grey20", `O1-mid` = model_col[["O1-mid"]])
    fit_lty = c("SS3 B2e" = "solid", `O1-mid` = "22")
    fn = read.csv(file.path(dir_script, "wp-fits-numbers.csv"), stringsAsFactors = FALSE)
    sel_model = fn$value[fn$quantity == "selectivity_model_shown"]

    # Figure 4: indices (observed with 95% intervals from the SE used in both fits)
    ix = fread(file.path(dir_script, "wp-fits-index.csv"))
    ix[, panel := sprintf("%s (%d-%d)", name, min(year), max(year)), by = index]
    il = rbind(ix[, .(panel, year, model = "SS3 B2e", pred = pred_ss3)],
               ix[, .(panel, year, model = "O1-mid", pred = pred_o1_mid)])
    il[, model := factor(model, levels = names(fit_col))]
    p4 = ggplot(ix, aes(year)) +
        geom_pointrange(aes(y = obs, ymin = obs * exp(-1.96 * se), ymax = obs * exp(1.96 * se)),
                        colour = "grey55", size = 0.15) +
        geom_line(data = il, aes(y = pred, colour = model, linetype = model), linewidth = 0.7) +
        facet_wrap(~panel, scales = "free") +
        scale_colour_manual(values = fit_col) + scale_linetype_manual(values = fit_lty) +
        expand_limits(y = 0) +
        labs(x = NULL, y = "Index", colour = NULL, linetype = NULL)
    save_png(p4, "fig-index.png", 3.6)

    # Figure 5: length compositions aggregated over years
    cp = fread(file.path(dir_script, "wp-fits-comps.csv"))
    # The CSV's bins are labelled by their lower edges; plotted at their centres
    bw = diff(sort(unique(cp$bin)))[1]
    cp[, bin := bin + bw / 2]
    cp[, panel := factor(sprintf("%d: %s", fishery, name), levels = unique(sprintf("%d: %s", fishery, name)))]
    cl = rbind(cp[, .(panel, bin, model = "SS3 B2e", pred = pred_ss3)],
               cp[, .(panel, bin, model = "O1-mid", pred = pred_o1_mid)])
    cl[, model := factor(model, levels = names(fit_col))]
    p5 = ggplot(cp, aes(bin)) +
        geom_col(aes(y = obs), fill = "grey82", width = bw * 0.9) +
        geom_line(data = cl, aes(y = pred, colour = model, linetype = model), linewidth = 0.6) +
        facet_wrap(~panel, ncol = 4, scales = "free_y") +
        scale_colour_manual(values = fit_col) + scale_linetype_manual(values = fit_lty) +
        labs(x = "Length (cm)", y = "Proportion", colour = NULL, linetype = NULL) +
        theme(strip.text = element_text(size = 7), axis.text = element_text(size = 7))
    save_png(p5 + theme(strip.text = element_text(size = 6.5)), "fig-comps.png", 8)

    # Figure 6: selectivity-at-length of the fleets with estimated selectivity
    sx = fread(file.path(dir_script, "wp-fits-selex.csv"))
    sx[, panel := factor(sprintf("%d: %s", fishery, name), levels = unique(sprintf("%d: %s", fishery, name)))]
    sel_lab = if (sel_model == "O2-mid") "O2-mid" else "O2 (not converged)"
    sx[, model := factor(ifelse(model == "SS3 B2e", "SS3 B2e", sel_lab), levels = c("SS3 B2e", sel_lab))]
    sel_col = setNames(c("grey20", "#C0392B"), c("SS3 B2e", sel_lab))
    sel_lty = setNames(c("solid", "22"), c("SS3 B2e", sel_lab))
    p6 = ggplot(sx, aes(length, sel, colour = model, linetype = model)) +
        geom_line(linewidth = 0.6) +
        facet_wrap(~panel, ncol = 4) +
        scale_colour_manual(values = sel_col) + scale_linetype_manual(values = sel_lty) +
        scale_y_continuous(breaks = c(0, 0.5, 1)) +
        labs(x = "Length (cm)", y = "Selectivity", colour = NULL, linetype = NULL) +
        theme(strip.text = element_text(size = 7), axis.text = element_text(size = 7))
    save_png(p6, "fig-selex.png", 8)

#_____________________________________________________________________________
# Numbers quoted in the paper
    num = rbind(
        B[, .(source = "bridge$summary", model = step, quantity = "nll", value = nll)],
        B[, .(source = "bridge$summary", model = step, quantity = "ssb0", value = ssb0)],
        B[, .(source = "bridge$summary", model = step, quantity = "depletion_2020", value = depletion)],
        B[, .(source = "bridge$summary", model = step, quantity = "n_par", value = n_par)],
        S[, .(source = "opal_cache$summary", model, quantity = "B0", value = B0)],
        S[, .(source = "opal_cache$summary", model, quantity = "depletion_2020", value = depletion_2020)],
        S[, .(source = "opal_cache$summary", model, quantity = "n_par", value = n_par)],
        S[, .(source = "opal_cache$summary", model, quantity = "max_gradient", value = max_gradient)],
        S[, .(source = "opal_cache$summary", model, quantity = "check_passes", value = as.numeric(check_passes))],
        data.table(source = "opal_cache$bridge", model = "O0",
                   quantity = c("rel_diff_ssb_first_year", "rel_diff_ssb_max_abs", "year_of_max_abs"),
                   value = c(br$rel_opal[1], max(abs(br$rel_opal)), br$year[which.max(abs(br$rel_opal))])),
        data.table(source = "opal_cache$o2_multistart", model = "O2",
                   quantity = c("n_starts", "n_distinct_objectives"),
                   value = c(nrow(opal_c$o2_multistart$table),
                             length(unique(round(opal_c$o2_multistart$table$objective))))),
        data.table(source = "opal_cache$checks", model = "conversion",
                   quantity = c("n_checks", "n_checks_pass"),
                   value = c(nrow(opal_c$checks), sum(opal_c$checks$pass))))
    fwrite(num, file.path(dir_script, "wp-numbers.csv"))
    cat(sprintf("opal cache: created %s, opal %s (%s), R %s\n", opal_c$created,
                opal_c$session$opal, opal_c$session$opal_sha, opal_c$session$r))
    cat(sprintf("bridge cache: made %s, SS3 %s\n", bridge$made_at, bridge$ss3_version))
    print(num, nrows = 200)
