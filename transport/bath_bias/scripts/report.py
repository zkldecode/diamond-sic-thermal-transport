"""Condition means, within-temperature paired contrasts, and current–jump fits."""
import math
import os
import statistics as stat

from transport import line_fit, write_csv


T95 = 4.302652729696142   # t(df=2), two-sided 95%
T975 = 6.20534681657074   # t(df=2), two-sided 97.5%, for two-group Bonferroni bounds
BIASES = (25, 50, 100)
FIT_METRICS = ("G_free_GW_m2K", "intercept_GW_m2", "G_origin_GW_m2K", "R2_free",
               "G_25_50_origin_GW_m2K", "J100_extra_vs_low_GW_m2", "J100_extra_vs_low_pct")


def estimates(values, name):
    fields = [name + suffix for suffix in ("_mean", "_SD", "_CI95_lo", "_CI95_hi")]
    if len(values) != 3:
        return dict.fromkeys(fields)
    mean, sd = stat.mean(values), stat.stdev(values)
    half = T95 * sd / math.sqrt(3)
    return dict(zip(fields, (mean, sd, mean - half, mean + half)))


def difference_of_means(high_t, low_t, name):
    """Pointwise 95% difference interval, valid under arbitrary cross-group dependence
    if individual t intervals have their nominal coverage."""
    fields = [name + suffix for suffix in ("_mean", "_CI95_lo", "_CI95_hi")]
    if len(high_t) != 3 or len(low_t) != 3:
        return dict.fromkeys(fields)
    diff = stat.mean(high_t) - stat.mean(low_t)
    radius = T975 * (stat.stdev(high_t) + stat.stdev(low_t)) / math.sqrt(3)
    return dict(zip(fields, (diff, diff - radius, diff + radius)))


def fit_seed(combo):
    # Ordered by imposed bias: 25, 50, 100 K. The x coordinate is the measured jump.
    x = [r["jump_K"] for r in combo]
    y = [r["J_GW_m2"] for r in combo]
    if len(set(x)) < 2:
        return None
    slope, intercept, r2 = line_fit(x, y)

    def origin_slope(xvalues, yvalues):
        return sum(a*b for a, b in zip(xvalues, yvalues)) / sum(a*a for a in xvalues)

    low_g = origin_slope(x[:2], y[:2])
    predicted = low_g * x[2]
    extra = y[2] - predicted
    return dict(G_free_GW_m2K=slope, intercept_GW_m2=intercept,
                G_origin_GW_m2K=origin_slope(x, y), R2_free=r2,
                G_25_50_origin_GW_m2K=low_g, J100_extra_vs_low_GW_m2=extra,
                J100_extra_vs_low_pct=100 * extra / predicted)


def summarize(folder, temps, records):
    good = {(r["T0_K"], r["bath_dT_K"], r["seed"]): r for r in records if r["status"] == "ok"}
    seeds = (1, 2, 3)

    def values(t, bias, key):
        return [good[t, bias, s][key] for s in seeds if (t, bias, s) in good]

    def paired(t, bias, ref):
        return [good[t, bias, s]["R_m2K_GW"] - good[t, ref, s]["R_m2K_GW"] for s in seeds
                if (t, bias, s) in good and (t, ref, s) in good]

    summary, differences, fits, singles = [], [], [], []
    for t in temps:
        for b in BIASES:
            row = dict(T0_K=t, bath_dT_K=b, hot_set_K=t+b/2, cold_set_K=t-b/2,
                       n_expected=3, n_valid=len(values(t, b, "jump_K")))
            for key in ("jump_K", "J_GW_m2", "R_m2K_GW", "T_interface_mean_K", "T_mobile_mean_K"):
                row.update(estimates(values(t, b, key), key))
            summary.append(row)
        for b, base in ((25, 100), (50, 100), (25, 50)):
            delta = paired(t, b, base)
            row = dict(T0_K=t, bath_dT_K=b, reference_dT_K=base, n_pairs=len(delta))
            row.update(estimates(delta, "R_minus_reference_m2K_GW"))
            # Also supply a conservative contrast without using seed pairing.
            unpaired = difference_of_means(values(t, b, "R_m2K_GW"),
                                           values(t, base, "R_m2K_GW"), "marginal")
            row.update(marginal_CI95_lo=unpaired["marginal_CI95_lo"],
                       marginal_CI95_hi=unpaired["marginal_CI95_hi"])
            row["percent_of_reference_mean"] = (100 * stat.mean(delta) /
                                               stat.mean(values(t, base, "R_m2K_GW"))
                                               if len(delta) == 3 else None)
            differences.append(row)
        seed_fits = []
        for seed in seeds:
            if all((t, b, seed) in good for b in BIASES):
                fit = fit_seed([good[t, b, seed] for b in BIASES])
                if fit:
                    singles.append(dict(T0_K=t, seed=seed, **fit))
                    seed_fits.append(fit)
        row = dict(T0_K=t, n_complete_seed_fits=len(seed_fits))
        for key in FIT_METRICS:
            row.update(estimates([r[key] for r in seed_fits if r[key] is not None], key))
        fits.append(row)
    def temperature_effect(lower_t):
        result = []
        for b in BIASES:
            high, low = values(450, b, "R_m2K_GW"), values(lower_t, b, "R_m2K_GW")
            row = dict(bath_dT_K=b, T_high_K=450, T_low_K=lower_t, n_high=len(high), n_low=len(low))
            row.update(difference_of_means(high, low, "R450_minus_R{}_m2K_GW".format(lower_t)))
            row.update(difference_of_means(paired(450, b, 100), paired(lower_t, b, 100),
                                           "endpoint_contrast_minus_100K_m2K_GW"))
            result.append(row)
        return result
    write_csv(folder/"seed_results.csv", records)
    write_csv(folder/"summary_by_bias.csv", summary)
    write_csv(folder/"linear_fit.csv", fits)
    write_csv(folder/"linear_fit_by_seed.csv", singles, ["T0_K", "seed", *FIT_METRICS])
    write_csv(folder/"paired_bias_effects.csv", differences)
    write_csv(folder/"endpoint_temperature_effect.csv", temperature_effect(250))
    if 350 in temps:
        write_csv(folder/"high_temperature_effect.csv", temperature_effect(350))
    return summary, fits

