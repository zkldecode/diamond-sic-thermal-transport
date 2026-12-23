"""Plot the verified finite-bias response for released-end trajectories."""
from pathlib import Path
import csv


def plot(folder, summary, fits):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.ticker import MultipleLocator

    folder = Path(folder)
    style = {250: ("#245F87", "o"), 450: ("#A74E22", "s")}
    options = {
        "font.family": "serif", "font.serif": ["Times New Roman", "Liberation Serif", "DejaVu Serif"],
        "mathtext.fontset": "stix", "font.size": 10, "axes.linewidth": .8,
        "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
        "xtick.major.size": 3.2, "ytick.major.size": 3.2, "axes.edgecolor": "#283036",
        "legend.frameon": False, "pdf.fonttype": 42, "savefig.facecolor": "white",
    }
    with plt.rc_context(options):
        fig, (af, ar) = plt.subplots(1, 2, figsize=(7.45, 3.05))
        fig.subplots_adjust(left=.088, right=.98, bottom=.18, top=.872, wspace=.39)
        # Draw the broader 450 K bars first. Both series use the exact bath values.
        for temp in (450,250):
            rows = sorted((r for r in summary if int(r["T0_K"]) == temp),
                          key=lambda r: int(r["bath_dT_K"]))
            f = next(r for r in fits if int(r["T0_K"]) == temp)
            def series(key):
                return [float(r[key]) for r in rows]
            delta, flux = series("jump_K_mean"), series("J_GW_m2_mean")
            color, marker = style[temp]
            points = dict(fmt=marker, color=color, mec=color, mfc="white" if temp==250 else color,
                          ms=6 if temp==250 else 4, mew=1.0, capsize=2.7 if temp==250 else 4.1,
                          elinewidth=.95, linestyle="none", zorder=3 if temp==250 else 2)
            af.errorbar(delta, flux, xerr=series("jump_K_SD"), yerr=series("J_GW_m2_SD"), **points)
            xs = [delta[0],delta[-1]]
            slope, intercept = float(f["G_free_GW_m2K_mean"]), float(f["intercept_GW_m2_mean"])
            af.plot(xs, [slope*x+intercept for x in xs],color=color,lw=1.15,zorder=1)
            ar.errorbar(series("bath_dT_K"),series("R_m2K_GW_mean"),yerr=series("R_m2K_GW_SD"),**points)
        af.set(title="(a)  Heat flux and interfacial jump", xlabel=r"Interfacial temperature jump, $\Delta T$ (K)",
               ylabel=r"Heat flux, $J$ (GW m$^{-2}$)", xlim=(0,73), ylim=(0,80))
        af.xaxis.set_major_locator(MultipleLocator(15)); af.yaxis.set_major_locator(MultipleLocator(20))
        ar.set(title="(b)  Resistance and bath difference", xlabel="Bath temperature difference (K)",
               ylabel=r"Resistance, $R_\mathrm{K}$ (m$^2$ K GW$^{-1}$)", xticks=[25,50,100],xlim=(13,112))
        # The visible range is based on the data-space mean ± SD of every condition.
        bounds=[float(r["R_m2K_GW_mean"])+sign*float(r["R_m2K_GW_SD"]) for r in summary for sign in (-1,1)]
        pad=(max(bounds)-min(bounds))*.13
        ar.set_ylim(min(bounds)-pad,max(bounds)+pad)
        ar.yaxis.set_major_locator(MultipleLocator(.10))
        for axis in (af,ar):
            axis.title.set_fontsize(11); axis.tick_params(pad=3)
        legend = [Line2D([],[],ls="none",marker=marker,color=color,mfc="white" if temp==250 else color,
                         markersize=5.3 if temp==250 else 4,label=f"{temp} K") for temp,(color,marker) in style.items()]
        af.legend(handles=legend,loc="upper left",handlelength=1,handletextpad=.35,
                  borderaxespad=.5,labelspacing=.28,fontsize=9)
        for ext in ("pdf","png"):
            fig.savefig(folder/("linear_response."+ext),dpi=500)
        plt.close(fig)


if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results",type=Path,help="directory containing summary_by_bias.csv and linear_fit.csv")
    folder=parser.parse_args().results
    def load(name):
        with (folder/name).open(encoding="utf-8-sig") as stream:
            return list(csv.DictReader(stream))
    plot(folder,load("summary_by_bias.csv"),load("linear_fit.csv"))
