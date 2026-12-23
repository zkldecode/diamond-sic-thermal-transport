#!/usr/bin/env python3
"""Publication-oriented plots from the static lambda scan CSV outputs."""
from __future__ import annotations
import argparse
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager


def read(path):
    with Path(path).open(encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    for row in rows:
        for key, value in row.items():
            try: row[key] = float(value)
            except ValueError: pass
    return rows


def values(rows, key):
    return np.array([r[key] for r in rows], dtype=float)


def make_plots(output):
    output=Path(output); figs=output/"figures"; figs.mkdir(exist_ok=True)
    available={f.name for f in font_manager.fontManager.ttflist}
    font=next((f for f in ("Times New Roman","Nimbus Roman","DejaVu Serif") if f in available),"serif")
    plt.rcParams.update({"font.family":font,"font.size":10,"axes.labelsize":11,
        "axes.linewidth":.85,"lines.linewidth":1.6,"xtick.direction":"in","ytick.direction":"in",
        "xtick.top":True,"ytick.right":True,"pdf.fonttype":42,"ps.fonttype":42,
        "svg.fonttype":"none","mathtext.fontset":"stix","legend.frameon":False})
    dft=read(output/"data/dft_reference.csv")
    exact=read(output/"data/lambda_at_dft_gaps.csv")
    dense=read(output/"data/lambda_dense_curves.csv")
    lambdas=sorted({r["lambda_value"] for r in exact})
    colors=plt.get_cmap("viridis")(np.linspace(.08,.85,len(lambdas)))
    style={l:("#C43B39" if l==1 else c) for l,c in zip(lambdas,colors)}
    valid=[r for r in dft if r["force_valid"]=="True"]

    def save(fig,name):
        for ext in ("pdf","svg","png"):
            fig.savefig(figs/f"{name}.{ext}",dpi=600 if ext=="png" else 150,bbox_inches="tight",facecolor="white")
        fig.savefig(figs/f"{name}_preview.png",dpi=150,bbox_inches="tight",facecolor="white")
        plt.close(fig)

    def panel(ax,key,near):
        points=dft if key=="E_bind_J_m2" else valid
        for lam in lambdas:
            rows=[r for r in (dense if near else exact) if r["lambda_value"]==lam]
            ax.plot(values(rows,"gap_A"),values(rows,key),color=style[lam],
                    lw=2.0 if lam==1 else 1.25,label=rf"$\lambda={lam:g}$")
        ax.scatter(values(points,"gap_A"),values(points,key),s=25,c="white",edgecolors="black",
                   linewidths=.9,zorder=5,label="DFT")
        ax.axhline(0,color=".55",lw=.6,ls="--",zorder=0)
        if near: ax.set_xlim(1.15,2.6)
        else: ax.set_xlim(.85,10.1)
        ax.set_xlabel(r"Interfacial plane separation, $d$ ($\AA$)")
        ax.set_ylabel(r"Binding energy (J m$^{-2}$)" if key=="E_bind_J_m2" else "Normal traction (GPa)")
        if near:
            shown=[r[key] for r in dense+dft if 1.15<=r["gap_A"]<=2.6 and np.isfinite(float(r[key]))]
            lo,hi=min(shown),max(shown); pad=.08*(hi-lo)
            ax.set_ylim(lo-pad,hi+pad)

    fig,axs=plt.subplots(1,2,figsize=(8.1,3.5),layout="constrained")
    for ax,key,label in zip(axs,("E_bind_J_m2","traction_GPa"),("(a)","(b)")):
        panel(ax,key,True);ax.text(.03,.96,label,transform=ax.transAxes,va="top",fontweight="bold")
    axs[0].legend(fontsize=8,ncol=2,loc="lower right")
    save(fig,"Fig1_lambda_binding_and_traction")

    fig,axs=plt.subplots(1,2,figsize=(8.1,3.5),layout="constrained")
    for ax,key,label in zip(axs,("E_bind_J_m2","traction_GPa"),("(a)","(b)")):
        panel(ax,key,False);ax.text(.03,.96,label,transform=ax.transAxes,va="top",fontweight="bold")
    axs[1].legend(fontsize=8,ncol=2,loc="upper right")
    save(fig,"FigS1_full_separation_range")

    fig,axs=plt.subplots(1,2,figsize=(8.1,3.5),layout="constrained")
    for lam in lambdas:
        rows=[r for r in dense if r["lambda_value"]==lam]
        axs[0].plot(values(rows,"gap_A"),values(rows,"normal_stiffness_GPa_per_A"),color=style[lam],label=rf"$\lambda={lam:g}$")
    axs[0].set(xlim=(1.25,2.2),ylim=(-100,1000),xlabel=r"Plane separation, $d$ ($\AA$)",
               ylabel=r"Normal stiffness (GPa $\AA^{-1}$)")
    axs[0].axhline(0,color=".5",lw=.6,ls="--")
    axs[0].legend(fontsize=8)
    axs[1].scatter(values(valid,"gap_A"),values(valid,"traction_GPa"),s=25,facecolors="white",edgecolors="black",label="DFT: slab force sum",zorder=3)
    axs[1].plot(values(dft,"gap_A"),values(dft,"traction_from_energy_fd_GPa"),"--",color="#47769B",label="DFT: energy finite difference")
    baseline=[r for r in dense if r["lambda_value"]==1.]
    axs[1].plot(values(baseline,"gap_A"),values(baseline,"traction_GPa"),color=style[1.],label=r"Model: $\lambda=1$")
    axs[1].set(xlim=(1.25,2.6),ylim=(-55,180),xlabel=r"Plane separation, $d$ ($\AA$)",ylabel="Normal traction (GPa)")
    axs[1].axhline(0,color=".5",lw=.6,ls="--");axs[1].legend(fontsize=8)
    for ax,label in zip(axs,("(a)","(b)")):
        ax.text(.03,.96,label,transform=ax.transAxes,va="top",fontweight="bold")
    save(fig,"FigS2_stiffness_and_force_diagnostic")
    (output/"plot_font.txt").write_text(f"Font used: {font}\nTimes New Roman is selected automatically when installed.\n")
    print(f"Saved figures to {figs}")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,default=Path(__file__).resolve().parent/"results")
    make_plots(p.parse_args().output)
