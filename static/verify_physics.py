#!/usr/bin/env python3
"""Reproducible numerical checks for image summation and scaling, without LAMMPS."""
from __future__ import annotations
import copy
import itertools
from pathlib import Path
import numpy as np
from siterm_core import CrossPotential, load_frames, load_parameters
from scan_siterm_lambda import write_csv

ROOT=Path(__file__).resolve().parent


def main():
    params=load_parameters(ROOT/"current_best_parameters.json")
    potential=CrossPotential(params)
    frames=load_frames(ROOT/"input/dft_structures.xyz")
    frame=next(f for f in frames if f["termination"]=="Siterm" and f["gap_A"]==1.46)
    original=potential.evaluate(frame)
    checks=[]
    def check(name,error,tolerance):
        checks.append(dict(check=name,error=float(error),tolerance=tolerance,passed=bool(error<tolerance)))
        if error>=tolerance:raise AssertionError(checks[-1])
    # Direct coefficient scaling must agree with scaling E and F outputs.
    for lam in (0.,.5,.75,1.25,1.5):
        p=copy.deepcopy(params)
        for k in ("D0_CC_eV","D0_CSi_eV","C6_CSi_eV_A6"):p[k]*=lam
        result=CrossPotential(p).evaluate(frame)
        for k in ("E_bind_eV","F_normal_eV_A"):
            check(f"coefficient_scaling_lambda{lam}_{k}",abs(result[k]-lam*original[k]),1e-10)
    # A 2x2 in-plane supercell must have four times extensive E and F,
    # despite using a different set of periodic images at the same cutoff.
    large=copy.deepcopy(frame);cell=frame["cell"]
    large["pos"]=np.concatenate([frame["pos"]+i*cell[0]+j*cell[1] for i,j in itertools.product(range(2),repeat=2)])
    large["types"]=np.tile(frame["types"],4)
    large["cell"]=cell.copy();large["cell"][:2]*=2
    r=potential.evaluate(large)
    for k in ("E_bind_eV","F_normal_eV_A"):
        check(f"supercell_extensivity_{k}",abs(r[k]-4*original[k]),1e-9)
    translated=copy.deepcopy(frame);translated["pos"]+=np.array([3.123,-1.876,4.1])
    r=potential.evaluate(translated)
    for k in ("E_bind_eV","F_normal_eV_A"):
        check(f"translation_invariance_{k}",abs(r[k]-original[k]),1e-9)
    # The current saved table is an independent supplied artifact.
    lines=(ROOT/"potentials/best_dispersion.table").read_text().splitlines()
    i=lines.index("DISP_CSI")+2
    while not lines[i].strip():i+=1
    table=np.loadtxt(lines[i:i+4000])
    check("regenerated_table_energy",np.max(abs(table[:,2]-potential.u)),1e-12)
    check("regenerated_table_force",np.max(abs(table[:,3]-potential.f)),1e-12)
    # Re-extracting raw DFT E and F must reproduce the supplied DFT CSV.
    import csv
    with (ROOT/"input/dft_original_summary.csv").open(encoding="utf-8-sig") as f:
        source={float(r["gap_A"]):r for r in csv.DictReader(f) if r["termination"]=="Si-terminated"}
    with (ROOT/"results/data/dft_reference.csv").open(encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            ref=source[float(row["gap_A"])]
            check(f"DFT_energy_d{row['gap_A']}",abs(float(ref["binding_energy_J_m2"])-float(row["E_bind_J_m2"])),1e-10)
            if row["force_valid"]=="True":
                check(f"DFT_force_d{row['gap_A']}",abs(float(ref["normal_force_density_GPa"])-float(row["traction_GPa"])),1e-9)
    write_csv(ROOT/"results/data/independent_numerical_checks.csv",checks)
    print(f"{len(checks)} numerical checks passed; this is not a LAMMPS execution.")


if __name__=="__main__":main()
