#!/usr/bin/env python3
"""Compare current Si-terminal parameters and lambda-scaled curves against DFT."""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
import shutil
from pathlib import Path
import numpy as np
from siterm_core import (CrossPotential, EV_A2_TO_J_M2, EV_A3_TO_GPA, EV_A_TO_NN,
                         converter, load_frames, load_parameters, reference_match)
ROOT = Path(__file__).resolve().parent


def write_csv(path, rows):
    if not rows:
        raise ValueError(f"Empty output: {path}")
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8-sig") as handle:
        out = csv.DictWriter(handle, fieldnames=list(rows[0]))
        out.writeheader(); out.writerows(rows)


def lambda_tag(value):
    return "lambda_"+format(value, ".12g").replace(".", "p")


def export_lammps(output, frames, references, potential, lambdas, predictions, n_diamond):
    root = output/"lammps_jobs"
    for folder in ("data", "potentials", "inputs"):
        (root/folder).mkdir(parents=True, exist_ok=True)
    for name in ("C_Tersoff_sp3_Shi2021.tersoff", "SiC_Vashishta_2007.vashishta"):
        shutil.copy2(ROOT/"potentials"/name, root/"potentials"/name)
    for frame in frames + references:
        converter.write_lammps_data(frame, root/"data"/f"{frame['name']}.data", n_diamond, "top")
    jobs = []
    for lam in lambdas:
        tag = lambda_tag(lam)
        table = f"potentials/{tag}.table"
        potential.write_table(root/table, lam)
        include = f"potentials/{tag}.inc"
        (root/include).write_text(potential.include_text(lam, table))
        selected = frames + references if lam == lambdas[0] else frames
        for frame in selected:
            key = f"{tag}_{frame['name']}"
            force_command = "compute Fdia diamond reduce sum fz" if np.any(frame["types"] == 1) else ""
            force_value = "c_Fdia" if force_command else "0.0"
            text = f'''# Static single point; no fixes, constraints or minimization.
clear
units metal
dimension 3
boundary p p p
atom_style atomic
read_data data/{frame['name']}.data
include {include}
neighbor 2.0 bin
neigh_modify every 1 delay 0 check yes
group diamond type 1
compute Emorse all pair morse epair
compute Edisp all pair table epair
{force_command}
variable Fn equal {force_value}
variable A equal lx*ly
variable Ecross equal c_Emorse+c_Edisp
thermo 1
thermo_style custom step atoms pe c_Emorse c_Edisp v_Fn v_A
thermo_modify norm no
run 0
print "STATIC_RESULT $(pe:%.16g) $(v_Ecross:%.16g) $(v_Fn:%.16g) $(v_A:%.16g)"
'''
            input_file = f"inputs/{key}.lammps"
            (root/input_file).write_text(text)
            pred = predictions.get((frame["source_frame"], lam), {})
            jobs.append(dict(job_id=key, input_file=input_file, config_role=frame["config_role"],
                             reference_type=frame["reference_type"], source_frame=frame["source_frame"],
                             lambda_value=lam, gap_A=frame["gap_A"],
                             expected_E_bind_eV=pred.get("E_bind_eV", 0.),
                             expected_F_normal_eV_A=pred.get("F_normal_eV_A", 0.)))
    write_csv(root/"jobs.csv", jobs)
    print(f"Exported {len(jobs)} LAMMPS single points to {root}", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--xyz", type=Path, default=ROOT/"input/dft_structures.xyz")
    ap.add_argument("--params", type=Path, default=ROOT/"current_best_parameters.json")
    ap.add_argument("--lambdas", nargs="+", type=float, default=[.5, .75, 1., 1.25, 1.5])
    ap.add_argument("--output", type=Path, default=ROOT/"results")
    ap.add_argument("--cc-mode", choices=("repulsive", "none"), default="repulsive",
                    help="repulsive: current NEMD; none: original Si-only fit")
    ap.add_argument("--n-diamond-c", type=int, default=100)
    ap.add_argument("--dense-min", type=float, default=1.)
    ap.add_argument("--dense-max", type=float, default=3.)
    ap.add_argument("--dense-step", type=float, default=.01)
    ap.add_argument("--export-lammps", action="store_true")
    ap.add_argument("--no-plots", action="store_true")
    args = ap.parse_args()
    if any(not np.isfinite(x) or x < 0 for x in args.lambdas):
        ap.error("lambda must be finite and >= 0")
    lambdas = sorted(set(args.lambdas + [1.]))
    if len({lambda_tag(x) for x in lambdas}) != len(lambdas):
        ap.error("lambda values are too close to distinguish file names")
    if not (0 < args.dense_step and 0 < args.dense_min < args.dense_max):
        ap.error("Invalid dense scan range")
    output = args.output.resolve(); output.mkdir(parents=True, exist_ok=True)
    data = output/"data"; data.mkdir(exist_ok=True)
    params = load_parameters(args.params)
    potential = CrossPotential(params, cc_mode=args.cc_mode)
    all_frames = load_frames(args.xyz, args.n_diamond_c)
    frames = sorted([f for f in all_frames if f["termination"] == "Siterm" and f["config_role"] == "interface"], key=lambda f:f["gap_A"])
    if len(frames) < 3 or len({f["gap_A"] for f in frames}) != len(frames):
        raise ValueError("Need >=3 distinct Si-terminal gaps; separate different stackings/datasets")
    references = []
    for name in ("diamond", "SiC_Si_terminated"):
        matches = [f for f in all_frames if f["reference_type"] == name]
        if len(matches) != 1:
            raise ValueError(f"Need one unambiguous reference {name}")
        references.append(matches[0])
    ref_energy = sum(f["energy"] for f in references)
    dft, base, checks = [], [], []
    origin = frames[0]
    for frame in frames:
        for ref in references:
            err = reference_match(frame, ref, ref["reference_type"] == "diamond")
            if err > 1e-5:
                raise ValueError(f"Reference geometry mismatch {err} A; cross energy is not reference binding energy")
            checks.append(dict(check="reference_geometry", gap_A=frame["gap_A"],
                               detail=ref["reference_type"], error=err, tolerance=1e-5, passed=err<1e-5))
        if not np.array_equal(frame["types"], origin["types"]):
            raise ValueError("Atom ordering changed across scan")
        displacement = frame["pos"]-origin["pos"]
        displacement[frame["types"] == 1, 2] -= frame["gap_A"]-origin["gap_A"]
        if np.max(np.abs(displacement)) > 1e-5:
            raise ValueError("Input geometries are not a rigid separation scan")
        area = frame["area_A2"]
        fn = float(frame["forces"][frame["types"] == 1, 2].sum()) if frame["force_valid"] else np.nan
        total_fn = float(frame["forces"][:, 2].sum()) if frame["force_valid"] else np.nan
        energy = frame["energy"]-ref_energy
        dft.append(dict(source_frame=frame["source_frame"], gap_A=frame["gap_A"], area_A2=area,
                        E_total_eV=frame["energy"], E_reference_sum_eV=ref_energy,
                        E_bind_eV=energy, E_bind_J_m2=energy/area*EV_A2_TO_J_M2,
                        F_normal_eV_A=fn, F_normal_nN=fn*EV_A_TO_NN,
                        traction_GPa=fn/area*EV_A3_TO_GPA,
                        force_valid=frame["force_valid"], total_Fz_eV_A=total_fn))
        b = potential.evaluate(frame)
        base.append(b)
        # Physical derivative check uses analytic C6. LAMMPS table E and F
        # have independent interpolants, with small interpolation residuals.
        h = 1e-4
        analytic = potential.evaluate(frame, analytic=True)
        fd = -(potential.evaluate(frame, h, analytic=True)["E_bind_eV"]-
               potential.evaluate(frame, -h, analytic=True)["E_bind_eV"])/(2*h)
        err = abs(fd-analytic["F_normal_eV_A"])
        tol = 2e-5*max(1., abs(analytic["F_normal_eV_A"]))
        checks.append(dict(check="analytic_force_vs_energy_derivative", gap_A=frame["gap_A"],
                           detail="h=1e-4 A", error=err, tolerance=tol, passed=err<tol))
        if err >= tol:
            raise ValueError(f"Energy/force derivative check failed at {frame['gap_A']} A")
    derivative = -np.gradient([r["E_bind_eV"] for r in dft], [r["gap_A"] for r in dft], edge_order=2)
    for row, deriv in zip(dft, derivative):
        row["traction_from_energy_fd_GPa"] = deriv/row["area_A2"]*EV_A3_TO_GPA
    write_csv(data/"dft_reference.csv", dft)
    rows, prediction_map = [], {}
    for lam in lambdas:
        for frame, b in zip(frames, base):
            row = dict(source_frame=frame["source_frame"], lambda_value=lam, gap_A=frame["gap_A"], area_A2=frame["area_A2"])
            row.update({key: (value if key.startswith("min_") else lam*value) for key,value in b.items()})
            row["E_bind_J_m2"] = row["E_bind_eV"]/row["area_A2"]*EV_A2_TO_J_M2
            row["F_normal_nN"] = row["F_normal_eV_A"]*EV_A_TO_NN
            row["traction_GPa"] = row["F_normal_eV_A"]/row["area_A2"]*EV_A3_TO_GPA
            rows.append(row); prediction_map[(frame["source_frame"],lam)] = row
    write_csv(data/"lambda_at_dft_gaps.csv", rows)
    print(f"Read {len(frames)} Si-terminal frames; valid force points: {sum(f['force_valid'] for f in frames)}", flush=True)
    dense_gap = np.arange(args.dense_min, args.dense_max+args.dense_step*.1, args.dense_step)
    if len(dense_gap)<3:
        raise ValueError("Need >=3 dense scan points")
    dense_base = [potential.evaluate(origin, shift=float(g-origin["gap_A"])) for g in dense_gap]
    area = origin["area_A2"]
    stiffness = -np.gradient([b["F_normal_eV_A"]/area*EV_A3_TO_GPA for b in dense_base], dense_gap, edge_order=2)
    dense = []
    for lam in lambdas:
        for g,b,k in zip(dense_gap,dense_base,stiffness):
            dense.append(dict(lambda_value=lam,gap_A=float(g),
                              E_bind_J_m2=lam*b["E_bind_eV"]/area*EV_A2_TO_J_M2,
                              traction_GPa=lam*b["F_normal_eV_A"]/area*EV_A3_TO_GPA,
                              normal_stiffness_GPa_per_A=lam*k))
    write_csv(data/"lambda_dense_curves.csv", dense)
    metrics = []
    for lam in lambdas:
        chosen = [r for r in rows if r["lambda_value"] == lam]
        for maximum,label in ((float("inf"),"all_gaps"),(3.,"gap_le_3A"),(1.8,"gap_le_1p8A")):
            de=[r["E_bind_J_m2"]-d["E_bind_J_m2"] for r,d in zip(chosen,dft) if r["gap_A"]<=maximum]
            df=[r["traction_GPa"]-d["traction_GPa"] for r,d in zip(chosen,dft) if r["gap_A"]<=maximum and d["force_valid"]]
            metrics.append(dict(lambda_value=lam, region=label, n_energy=len(de), n_force=len(df),
                                energy_RMSE_J_m2=float(np.sqrt(np.mean(np.square(de)))),
                                traction_RMSE_GPa=float(np.sqrt(np.mean(np.square(df))))))
    write_csv(data/"errors_against_DFT.csv", metrics)
    summaries=[]
    for lam in lambdas:
        curve=[r for r in dense if r["lambda_value"]==lam]
        idx=int(np.argmin([r["E_bind_J_m2"] for r in curve])); minimum=curve[idx]
        roots=[]
        if lam > 0:
            for a,b in zip(curve[:-1],curve[1:]):
                if a["traction_GPa"]>0 and b["traction_GPa"]<=0:
                    roots.append(a["gap_A"]+(b["gap_A"]-a["gap_A"])*a["traction_GPa"]/(a["traction_GPa"]-b["traction_GPa"]))
        summaries.append(dict(lambda_value=lam, minimum_gap_on_grid_A=minimum["gap_A"] if lam>0 else np.nan,
                              minimum_E_bind_J_m2=minimum["E_bind_J_m2"],
                              zero_force_gap_interpolated_A=roots[0] if roots else np.nan,
                              stiffness_at_grid_min_GPa_per_A=minimum["normal_stiffness_GPa_per_A"],
                              minimum_at_scan_boundary=idx in (0,len(curve)-1)))
    write_csv(data/"curve_summary.csv", summaries)
    write_csv(data/"validation_checks.csv", checks)
    provenance = dict(parameters=params, cc_mode=args.cc_mode,lambdas=lambdas,
                      xyz_sha256=hashlib.sha256(args.xyz.read_bytes()).hexdigest(),
                      parameters_sha256=hashlib.sha256(args.params.read_bytes()).hexdigest(),
                      dft_energy_reference="DFT E(interface)-E(diamond slab)-E(Si-terminated SiC slab)",
                      model_energy_reference="cross-material pair sum; identical isolated reference geometries verified",
                      force_definition="sum of normal forces on ALL diamond atoms; positive repulsive",
                      calculation="Python periodic pair sum matching Morse and LAMMPS table linear 4000",
                      lammps_executed=False,
                      invalid_dft_force_gaps_A=[f["gap_A"] for f in frames if not f["force_valid"]],
                      max_outer_vacuum_cross_energy_eV=max(abs(b["E_across_outer_vacuum_eV"]) for b in base))
    (output/"provenance.json").write_text(json.dumps(provenance,indent=2),encoding="utf-8")
    if args.export_lammps:
        export_lammps(output, frames, references, potential, lambdas, prediction_map, args.n_diamond_c)
    if not args.no_plots:
        from plot_results import make_plots
        make_plots(output)
    print(f"Completed: {output}", flush=True)


if __name__ == "__main__":
    main()
