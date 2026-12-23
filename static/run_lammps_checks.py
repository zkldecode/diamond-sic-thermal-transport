#!/usr/bin/env python3
"""Run exported LAMMPS single points and verify energy, force and reference closure."""
from __future__ import annotations
import argparse
import csv
import json
import math
import os
from pathlib import Path
import re
import shlex
import subprocess
from scan_siterm_lambda import write_csv
from siterm_core import EV_A2_TO_J_M2, EV_A3_TO_GPA

NUMBER=r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][-+]?\d+)?"
RESULT=re.compile(rf"^STATIC_RESULT\s+({NUMBER})\s+({NUMBER})\s+({NUMBER})\s+({NUMBER})\s*$",re.M)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jobs",type=Path,default=Path(__file__).resolve().parent/"results/lammps_jobs")
    p.add_argument("--lammps",default=os.environ.get("LAMMPS_CMD","lmp_mpi"))
    p.add_argument("--timeout",type=float,default=300.)
    args=p.parse_args();root=args.jobs.resolve()
    with (root/"jobs.csv").open(encoding="utf-8-sig") as f: jobs=list(csv.DictReader(f))
    command=shlex.split(args.lammps)
    if not command:raise ValueError("Empty LAMMPS command")
    (root/"logs").mkdir(exist_ok=True)
    # Failures stop immediately and preserve all completed rows.
    results=[]
    for index,job in enumerate(jobs,1):
        run=subprocess.run(command+["-in",job["input_file"],"-log","none"],cwd=root,
                           text=True,capture_output=True,timeout=args.timeout)
        log=root/"logs"/(job["job_id"]+".log")
        log.write_text(run.stdout+"\n"+run.stderr)
        match=RESULT.search(run.stdout)
        if run.returncode or not match:
            raise RuntimeError(f"LAMMPS failed ({run.returncode}): {log}")
        total,cross,force,area=map(float,match.groups())
        if not all(math.isfinite(x) for x in (total,cross,force,area)) or area<=0:
            raise ValueError(f"Nonfinite result: {log}")
        row=dict(job, E_total_eV=total,E_bind_eV=cross,F_normal_eV_A=force,area_A2=area,
                 E_bind_J_m2=cross/area*EV_A2_TO_J_M2,traction_GPa=force/area*EV_A3_TO_GPA,
                 E_difference_from_python_eV=cross-float(job["expected_E_bind_eV"]),
                 F_difference_from_python_eV_A=force-float(job["expected_F_normal_eV_A"]))
        results.append(row);write_csv(root/"lammps_results_partial.csv",results)
        print(f"[{index}/{len(jobs)}] {job['job_id']}: E={cross:.8g} eV; F={force:.8g} eV/A",flush=True)
    refs={r["reference_type"]:r["E_total_eV"] for r in results if r["config_role"]=="reference"}
    if set(refs)!={"diamond","SiC_Si_terminated"}:raise ValueError("Missing reference calculations")
    failures=[]
    for row in results:
        closure=row["E_total_eV"]-sum(refs.values())-row["E_bind_eV"] if row["config_role"]=="interface" else 0.
        row["reference_closure_error_eV"]=closure
        row["E_bind_reference_eV"]=row["E_bind_eV"]+closure if row["config_role"]=="interface" else ""
        row["passed"]=abs(closure)<1e-4 and abs(row["E_difference_from_python_eV"])<2e-5 and abs(row["F_difference_from_python_eV_A"])<2e-5
        if not row["passed"]:failures.append(row["job_id"])
    write_csv(root/"lammps_results_checked.csv",results)
    (root/"lammps_validation.json").write_text(json.dumps(dict(lammps_executed=True,
        command=args.lammps,passed=not failures,failed_jobs=failures,job_count=len(jobs)),indent=2))
    if failures:raise RuntimeError(f"Validation failed in {len(failures)} jobs; inspect lammps_results_checked.csv")
    print("All LAMMPS energy, force and reference-closure checks passed.")


if __name__=="__main__":main()
