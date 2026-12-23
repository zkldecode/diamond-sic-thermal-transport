#!/usr/bin/env python3
"""Rebase bath energies within each run; preserve LAMMPS tally signs.

The raw files are never overwritten. Only Python's standard library is used.
This works whether a LAMMPS version resets Langevin tallies at run boundaries
or preserves them: the offset is read from the SAME stage's initial row.
"""
import argparse
import json
import math
from pathlib import Path

STAGES = (("Ener_equ0", "relax_steps"), ("Ener_equ", "production_steps"),
          ("Ener_pdos", "pdos_steps"))


def read_rows(path):
    rows = []
    for line in path.read_text().splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        values = [float(v) for v in line.split()]
        if len(values) != 4 or not all(math.isfinite(v) for v in values):
            raise ValueError("Expected four finite columns in " + path.name)
        if rows and values[1] <= rows[-1][1]:
            raise ValueError("Times must strictly increase in " + path.name)
        rows.append(values)
    if len(rows) < 2 or abs(rows[0][1]) > 1e-10:
        raise ValueError(path.name + " must contain its time=0 row and later samples.")
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--directory", type=Path, default=Path("."))
    args = ap.parse_args()
    cfg = json.loads((args.directory/"settings.json").read_text())
    prepared, audit = [], {}
    for name, steps in STAGES:
        rows = read_rows(args.directory/(name+"_raw.dat"))
        duration = cfg[steps]*cfg["dt_ps"]
        if not math.isclose(rows[-1][1], duration, rel_tol=1e-8, abs_tol=1e-9):
            raise ValueError(f"{name}: expected complete stage of {duration} ps; got {rows[-1][1]} ps.")
        ehot0, ecold0 = rows[0][2:4]
        text = ["# global_step stage_time_ps E_hot_eV E_cold_eV",
                "# Same-stage raw first row subtracted; original LAMMPS energy signs retained."]
        for step, time, ehot, ecold in rows:
            text.append(f"{int(step)} {time:.15g} {ehot-ehot0:.15g} {ecold-ecold0:.15g}")
        prepared.append((args.directory/(name+".dat"), "\n".join(text)+"\n"))
        audit[name] = {"rows": len(rows), "duration_ps": rows[-1][1],
                       "subtracted_hot_eV": ehot0, "subtracted_cold_eV": ecold0,
                       "hot_final_eV": rows[-1][2]-ehot0,
                       "cold_final_eV": rows[-1][3]-ecold0}
    for path, text in prepared:
        path.write_text(text)
    (args.directory/"energy_rebase.json").write_text(json.dumps(audit, indent=2)+"\n")
    print("Energy files rebased to their own stage starts; raw files preserved.")


if __name__ == "__main__":
    main()
