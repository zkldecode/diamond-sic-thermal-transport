#!/usr/bin/env python3
"""Run independent termination-specific LAMMPS binding-energy calculations.

For Cterm structures only the type 1-2 Morse+damped-C6 cross interaction is
active.  For Siterm structures only type 1-3 is active.  The other cross pair
is assigned zero Morse depth and the zero-valued dispersion-table section.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import re
import shlex
import shutil
import subprocess
import sys
from pathlib import Path


NUMBER = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][-+]?\d+)?"
RESULT_RE = re.compile(
    rf"BINDING_RESULT\s+(\S+)\s+({NUMBER})\s+"
    rf"({NUMBER})\s+({NUMBER})\s+({NUMBER})\s+({NUMBER})\s+({NUMBER})\s+({NUMBER})"
)

VALID_TARGETS = ("Cterm", "Siterm")


def parse_targets(value):
    targets = [item.strip() for item in value.split(",") if item.strip()]
    if not targets or any(target not in VALID_TARGETS for target in targets):
        raise argparse.ArgumentTypeError(
            "--targets must be Cterm, Siterm, or Cterm,Siterm"
        )
    return tuple(dict.fromkeys(targets))


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True, help="manifest.csv from converter")
    parser.add_argument("--params", default="morse_parameters.json")
    parser.add_argument("--input-script", default="in.binding_single.morse.lammps")
    parser.add_argument("--lammps", default=os.environ.get("LAMMPS_CMD", "lmp"))
    parser.add_argument("--output", default="binding_results_morse.csv")
    parser.add_argument(
        "--targets",
        type=parse_targets,
        default=VALID_TARGETS,
        help=(
            "Termination(s) to calculate. Independent fitting normally passes "
            "exactly one of Cterm or Siterm."
        ),
    )
    parser.add_argument(
        "--max-gap",
        type=float,
        default=3.0,
        help=(
            "Only calculate interface structures with 0 <= gap_A <= this "
            "value (default: 3.0 A)."
        ),
    )
    parser.add_argument("--allow-placeholder", action="store_true")
    parser.add_argument("--keep-going", action="store_true")
    return parser.parse_args()


def load_parameters(path, allow_placeholder):
    with path.open("r", encoding="utf-8") as handle:
        params = json.load(handle)
    required = (
        "D0_CC_eV",
        "alpha_CC_invA",
        "r0_CC_A",
        "D0_CSi_eV",
        "alpha_CSi_invA",
        "r0_CSi_A",
        "cutoff_A",
    )
    missing = [key for key in required if key not in params]
    if missing:
        raise ValueError(f"Missing Morse parameter(s): {', '.join(missing)}")
    if params.get("parameters_are_placeholders", False) and not allow_placeholder:
        raise ValueError(
            "Morse parameters are marked as placeholders. Fit/edit morse_parameters.json, "
            "or use --allow-placeholder only to test the workflow."
        )
    for key in required:
        params[key] = float(params[key])
        if params[key] <= 0.0:
            raise ValueError(f"{key} must be positive")
    return params


def main():
    args = parse_args()
    script_dir = Path(__file__).resolve().parent
    manifest_path = Path(args.manifest).resolve()
    manifest_dir = manifest_path.parent
    params_path = Path(args.params)
    if not params_path.is_absolute():
        params_path = (
            params_path.resolve()
            if params_path.exists()
            else (script_dir / params_path).resolve()
        )
    input_script = Path(args.input_script)
    if not input_script.is_absolute():
        input_script = (
            input_script.resolve()
            if input_script.exists()
            else (script_dir / input_script).resolve()
        )
    output_path = Path(args.output).resolve()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    log_dir = output_path.parent / "lammps_logs"
    log_dir.mkdir(parents=True, exist_ok=True)

    params = load_parameters(params_path, args.allow_placeholder)
    potential_dir = script_dir / "potentials"
    tersoff = (potential_dir / "C_Tersoff_sp3_Shi2021.tersoff").resolve()
    vashishta = (potential_dir / "SiC_Vashishta_2007.vashishta").resolve()
    for needed in (input_script, tersoff, vashishta):
        if not needed.is_file():
            raise FileNotFoundError(needed)

    command_prefix = shlex.split(args.lammps)
    if not command_prefix:
        raise ValueError("Empty LAMMPS command")
    if shutil.which(command_prefix[0]) is None and not Path(command_prefix[0]).is_file():
        raise FileNotFoundError(f"LAMMPS executable not found: {command_prefix[0]}")

    with manifest_path.open("r", newline="", encoding="utf-8") as handle:
        structures = list(csv.DictReader(handle))
    if not structures:
        raise ValueError("Manifest is empty")

    # During parameter optimization, only interface structures within the
    # requested separation range are needed. Isolated reference structures are
    # excluded because E_bind is evaluated directly from the cross-interface
    # Morse + tabulated-dispersion substyles.
    if args.max_gap is not None:
        if not math.isfinite(args.max_gap) or args.max_gap <= 0.0:
            raise ValueError("--max-gap must be a finite positive value")

        filtered_structures = []
        for item in structures:
            config_role = (item.get("config_role") or "interface").strip().lower()
            if config_role != "interface":
                continue

            try:
                gap_value = float(item.get("gap_A", "nan"))
            except (TypeError, ValueError):
                continue

            termination = (item.get("termination") or "").strip()
            if (
                termination in args.targets
                and math.isfinite(gap_value)
                and 0.0 <= gap_value <= args.max_gap
            ):
                filtered_structures.append(item)

        structures = filtered_structures
        if not structures:
            raise ValueError(
                "No interface structures satisfy the requested termination and "
                f"0 <= gap_A <= {args.max_gap:.6g} A"
            )

        print(
            f"Selected {len(structures)} interface structures with "
            f"termination={','.join(args.targets)} and "
            f"gap_A <= {args.max_gap:.6g} A"
        )

    rows = []
    failed = 0
    for index, item in enumerate(structures, start=1):
        data_path = Path(item["data_file"])
        if not data_path.is_absolute():
            data_path = (manifest_dir / data_path).resolve()
        termination = item.get("termination") or "unknown"
        gap = item.get("gap_A") or "-1"
        tag = f"{index:03d}_{termination}_d{gap}A"

        # Enforce strict termination independence.  Both cross pairs remain
        # formally assigned in LAMMPS, but the inactive pair has D0=0 and uses
        # the identically zero DISP_ZERO table section.
        if termination == "Cterm":
            active_pair = "1-2 (Cterm)"
            d0_cc = params["D0_CC_eV"]
            d0_csi = 0.0
            disp_12_section = "DISP_CC"
            disp_13_section = "DISP_ZERO"
        elif termination == "Siterm":
            active_pair = "1-3 (Siterm)"
            d0_cc = 0.0
            d0_csi = params["D0_CSi_eV"]
            disp_12_section = "DISP_ZERO"
            disp_13_section = "DISP_CSI"
        else:
            raise ValueError(f"Unsupported termination in manifest: {termination!r}")

        command = command_prefix + [
            "-in",
            str(input_script),
            "-var",
            "data_file",
            str(data_path),
            "-var",
            "tersoff_file",
            str(tersoff),
            "-var",
            "vashishta_file",
            str(vashishta),
            "-var",
            "D0_CC",
            f"{d0_cc:.16g}",
            "-var",
            "alpha_CC",
            f"{params['alpha_CC_invA']:.16g}",
            "-var",
            "r0_CC",
            f"{params['r0_CC_A']:.16g}",
            "-var",
            "D0_CSi",
            f"{d0_csi:.16g}",
            "-var",
            "alpha_CSi",
            f"{params['alpha_CSi_invA']:.16g}",
            "-var",
            "r0_CSi",
            f"{params['r0_CSi_A']:.16g}",
            "-var",
            "morse_cut",
            f"{params['cutoff_A']:.16g}",
            "-var",
            "disp_12_section",
            disp_12_section,
            "-var",
            "disp_13_section",
            disp_13_section,
            "-var",
            "termination",
            termination,
            "-var",
            "gap",
            gap,
            "-log",
            "none",
        ]
        completed = subprocess.run(command, text=True, capture_output=True)
        combined = completed.stdout + "\n" + completed.stderr
        log_path = log_dir / f"{tag}.log"
        log_path.write_text(combined, encoding="utf-8")
        match = RESULT_RE.search(combined)

        base = {
            "config_role": item.get("config_role", "interface") or "interface",
            "reference_type": item.get("reference_type", ""),
            "reference_for": item.get("reference_for", ""),
            "termination": termination,
            "gap_A": gap,
            "source_file": item.get("source_file", ""),
            "data_file": str(data_path),
            "dft_total_energy_eV": item.get("dft_total_energy_eV", ""),
            "D0_CC_eV": params["D0_CC_eV"],
            "alpha_CC_invA": params["alpha_CC_invA"],
            "r0_CC_A": params["r0_CC_A"],
            "D0_CSi_eV": params["D0_CSi_eV"],
            "alpha_CSi_invA": params["alpha_CSi_invA"],
            "r0_CSi_A": params["r0_CSi_A"],
            "active_cross_pair": active_pair,
            "effective_D0_CC_eV": d0_cc,
            "effective_D0_CSi_eV": d0_csi,
            "disp_12_section": disp_12_section,
            "disp_13_section": disp_13_section,
            "cutoff_A": params["cutoff_A"],
        }
        if completed.returncode == 0 and match:
            values = list(map(float, match.groups()[2:]))
            e_total, e_internal, e_bind, area, e_bind_a2, e_bind_jm2 = values
            base.update(
                {
                    "E_total_eV": f"{e_total:.16g}",
                    "E_internal_eV": f"{e_internal:.16g}",
                    "E_bind_eV": f"{e_bind:.16g}",
                    "area_A2": f"{area:.16g}",
                    "E_bind_eV_A2": f"{e_bind_a2:.16g}",
                    "E_bind_J_m2": f"{e_bind_jm2:.16g}",
                    "work_of_adhesion_J_m2": f"{-e_bind_jm2:.16g}",
                    "status": "ok",
                    "log_file": str(log_path),
                }
            )
            print(f"[{index}/{len(structures)}] {termination} d={gap} A: {e_bind_jm2:.6g} J/m^2")
        else:
            failed += 1
            base.update(
                {
                    "E_total_eV": "",
                    "E_internal_eV": "",
                    "E_bind_eV": "",
                    "area_A2": item.get("area_A2", ""),
                    "E_bind_eV_A2": "",
                    "E_bind_J_m2": "",
                    "work_of_adhesion_J_m2": "",
                    "status": f"failed_returncode_{completed.returncode}",
                    "log_file": str(log_path),
                }
            )
            print(f"[{index}/{len(structures)}] FAILED: see {log_path}", file=sys.stderr)
            if not args.keep_going:
                rows.append(base)
                break
        rows.append(base)

    reference_energies = {
        row["reference_type"]: float(row["E_total_eV"])
        for row in rows
        if row["status"] == "ok"
        and row["config_role"] == "reference"
        and row["reference_type"]
    }
    for row in rows:
        row["E_bind_reference_eV"] = ""
        row["E_bind_reference_eV_A2"] = ""
        row["E_bind_reference_J_m2"] = ""
        row["reference_closure_error_eV"] = ""
        if row["status"] != "ok" or row["config_role"] != "interface":
            continue
        sic_reference = {
            "Cterm": "SiC_C_terminated",
            "Siterm": "SiC_Si_terminated",
        }.get(row["termination"])
        if not sic_reference:
            continue
        if "diamond" not in reference_energies or sic_reference not in reference_energies:
            continue
        explicit = (
            float(row["E_total_eV"])
            - reference_energies["diamond"]
            - reference_energies[sic_reference]
        )
        area = float(row["area_A2"])
        explicit_a2 = explicit / area
        explicit_jm2 = explicit_a2 * 16.02176634
        closure = explicit - float(row["E_bind_eV"])
        row["E_bind_reference_eV"] = f"{explicit:.16g}"
        row["E_bind_reference_eV_A2"] = f"{explicit_a2:.16g}"
        row["E_bind_reference_J_m2"] = f"{explicit_jm2:.16g}"
        row["reference_closure_error_eV"] = f"{closure:.16g}"

    fieldnames = list(rows[0])
    with output_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    print(output_path)
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
