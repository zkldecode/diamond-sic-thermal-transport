#!/usr/bin/env python3
"""Prepare an atomic Si-terminated SiC/diamond slab; standard library only.

Two input types: 1=C everywhere, 2=Si. A real interface_z_A is REQUIRED.
Three input types: 1=diamond C, 2=SiC C, 3=SiC Si.
No graphene, mixed termination, or periodically wrapped material slabs.
Coordinates and atom IDs are preserved; nonperiodic z image flags are reset.
"""
import argparse
import collections
import json
import math
from pathlib import Path
import re
import sys


def require(condition, message):
    if not condition:
        raise ValueError(message)


def numeric(value, name, positive=True, integer=False):
    require(not isinstance(value, bool) and isinstance(value, (int, float)),
            name + " must be numeric.")
    require(math.isfinite(value), name + " must be finite.")
    if positive:
        require(value > 0, name + " must be positive.")
    if integer:
        require(int(value) == value, name + " must be an integer.")
    return value


def read_atomic_data(path):
    raw = path.read_text(encoding="utf-8-sig").splitlines()
    require(bool(raw), "Empty data file.")
    sections = {}
    header = []
    active = None
    allowed = {"Masses", "Atoms", "Velocities", "Pair Coeffs", "PairIJ Coeffs"}
    atom_style = ""
    for line in raw[1:]:
        body, _, comment = line.partition("#")
        body = body.strip()
        if not body:
            continue
        if re.match(r"^[A-Za-z]", body):
            require(body in allowed, "Unsupported data section: " + body)
            require(body not in sections, "Duplicate data section: " + body)
            sections[body] = []
            active = body
            if body == "Atoms":
                atom_style = comment.strip()
        elif active is None:
            header.append(body)
        else:
            sections[active].append(body.split())
    require(not atom_style or atom_style == "atomic",
            "Only Atoms # atomic is supported; got: " + atom_style)
    counts = {}
    bounds = {}
    tilt = [0.0, 0.0, 0.0]
    has_tilt = False
    cell_vectors = {}
    cell_origin = None
    for line in header:
        fields = line.split()
        if len(fields) == 2 and fields[1] == "atoms":
            counts["atoms"] = int(fields[0])
        elif len(fields) == 3 and fields[1:] == ["atom", "types"]:
            counts["types"] = int(fields[0])
        elif len(fields) == 4 and fields[-2:] in (
                ["xlo", "xhi"], ["ylo", "yhi"], ["zlo", "zhi"]):
            bounds[fields[-2][0]] = [float(fields[0]), float(fields[1])]
        elif len(fields) == 6 and fields[-3:] == ["xy", "xz", "yz"]:
            tilt = [float(x) for x in fields[:3]]
            has_tilt = True
        elif len(fields) == 4 and fields[-1] in ("avec", "bvec", "cvec"):
            require(fields[-1] not in cell_vectors, "Duplicate cell vector.")
            cell_vectors[fields[-1]] = [float(x) for x in fields[:3]]
        elif len(fields) == 5 and fields[-2:] == ["abc", "origin"]:
            require(cell_origin is None, "Duplicate abc origin.")
            cell_origin = [float(x) for x in fields[:3]]
        elif fields[0] == "0" and " ".join(fields[1:]) in (
                "bonds", "angles", "dihedrals", "impropers",
                "bond types", "angle types", "dihedral types", "improper types"):
            # Empty topology counters may be emitted by generic exporters.
            continue
        else:
            raise ValueError("Unsupported data header line: " + line)
    if cell_vectors or cell_origin is not None:
        require(not bounds and not has_tilt,
                "Do not mix vector and xlo/xhi cell descriptions.")
        require(set(cell_vectors) == {"avec", "bvec", "cvec"},
                "The vector cell needs avec, bvec and cvec.")
        origin = [0.0, 0.0, 0.0] if cell_origin is None else cell_origin
        a, b, c = [cell_vectors[name] for name in ("avec", "bvec", "cvec")]
        require(all(math.isfinite(x) for v in (a, b, c, origin) for x in v),
                "Non-finite cell vector or origin.")
        require(max(abs(a[1]), abs(a[2]), abs(b[2]), abs(c[0]), abs(c[1])) < 1e-12,
                "The vector cell must already be aligned: a=(ax,0,0), "
                "b=(xy,by,0), c=(0,0,cz). No implicit rotation is performed.")
        require(a[0] > 0 and b[1] > 0 and c[2] > 0,
                "Cell diagonal lengths must be positive.")
        bounds = {dim: [origin[i], origin[i] + length]
                  for i, (dim, length) in enumerate(zip("xyz", (a[0], b[1], c[2])))}
        tilt = [b[0], 0.0, 0.0]
        has_tilt = abs(b[0]) > 1e-12
    require(set(bounds) == {"x", "y", "z"}, "Missing x/y/z box bounds.")
    for dim, limits in bounds.items():
        require(all(math.isfinite(x) for x in limits) and limits[1] > limits[0],
                "Invalid box limits for " + dim)
    require(all(math.isfinite(x) for x in tilt), "Invalid box tilt.")
    require(abs(tilt[1]) < 1e-12 and abs(tilt[2]) < 1e-12,
            "This z-directed workflow supports orthogonal or xy-tilted boxes "
            "(xz=yz=0). Reorient the model before using this workflow.")
    require(counts.get("types") in (2, 3), "Input must have 2 or 3 atom types.")
    atom_rows = sections.get("Atoms", [])
    require(len(atom_rows) == counts.get("atoms") and len(atom_rows) > 0,
            "Atom count does not match the data header.")
    atoms = []
    seen = set()
    for fields in atom_rows:
        require(len(fields) in (5, 8), "An atomic row must have 5 or 8 columns.")
        atom_id, atom_type = int(fields[0]), int(fields[1])
        xyz = [float(v) for v in fields[2:5]]
        require(atom_id > 0 and atom_id not in seen, "Invalid or duplicate atom ID.")
        require(1 <= atom_type <= counts["types"], "Atom type exceeds data header.")
        require(all(math.isfinite(v) for v in xyz), "Non-finite atom position.")
        require(bounds["z"][0] <= xyz[2] <= bounds["z"][1],
                "z coordinates must already lie inside the stated box.")
        if len(fields) == 8:
            [int(v) for v in fields[5:8]]
        seen.add(atom_id)
        atoms.append({"id": atom_id, "type": atom_type, "z": xyz[2],
                      "fields": fields[:]})
    velocities = sections.get("Velocities", [])
    if velocities:
        velocity_ids = []
        for fields in velocities:
            require(len(fields) == 4, "An atomic velocity row needs 4 columns.")
            velocity_ids.append(int(fields[0]))
            require(all(math.isfinite(float(v)) for v in fields[1:]),
                    "Non-finite velocity.")
        require(len(velocity_ids) == len(seen) and set(velocity_ids) == seen,
                "Velocity IDs must match the atom IDs exactly.")
    masses = {}
    for fields in sections.get("Masses", []):
        require(len(fields) == 2, "Unsupported Masses row.")
        masses[int(fields[0])] = float(fields[1])
    return {"atoms": atoms, "types": counts["types"], "bounds": bounds,
            "tilt": tilt, "has_tilt": has_tilt, "velocities": velocities,
            "input_cell_format": "vectors" if cell_vectors else "bounds",
            "masses": masses, "ignored_coefficients": any(
                name in sections for name in ("Pair Coeffs", "PairIJ Coeffs"))}


def validate_settings(cfg):
    require(cfg.get("input_type_mode") in ("auto", "two", "three"),
            "input_type_mode must be auto, two, or three.")
    require(cfg.get("sic_side") in ("lower", "upper"),
            "sic_side must be lower or upper.")
    integer_keys = (
        "n_layers", "npt_steps", "nvt_steps",
        "nve_check_steps", "relax_steps", "production_steps", "pdos_steps",
        "profile_nevery", "profile_nrepeat", "profile_nfreq", "energy_every",
        "structure_every", "pdos_every", "velocity_seed", "hot_seed", "cold_seed")
    real_keys = (
        "dt_ps", "T_equ_K", "T_hot_K", "T_cold_K", "nh_damp_ps",
        "langevin_damp_ps", "pressure_damp_ps", "pdos_half_width_A",
        "fixed_width_A", "bath_width_A")
    for key in integer_keys:
        numeric(cfg.get(key), key, integer=True)
    for key in real_keys:
        numeric(cfg.get(key), key)
    require(isinstance(cfg.get("dump_total_forces"), bool),
            "dump_total_forces must be true or false.")
    require(cfg["T_hot_K"] > cfg["T_cold_K"], "Hot temperature must exceed cold.")
    require(cfg["n_layers"] >= 3, "At least three profile bins are required.")
    require(cfg["profile_nfreq"] % cfg["profile_nevery"] == 0 and
            cfg["profile_nevery"] * cfg["profile_nrepeat"] <= cfg["profile_nfreq"],
            "Invalid ave/chunk Nevery, Nrepeat, Nfreq combination.")
    for key in ("relax_steps", "production_steps"):
        require(cfg[key] % cfg["profile_nfreq"] == 0,
                key + " must be a multiple of profile_nfreq.")
        require(cfg[key] % cfg["energy_every"] == 0,
                key + " must be a multiple of energy_every.")
    require(cfg["pdos_steps"] % cfg["pdos_every"] == 0,
            "pdos_steps must be a multiple of pdos_every.")
    require(cfg["nve_check_steps"] >= 1000 and cfg["nve_check_steps"] % 1000 == 0,
            "nve_check_steps must be a positive multiple of 1000.")
    for key in ("velocity_seed", "hot_seed", "cold_seed"):
        require(cfg[key] < 900000000, key + " must be below 900000000.")
    require(cfg["energy_every"] % cfg["profile_nevery"] == 0,
            "energy_every must be divisible by profile_nevery for stress sampling.")
    for key in ("npt_steps", "nvt_steps", "nve_check_steps", "relax_steps", "production_steps", "pdos_steps"):
        require(cfg[key] % cfg["energy_every"] == 0,
                key + " must be a multiple of energy_every for complete stress windows.")
    return integer_keys, real_keys


def prepare(cfg, model, output_dir):
    integer_keys, real_keys = validate_settings(cfg)
    ntypes = model["types"]
    mode = cfg["input_type_mode"]
    require(mode == "auto" or ntypes == {"two": 2, "three": 3}.get(mode),
            "input_type_mode conflicts with the data header.")
    for typ, mass in model["masses"].items():
        expected_silicon = (typ == 2 if ntypes == 2 else typ == 3)
        require((25.0 < mass < 32.0) if expected_silicon else (10.0 < mass < 15.0),
                "Mass/type mapping conflicts with the required input convention.")
    atoms = model["atoms"]
    side = 1.0 if cfg["sic_side"] == "lower" else -1.0
    split = cfg.get("interface_z_A")
    if split is not None:
        numeric(split, "interface_z_A", positive=False)
    if ntypes == 2:
        require(split is not None,
                "Two-type data requires interface_z_A in settings.json. "
                "Enter the REAL plane between SiC and diamond (Angstrom); "
                "the PDOS window does not determine this plane.")
        for atom in atoms:
            if atom["type"] == 2:
                require(side * atom["z"] < side * split,
                        "A Si atom lies outside the selected SiC half-space. "
                        "Check interface_z_A and sic_side.")
                atom["type"] = 3
            elif side * atom["z"] < side * split:
                atom["type"] = 2
    counts = collections.Counter(a["type"] for a in atoms)
    require(all(counts[t] > 0 for t in (1, 2, 3)), "All three material types are required.")
    sic = [a for a in atoms if a["type"] in (2, 3)]
    dia = [a for a in atoms if a["type"] == 1]
    sic_face_q = max(side * a["z"] for a in sic)
    dia_face_q = min(side * a["z"] for a in dia)
    require(sic_face_q < dia_face_q,
            "SiC and diamond z ranges overlap or sic_side is incorrect. "
            "A single planar material split is not valid for this model.")
    if split is None:
        split = side * (sic_face_q + dia_face_q) / 2.0
    require(sic_face_q < side * split < dia_face_q,
            "interface_z_A must lie strictly in the gap between the two materials.")
    # A geometry check of the interface-facing SiC layer, not a stability proof.
    surface = [a for a in sic if sic_face_q - side * a["z"] <= 0.20]
    require(all(a["type"] == 3 for a in surface),
            "The interface-facing SiC layer is C-terminated or mixed within "
            "0.20 Angstrom. Retyping does not convert a C-terminated structure "
            "into a Si-terminated one.")
    zlo, zhi = model["bounds"]["z"]
    dz = (zhi - zlo) / cfg["n_layers"]
    fixed = cfg["fixed_width_A"]
    bath = cfg["bath_width_A"]
    require(zhi-zlo > 2*(fixed+bath), "The two end/bath regions overlap.")
    bl1 = zlo + fixed
    bl2 = zlo + fixed + bath
    br1 = zhi - fixed - bath
    br2 = zhi - fixed
    regions = {
        "fixed_L": [a for a in atoms if a["z"] <= bl1],
        "fixed_R": [a for a in atoms if a["z"] >= br2],
        "bath_lower": [a for a in atoms if bl1 < a["z"] <= bl2],
        "bath_upper": [a for a in atoms if br1 <= a["z"] < br2]}
    for name, members in regions.items():
        require(bool(members), name + " is empty. Check box vacuum and layer widths.")
    hot = regions["bath_lower" if side == 1 else "bath_upper"]
    cold = regions["bath_upper" if side == 1 else "bath_lower"]
    require(all(a["type"] in (2, 3) for a in hot), "The hot bath must lie entirely in SiC.")
    require(all(a["type"] == 1 for a in cold), "The cold bath must lie entirely in diamond.")
    center = side * (sic_face_q + dia_face_q) / 2.0
    require(center - cfg["pdos_half_width_A"] > bl2 and
            center + cfg["pdos_half_width_A"] < br1,
            "The requested PDOS window overlaps a thermostat. Reduce its width "
            "or adjust the model/bath geometry.")
    output_dir.mkdir(parents=True, exist_ok=True)
    lines = [
        "Si-terminated SiC/diamond; 1=diamond C, 2=SiC C, 3=SiC Si",
        "", "{} atoms".format(len(atoms)), "3 atom types", ""]
    for dim in "xyz":
        lo, hi = model["bounds"][dim]
        lines.append("{:.17g} {:.17g} {}lo {}hi".format(lo, hi, dim, dim))
    if model["has_tilt"]:
        lines.append("{:.17g} {:.17g} {:.17g} xy xz yz".format(*model["tilt"]))
    lines += ["", "Masses", "", "1 12.0107", "2 12.0107", "3 28.0855",
              "", "Atoms # atomic", ""]
    for atom in atoms:
        fields = atom["fields"][:]
        fields[1] = str(atom["type"])
        if len(fields) == 8:
            fields[7] = "0"
        lines.append(" ".join(fields))
    if model["velocities"]:
        lines += ["", "Velocities", ""]
        lines += [" ".join(fields) for fields in model["velocities"]]
    (output_dir / "20nm.morse.data").write_text("\n".join(lines) + "\n", encoding="utf-8")
    runtime = [
        "# Generated by prepare_model.py from settings.json; edit settings.json.",
        "# Re-run preparation after any settings change.",
        "variable sic_is_lower equal {}".format(1 if side == 1 else 0),
        "variable initial_interface_z equal {:.17g}".format(center),
        "variable dump_total_forces equal {}".format(int(cfg["dump_total_forces"]))]
    for key in integer_keys:
        runtime.append("variable {} equal {}".format(key, int(cfg[key])))
    for key in real_keys:
        runtime.append("variable {} equal {:.17g}".format(key, cfg[key]))
    (output_dir / "runtime.inc").write_text("\n".join(runtime) + "\n", encoding="utf-8")
    with (output_dir / "runtime.inc").open("a", encoding="utf-8") as f:
        f.write("variable stress_nrepeat equal {}\n".format(cfg["energy_every"] // cfg["profile_nevery"]))
    # Use original atom IDs for end/bath/plane groups. With z-free ends and
    # shrink-wrapped boundaries these memberships must not follow the box edges.
    def id_group(name, members):
        ids = sorted(a["id"] for a in members)
        return ["group {} id {}".format(name, " ".join(map(str, ids[i:i+100])))
                for i in range(0, len(ids), 100)]
    group_lines = ["# Fixed is the legacy group name: only x/y are constrained in the new input.",
                   "# Static atom membership from the original model; z motion is unrestricted.",
                   "group Diamond type 1", "group SiC type 2 3",
                   "variable Z1 equal {:.17g}".format(zlo),
                   "variable Z2 equal {:.17g}".format(zhi),
                   "variable Len equal v_Z2-v_Z1", "variable Dz equal v_Len/v_n_layers",
                   "variable Dscale equal 1.0/v_n_layers",
                   "variable BL1 equal v_Z1+v_fixed_width_A",
                   "variable BL2 equal v_Z1+v_fixed_width_A+v_bath_width_A",
                   "variable BR1 equal v_Z2-v_fixed_width_A-v_bath_width_A",
                   "variable BR2 equal v_Z2-v_fixed_width_A"]
    for name in ("fixed_L", "fixed_R", "bath_lower", "bath_upper"):
        group_lines.extend(id_group(name, regions[name]))
    group_lines += ["group Fixed union fixed_L fixed_R", "group mobile subtract all Fixed",
                    "group Hot union " + ("bath_lower" if side == 1 else "bath_upper"),
                    "group Cold union " + ("bath_upper" if side == 1 else "bath_lower")]
    group_lines.extend(id_group("PlaneSiC", surface))
    group_lines.extend(id_group("PlaneDiamond", [a for a in dia if side*a["z"]-dia_face_q <= 0.20]))
    (output_dir / "groups.inc").write_text("\n".join(group_lines)+"\n", encoding="utf-8")
    report = {
        "model": "direct Si-terminated SiC/diamond; no graphene",
        "input_types": ntypes,
        "output_type_counts": dict(sorted(counts.items())),
        "sic_side": cfg["sic_side"], "classification_plane_z_A": split,
        "initial_interface_center_z_A": center,
        "interface_gap_A": dia_face_q - sic_face_q,
        "termination_check": "Si only in the outermost 0.20 Angstrom of SiC",
        "box_bounds_A": model["bounds"], "tilt_A": model["tilt"],
        "input_cell_format": model["input_cell_format"],
        "bin_width_A": dz,
        "fixed_width_A": fixed, "bath_width_A": bath,
        "region_boundaries_A": {"BL1": bl1, "BL2": bl2, "BR1": br1, "BR2": br2},
        "region_counts": {name: len(members) for name, members in regions.items()},
        "old_coefficients_removed": model["ignored_coefficients"],
        "coordinates_and_ids_preserved": True,
        "note": "Initial geometry check only; no MD or force evaluation performed."}
    (output_dir / "model_report.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2, ensure_ascii=False))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--settings", default="settings.json")
    parser.add_argument("--output-dir", default=".")
    args = parser.parse_args()
    settings_path = Path(args.settings).resolve()
    cfg = json.loads(settings_path.read_text(encoding="utf-8-sig"))
    source = Path(cfg["data_file"]).expanduser()
    if not source.is_absolute():
        source = settings_path.parent / source
    require(source.is_file(), "Input data file not found: " + str(source))
    output_dir = Path(args.output_dir).resolve()
    require(source.resolve() != (output_dir / "20nm.morse.data").resolve(),
            "Input data_file cannot be the generated output 20nm.morse.data.")
    prepare(cfg, read_atomic_data(source), output_dir)
    print("Prepared 20nm.morse.data, runtime.inc, and model_report.json.")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, OSError) as exc:
        sys.exit("PREPARATION ERROR: " + str(exc))
