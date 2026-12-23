#!/usr/bin/env python3
"""Convert VASP POSCAR files or multi-frame extended XYZ to LAMMPS data.

Atom types in the output are fixed as
  1 = diamond C
  2 = SiC C
  3 = SiC Si

For the 196-atom models used in this project, the topmost 100 carbon atoms
belong to diamond.  Override --n-diamond-c and --diamond-side if needed.
"""

from __future__ import annotations

import argparse
import csv
import math
import re
import shlex
from pathlib import Path


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def norm(a):
    return math.sqrt(dot(a, a))


def scale_vec(s, a):
    return tuple(s * x for x in a)


def cart_to_frac(r, cell):
    a, b, c = cell
    volume = dot(a, cross(b, c))
    if volume <= 0.0:
        raise ValueError("The cell must be right-handed with positive volume")
    return (
        dot(r, cross(b, c)) / volume,
        dot(r, cross(c, a)) / volume,
        dot(r, cross(a, b)) / volume,
    )


def restricted_cell(cell):
    """Return LAMMPS restricted triclinic parameters for a general cell."""
    a, b, c = cell
    lx = norm(a)
    if lx == 0.0:
        raise ValueError("Zero-length first lattice vector")
    ahat = scale_vec(1.0 / lx, a)
    xy = dot(b, ahat)
    ly2 = dot(b, b) - xy * xy
    if ly2 <= 0.0:
        raise ValueError("Degenerate first and second lattice vectors")
    ly = math.sqrt(ly2)
    xz = dot(c, ahat)
    yz = (dot(b, c) - xy * xz) / ly
    lz2 = dot(c, c) - xz * xz - yz * yz
    if lz2 <= 0.0:
        raise ValueError("Degenerate lattice vectors")
    lz = math.sqrt(lz2)
    return lx, ly, lz, xy, xz, yz


def frac_to_restricted(frac, box):
    f0, f1, f2 = frac
    lx, ly, lz, xy, xz, yz = box
    return (
        f0 * lx + f1 * xy + f2 * xz,
        f1 * ly + f2 * yz,
        f2 * lz,
    )


def wrap_frac(frac):
    wrapped = []
    for x in frac:
        y = x - math.floor(x)
        if abs(y - 1.0) < 1.0e-12 or abs(y) < 1.0e-12:
            y = 0.0
        wrapped.append(y)
    return tuple(wrapped)


def parse_key_values(text):
    result = {}
    for token in shlex.split(text, posix=True):
        if "=" in token:
            key, value = token.split("=", 1)
            result[key] = value
    return result


def infer_term_gap(text, metadata=None):
    metadata = metadata or {}
    term_raw = str(metadata.get("termination", ""))
    combined = f"{term_raw} {text}"
    if re.search(r"(?:^|[^A-Za-z])C(?:-|_)?term", combined, re.I):
        termination = "Cterm"
    elif re.search(r"Si(?:-|_)?term", combined, re.I):
        termination = "Siterm"
    else:
        termination = "unknown"

    gap = None
    if "gap_A" in metadata:
        try:
            gap = float(metadata["gap_A"])
        except ValueError:
            pass
    if gap is None:
        match = re.search(r"(?:^|[_-])d([0-9]+(?:\.[0-9]+)?)A(?:[_-]|\.|$)", text, re.I)
        if match:
            gap = float(match.group(1))
    return termination, gap


def infer_role(text, metadata=None):
    metadata = metadata or {}
    reference_type = str(metadata.get("reference_type", ""))
    config_role = str(metadata.get("config_role", ""))
    reference_for = str(metadata.get("reference_for", ""))
    combined = f"{text} {reference_type}".lower()
    if not config_role:
        config_role = "reference" if "reference" in combined or reference_type else "interface"
    if not reference_type and config_role == "reference":
        if "diamond" in combined:
            reference_type = "diamond"
        elif "sic" in combined and ("c_terminated" in combined or "cterm" in combined):
            reference_type = "SiC_C_terminated"
        elif "sic" in combined and ("si_terminated" in combined or "siterm" in combined):
            reference_type = "SiC_Si_terminated"
    if not reference_for:
        if reference_type == "diamond":
            reference_for = "Cterm,Siterm"
        elif reference_type == "SiC_C_terminated":
            reference_for = "Cterm"
        elif reference_type == "SiC_Si_terminated":
            reference_for = "Siterm"
    return config_role, reference_type, reference_for


def read_poscar(path):
    lines = [line.rstrip() for line in path.read_text(encoding="utf-8").splitlines()]
    if len(lines) < 8:
        raise ValueError(f"{path}: incomplete POSCAR")
    title = lines[0].strip()
    scale_tokens = lines[1].split()
    if len(scale_tokens) != 1:
        raise ValueError(f"{path}: only a scalar POSCAR scale factor is supported")
    scale = float(scale_tokens[0])
    raw_cell = [tuple(map(float, lines[i].split()[:3])) for i in range(2, 5)]
    if scale < 0.0:
        raw_volume = dot(raw_cell[0], cross(raw_cell[1], raw_cell[2]))
        scale = (abs(scale) / raw_volume) ** (1.0 / 3.0)
    cell = [scale_vec(scale, vector) for vector in raw_cell]

    symbols = lines[5].split()
    if all(re.fullmatch(r"[+-]?\d+", item) for item in symbols):
        raise ValueError(f"{path}: VASP4 POSCAR without element names is not supported")
    counts = list(map(int, lines[6].split()))
    if len(symbols) != len(counts):
        raise ValueError(f"{path}: element/count line length mismatch")
    species = [symbol for symbol, count in zip(symbols, counts) for _ in range(count)]

    index = 7
    if lines[index].strip().lower().startswith("s"):
        index += 1
    mode = lines[index].strip().lower()
    index += 1
    if len(lines) < index + len(species):
        raise ValueError(f"{path}: not enough coordinate lines")

    fractions = []
    for line in lines[index : index + len(species)]:
        xyz = tuple(map(float, line.split()[:3]))
        if mode.startswith("d"):
            frac = xyz
        elif mode.startswith("c") or mode.startswith("k"):
            frac = cart_to_frac(scale_vec(scale, xyz), cell)
        else:
            raise ValueError(f"{path}: unknown coordinate mode {lines[index - 1]!r}")
        fractions.append(wrap_frac(frac))

    descriptor = f"{title} {path.name}"
    termination, gap = infer_term_gap(descriptor)
    config_role, reference_type, reference_for = infer_role(descriptor)
    return {
        "name": path.stem,
        "source": str(path.resolve()),
        "source_frame": 0,
        "cell": cell,
        "species": species,
        "fractions": fractions,
        "termination": termination,
        "gap_A": gap,
        "dft_total_energy_eV": None,
        "config_role": config_role,
        "reference_type": reference_type,
        "reference_for": reference_for,
    }


def read_extxyz(path):
    frames = []
    with path.open("r", encoding="utf-8") as handle:
        frame_index = 0
        while True:
            first = handle.readline()
            if not first:
                break
            if not first.strip():
                continue
            try:
                n_atoms = int(first.strip())
            except ValueError as exc:
                raise ValueError(f"{path}: expected atom count near frame {frame_index}") from exc
            header = handle.readline().rstrip("\n")
            metadata = parse_key_values(header)
            lattice = metadata.get("Lattice")
            if lattice is None:
                raise ValueError(f"{path}: frame {frame_index} has no Lattice field")
            values = list(map(float, lattice.split()))
            if len(values) != 9:
                raise ValueError(f"{path}: frame {frame_index} Lattice needs 9 numbers")
            cell = [tuple(values[i : i + 3]) for i in (0, 3, 6)]
            species = []
            fractions = []
            for _ in range(n_atoms):
                fields = handle.readline().split()
                if len(fields) < 4:
                    raise ValueError(f"{path}: truncated atom record in frame {frame_index}")
                species.append(fields[0])
                cart = tuple(map(float, fields[1:4]))
                fractions.append(wrap_frac(cart_to_frac(cart, cell)))

            termination, gap = infer_term_gap(
                f"{path.name} {metadata.get('source_file', '')}", metadata
            )
            config_role, reference_type, reference_for = infer_role(
                f"{path.name} {metadata.get('source_file', '')}", metadata
            )
            energy = None
            if "energy" in metadata:
                try:
                    energy = float(metadata["energy"])
                except ValueError:
                    pass
            frames.append(
                {
                    "name": f"{path.stem}_frame{frame_index:03d}",
                    "source": str(path.resolve()),
                    "source_frame": frame_index,
                    "cell": cell,
                    "species": species,
                    "fractions": fractions,
                    "termination": termination,
                    "gap_A": gap,
                    "dft_total_energy_eV": energy,
                    "config_role": config_role,
                    "reference_type": reference_type,
                    "reference_for": reference_for,
                }
            )
            frame_index += 1
    return frames


def sanitize_name(text):
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", text).strip("._") or "structure"


def classify_types(species, coords, n_diamond_c, diamond_side, reference_type=""):
    normalized = [item.capitalize() for item in species]
    unsupported = sorted(set(normalized) - {"C", "Si"})
    if unsupported:
        raise ValueError(f"Unsupported elements: {', '.join(unsupported)}")
    if reference_type == "diamond":
        if set(normalized) != {"C"}:
            raise ValueError("Diamond reference must contain only C atoms")
        return [1] * len(normalized)
    if reference_type in {"SiC_C_terminated", "SiC_Si_terminated"}:
        if "Si" not in normalized or "C" not in normalized:
            raise ValueError("SiC reference must contain both C and Si atoms")
        return [2 if symbol == "C" else 3 for symbol in normalized]

    carbon = [i for i, symbol in enumerate(normalized) if symbol == "C"]
    if not 0 < n_diamond_c < len(carbon):
        raise ValueError(
            f"n_diamond_c={n_diamond_c} is invalid for {len(carbon)} carbon atoms"
        )
    ranked = sorted(carbon, key=lambda i: coords[i][2])
    diamond = set(ranked[-n_diamond_c:] if diamond_side == "top" else ranked[:n_diamond_c])
    types = []
    for i, symbol in enumerate(normalized):
        if symbol == "Si":
            types.append(3)
        elif i in diamond:
            types.append(1)
        else:
            types.append(2)
    return types


def write_lammps_data(frame, output_path, n_diamond_c, diamond_side):
    box = restricted_cell(frame["cell"])
    coords = [frac_to_restricted(frac, box) for frac in frame["fractions"]]
    atom_types = classify_types(
        frame["species"], coords, n_diamond_c, diamond_side, frame.get("reference_type", "")
    )
    lx, ly, lz, xy, xz, yz = box
    with output_path.open("w", encoding="utf-8") as handle:
        handle.write("Diamond(111)/3C-SiC(111); 1=diamond-C 2=SiC-C 3=SiC-Si\n\n")
        handle.write(f"{len(coords)} atoms\n")
        handle.write("3 atom types\n\n")
        handle.write(f"0.0 {lx:.16g} xlo xhi\n")
        handle.write(f"0.0 {ly:.16g} ylo yhi\n")
        handle.write(f"0.0 {lz:.16g} zlo zhi\n")
        handle.write(f"{xy:.16g} {xz:.16g} {yz:.16g} xy xz yz\n\n")
        handle.write("Masses\n\n")
        handle.write("1 12.011 # diamond-C\n")
        handle.write("2 12.011 # SiC-C\n")
        handle.write("3 28.0855 # SiC-Si\n\n")
        handle.write("Atoms # atomic\n\n")
        for atom_id, (atom_type, xyz) in enumerate(zip(atom_types, coords), start=1):
            handle.write(
                f"{atom_id} {atom_type} {xyz[0]:.16g} {xyz[1]:.16g} {xyz[2]:.16g}\n"
            )

    counts = {atom_type: atom_types.count(atom_type) for atom_type in (1, 2, 3)}
    return box, counts


def collect_inputs(paths, pattern):
    files = []
    for raw in paths:
        path = Path(raw)
        if path.is_dir():
            files.extend(p for p in path.rglob(pattern) if p.is_file())
        elif path.is_file():
            files.append(path)
        else:
            raise FileNotFoundError(path)
    return sorted(set(p.resolve() for p in files))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", nargs="+", help="POSCAR/.vasp, extxyz/.xyz, or directories")
    parser.add_argument("-o", "--output", default="data", help="Output directory")
    parser.add_argument("--glob", default="*.vasp", help="Recursive glob used for directory inputs")
    parser.add_argument("--n-diamond-c", type=int, default=100)
    parser.add_argument("--diamond-side", choices=("top", "bottom"), default="top")
    args = parser.parse_args()

    output_dir = Path(args.output).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    input_files = collect_inputs(args.inputs, args.glob)
    if not input_files:
        raise SystemExit("No input structures found")

    records = []
    used_names = set()
    for input_path in input_files:
        if input_path.suffix.lower() in {".xyz", ".extxyz"}:
            frames = read_extxyz(input_path)
        else:
            frames = [read_poscar(input_path)]
        for frame in frames:
            gap_text = "unknown" if frame["gap_A"] is None else f"d{frame['gap_A']:.3f}A"
            base = sanitize_name(f"{frame['name']}_{frame['termination']}_{gap_text}")
            candidate = base
            serial = 1
            while candidate in used_names:
                serial += 1
                candidate = f"{base}_{serial}"
            used_names.add(candidate)
            data_path = output_dir / f"{candidate}.data"
            box, counts = write_lammps_data(
                frame, data_path, args.n_diamond_c, args.diamond_side
            )
            lx, ly, lz, xy, xz, yz = box
            records.append(
                {
                    "data_file": data_path.name,
                    "source_file": frame["source"],
                    "source_frame": frame["source_frame"],
                    "termination": frame["termination"],
                    "gap_A": "" if frame["gap_A"] is None else f"{frame['gap_A']:.8g}",
                    "config_role": frame.get("config_role", "interface"),
                    "reference_type": frame.get("reference_type", ""),
                    "reference_for": frame.get("reference_for", ""),
                    "dft_total_energy_eV": ""
                    if frame["dft_total_energy_eV"] is None
                    else f"{frame['dft_total_energy_eV']:.16g}",
                    "n_atoms": sum(counts.values()),
                    "n_diamond_C": counts[1],
                    "n_SiC_C": counts[2],
                    "n_SiC_Si": counts[3],
                    "area_A2": f"{lx * ly:.16g}",
                    "lx_A": f"{lx:.16g}",
                    "ly_A": f"{ly:.16g}",
                    "lz_A": f"{lz:.16g}",
                    "xy_A": f"{xy:.16g}",
                    "xz_A": f"{xz:.16g}",
                    "yz_A": f"{yz:.16g}",
                }
            )

    manifest_path = output_dir / "manifest.csv"
    with manifest_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)
    print(f"Converted {len(records)} structure(s)")
    print(manifest_path)


if __name__ == "__main__":
    main()
