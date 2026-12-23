"""Released-end ITR using the same spatial and temporal averages as the 100 K archive."""
import csv
import math
import os
import statistics as stat
import tempfile
from pathlib import Path


START = 500000       # end of gradient establishment
BLOCK = 100000       # 50 ps temperature profile
EVERY = 10000        # 5 ps bath energies and geometry
DT = 0.0005          # ps
END = START + 5 * BLOCK
FLUX_UNIT = 16021.76634   # (eV/ps)/angstrom^2 to GW/m^2


def write_csv(path, rows, fields=None):
    """Replace a complete table in one operation, including header-only status tables."""
    fields = fields or list(dict.fromkeys(key for row in rows for key in row))
    with tempfile.NamedTemporaryFile(mode="w", dir=path.parent, prefix=path.name + ".",
                                     encoding="utf-8-sig", newline="", delete=False) as stream:
        tmp = Path(stream.name)
        try:
            writer = csv.DictWriter(stream, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)
        except BaseException:
            tmp.unlink()
            raise
    os.replace(str(tmp), str(path))


def line_fit(x, y):
    """OLS with a free intercept. Returns slope, intercept, and R-squared."""
    mx, my = stat.mean(x), stat.mean(y)
    xx = sum((v - mx) ** 2 for v in x)
    if xx == 0 or len(x) != len(y):
        raise ValueError("Linear fit needs at least two distinct abscissas")
    slope = sum((a - mx) * (b - my) for a, b in zip(x, y)) / xx
    intercept = my - slope * mx
    yy = sum((v - my) ** 2 for v in y)
    residual = sum((b - intercept - slope * a) ** 2 for a, b in zip(x, y))
    return slope, intercept, (1 - residual / yy if yy else None)


def numeric_table(path):
    headers, rows = [], []
    with path.open(encoding="utf-8-sig") as stream:
        for lineno, line in enumerate(stream, 1):
            line = line.strip()
            if line.startswith("#"):
                headers.append(line[1:].strip().split())
            elif line:
                row = [float(v) for v in line.split()]
                if not all(math.isfinite(v) for v in row):
                    raise ValueError("{}:{} contains nonfinite data".format(path, lineno))
                rows.append(row)
    return headers, rows


def check_steps(rows, first, last, stride, name):
    expected = list(range(first, last + 1, stride))
    if [row[0] for row in rows] != expected:
        raise ValueError("{}: missing or duplicate samples; expected {} steps from {} to {}"
                         .format(name, len(expected), first, last))


def read_profiles(path):
    _, rows = numeric_table(path)
    frames = []
    for offset in range(0, len(rows), 41):
        head = rows[offset]
        chunk = rows[offset + 1:offset + 41]
        if len(head) != 3 or head[1] != 40 or len(chunk) != 40:
            raise ValueError("Incomplete 40-bin temperature profile: " + str(path))
        if any(len(row) != 4 or row[0] != i or row[2] < 0 for i, row in enumerate(chunk, 1)):
            raise ValueError("Invalid temperature profile: " + str(path))
        frames.append((head[0], chunk))
    check_steps(frames, START + BLOCK, END, BLOCK, path.name)
    coords = [r[1] for r in frames[0][1]]
    if coords != sorted(set(coords)) or any([r[1] for r in frame] != coords for _, frame in frames):
        raise ValueError("Profile bin centers changed: " + str(path))
    return frames


def read_observations(folder):
    profiles = read_profiles(folder / "temp_equ.dat")
    headers, raw = numeric_table(folder / "interface_production.dat")
    header = next((row for row in headers if row[:1] == ["Step"]), [])
    wanted = ("Area_A2", "PlaneCenter_A", "LowerBathMax_A", "UpperBathMin_A",
              "Tmobile_K", "MobileOutsideProfile")
    if any(k not in header for k in wanted) or any(len(row) != len(header) for row in raw):
        raise ValueError("Invalid production monitor in " + str(folder))
    check_steps(raw, START + EVERY, END, EVERY, "interface_production.dat")
    monitor = [dict(zip(header, row)) for row in raw]
    energy_path = folder / "Ener_equ_raw.dat"
    if not energy_path.is_file():
        energy_path = folder / "Ener_equ.dat"
    headers, energy = numeric_table(energy_path)
    valid_sign_headers = (["E_hot_raw_eV", "E_cold_raw_eV"], ["E_hot_eV", "E_cold_eV"])
    if not headers or headers[0][2:4] not in valid_sign_headers:
        raise ValueError("Expected signed raw LAMMPS bath tallies in " + str(energy_path))
    check_steps(energy, START, END, EVERY, energy_path.name)
    if any(len(row) != 4 or abs(row[1] - (row[0] - START) * DT) > 1e-7 for row in energy):
        raise ValueError("Unexpected bath-energy columns or times in " + str(energy_path))
    return profiles, monitor, energy


def window(observations, start_ps, end_ps, exclude=10.0):
    profiles, monitor, energy = observations
    start, end = START + round(start_ps / DT), START + round(end_ps / DT)
    selected = [chunk for step, chunk in profiles if start < step <= end]
    geom = [row for row in monitor if start < row["Step"] <= end]
    energies = [row for row in energy if start <= row[0] <= end]
    area = stat.mean(row["Area_A2"] for row in geom)
    if area <= 0:
        raise ValueError("Transverse area must be positive")
    center = stat.mean(row["PlaneCenter_A"] for row in geom)
    bath_lo = stat.mean(row["LowerBathMax_A"] for row in geom)
    bath_hi = stat.mean(row["UpperBathMin_A"] for row in geom)
    left, right, profile = [], [], []
    for cell in zip(*selected):
        coord = cell[0][1]
        counts = sum(row[2] for row in cell)
        temp = sum(row[2] * row[3] for row in cell) / counts if counts else None
        side = "excluded"
        if counts and bath_lo + 10 <= coord <= center - exclude:
            left.append((coord - center, temp))
            side = "SiC"
        elif counts and center + exclude <= coord <= bath_hi - 10:
            right.append((coord - center, temp))
            side = "diamond"
        profile.append(dict(z_A=coord, z_minus_interface_A=coord - center, mean_bin_count=counts/len(cell),
                            T_bin_K=temp, fit_side=side))
    time = [r[1] for r in energies]
    # LAMMPS tallies heat supplied by the hot bath as negative and heat removed by the cold bath as positive.
    # Keep the signs so that reversed heat flow remains visible at small imposed bias.
    ph, _, r2h = line_fit(time, [-(r[2] - energies[0][2]) for r in energies])
    pc, _, r2c = line_fit(time, [r[3] - energies[0][3] for r in energies])
    flux = (ph + pc) * 0.5 * FLUX_UNIT / area
    imbalance = 200 * abs(ph - pc) / (abs(ph) + abs(pc)) if ph or pc else None
    result = dict(start_ps=start_ps, end_ps=end_ps, area_A2=area, center_A=center,
                  lower_bath_edge_A=bath_lo, upper_bath_edge_A=bath_hi,
                  hot_to_atoms_eV_ps=ph, cold_removed_eV_ps=pc, imbalance_pct=imbalance,
                  hot_power_R2=r2h, cold_power_R2=r2c, J_GW_m2=flux,
                  n_fit_SiC=len(left), n_fit_diamond=len(right),
                  outside_profile_max=max(r["MobileOutsideProfile"] for r in geom),
                  T_mobile_mean_K=stat.mean(r["Tmobile_K"] for r in geom),
                  T_SiC_interface_K=None, T_diamond_interface_K=None, T_interface_mean_K=None, jump_K=None,
                  R_m2K_GW=None, status="insufficient_fit_bins")
    if min(len(left), len(right)) < 3:
        return result, profile
    sh, th, _ = line_fit(*zip(*left))
    sc, tc, _ = line_fit(*zip(*right))
    jump = th - tc
    for row in profile:
        if row["fit_side"] == "SiC":
            row["T_fit_K"] = th + sh * row["z_minus_interface_A"]
        elif row["fit_side"] == "diamond":
            row["T_fit_K"] = tc + sc * row["z_minus_interface_A"]
        else:
            row["T_fit_K"] = None
    result.update(T_SiC_interface_K=th, T_diamond_interface_K=tc,
                  T_interface_mean_K=0.5*(th + tc), jump_K=jump,
                  SiC_slope_K_A=sh, diamond_slope_K_A=sc)
    if ph > 0 and pc > 0 and jump > 0:
        result.update(R_m2K_GW=jump / flux, status="ok")
    else:
        result["status"] = "unresolved_heat_flow"
    return result, profile


def analyze(folder, diagnostics=False):
    observations = read_observations(folder)
    result, profile = window(observations, 0, 250)
    result["R_first100ps"] = window(observations, 0, 100)[0]["R_m2K_GW"]
    result["R_last150ps"] = window(observations, 100, 250)[0]["R_m2K_GW"]
    if diagnostics:
        blocks = [window(observations, t, t + 50)[0] for t in range(0, 250, 50)]
        write_csv(folder / "time_blocks.csv", blocks)
        write_csv(folder / "profile_fit.csv", profile)
        path = folder / "bath_temperatures.dat"
        if path.is_file():
            _, rows = numeric_table(path)
            check_steps(rows, START + EVERY, END, EVERY, path.name)
            if any(len(r) != 3 for r in rows):
                raise ValueError("Invalid bath temperature file " + str(path))
            result.update(measured_hot_K=stat.mean(r[1] for r in rows),
                          measured_cold_K=stat.mean(r[2] for r in rows))
    return result
