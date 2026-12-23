#!/usr/bin/env python3
"""
Independent termination-specific optimizer for diamond(111)/3C-SiC(111)
cross-interface Morse + rationally damped C6 terms.

The optimizer wraps an existing batch runner (for example run_batch_morse.py):

  1. write a candidate parameter JSON;
  2. generate its force-shifted damped-C6 LAMMPS table and input file;
  3. execute the existing run_batch_morse.py command;
  4. run and score exactly one requested termination at separations up to 3 A;
  5. update the Morse parameters with differential evolution.

No third-party Python package is required for optimization. By default the C6
coefficients and damping radii are read from the initial JSON and kept fixed.
Use ``--optimize-c6`` and ``--optimize-rdamp`` to fit the termination-matched
C6 coefficient and damping radius together with the Morse parameters. Because
C6 and damping are correlated over a <=3 A fitting window, use bounded searches
and validate the resulting attractive tail before production simulations.

Run the optimizer once with ``--targets Cterm`` and once with
``--targets Siterm``.  The batch runner activates only the corresponding
cross-interface pair in each calculation and sets the other Morse and
dispersion pair contributions exactly to zero.  The resulting parameter sets
are termination-specific effective potentials and should remain separate.

Typical optimization command
----------------------------

python optimize_morse.py optimize \
  --initial-params morse_parameters.json \
  --dft-csv dft_all_results_with_dft3.csv \
  --lammps-input-template in.binding_single.morse.lammps \
  --runner-cmd 'python run_batch_morse.py --params {params} --input-script {input_script} --targets {termination} --output {run_dir}/binding_results_morse.csv' \
  --runner-cwd . \
  --result-glob 'binding_results_morse.csv' \
  --output-dir independent_Cterm \
  --targets Cterm \
  --max-evals 504 \
  --population-size 24 \
  --optimize-c6 \
  --optimize-rdamp

The placeholders available in --runner-cmd are:
  {params}       absolute path to the candidate JSON
  {run_dir}      absolute path to the evaluation directory
  {input_script} candidate-specific LAMMPS input with the table path embedded
  {dispersion_table} absolute path to the candidate LAMMPS table
  {termination}  active scoring target (kept for compatible command templates)
  {eval_id}      zero-padded evaluation number

Use the score command to evaluate an existing result without running LAMMPS:

python optimize_morse.py score \
  --dft-csv dft_all_results_with_dft3.csv \
  --model-csv binding_results_morse.csv
"""

from __future__ import annotations

import argparse
import csv
import glob
import json
import math
import random
import shlex
import shutil
import subprocess
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Mapping, MutableMapping, Optional, Sequence, Tuple


MORSE_PARAMETER_KEYS: Dict[str, Tuple[str, str, str]] = {
    "Cterm": ("D0_CC_eV", "alpha_CC_invA", "r0_CC_A"),
    "Siterm": ("D0_CSi_eV", "alpha_CSi_invA", "r0_CSi_A"),
}

DISPERSION_PARAMETER_KEYS: Tuple[str, str] = (
    "C6_CC_eV_A6",
    "C6_CSi_eV_A6",
)

C6_PARAMETER_KEYS: Dict[str, str] = {
    "Cterm": "C6_CC_eV_A6",
    "Siterm": "C6_CSi_eV_A6",
}

DAMPING_PARAMETER_KEYS: Tuple[str, str] = (
    "Rdamp_CC_A",
    "Rdamp_CSi_A",
)

RDAMP_PARAMETER_KEYS: Dict[str, str] = {
    "Cterm": "Rdamp_CC_A",
    "Siterm": "Rdamp_CSi_A",
}

ALL_PARAMETER_KEYS: Tuple[str, ...] = (
    *MORSE_PARAMETER_KEYS["Cterm"],
    DISPERSION_PARAMETER_KEYS[0],
    *MORSE_PARAMETER_KEYS["Siterm"],
    DISPERSION_PARAMETER_KEYS[1],
    *DAMPING_PARAMETER_KEYS,
)

DFT_TERMINATION = {
    "Cterm": "C-terminated",
    "Siterm": "Si-terminated",
}

# C6 and damping-radius bounds become active when --optimize-c6 and
# --optimize-rdamp are supplied, respectively.
DEFAULT_BOUNDS: Dict[str, Dict[str, Tuple[float, float]]] = {
    "Cterm": {
        # Wider exploratory bounds for the C-terminated interface.  The
        # previous ranges were narrow relative to the strong correlation
        # among D0, alpha, r0 and the damping radius.
        "D0_CC_eV": (2.00, 6.00),
        "alpha_CC_invA": (1.80, 4.50),
        "r0_CC_A": (1.15, 1.55),
        "C6_CC_eV_A6": (0.0, 40.0),
        "Rdamp_CC_A": (2.00, 4.50),
    },
    "Siterm": {
        "D0_CSi_eV": (0.45, 1.10),
        "alpha_CSi_invA": (2.40, 3.40),
        "r0_CSi_A": (1.70, 1.85),
        "C6_CSi_eV_A6": (0.0, 100.0),
        "Rdamp_CSi_A": (2.2, 3.8),
    },
}

DEFAULT_ADDITIONAL_PARAMETERS: Dict[str, object] = {
    "C6_CC_eV_A6": 15.0,
    "Rdamp_CC_A": 2.50,
    "C6_CSi_eV_A6": 40.0,
    "Rdamp_CSi_A": 3.00,
    "cutoff_A": 12.0,
    "dispersion_model": "rational_damped_C6_force_shifted",
}

TABLE_TOKEN = "__DISPERSION_TABLE__"


@dataclass
class CurvePoint:
    gap: float
    energy: float
    force: Optional[float] = None


@dataclass
class CurveFeatures:
    equilibrium_gap: float
    well_depth: float
    curvature: float


@dataclass
class ScoreResult:
    score: float
    metrics: Dict[str, float]


def finite_float(value: object) -> Optional[float]:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


def read_csv_rows(path: Path) -> List[Dict[str, str]]:
    with path.open("r", newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def load_dft_curves(path: Path) -> Dict[str, List[CurvePoint]]:
    rows = read_csv_rows(path)
    curves: Dict[str, List[CurvePoint]] = {"Cterm": [], "Siterm": []}
    inverse = {value: key for key, value in DFT_TERMINATION.items()}

    required = {"termination", "gap_A", "binding_energy_J_m2"}
    if not rows or not required.issubset(rows[0]):
        raise ValueError(f"DFT CSV lacks required columns: {sorted(required)}")

    for row in rows:
        target = inverse.get(row.get("termination", ""))
        gap = finite_float(row.get("gap_A"))
        energy = finite_float(row.get("binding_energy_J_m2"))
        force = finite_float(row.get("normal_force_density_GPa"))
        if target and gap is not None and energy is not None:
            curves[target].append(CurvePoint(gap, energy, force))

    for target in curves:
        curves[target].sort(key=lambda point: point.gap)
        if len(curves[target]) < 3:
            raise ValueError(f"Insufficient DFT points for {target}")
    return curves


def load_model_curves(
    path: Path,
    required_targets: Sequence[str] = ("Cterm", "Siterm"),
) -> Dict[str, List[CurvePoint]]:
    rows = read_csv_rows(path)
    curves: Dict[str, List[CurvePoint]] = {"Cterm": [], "Siterm": []}
    required = {"termination", "gap_A", "E_bind_J_m2"}
    if not rows or not required.issubset(rows[0]):
        raise ValueError(f"Model CSV lacks required columns: {sorted(required)}")

    for row in rows:
        target = row.get("termination", "")
        gap = finite_float(row.get("gap_A"))
        energy = finite_float(row.get("E_bind_J_m2"))
        if target in curves and gap is not None and energy is not None and gap >= 0.0:
            curves[target].append(CurvePoint(gap, energy, None))

    for target in required_targets:
        curves[target].sort(key=lambda point: point.gap)
        if len(curves[target]) < 3:
            raise ValueError(f"Insufficient model points for {target} in {path}")
        attach_numerical_forces(curves[target])
    return curves


def shifted_to_largest_gap(points: Sequence[CurvePoint]) -> List[CurvePoint]:
    """Set the largest-gap energy to zero without modifying the input list."""
    baseline = max(points, key=lambda point: point.gap).energy
    return [CurvePoint(point.gap, point.energy - baseline, point.force) for point in points]


def local_quadratic_coefficients(
    p1: CurvePoint, p2: CurvePoint, p3: CurvePoint
) -> Optional[Tuple[float, float, float]]:
    x1, y1 = p1.gap, p1.energy
    x2, y2 = p2.gap, p2.energy
    x3, y3 = p3.gap, p3.energy
    denominator = (x1 - x2) * (x1 - x3) * (x2 - x3)
    if abs(denominator) < 1.0e-14:
        return None
    a = (x3 * (y2 - y1) + x2 * (y1 - y3) + x1 * (y3 - y2)) / denominator
    b = (
        x3 * x3 * (y1 - y2)
        + x2 * x2 * (y3 - y1)
        + x1 * x1 * (y2 - y3)
    ) / denominator
    c = y1 - a * x1 * x1 - b * x1
    return a, b, c


def attach_numerical_forces(points: List[CurvePoint]) -> None:
    """Calculate force density as -10*dE/dgap (J m^-2 A^-1 -> GPa)."""
    if len(points) < 2:
        return
    for index, point in enumerate(points):
        if index == 0:
            right = points[1]
            derivative = (right.energy - point.energy) / (right.gap - point.gap)
        elif index == len(points) - 1:
            left = points[-2]
            derivative = (point.energy - left.energy) / (point.gap - left.gap)
        else:
            coeffs = local_quadratic_coefficients(points[index - 1], point, points[index + 1])
            if coeffs is None:
                derivative = (points[index + 1].energy - points[index - 1].energy) / (
                    points[index + 1].gap - points[index - 1].gap
                )
            else:
                a, b, _ = coeffs
                derivative = 2.0 * a * point.gap + b
        point.force = -10.0 * derivative


def curve_features(points: Sequence[CurvePoint]) -> CurveFeatures:
    minimum_index = min(range(len(points)), key=lambda index: points[index].energy)
    minimum = points[minimum_index]
    equilibrium = minimum.gap
    energy = minimum.energy
    curvature = 0.0

    if 0 < minimum_index < len(points) - 1:
        coeffs = local_quadratic_coefficients(
            points[minimum_index - 1], minimum, points[minimum_index + 1]
        )
        if coeffs is not None:
            a, b, c = coeffs
            if a > 0.0:
                vertex = -b / (2.0 * a)
                left = points[minimum_index - 1].gap
                right = points[minimum_index + 1].gap
                if left <= vertex <= right:
                    equilibrium = vertex
                    energy = a * vertex * vertex + b * vertex + c
                    curvature = 2.0 * a

    return CurveFeatures(equilibrium, max(0.0, -energy), max(0.0, curvature))


def weighted_rmse(values: Iterable[Tuple[float, float]]) -> float:
    numerator = 0.0
    denominator = 0.0
    for error, weight in values:
        numerator += weight * error * error
        denominator += weight
    return math.sqrt(numerator / denominator) if denominator > 0.0 else float("inf")


def matched_points(
    dft: Sequence[CurvePoint], model: Sequence[CurvePoint]
) -> List[Tuple[CurvePoint, CurvePoint]]:
    model_by_gap = {round(point.gap, 8): point for point in model}
    output = []
    for dft_point in dft:
        model_point = model_by_gap.get(round(dft_point.gap, 8))
        if model_point is not None:
            output.append((dft_point, model_point))
    return output


def score_termination(
    dft_points: Sequence[CurvePoint],
    model_points: Sequence[CurvePoint],
    target: str,
    profile: str = "thermal",
) -> ScoreResult:
    fit_min, fit_max = (
        (0.70, 3.00) if target == "Cterm" else (1.00, 3.00)
    )
    sigma = 0.35

    # Cterm is optimized for the remaining deficiencies of the previous fit:
    # attractive-force depth, 1.8--3.0 A decay, and well curvature.  Siterm
    # retains the established scoring because its fit is already satisfactory.
    if target == "Cterm":
        component_weights = {
            "energy": 0.35,
            "force": 0.40,
            "tail": 0.00,
            "equilibrium": 0.05,
            "well": 0.05,
            "curvature": 0.15,
        }
    else:
        component_weights = {
            "energy": 0.40,
            "force": 0.30,
            "tail": 0.00,
            "equilibrium": 0.10,
            "well": 0.10,
            "curvature": 0.10,
        }

    # Do not re-zero either curve at its largest available gap. The DFT column
    # is already referenced to isolated slabs, while the LAMMPS model reports
    # the direct cross-interface energy.
    dft_fit = [
        CurvePoint(point.gap, point.energy, point.force)
        for point in dft_points
        if fit_min <= point.gap <= fit_max
    ]
    model_fit = [
        CurvePoint(point.gap, point.energy, point.force)
        for point in model_points
        if fit_min <= point.gap <= fit_max
    ]

    # Use the same numerical derivative for DFT and LAMMPS energies. This avoids
    # mixing curve derivatives with residual slab stresses or atomic forces.
    attach_numerical_forces(dft_fit)
    attach_numerical_forces(model_fit)

    selected = matched_points(dft_fit, model_fit)
    if len(selected) < 5:
        raise ValueError(
            f"Only {len(selected)} matching gaps in {fit_min:.2f}--{fit_max:.2f} A "
            f"for {target}"
        )

    dft_features = curve_features(dft_fit)
    model_features = curve_features(model_fit)
    well_scale = max(dft_features.well_depth, 0.1)

    force_pairs = [
        (dft, model)
        for dft, model in selected
        if dft.force is not None
        and model.force is not None
        and math.isfinite(dft.force)
        and math.isfinite(model.force)
    ]
    if len(force_pairs) < 3:
        raise ValueError(f"Insufficient finite force points for {target}")

    zone_metrics: Dict[str, float] = {}
    tail_selected: List[Tuple[CurvePoint, CurvePoint]] = []

    if target == "Cterm":
        # Each interval first produces its own RMSE. The three interval RMSEs
        # are then combined, so the dense short-distance grid cannot dominate
        # merely by containing more points.
        zones = (
            ("repulsive_well", 0.70, 1.10, True, 0.20),
            ("strong_attraction", 1.10, 1.80, False, 0.45),
            ("attractive_tail", 1.80, 3.00, False, 0.35),
        )

        # A fixed DFT scale is shared by every force zone. Positive hard-core
        # repulsion is deliberately excluded from this scale so the attractive
        # minimum remains visible to the objective.
        attractive_dft_forces = [
            abs(dft.force)
            for dft, _ in force_pairs
            if dft.force is not None and dft.force < 0.0
        ]
        force_scale = max(max(attractive_dft_forces, default=0.0), 30.0)

        energy_rmse = 0.0
        energy_nrmse = 0.0
        force_rmse = 0.0
        force_nrmse = 0.0
        zone_weight_sum = 0.0

        for name, lower, upper, include_lower, zone_weight in zones:
            def in_zone(gap: float) -> bool:
                left_ok = gap >= lower if include_lower else gap > lower
                return left_ok and gap <= upper

            energy_zone = [
                (dft, model) for dft, model in selected if in_zone(dft.gap)
            ]
            force_zone = [
                (dft, model) for dft, model in force_pairs if in_zone(dft.gap)
            ]
            if not energy_zone or not force_zone:
                raise ValueError(
                    f"Cterm scoring zone {name} ({lower:.2f}, {upper:.2f} A) "
                    "contains no matched energy/force points"
                )

            zone_energy_rmse = weighted_rmse(
                ((model.energy - dft.energy, 1.0) for dft, model in energy_zone)
            )
            zone_force_rmse = weighted_rmse(
                ((model.force - dft.force, 1.0) for dft, model in force_zone)
            )
            zone_energy_nrmse = zone_energy_rmse / well_scale
            zone_force_nrmse = zone_force_rmse / force_scale

            energy_rmse += zone_weight * zone_energy_rmse
            energy_nrmse += zone_weight * zone_energy_nrmse
            force_rmse += zone_weight * zone_force_rmse
            force_nrmse += zone_weight * zone_force_nrmse
            zone_weight_sum += zone_weight

            zone_metrics.update(
                {
                    f"{name}_weight": zone_weight,
                    f"{name}_point_count": float(len(energy_zone)),
                    f"{name}_energy_rmse_J_m2": zone_energy_rmse,
                    f"{name}_energy_nrmse": zone_energy_nrmse,
                    f"{name}_force_rmse_GPa": zone_force_rmse,
                    f"{name}_force_nrmse": zone_force_nrmse,
                }
            )
            if name == "attractive_tail":
                tail_selected = energy_zone

        if zone_weight_sum <= 0.0:
            raise ValueError("Cterm zone weights must have a positive sum")
        energy_rmse /= zone_weight_sum
        energy_nrmse /= zone_weight_sum
        force_rmse /= zone_weight_sum
        force_nrmse /= zone_weight_sum

        # Diagnostic only: the tail is already included in the zoned energy
        # and force objectives, so its separate component weight remains zero.
        tail_rmse = zone_metrics["attractive_tail_energy_rmse_J_m2"]
        tail_nrmse = zone_metrics["attractive_tail_energy_nrmse"]
    else:
        def point_weight(gap: float) -> float:
            z = (gap - dft_features.equilibrium_gap) / sigma
            return 1.0 + 4.0 * math.exp(-0.5 * z * z)

        energy_rmse = weighted_rmse(
            (
                (model.energy - dft.energy, point_weight(dft.gap))
                for dft, model in selected
            )
        )
        energy_nrmse = energy_rmse / well_scale
        force_scale = max(
            (abs(dft.force) for dft, _ in force_pairs),
            default=1.0,
        )
        force_scale = max(force_scale, 1.0)
        force_rmse = weighted_rmse(
            (
                (model.force - dft.force, point_weight(dft.gap))
                for dft, model in force_pairs
            )
        )
        force_nrmse = force_rmse / force_scale
        tail_rmse = 0.0
        tail_nrmse = 0.0

    equilibrium_error_A = model_features.equilibrium_gap - dft_features.equilibrium_gap
    equilibrium_scaled = abs(equilibrium_error_A) / 0.05
    well_relative_error = abs(
        model_features.well_depth - dft_features.well_depth
    ) / well_scale
    curvature_scale = max(dft_features.curvature, 1.0)
    curvature_relative_error = abs(
        model_features.curvature - dft_features.curvature
    ) / curvature_scale

    score = (
        component_weights["energy"] * energy_nrmse
        + component_weights["force"] * force_nrmse
        + component_weights["tail"] * tail_nrmse
        + component_weights["equilibrium"] * equilibrium_scaled
        + component_weights["well"] * well_relative_error
        + component_weights["curvature"] * curvature_relative_error
    )

    metrics = {
        "score": score,
        "energy_rmse_J_m2": energy_rmse,
        "energy_nrmse": energy_nrmse,
        "tail_rmse_J_m2": tail_rmse,
        "tail_nrmse": tail_nrmse,
        "force_rmse_GPa": force_rmse,
        "force_nrmse": force_nrmse,
        "force_normalization_GPa": force_scale,
        "dft_equilibrium_gap_A": dft_features.equilibrium_gap,
        "model_equilibrium_gap_A": model_features.equilibrium_gap,
        "equilibrium_error_A": equilibrium_error_A,
        "dft_well_depth_J_m2": dft_features.well_depth,
        "model_well_depth_J_m2": model_features.well_depth,
        "well_relative_error": well_relative_error,
        "dft_curvature_J_m2_A2": dft_features.curvature,
        "model_curvature_J_m2_A2": model_features.curvature,
        "curvature_relative_error": curvature_relative_error,
        "matched_point_count": float(len(selected)),
        "tail_point_count": float(len(tail_selected)),
        **zone_metrics,
    }
    return ScoreResult(score, metrics)

def score_model_csv(
    dft_csv: Path,
    model_csv: Path,
    targets: Sequence[str],
    profile: str,
) -> Tuple[float, Dict[str, Dict[str, float]]]:
    dft_curves = load_dft_curves(dft_csv)
    model_curves = load_model_curves(model_csv, targets)
    details: Dict[str, Dict[str, float]] = {}
    scores = []
    for target in targets:
        result = score_termination(dft_curves[target], model_curves[target], target, profile)
        details[target] = result.metrics
        scores.append(result.score)

    # A single-target fit returns that target's score.  For the final joint
    # comparison, combine the mean and the worst termination so that a good
    # Si-terminated fit cannot hide a poor C-terminated fit (or vice versa).
    mean_score = sum(scores) / len(scores)
    worst_score = max(scores)
    joint_score = 0.5 * mean_score + 0.5 * worst_score
    return joint_score, details


def plot_best_fit_comparison(
    dft_csv: Path,
    model_csv: Path,
    output_prefix: Path,
    targets: Sequence[str],
    details: Optional[Mapping[str, Mapping[str, float]]] = None,
) -> Tuple[Path, Path]:
    """Plot <=3 A energy and force curves for the requested termination(s)."""
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError as exc:
        raise RuntimeError(
            "Automatic plotting requires matplotlib in the active Python environment"
        ) from exc

    dft_curves = load_dft_curves(dft_csv)
    plot_targets = tuple(targets)
    if not plot_targets:
        raise ValueError("At least one plotting target is required")
    model_curves = load_model_curves(model_csv, plot_targets)

    windows = {
        "Cterm": (0.70, 3.00),
        "Siterm": (1.00, 3.00),
    }
    plot_data: Dict[str, Tuple[List[CurvePoint], List[CurvePoint]]] = {}
    for target in plot_targets:
        lower, upper = windows[target]
        dft_fit = [
            CurvePoint(point.gap, point.energy, point.force)
            for point in dft_curves[target]
            if lower <= point.gap <= upper
        ]
        model_fit = [
            CurvePoint(point.gap, point.energy, point.force)
            for point in model_curves[target]
            if lower <= point.gap <= upper
        ]
        attach_numerical_forces(dft_fit)
        attach_numerical_forces(model_fit)
        plot_data[target] = (dft_fit, model_fit)

    plt.rcParams.update(
        {
            "font.family": "serif",
            "font.serif": ["DejaVu Serif"],
            "font.size": 10,
            "axes.linewidth": 1.0,
            "xtick.direction": "in",
            "ytick.direction": "in",
            "xtick.top": True,
            "ytick.right": True,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )

    ncolumns = len(plot_targets)
    fig, axes = plt.subplots(
        2,
        ncolumns,
        figsize=(3.8 * ncolumns, 5.7),
        constrained_layout=True,
        squeeze=False,
    )
    titles = {
        "Cterm": "C-terminated",
        "Siterm": "Si-terminated",
    }

    for column, target in enumerate(plot_targets):
        lower, upper = windows[target]
        dft_points, model_points = plot_data[target]
        energy_axis = axes[0, column]
        force_axis = axes[1, column]

        energy_axis.plot(
            [point.gap for point in model_points],
            [point.energy for point in model_points],
            color="#C4473A",
            linewidth=1.8,
            label="LAMMPS Morse + damped C6",
            zorder=2,
        )
        energy_axis.scatter(
            [point.gap for point in dft_points],
            [point.energy for point in dft_points],
            s=18,
            facecolor="#222222",
            edgecolor="white",
            linewidth=0.35,
            label="DFT-D3",
            zorder=3,
        )
        energy_axis.axhline(
            0.0, color="#777777", linewidth=0.7, linestyle="--", zorder=1
        )
        energy_axis.set_title(
            f"({chr(ord('a') + column)}) {titles[target]}: energy",
            loc="left",
            fontsize=10,
        )
        energy_axis.set_xlabel(r"Interface separation, $d$ ($\AA$)")
        energy_axis.set_ylabel(r"Binding energy (J m$^{-2}$)")
        energy_axis.set_xlim(lower, upper)
        energy_axis.grid(False)

        force_axis.plot(
            [point.gap for point in model_points],
            [point.force for point in model_points],
            color="#C4473A",
            linewidth=1.8,
            label="LAMMPS Morse + damped C6",
            zorder=2,
        )
        force_axis.scatter(
            [point.gap for point in dft_points],
            [point.force for point in dft_points],
            s=18,
            facecolor="#222222",
            edgecolor="white",
            linewidth=0.35,
            label="DFT-D3",
            zorder=3,
        )
        force_axis.axhline(
            0.0, color="#777777", linewidth=0.7, linestyle="--", zorder=1
        )
        force_axis.set_title(
            f"({chr(ord('a') + ncolumns + column)}) {titles[target]}: force",
            loc="left",
            fontsize=10,
        )
        force_axis.set_xlabel(r"Interface separation, $d$ ($\AA$)")
        force_axis.set_ylabel("Normal force density (GPa)")
        force_axis.set_xlim(lower, upper)
        force_axis.grid(False)

        if details and target in details:
            target_score = finite_float(details[target].get("score"))
            if target_score is not None:
                energy_axis.text(
                    0.97,
                    0.06,
                    f"score = {target_score:.4f}",
                    transform=energy_axis.transAxes,
                    ha="right",
                    va="bottom",
                    fontsize=8.5,
                )

    axes[0, -1].legend(loc="best", frameon=False, fontsize=8.5)

    png_path = output_prefix.with_suffix(".png")
    pdf_path = output_prefix.with_suffix(".pdf")
    fig.savefig(png_path, dpi=400, bbox_inches="tight")
    fig.savefig(pdf_path, bbox_inches="tight")
    plt.close(fig)
    return png_path, pdf_path


def plot_optimization_convergence(history_csv: Path, output_prefix: Path) -> Tuple[Path, Path]:
    """Plot candidate scores and the running best score."""
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError as exc:
        raise RuntimeError(
            "Automatic plotting requires matplotlib in the active Python environment"
        ) from exc

    evaluations: List[int] = []
    scores: List[float] = []
    for row in read_csv_rows(history_csv):
        if row.get("status") != "ok":
            continue
        score = finite_float(row.get("score"))
        try:
            evaluation = int(row.get("eval_number", ""))
        except ValueError:
            continue
        if score is not None:
            evaluations.append(evaluation)
            scores.append(score)
    if not scores:
        raise ValueError(f"No successful scores found in {history_csv}")

    running_best: List[float] = []
    best = float("inf")
    for score in scores:
        best = min(best, score)
        running_best.append(best)

    fig, axis = plt.subplots(figsize=(6.2, 4.0), constrained_layout=True)
    axis.plot(evaluations, scores, color="#B9BEC7", linewidth=0.8, alpha=0.8,
              label="Candidate score")
    axis.plot(evaluations, running_best, color="#2864A5", linewidth=2.0,
              label="Best-so-far score")
    axis.set_xlabel("Joint parameter evaluation")
    axis.set_ylabel("Joint objective score")
    axis.set_title("Morse + damped C6 optimization convergence")
    axis.tick_params(direction="in", top=True, right=True)
    axis.legend(frameon=False)

    png_path = output_prefix.with_suffix(".png")
    pdf_path = output_prefix.with_suffix(".pdf")
    fig.savefig(png_path, dpi=400, bbox_inches="tight")
    fig.savefig(pdf_path, bbox_inches="tight")
    plt.close(fig)
    return png_path, pdf_path


def load_json(path: Path) -> Dict[str, object]:
    with path.open("r", encoding="utf-8") as handle:
        value = json.load(handle)
    if not isinstance(value, dict):
        raise ValueError(f"Expected a JSON object in {path}")
    return value


def save_json(path: Path, value: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w", encoding="utf-8") as handle:
        json.dump(value, handle, indent=2, ensure_ascii=False)
        handle.write("\n")
    temporary.replace(path)


def load_bounds(path: Optional[Path]) -> Dict[str, Dict[str, Tuple[float, float]]]:
    output = {
        target: {key: tuple(value) for key, value in values.items()}
        for target, values in DEFAULT_BOUNDS.items()
    }
    if path is None:
        return output
    raw = load_json(path)
    # Accept the documented nested format and a convenient flat format.
    for target in ("Cterm", "Siterm"):
        section = raw.get(target, raw)
        if not isinstance(section, dict):
            raise ValueError(f"Bounds JSON object {target} is invalid")
        for key in output[target]:
            if key not in section:
                continue
            item = section[key]
            if not isinstance(item, list) or len(item) != 2:
                raise ValueError(f"Bounds for {target}/{key} must be [lower, upper]")
            lower, upper = float(item[0]), float(item[1])
            if not math.isfinite(lower) or not math.isfinite(upper) or not lower < upper:
                raise ValueError(f"Invalid bounds for {target}/{key}: {item}")
            output[target][key] = (lower, upper)
    return output


def active_parameter_keys(
    targets: Sequence[str],
    optimize_c6: bool,
    optimize_rdamp: bool,
) -> Tuple[str, ...]:
    keys: List[str] = []
    for target in targets:
        for key in MORSE_PARAMETER_KEYS[target]:
            if key not in keys:
                keys.append(key)
        if optimize_c6:
            c6_key = C6_PARAMETER_KEYS[target]
            if c6_key not in keys:
                keys.append(c6_key)
        if optimize_rdamp:
            rdamp_key = RDAMP_PARAMETER_KEYS[target]
            if rdamp_key not in keys:
                keys.append(rdamp_key)
    return tuple(keys)


def bounds_for_keys(
    nested: Mapping[str, Mapping[str, Tuple[float, float]]],
    keys: Sequence[str],
) -> List[Tuple[float, float]]:
    output = []
    for key in keys:
        target = "Cterm" if "CC" in key else "Siterm"
        output.append(nested[target][key])
    return output


def with_dispersion_defaults(params: Mapping[str, object]) -> Dict[str, object]:
    output = dict(params)
    for key, value in DEFAULT_ADDITIONAL_PARAMETERS.items():
        output.setdefault(key, value)
    for key in ALL_PARAMETER_KEYS:
        if finite_float(output.get(key)) is None:
            raise ValueError(f"Initial JSON lacks finite parameter {key}")
    cutoff = finite_float(output.get("cutoff_A"))
    if cutoff is None or cutoff <= 2.0:
        raise ValueError("cutoff_A must be a finite value greater than 2 A")
    output["parameters_are_placeholders"] = False
    return output


def parameter_vector(params: Mapping[str, object], keys: Sequence[str]) -> List[float]:
    vector = []
    for key in keys:
        value = finite_float(params.get(key))
        if value is None:
            raise ValueError(f"Initial JSON lacks finite parameter {key}")
        vector.append(value)
    return vector


def apply_vector(
    base: Mapping[str, object], keys: Sequence[str], vector: Sequence[float]
) -> Dict[str, object]:
    output = dict(base)
    for key, value in zip(keys, vector):
        output[key] = float(value)
    output["parameters_are_placeholders"] = False
    output["dispersion_model"] = "rational_damped_C6_force_shifted"
    return output


def clipped(vector: Sequence[float], bounds: Sequence[Tuple[float, float]]) -> List[float]:
    return [max(lower, min(upper, value)) for value, (lower, upper) in zip(vector, bounds)]


def parameter_cache_key(params: Mapping[str, object]) -> str:
    values = []
    for key in ALL_PARAMETER_KEYS:
        value = finite_float(params.get(key))
        values.append(f"{value:.10g}" if value is not None else "nan")
    return "|".join(values)


def raw_dispersion_energy_force(r: float, c6: float, rdamp: float) -> Tuple[float, float]:
    denominator = r**6 + rdamp**6
    energy = -c6 / denominator
    force = -6.0 * c6 * r**5 / denominator**2
    return energy, force


def write_dispersion_section(
    handle: object,
    name: str,
    c6: float,
    rdamp: float,
    cutoff: float,
    npoints: int,
) -> None:
    rmin = 0.10
    energy_cut, force_cut = raw_dispersion_energy_force(cutoff, c6, rdamp)
    handle.write(f"{name}\n")
    handle.write(f"N {npoints} R {rmin:.12g} {cutoff:.12g}\n\n")
    for index in range(npoints):
        r = rmin + (cutoff - rmin) * index / (npoints - 1)
        energy, force = raw_dispersion_energy_force(r, c6, rdamp)
        # U_fs = U-Uc+(r-rc)Fc and F_fs = F-Fc, so U(rc)=F(rc)=0.
        energy_fs = energy - energy_cut + (r - cutoff) * force_cut
        force_fs = force - force_cut
        handle.write(
            f"{index + 1:d} {r:.12e} {energy_fs:.12e} {force_fs:.12e}\n"
        )
    handle.write("\n")


def write_dispersion_table(path: Path, params: Mapping[str, object], npoints: int) -> None:
    cutoff = float(params["cutoff_A"])
    with path.open("w", encoding="utf-8") as handle:
        handle.write(
            "# Force-shifted rationally damped C6 cross-interface dispersion\n"
            "# units metal: r[A], U[eV], F[eV/A], C6[eV A^6]\n\n"
        )
        write_dispersion_section(
            handle, "DISP_CC", float(params["C6_CC_eV_A6"]),
            float(params["Rdamp_CC_A"]), cutoff, npoints
        )
        write_dispersion_section(
            handle, "DISP_CSI", float(params["C6_CSi_eV_A6"]),
            float(params["Rdamp_CSi_A"]), cutoff, npoints
        )
        # The runner selects this section for the cross pair that is inactive
        # in the current termination.  It is identically zero at every r.
        write_dispersion_section(
            handle, "DISP_ZERO", 0.0, 1.0, cutoff, npoints
        )


def render_lammps_input(template: Path, output: Path, table: Path) -> None:
    content = template.read_text(encoding="utf-8")
    if TABLE_TOKEN not in content:
        raise ValueError(f"LAMMPS template lacks required token {TABLE_TOKEN}")
    table_text = str(table.resolve())
    if '"' in table_text:
        raise ValueError("Dispersion-table path contains an unsupported quote character")
    output.write_text(content.replace(TABLE_TOKEN, table_text), encoding="utf-8")


class Evaluator:
    def __init__(
        self,
        dft_csv: Path,
        initial_params: Mapping[str, object],
        runner_cmd: str,
        runner_cwd: Path,
        result_glob: str,
        output_dir: Path,
        lammps_input_template: Path,
        table_points: int,
        profile: str,
        targets: Sequence[str],
        timeout_seconds: Optional[float],
        resume: bool,
    ) -> None:
        self.dft_csv = dft_csv.resolve()
        self.base_params = dict(initial_params)
        self.runner_cmd = runner_cmd
        self.runner_cwd = runner_cwd.resolve()
        self.result_glob = result_glob
        self.output_dir = output_dir.resolve()
        self.lammps_input_template = lammps_input_template.resolve()
        self.table_points = table_points
        self.profile = profile
        self.targets = tuple(targets)
        self.timeout_seconds = timeout_seconds
        self.history_path = self.output_dir / "optimization_history.csv"
        self.cache: Dict[str, Tuple[float, Path, Dict[str, Dict[str, float]]]] = {}
        self.eval_count = 0
        self.output_dir.mkdir(parents=True, exist_ok=True)
        if resume and self.history_path.exists():
            self._load_history()

    def _load_history(self) -> None:
        rows = read_csv_rows(self.history_path)
        if rows and not {"C6_CC_eV_A6", "C6_CSi_eV_A6"}.issubset(rows[0]):
            raise ValueError(
                "This directory contains old Morse-only history. Use a new output "
                "directory for joint Morse+C6 optimization."
            )
        for row in rows:
            self.eval_count = max(self.eval_count, int(row.get("eval_number", "0") or 0))
            if row.get("status") != "ok":
                continue
            params = {}
            for key in ALL_PARAMETER_KEYS:
                value = finite_float(row.get(key))
                if value is not None:
                    params[key] = value
            score = finite_float(row.get("score"))
            result_csv = row.get("result_csv", "")
            run_dir = row.get("run_dir", "")
            mode = row.get("target", "")
            if score is not None and result_csv:
                details: Dict[str, Dict[str, float]] = {}
                details_path = Path(run_dir) / "score_details.json" if run_dir else None
                if details_path and details_path.exists():
                    try:
                        loaded = load_json(details_path)
                        details = {
                            str(name): {
                                str(key): float(value)
                                for key, value in metrics.items()
                                if finite_float(value) is not None
                            }
                            for name, metrics in loaded.items()
                            if isinstance(metrics, dict)
                        }
                    except (OSError, ValueError, TypeError):
                        details = {}
                cached_targets = tuple(
                    target for target in self.targets if target in details
                )
                if cached_targets:
                    cache_key = self._evaluation_cache_key(params, cached_targets)
                    self.cache[cache_key] = (score, Path(result_csv), details)

    @staticmethod
    def _evaluation_cache_key(
        params: Mapping[str, object],
        score_targets: Sequence[str],
    ) -> str:
        return f"{parameter_cache_key(params)}::targets={','.join(score_targets)}"

    def _append_history(self, record: Mapping[str, object]) -> None:
        fieldnames = [
            "eval_number",
            "target",
            "status",
            "score",
            *ALL_PARAMETER_KEYS,
            "result_csv",
            "run_dir",
            "elapsed_seconds",
            "message",
        ]
        exists = self.history_path.exists()
        with self.history_path.open("a", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=fieldnames)
            if not exists:
                writer.writeheader()
            writer.writerow({key: record.get(key, "") for key in fieldnames})

    def _find_new_result(self, run_dir: Path, started_at: float) -> Path:
        patterns = []
        pattern_path = Path(self.result_glob)
        if pattern_path.is_absolute():
            patterns.append(str(pattern_path))
        else:
            patterns.append(str(run_dir / self.result_glob))
            if self.runner_cwd != run_dir:
                patterns.append(str(self.runner_cwd / self.result_glob))

        candidates: List[Path] = []
        for pattern in patterns:
            candidates.extend(Path(item) for item in glob.glob(pattern, recursive=True))
        candidates = [
            path
            for path in candidates
            if path.is_file() and path.stat().st_mtime >= started_at - 2.0
        ]
        if not candidates:
            raise FileNotFoundError(
                "No newly generated result CSV matched --result-glob. "
                f"Searched: {patterns}"
            )
        return max(candidates, key=lambda path: path.stat().st_mtime).resolve()

    def evaluate(
        self,
        params: Mapping[str, object],
        mode: str,
        score_targets: Optional[Sequence[str]] = None,
    ) -> Tuple[float, Path, Dict[str, Dict[str, float]]]:
        active_targets = tuple(score_targets or self.targets)
        cache_key = self._evaluation_cache_key(params, active_targets)
        if cache_key in self.cache:
            return self.cache[cache_key]

        self.eval_count += 1
        eval_id = f"{self.eval_count:05d}"
        run_dir = self.output_dir / f"eval_{eval_id}_{mode}"
        run_dir.mkdir(parents=True, exist_ok=False)
        params_path = run_dir / "morse_parameters.json"
        save_json(params_path, params)
        table_path = run_dir / "dispersion.table"
        input_path = run_dir / "in.binding_single.morse_disp.lammps"
        write_dispersion_table(table_path, params, self.table_points)
        render_lammps_input(self.lammps_input_template, input_path, table_path)

        substitutions = {
            "params": str(params_path.resolve()),
            "run_dir": str(run_dir.resolve()),
            "input_script": str(input_path.resolve()),
            "dispersion_table": str(table_path.resolve()),
            "termination": ",".join(active_targets),
            "eval_id": eval_id,
        }
        try:
            rendered = self.runner_cmd.format(**substitutions)
        except KeyError as exc:
            raise ValueError(f"Unknown placeholder in --runner-cmd: {exc}") from exc
        command = shlex.split(rendered)
        if not command:
            raise ValueError("--runner-cmd produced an empty command")

        log_path = run_dir / "runner.log"
        started_at = time.time()
        status = "failed"
        score = 1.0e9
        result_csv: Optional[Path] = None
        message = ""
        details: Dict[str, Dict[str, float]] = {}

        try:
            with log_path.open("w", encoding="utf-8") as log_handle:
                completed = subprocess.run(
                    command,
                    cwd=self.runner_cwd,
                    stdout=log_handle,
                    stderr=subprocess.STDOUT,
                    text=True,
                    timeout=self.timeout_seconds,
                    check=False,
                )
            if completed.returncode != 0:
                raise RuntimeError(
                    f"Runner exited with code {completed.returncode}; see {log_path}"
                )
            result_csv = self._find_new_result(run_dir, started_at)
            score, details = score_model_csv(
                self.dft_csv, result_csv, active_targets, self.profile
            )
            status = "ok"
            save_json(run_dir / "score_details.json", details)
        except Exception as exc:  # Preserve failed evaluations in the history.
            message = str(exc)

        elapsed = time.time() - started_at
        record: Dict[str, object] = {
            "eval_number": self.eval_count,
            "target": mode,
            "status": status,
            "score": score,
            "result_csv": str(result_csv) if result_csv else "",
            "run_dir": str(run_dir),
            "elapsed_seconds": f"{elapsed:.3f}",
            "message": message,
        }
        for key in ALL_PARAMETER_KEYS:
            record[key] = params.get(key, "")
        self._append_history(record)

        if status != "ok":
            print(f"[{eval_id}] {mode} FAILED: {message}", flush=True)
        else:
            values = ", ".join(
                f"{key}={float(params[key]):.6g}"
                for key in ("C6_CC_eV_A6", "C6_CSi_eV_A6")
            )
            print(
                f"[{eval_id}] {mode} score={score:.6g}; {values}",
                flush=True,
            )
        result = (score, result_csv or Path(), details)
        self.cache[cache_key] = result
        return result


def optimize_joint(
    evaluator: Evaluator,
    base_params: Mapping[str, object],
    score_targets: Sequence[str],
    keys: Sequence[str],
    bounds: Sequence[Tuple[float, float]],
    max_evals: int,
    population_size: int,
    mutation: float,
    crossover: float,
    rng: random.Random,
) -> Tuple[Dict[str, object], float, Dict[str, Dict[str, float]], Path]:
    dimension = len(keys)
    mode = f"{'_'.join(score_targets)}_{dimension}p"
    minimum_population = 2 * dimension + 2
    if population_size < minimum_population:
        raise ValueError(
            f"population-size must be at least {minimum_population} for {dimension} active parameters"
        )

    initial = clipped(parameter_vector(base_params, keys), bounds)
    population: List[List[float]] = [initial]
    for _ in range(population_size - 1):
        population.append([rng.uniform(lower, upper) for lower, upper in bounds])

    scores: List[float] = []
    details_by_index: List[Dict[str, Dict[str, float]]] = []
    result_paths: List[Path] = []
    evaluations = 0
    for vector in population:
        params = apply_vector(base_params, keys, vector)
        score, result_path, details = evaluator.evaluate(
            params, mode, score_targets
        )
        scores.append(score)
        details_by_index.append(details)
        result_paths.append(result_path)
        evaluations += 1

    while evaluations < max_evals:
        for index in range(population_size):
            if evaluations >= max_evals:
                break
            candidates = [item for item in range(population_size) if item != index]
            a_index, b_index, c_index = rng.sample(candidates, 3)
            mutant = [
                population[a_index][j]
                + mutation * (population[b_index][j] - population[c_index][j])
                for j in range(dimension)
            ]
            mutant = clipped(mutant, bounds)
            forced_dimension = rng.randrange(dimension)
            trial = [
                mutant[j]
                if rng.random() < crossover or j == forced_dimension
                else population[index][j]
                for j in range(dimension)
            ]
            trial_params = apply_vector(base_params, keys, trial)
            trial_score, trial_result_path, trial_details = evaluator.evaluate(
                trial_params, mode, score_targets
            )
            evaluations += 1
            if trial_score <= scores[index]:
                population[index] = trial
                scores[index] = trial_score
                details_by_index[index] = trial_details
                result_paths[index] = trial_result_path

    best_index = min(range(population_size), key=lambda idx: scores[idx])
    best_params = apply_vector(base_params, keys, population[best_index])
    return (
        best_params,
        scores[best_index],
        details_by_index[best_index],
        result_paths[best_index],
    )


def optimize_by_termination(
    evaluator: Evaluator,
    base_params: Mapping[str, object],
    nested_bounds: Mapping[str, Mapping[str, Tuple[float, float]]],
    targets: Sequence[str],
    optimize_c6: bool,
    optimize_rdamp: bool,
    max_evals: int,
    population_size: int,
    mutation: float,
    crossover: float,
    grouped_rounds: int,
    rng: random.Random,
) -> Tuple[Dict[str, object], float, Dict[str, Dict[str, float]], Path]:
    """Optimize one Morse block at a time, using its matching termination.

    If both terminations are requested, one grouped round consists of a Cterm
    phase and a Siterm phase. The matching three Morse parameters are active
    in each phase; when requested, the matching C6 coefficient and damping
    radius are active too. The endpoint with the best balanced joint score is
    retained as the final answer.
    """

    if len(targets) == 1:
        keys = active_parameter_keys(targets, optimize_c6, optimize_rdamp)
        return optimize_joint(
            evaluator=evaluator,
            base_params=base_params,
            score_targets=targets,
            keys=keys,
            bounds=bounds_for_keys(nested_bounds, keys),
            max_evals=max_evals,
            population_size=population_size,
            mutation=mutation,
            crossover=crossover,
            rng=rng,
        )

    phase_targets = [target for _ in range(grouped_rounds) for target in targets]
    phase_count = len(phase_targets)
    minimum_total = phase_count * population_size
    if max_evals < minimum_total:
        raise ValueError(
            "Grouped optimization needs at least "
            f"grouped_rounds * number_of_targets * population_size = {minimum_total} "
            "evaluations. Increase --max-evals, reduce --population-size, or "
            "reduce --grouped-rounds."
        )

    base_budget, remainder = divmod(max_evals, phase_count)
    phase_budgets = [
        base_budget + (1 if index < remainder else 0)
        for index in range(phase_count)
    ]

    current_params = dict(base_params)
    best_params: Optional[Dict[str, object]] = None
    best_score = math.inf
    best_details: Dict[str, Dict[str, float]] = {}
    best_result_path = Path()

    for phase_index, (target, phase_evals) in enumerate(
        zip(phase_targets, phase_budgets), start=1
    ):
        keys = active_parameter_keys([target], optimize_c6, optimize_rdamp)
        print(
            f"\nGrouped phase {phase_index}/{phase_count}: {target} controls "
            f"{', '.join(keys)} ({phase_evals} evaluations)",
            flush=True,
        )
        phase_params, phase_score, _, phase_result_path = optimize_joint(
            evaluator=evaluator,
            base_params=current_params,
            score_targets=[target],
            keys=keys,
            bounds=bounds_for_keys(nested_bounds, keys),
            max_evals=phase_evals,
            population_size=population_size,
            mutation=mutation,
            crossover=crossover,
            rng=rng,
        )
        current_params = phase_params

        if phase_score >= 1.0e8 or not phase_result_path.is_file():
            continue
        joint_score, joint_details = score_model_csv(
            evaluator.dft_csv,
            phase_result_path,
            targets,
            evaluator.profile,
        )
        print(
            f"Grouped phase {phase_index} endpoint: {target}_score={phase_score:.6g}, "
            f"balanced_joint_score={joint_score:.6g}",
            flush=True,
        )
        if joint_score < best_score:
            best_params = dict(phase_params)
            best_score = joint_score
            best_details = joint_details
            best_result_path = phase_result_path

    if best_params is None:
        return dict(base_params), 1.0e9, {}, Path()
    return best_params, best_score, best_details, best_result_path


def parse_targets(value: str) -> List[str]:
    targets = [item.strip() for item in value.split(",") if item.strip()]
    if not targets or any(target not in MORSE_PARAMETER_KEYS for target in targets):
        raise argparse.ArgumentTypeError("Targets must be Cterm, Siterm, or Cterm,Siterm")
    return list(dict.fromkeys(targets))


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Optimize one independent termination-specific interfacial Morse "
            "potential against <=3 A DFT energy/force curves."
        )
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    score_parser = subparsers.add_parser("score", help="Score an existing model CSV")
    score_parser.add_argument("--dft-csv", type=Path, required=True)
    score_parser.add_argument("--model-csv", type=Path, required=True)
    score_parser.add_argument("--targets", type=parse_targets, default=["Cterm", "Siterm"])
    score_parser.add_argument("--profile", choices=("thermal", "full"), default="thermal")
    score_parser.add_argument("--json-output", type=Path)

    optimize_parser = subparsers.add_parser("optimize", help="Run automatic optimization")
    optimize_parser.add_argument("--initial-params", type=Path, required=True)
    optimize_parser.add_argument("--dft-csv", type=Path, required=True)
    optimize_parser.add_argument("--lammps-input-template", type=Path, required=True)
    optimize_parser.add_argument(
        "--runner-cmd",
        required=True,
        help="Command template containing {params} and {input_script}; see documentation.",
    )
    optimize_parser.add_argument("--runner-cwd", type=Path, default=Path.cwd())
    optimize_parser.add_argument(
        "--result-glob", default="**/binding_results_morse*.csv"
    )
    optimize_parser.add_argument(
        "--output-dir", type=Path, default=Path("morse_c6_optimization")
    )
    optimize_parser.add_argument("--bounds-json", type=Path)
    optimize_parser.add_argument(
        "--targets",
        type=parse_targets,
        default=["Cterm"],
        help=(
            "Exactly one optimization target: Cterm or Siterm. Run twice to "
            "obtain the two independent effective potentials."
        ),
    )
    optimize_parser.add_argument("--profile", choices=("thermal", "full"), default="thermal")
    optimize_parser.add_argument("--max-evals", type=int, default=504)
    optimize_parser.add_argument(
        "--max-evals-per-target",
        dest="max_evals",
        type=int,
        default=argparse.SUPPRESS,
        help=argparse.SUPPRESS,
    )
    optimize_parser.add_argument("--population-size", type=int, default=24)
    optimize_parser.add_argument(
        "--grouped-rounds",
        type=int,
        default=4,
        help=(
            "Number of alternating Cterm/Siterm block-optimization rounds when "
            "both targets are requested (default: 4). Ignored for one target."
        ),
    )
    optimize_parser.add_argument("--mutation", type=float, default=0.70)
    optimize_parser.add_argument("--crossover", type=float, default=0.80)
    optimize_parser.add_argument("--seed", type=int, default=20260901)
    optimize_parser.add_argument("--timeout-seconds", type=float)
    optimize_parser.add_argument("--table-points", type=int, default=4000)
    optimize_parser.add_argument(
        "--optimize-c6",
        action="store_true",
        help=(
            "Optimize the termination-matched C6 coefficient together with "
            "the Morse block. Use with --optimize-rdamp to fit both damped-C6 "
            "parameters."
        ),
    )
    optimize_parser.add_argument(
        "--optimize-rdamp",
        action="store_true",
        help=(
            "Optimize the termination-matched short-range damping radius together "
            "with the Morse block. Recommended when the 1.5--3.0 A attractive "
            "shoulder is systematically biased."
        ),
    )
    optimize_parser.add_argument(
        "--no-plot",
        action="store_true",
        help="Skip automatic DFT/model comparison and convergence plots.",
    )
    optimize_parser.add_argument("--no-resume", action="store_true")
    return parser


def command_score(args: argparse.Namespace) -> int:
    score, details = score_model_csv(
        args.dft_csv.resolve(),
        args.model_csv.resolve(),
        args.targets,
        args.profile,
    )
    output = {
        "overall_score": score,
        "profile": args.profile,
        "targets": args.targets,
        "details": details,
    }
    print(json.dumps(output, indent=2, ensure_ascii=False))
    if args.json_output:
        save_json(args.json_output.resolve(), output)
    return 0


def command_optimize(args: argparse.Namespace) -> int:
    if "{params}" not in args.runner_cmd:
        raise ValueError("--runner-cmd must contain the {params} placeholder")
    if "{input_script}" not in args.runner_cmd:
        raise ValueError("--runner-cmd must contain the {input_script} placeholder")
    if "{termination}" not in args.runner_cmd:
        raise ValueError(
            "Independent fitting requires {termination} in --runner-cmd, normally "
            "as '--targets {termination}', so only the active termination is run."
        )
    if len(args.targets) != 1:
        raise ValueError(
            "Independent fitting requires exactly one --targets value. Run once "
            "with --targets Cterm and once with --targets Siterm."
        )
    if args.max_evals < args.population_size:
        raise ValueError("--max-evals must be >= --population-size")
    if args.grouped_rounds < 1:
        raise ValueError("--grouped-rounds must be at least 1")
    if not (0.0 < args.mutation <= 2.0):
        raise ValueError("--mutation must be in (0, 2]")
    if not (0.0 <= args.crossover <= 1.0):
        raise ValueError("--crossover must be in [0, 1]")
    if args.table_points < 1000:
        raise ValueError("--table-points must be at least 1000")
    if not args.no_plot:
        try:
            import matplotlib  # noqa: F401
        except ImportError as exc:
            raise RuntimeError(
                "matplotlib is required for automatic plots; install it or use --no-plot"
            ) from exc

    initial_params = with_dispersion_defaults(load_json(args.initial_params.resolve()))
    lammps_template = args.lammps_input_template.resolve()
    if not lammps_template.is_file():
        raise FileNotFoundError(f"LAMMPS input template not found: {lammps_template}")
    template_text = lammps_template.read_text(encoding="utf-8")
    if TABLE_TOKEN not in template_text:
        raise ValueError(f"LAMMPS input template lacks token {TABLE_TOKEN}")
    bounds = load_bounds(args.bounds_json.resolve() if args.bounds_json else None)
    all_requested_keys = active_parameter_keys(
        args.targets, args.optimize_c6, args.optimize_rdamp
    )
    block_dimension = max(
        len(active_parameter_keys([target], args.optimize_c6, args.optimize_rdamp))
        for target in args.targets
    )
    minimum_population = 2 * block_dimension + 2
    if args.population_size < minimum_population:
        raise ValueError(
            f"--population-size must be >= {minimum_population} for each "
            f"{block_dimension}-parameter termination block"
        )
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    save_json(output_dir / "bounds_used.json", bounds)
    save_json(output_dir / "initial_parameters.json", initial_params)

    evaluator = Evaluator(
        dft_csv=args.dft_csv,
        initial_params=initial_params,
        runner_cmd=args.runner_cmd,
        runner_cwd=args.runner_cwd,
        result_glob=args.result_glob,
        output_dir=output_dir,
        lammps_input_template=lammps_template,
        table_points=args.table_points,
        profile=args.profile,
        targets=args.targets,
        timeout_seconds=args.timeout_seconds,
        resume=not args.no_resume,
    )

    rng = random.Random(args.seed)
    print(
        f"\nTermination-grouped optimization of {len(all_requested_keys)} requested "
        f"Morse parameters with {args.max_evals} total evaluations...",
        flush=True,
    )
    final_parameters, score, details, best_result_source = optimize_by_termination(
        evaluator=evaluator,
        base_params=initial_params,
        nested_bounds=bounds,
        targets=args.targets,
        optimize_c6=args.optimize_c6,
        optimize_rdamp=args.optimize_rdamp,
        max_evals=args.max_evals,
        population_size=args.population_size,
        mutation=args.mutation,
        crossover=args.crossover,
        grouped_rounds=args.grouped_rounds,
        rng=rng,
    )
    if score >= 1.0e8:
        raise RuntimeError(
            f"Every optimization evaluation failed. Inspect runner.log files under {output_dir}."
        )
    final_parameters["parameters_are_placeholders"] = False
    save_json(output_dir / "best_parameters.json", final_parameters)
    final_table = output_dir / "best_dispersion.table"
    final_input = output_dir / "in.binding_single.best_morse_disp.lammps"
    best_result_csv = output_dir / "best_binding_results_morse_c6.csv"
    write_dispersion_table(final_table, final_parameters, args.table_points)
    render_lammps_input(lammps_template, final_input, final_table)
    if not best_result_source.is_file():
        raise FileNotFoundError(f"Best candidate result CSV is missing: {best_result_source}")
    shutil.copy2(best_result_source, best_result_csv)

    plot_files: Dict[str, str] = {}
    if not args.no_plot:
        comparison_prefix = output_dir / "DFT_vs_LAMMPS_Morse_C6"
        convergence_prefix = output_dir / "optimization_convergence"
        comparison_png, comparison_pdf = plot_best_fit_comparison(
            args.dft_csv.resolve(),
            best_result_csv,
            comparison_prefix,
            args.targets,
            details,
        )
        convergence_png, convergence_pdf = plot_optimization_convergence(
            evaluator.history_path, convergence_prefix
        )
        plot_files = {
            "comparison_png": str(comparison_png),
            "comparison_pdf": str(comparison_pdf),
            "convergence_png": str(convergence_png),
            "convergence_pdf": str(convergence_pdf),
        }
    save_json(
        output_dir / "optimization_summary.json",
        {
            "profile": args.profile,
            "targets": args.targets,
            "optimization_mode": (
                "termination_grouped_alternating"
                if len(args.targets) > 1
                else "single_termination_block"
            ),
            "active_parameter_keys": list(all_requested_keys),
            "optimize_c6": args.optimize_c6,
            "optimize_rdamp": args.optimize_rdamp,
            "grouped_rounds": args.grouped_rounds,
            "seed": args.seed,
            "max_evals": args.max_evals,
            "population_size": args.population_size,
            "best_balanced_score": score,
            "details": details,
            "best_parameters_file": str(output_dir / "best_parameters.json"),
            "best_dispersion_table": str(final_table),
            "best_lammps_input": str(final_input),
            "best_model_csv": str(best_result_csv),
            "plot_files": plot_files,
            "history_file": str(evaluator.history_path),
        },
    )
    print("\nOptimization finished.")
    print(f"Best parameters: {output_dir / 'best_parameters.json'}")
    print(f"Best model CSV:  {best_result_csv}")
    if plot_files:
        print(f"Comparison plot: {plot_files['comparison_png']}")
        print(f"Convergence plot:{plot_files['convergence_png']}")
    print(f"History:        {evaluator.history_path}")
    return 0


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        if args.command == "score":
            return command_score(args)
        if args.command == "optimize":
            return command_optimize(args)
        parser.error(f"Unknown command {args.command}")
    except KeyboardInterrupt:
        print("Interrupted; completed evaluations remain in optimization_history.csv", file=sys.stderr)
        return 130
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
