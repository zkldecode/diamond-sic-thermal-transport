#!/usr/bin/env python3
"""Fixed-geometry SiC/diamond cross-interface energies and normal forces.

Enumerates ALL periodic images inside the pair cutoff, including for skew
cells; does not assume minimum-image cutoffs. Forces are on the entire diamond
slab, positive along the SiC-to-diamond normal. No relaxation is performed.
"""
from __future__ import annotations

import itertools
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import linear_sum_assignment

import convert_dft_structures as converter

EV_A2_TO_J_M2 = 16.02176634
EV_A3_TO_GPA = 160.2176634
EV_A_TO_NN = 1.602176634


def load_frames(path, n_diamond=100):
    """Read extxyz Properties explicitly; never reinterpret missing forces as zero."""
    path = Path(path)
    frames = []
    with path.open(encoding="utf-8") as handle:
        while True:
            line = handle.readline()
            if not line:
                break
            if not line.strip():
                continue
            count = int(line)
            meta = converter.parse_key_values(handle.readline())
            props = meta.get("Properties", "species:S:1:pos:R:3").split(":")
            if len(props) % 3:
                raise ValueError("Invalid extxyz Properties")
            spans, offset = {}, 0
            for i in range(0, len(props), 3):
                width = int(props[i + 2])
                spans[props[i]] = slice(offset, offset + width)
                offset += width
            lines = [handle.readline().split() for _ in range(count)]
            if any(len(row) != offset for row in lines):
                raise ValueError(f"Invalid atom record in frame {len(frames)}")
            species = [row[spans["species"]][0] for row in lines]
            pos = np.array([row[spans["pos"]] for row in lines], float)
            cell = np.array(meta["Lattice"].split(), float).reshape(3, 3)
            if not np.isfinite(pos).all() or np.linalg.det(cell) <= 0:
                raise ValueError("Invalid coordinates or cell")
            box = converter.restricted_cell(cell)
            # Convert both positions and forces into the restricted-cell basis.
            a, b = cell[:2]
            normal = np.cross(a, b); normal /= np.linalg.norm(normal)
            ex = a / np.linalg.norm(a); ey = np.cross(normal, ex)
            rotation = np.column_stack((ex, ey, normal))
            frac = pos @ np.linalg.inv(cell)
            frac -= np.floor(frac)
            pos = np.array([converter.frac_to_restricted(v, box) for v in frac])
            restricted = cell @ rotation
            desc = f"{path.name} {meta.get('source_file', '')}"
            term, gap = converter.infer_term_gap(desc, meta)
            role, ref, ref_for = converter.infer_role(desc, meta)
            types = np.array(converter.classify_types(species, pos, n_diamond, "top", ref))
            key = "forces" if "forces" in spans else "force" if "force" in spans else None
            force = np.array([row[spans[key]] for row in lines], float) @ rotation if key else None
            valid_flag = meta.get("force_valid", "T").lower() in ("t", "true", "1")
            valid = bool(valid_flag and force is not None and np.isfinite(force).all())
            energy = float(meta.get("energy", "nan"))
            if not np.isfinite(energy):
                raise ValueError(f"Missing DFT energy in frame {len(frames)}")
            periodic = [s.lower() in ("t", "true", "1") for s in meta.get("pbc", "T T T").split()]
            if periodic != [True, True, True]:
                raise ValueError("This package requires the original p p p slab boundary")
            frame = dict(name=f"frame{len(frames):03d}", source=str(path.resolve()),
                         source_frame=len(frames), cell=restricted, species=species,
                         fractions=frac, pos=pos, types=types, forces=force,
                         force_valid=valid, energy=energy, metadata=meta,
                         termination=term, gap_A=gap, config_role=role,
                         reference_type=ref, reference_for=ref_for,
                         area_A2=float(np.linalg.norm(np.cross(a, b))))
            if role == "interface" and term == "Siterm":
                if gap is None:
                    raise ValueError("Si-terminal frame lacks gap_A")
                dz = pos[types == 1, 2].min() - pos[types != 1, 2].max()
                if abs(dz - gap) > 1e-5:
                    raise ValueError("gap_A is not the actual plane separation; inspect slab assignment")
            frames.append(frame)
    return frames


def reference_match(interface, reference, diamond):
    """Match identical slabs, allowing translation, reordering and in-plane PBC."""
    if not np.allclose(interface["cell"], reference["cell"], atol=1e-7):
        raise ValueError("Reference/interface cell mismatch")
    mask = interface["types"] == 1 if diamond else interface["types"] != 1
    p = interface["pos"][mask].copy(); q = reference["pos"].copy()
    if len(p) != len(q):
        raise ValueError("Reference/interface atom count mismatch")
    p[:, 2] -= p[:, 2].min(); q[:, 2] -= q[:, 2].min()
    cell = interface["cell"]; inv = np.linalg.inv(cell)
    delta = (p[:, None] - q[None]) @ inv
    # Minimum over nearby images, suitable for the supplied restricted cell.
    delta[:, :, :2] -= np.rint(delta[:, :, :2])
    cost = np.full(delta.shape[:2], np.inf)
    for i, j in itertools.product((-1, 0, 1), repeat=2):
        cost = np.minimum(cost, np.linalg.norm((delta - [i, j, 0]) @ cell, axis=2))
    left = np.array(interface["species"])[mask]
    right = np.array(reference["species"])
    cost[left[:, None] != right[None]] = 1e6
    ri, ci = linear_sum_assignment(cost)
    return float(cost[ri, ci].max())


def load_parameters(path):
    params = json.loads(Path(path).read_text())
    required = [f"{stem}_{pair}_{unit}" for pair in ("CC", "CSi")
                for stem, unit in (("D0", "eV"), ("alpha", "invA"), ("r0", "A"))]
    required += ["cutoff_A", "C6_CSi_eV_A6", "Rdamp_CSi_A"]
    if params.get("parameters_are_placeholders", False):
        raise ValueError("Placeholder parameters are not accepted")
    for key in required:
        if key not in params or not np.isfinite(float(params[key])) or float(params[key]) <= 0:
            raise ValueError(f"Missing/invalid positive parameter: {key}")
    if params.get("dispersion_model") != "rational_damped_C6_force_shifted":
        raise ValueError("Unsupported dispersion model; do not silently reuse a different potential")
    return params


def morse(r, D, alpha, r0, cutoff):
    x = np.exp(-alpha * (r - r0)); xc = np.exp(-alpha * (cutoff - r0))
    energy = D * (x*x - 2*x - xc*xc + 2*xc)
    force = 2 * D * alpha * (x*x - x)
    return np.where(r < cutoff, energy, 0.), np.where(r < cutoff, force, 0.)


def dispersion(r, C6, damping, cutoff):
    """U=-C6/(r^6+Rd^6), with E(rc)=F(rc)=0 and F=-dU/dr."""
    raw = -C6 / (r**6 + damping**6)
    force = -6*C6*r**5 / (r**6 + damping**6)**2
    ec = -C6 / (cutoff**6 + damping**6)
    fc = -6*C6*cutoff**5 / (cutoff**6 + damping**6)**2
    energy = raw - ec + (r - cutoff)*fc
    return np.where(r < cutoff, energy, 0.), np.where(r < cutoff, force-fc, 0.)


class CrossPotential:
    def __init__(self, params, cc_mode="repulsive", table_points=4000):
        self.p = params
        self.cc_mode = cc_mode
        self.cutoff = float(params["cutoff_A"])
        self.table_points = table_points
        if cc_mode not in ("repulsive", "none"):
            raise ValueError("CC mode must be repulsive (actual NEMD) or none (original Si fit)")
        self.r = np.linspace(0.1, self.cutoff, table_points)
        self.u, self.f = dispersion(self.r, params["C6_CSi_eV_A6"], params["Rdamp_CSi_A"], self.cutoff)
        # Same R -> spline -> uniform r^2 -> linear interpolation as table linear.
        self.rsq = np.linspace(self.r[0]**2, self.r[-1]**2, table_points)
        ri = np.sqrt(self.rsq)
        es = CubicSpline(self.r, self.u, bc_type=((1, -self.f[0]), (1, -self.f[-1])))
        fs = CubicSpline(self.r, self.f, bc_type=(
            (1, (self.f[1]-self.f[0])/(self.r[1]-self.r[0])),
            (1, (self.f[-1]-self.f[-2])/(self.r[-1]-self.r[-2]))))
        self.etable = es(ri); self.ftable = fs(ri)/ri

    def radial(self, r, atom_type, analytic=False):
        p = self.p
        if atom_type == 2:
            if self.cc_mode == "none":
                return np.zeros_like(r), np.zeros_like(r), np.zeros_like(r), np.zeros_like(r)
            em, fm = morse(r, p["D0_CC_eV"], p["alpha_CC_invA"], p["r0_CC_A"], p["r0_CC_A"])
            return em, fm, np.zeros_like(r), np.zeros_like(r)
        em, fm = morse(r, p["D0_CSi_eV"], p["alpha_CSi_invA"], p["r0_CSi_A"], self.cutoff)
        if analytic:
            ed, fd = dispersion(r, p["C6_CSi_eV_A6"], p["Rdamp_CSi_A"], self.cutoff)
        else:
            if np.any(r < self.r[0]):
                raise ValueError("Pair separation below table inner cutoff")
            ed = np.interp(r*r, self.rsq, self.etable)
            fd = np.interp(r*r, self.rsq, self.ftable)*r
        return em, fm, ed, fd

    def evaluate(self, frame, shift=0., analytic=False):
        types, cell = frame["types"], frame["cell"]
        dia = frame["pos"][types == 1].copy(); dia[:, 2] += shift
        sic = frame["pos"][types != 1]; stypes = types[types != 1]
        inv = np.linalg.inv(cell)
        result = {k: 0. for k in ("E_CSi_Morse_eV", "E_CSi_dispersion_eV", "E_CC_eV",
                  "F_CSi_Morse_eV_A", "F_CSi_dispersion_eV_A", "F_CC_eV_A",
                  "E_across_outer_vacuum_eV", "F_across_outer_vacuum_eV_A")}
        mins = {}
        for typ in (2, 3):
            delta = dia[:, None] - sic[stypes == typ][None]
            # Reciprocal bounds guarantee all image vectors with r < cutoff.
            cutoff = self.cutoff
            df = delta @ inv
            width = cutoff*np.linalg.norm(inv, axis=0)
            lower = np.ceil(df.min(axis=(0, 1)) - width).astype(int)
            upper = np.floor(df.max(axis=(0, 1)) + width).astype(int)
            mins[typ] = np.inf
            for image in itertools.product(*(range(a, b+1) for a, b in zip(lower, upper))):
                dr = delta - np.array(image) @ cell
                rr = np.einsum("ijk,ijk->ij", dr, dr)
                mins[typ] = min(mins[typ], float(np.sqrt(rr.min())))
                mask = rr < cutoff*cutoff
                if not mask.any():
                    continue
                r = np.sqrt(rr[mask]); zhat = dr[:, :, 2][mask]/r
                em, fm, ed, fd = self.radial(r, typ, analytic=analytic)
                if typ == 2:
                    result["E_CC_eV"] += float(em.sum())
                    result["F_CC_eV_A"] += float((fm*zhat).sum())
                else:
                    result["E_CSi_Morse_eV"] += float(em.sum())
                    result["E_CSi_dispersion_eV"] += float(ed.sum())
                    result["F_CSi_Morse_eV_A"] += float((fm*zhat).sum())
                    result["F_CSi_dispersion_eV_A"] += float((fd*zhat).sum())
                if image[2] != 0:
                    result["E_across_outer_vacuum_eV"] += float((em+ed).sum())
                    result["F_across_outer_vacuum_eV_A"] += float(((fm+fd)*zhat).sum())
        result["E_bind_eV"] = sum(result[k] for k in ("E_CSi_Morse_eV", "E_CSi_dispersion_eV", "E_CC_eV"))
        result["F_normal_eV_A"] = sum(result[k] for k in ("F_CSi_Morse_eV_A", "F_CSi_dispersion_eV_A", "F_CC_eV_A"))
        result.update(min_CC_A=mins[2], min_CSi_A=mins[3])
        return result

    def write_table(self, path, coupling):
        with Path(path).open("w") as handle:
            handle.write("# Force-shifted rationally damped C6; energy and force both scaled\n\n")
            handle.write(f"DISP_CSI\nN {len(self.r)} R {self.r[0]:.16g} {self.r[-1]:.16g}\n\n")
            for i, (r, u, f) in enumerate(zip(self.r, self.u, self.f), 1):
                handle.write(f"{i} {r:.16e} {coupling*u:.16e} {coupling*f:.16e}\n")

    def include_text(self, coupling, table_path, potential_prefix="potentials"):
        """Scale coefficients directly, so compute pair already returns scaled E."""
        p = self.p; rc = self.cutoff
        lines = ["# Types: 1 diamond-C; 2 SiC-C; 3 SiC-Si",
                 f"# lambda = {coupling:.16g}; all cross-interface terms scale together",
                 "mass 1 12.0107", "mass 2 12.0107", "mass 3 28.0855",
                 f"pair_style hybrid/overlay tersoff vashishta morse {rc:.16g} table linear {self.table_points}",
                 f'pair_coeff * * tersoff "{potential_prefix}/C_Tersoff_sp3_Shi2021.tersoff" C NULL NULL',
                 f'pair_coeff * * vashishta "{potential_prefix}/SiC_Vashishta_2007.vashishta" NULL C Si']
        if self.cc_mode == "repulsive":
            lines.append(f"pair_coeff 1 2 morse {coupling*p['D0_CC_eV']:.16g} {p['alpha_CC_invA']:.16g} {p['r0_CC_A']:.16g} {p['r0_CC_A']:.16g}")
        else:
            lines.append("pair_coeff 1 2 none")
        lines += [f"pair_coeff 1 3 morse {coupling*p['D0_CSi_eV']:.16g} {p['alpha_CSi_invA']:.16g} {p['r0_CSi_A']:.16g} {rc:.16g}",
                  f'pair_coeff 1 3 table "{table_path}" DISP_CSI {rc:.16g}',
                  "pair_modify pair morse shift yes"]
        return "\n".join(lines)+"\n"
