#!/usr/bin/env python3
"""filling - parametrize a guest, place it inside the cage cavity, and
optionally surround the cage with N counterions in one pass.

Console-script name: ``filling`` (legacy module name: seasoning_inside).

Strategy (guest, inside):
  1. Align the guest's longest principal axis with the cage's longest axis
     (Pt-Pt vector when present, otherwise PCA on heavy atoms) so an elongated
     guest lies along the natural channel.
  2. Try random rotations + small jitter at the cavity center.
  3. Use a tight clash cutoff (default 2.0 A); relax progressively if no fit.
  4. If even the relaxed search cannot keep the guest at least --inside-accept
     (default 2.0 A) from the cage, the cavity is too tight: place the guest
     OUTSIDE the cage (shell placement, like a counterion) and print a loud
     WARNING instead of forcing an overlapping in-cavity pose. This prevents the
     NaN/blow-up crashes that an overlapping guest causes in equilibration.
     Use --inside-only to disable the fallback (legacy best-effort behaviour).

Strategy (counterions, outside): when --counterions N > 0, place N copies of
a counterion template in random shells around the cage (radius = cage radius +
buffer .. + buffer + 15 A). Residue names cycle BFA, BFB, ..., BFZ, BGA, ...
(matching the standalone ``seasoning`` script). Per-anion ``BFx.{pdb,mol2,
frcmod}`` are written next to the cage by re-using the counterion template;
the guest is treated as a fixed obstacle so counterions never overlap it.

Inputs:
  --cage bone.pdb              cage PDB (no guest)
  --templ GUEST.pdb|.xyz       guest molecule; .xyz auto-converted via OpenBabel
  --resname GS1                guest residue name (default GS1)
  [--autoparam]                also produce GUEST.mol2 + GUEST.frcmod via
                               antechamber (AM1-BCC, GAFF2) + parmchk2
  [--charge N]                 net charge passed to antechamber for the guest
  [--counterions N]            also place N counterions around the cage
  [--counterion-templ BFA.pdb] counterion PDB template (resname cycles BFA..)
  [--counterion-mol2 BFA.mol2] counterion MOL2 to be renamed per copy
  [--counterion-frcmod BFA.frcmod]   counterion FRCMOD (copied per copy)

Output:
  tastybone.pdb            cage + 1 guest (GS1) inside + N counterions outside
  [GUEST.mol2, GUEST.frcmod]   when --autoparam is set
  [BFA.pdb/mol2/frcmod, BFB...]    one set per placed counterion
"""
import argparse, math, os, random, re, shutil, string, subprocess, sys, tempfile
from itertools import combinations

try:
    import numpy as np
except ImportError:
    sys.stderr.write("numpy is required for filling/seasoning_inside.py\n")
    sys.exit(2)


# ---------- External tool discovery ----------
# Tools are resolved from the user's PATH (so any conda/AmberTools env that is
# active will be picked up). OpenBabel's own BABEL_LIBDIR / BABEL_DATADIR env
# vars are still honored for its data directories.
OBABEL_NAMES      = ["obabel", "babel"]
ANTECHAMBER_NAMES = ["antechamber"]
PARMCHK2_NAMES    = ["parmchk2"]


def _find_exe(names):
    for name in names:
        which = shutil.which(name)
        if which:
            return which
    return None


def _obabel_env():
    # Pass BABEL_LIBDIR / BABEL_DATADIR through if the user set them; otherwise
    # let OpenBabel use the defaults compiled into the binary on PATH.
    return os.environ.copy()


def xyz_to_pdb(xyz_path, pdb_path):
    obabel = _find_exe(OBABEL_NAMES)
    if obabel is None:
        raise RuntimeError(
            "OpenBabel (obabel) not found on PATH. Install OpenBabel or add it "
            "to your PATH."
        )
    print(f"  obabel: {xyz_path} -> {pdb_path}")
    res = subprocess.run(
        [obabel, xyz_path, f"-O{pdb_path}"],
        capture_output=True, text=True, env=_obabel_env(),
    )
    if res.returncode != 0 or not os.path.isfile(pdb_path):
        raise RuntimeError(
            f"obabel failed (rc={res.returncode}):\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
        )


def read_mol2_atom_names(mol2_path):
    """Return the atom names from a mol2 @<TRIPOS>ATOM block, in file order."""
    names, in_atoms = [], False
    with open(mol2_path) as f:
        for line in f:
            if line.startswith("@<TRIPOS>ATOM"):
                in_atoms = True
                continue
            if line.startswith("@<TRIPOS>"):
                if in_atoms:
                    break
                continue
            if in_atoms:
                parts = line.split()
                if len(parts) >= 2:
                    names.append(parts[1])
    return names


def run_autoparam(pdb_path, stem, charge, resname, atom_type="gaff2"):
    """antechamber + parmchk2 -> <stem>.mol2 and <stem>.frcmod next to pdb_path."""
    antechamber = _find_exe(ANTECHAMBER_NAMES)
    if antechamber is None:
        raise RuntimeError(
            "antechamber not found on PATH. Activate AmberTools (e.g. "
            "`conda activate AmberTools`)."
        )
    parmchk2 = _find_exe(PARMCHK2_NAMES)
    if parmchk2 is None:
        raise RuntimeError(
            "parmchk2 not found on PATH. Activate AmberTools (e.g. "
            "`conda activate AmberTools`)."
        )

    out_dir = os.path.dirname(os.path.abspath(pdb_path)) or "."
    final_mol2   = os.path.join(out_dir, f"{stem}.mol2")
    final_frcmod = os.path.join(out_dir, f"{stem}.frcmod")

    # Run antechamber + parmchk2 in a scratch tempdir so sqm.*, ATOMTYPE.INF,
    # ANTECHAMBER_*.AC, NEWPDB.PDB etc. never land in the cage directory.
    with tempfile.TemporaryDirectory(prefix=f"filling_{stem}_") as scratch:
        scratch_mol2   = os.path.join(scratch, f"{stem}.mol2")
        scratch_frcmod = os.path.join(scratch, f"{stem}.frcmod")
        scratch_pdb    = os.path.join(scratch, os.path.basename(pdb_path))
        # OpenBabel's PDB writer double-lists a double-bond partner in CONECT
        # records (e.g. "CONECT 2 19 19 1 6") and can even displace a real
        # neighbor. antechamber -fi pdb copies those bonds verbatim, yielding a
        # mol2 with duplicate/wrong bonds that tleap rejects with
        # "1-4: cannot add bond". Strip CONECT so antechamber perceives the
        # connectivity from the geometry instead (reliable for these guests).
        with open(pdb_path) as _src, open(scratch_pdb, "w") as _dst:
            for _l in _src:
                if _l.startswith("CONECT"):
                    continue
                _dst.write(_l)

        print(f"  antechamber: AM1-BCC, GAFF2, nc={charge}, resname={resname}")
        ac = subprocess.run(
            [antechamber,
             "-i", scratch_pdb,    "-fi", "pdb",
             "-o", scratch_mol2,   "-fo", "mol2",
             "-c", "bcc", "-nc", str(int(charge)),
             "-at", atom_type, "-rn", resname,
             "-pf", "y"],
            capture_output=True, text=True, cwd=scratch,
        )
        if ac.returncode != 0 or not os.path.isfile(scratch_mol2):
            raise RuntimeError(
                f"antechamber failed (rc={ac.returncode}):\nSTDOUT:\n{ac.stdout}\nSTDERR:\n{ac.stderr}"
            )

        print(f"  parmchk2: GAFF2 frcmod")
        pc = subprocess.run(
            [parmchk2, "-i", scratch_mol2, "-f", "mol2",
             "-o", scratch_frcmod, "-s", atom_type],
            capture_output=True, text=True, cwd=scratch,
        )
        if pc.returncode != 0 or not os.path.isfile(scratch_frcmod):
            raise RuntimeError(
                f"parmchk2 failed (rc={pc.returncode}):\nSTDOUT:\n{pc.stdout}\nSTDERR:\n{pc.stderr}"
            )

        shutil.copy2(scratch_mol2,   final_mol2)
        shutil.copy2(scratch_frcmod, final_frcmod)

    return final_mol2, final_frcmod


def parse_pdb_line(line):
    if line.startswith("TOM"):
        line = "A" + line
    return {
        'record':   line[:6].strip(),
        'serial':   int(line[6:11]),
        'atom_name': line[12:16],
        'alt_loc':  line[16],
        'res_name': line[17:20].strip(),
        'chain':    line[21],
        'res_seq':  int(line[22:26]),
        'x': float(line[30:38]),
        'y': float(line[38:46]),
        'z': float(line[46:54]),
        'line_rest': line[54:].rstrip(),
    }


def read_pdb_atoms(path):
    atoms, headers = [], []
    with open(path) as f:
        for line in f:
            if line.startswith(("ATOM", "HETATM", "TOM")):
                try:
                    atoms.append(parse_pdb_line(line))
                except Exception:
                    continue
            elif line.startswith(("TER", "END", "CONECT", "MASTER")):
                continue
            else:
                headers.append(line)
    return atoms, headers


def write_atom_line(atom, serial, res_seq, res_name, coords):
    x, y, z = coords
    raw_name = atom['atom_name'].strip()
    if len(raw_name) < 4:
        atom_name_fmt = f" {raw_name:<3}"
    else:
        atom_name_fmt = f"{raw_name:<4}"
    chain_id = atom['chain'].strip() or " "
    chain_id = chain_id[0]
    return (
        f"{atom['record']:<6}"
        f"{serial:>5d}"
        " "
        f"{atom_name_fmt[:4]}"
        f"{atom['alt_loc']:1}"
        f"{res_name:>3}"
        " "
        f"{chain_id}"
        f"{res_seq:>4d}"
        "    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}"
        f"{atom['line_rest']}\n"
    )


def coords_array(atoms):
    return np.array([[a['x'], a['y'], a['z']] for a in atoms], dtype=float)


def principal_axis(xyz):
    """Return unit vector of the largest-variance axis (PCA)."""
    c = xyz.mean(axis=0)
    M = xyz - c
    _, _, vt = np.linalg.svd(M, full_matrices=False)
    return c, vt[0] / np.linalg.norm(vt[0])


def rotation_align(v_from, v_to):
    """3x3 rotation matrix aligning unit vector v_from onto v_to."""
    a = v_from / np.linalg.norm(v_from)
    b = v_to   / np.linalg.norm(v_to)
    v = np.cross(a, b)
    s = np.linalg.norm(v)
    c = float(np.dot(a, b))
    if s < 1e-8:
        if c > 0:
            return np.eye(3)
        # 180-degree flip; pick any perpendicular axis
        axis = np.array([1.0, 0.0, 0.0])
        if abs(a[0]) > 0.9:
            axis = np.array([0.0, 1.0, 0.0])
        axis -= a * float(np.dot(axis, a))
        axis /= np.linalg.norm(axis)
        return rotation_axis_angle(axis, math.pi)
    K = np.array([[0, -v[2], v[1]],
                  [v[2], 0, -v[0]],
                  [-v[1], v[0], 0]])
    return np.eye(3) + K + K @ K * ((1 - c) / (s * s))


def rotation_axis_angle(axis, angle):
    axis = axis / np.linalg.norm(axis)
    c, s = math.cos(angle), math.sin(angle)
    x, y, z = axis
    C = 1 - c
    return np.array([
        [c + x*x*C,    x*y*C - z*s, x*z*C + y*s],
        [y*x*C + z*s,  c + y*y*C,   y*z*C - x*s],
        [z*x*C - y*s,  z*y*C + x*s, c + z*z*C  ],
    ])


def random_rotation(rng):
    """Uniformly distributed rotation matrix (Shoemake / quaternion)."""
    u1, u2, u3 = rng.random(), rng.random(), rng.random()
    q = np.array([
        math.sqrt(1 - u1) * math.sin(2 * math.pi * u2),
        math.sqrt(1 - u1) * math.cos(2 * math.pi * u2),
        math.sqrt(u1)     * math.sin(2 * math.pi * u3),
        math.sqrt(u1)     * math.cos(2 * math.pi * u3),
    ])
    x, y, z, w = q
    return np.array([
        [1 - 2*(y*y + z*z), 2*(x*y - z*w),     2*(x*z + y*w)],
        [2*(x*y + z*w),     1 - 2*(x*x + z*z), 2*(y*z - x*w)],
        [2*(x*z - y*w),     2*(y*z + x*w),     1 - 2*(x*x + y*y)],
    ])


def min_pair_dist(cand, cage_xyz):
    """Smallest distance from any candidate atom to any cage atom."""
    diff = cand[:, None, :] - cage_xyz[None, :, :]
    d2 = (diff * diff).sum(axis=-1)
    return math.sqrt(float(d2.min()))


def cage_center_and_axis(cage_atoms):
    """Use Pt-Pt midpoint and vector if >=2 Pt atoms; else PCA centroid+axis."""
    pt_xyz = np.array([[a['x'], a['y'], a['z']] for a in cage_atoms
                       if a['atom_name'].strip().upper().startswith('PT')], dtype=float)
    xyz = coords_array(cage_atoms)
    if len(pt_xyz) >= 2:
        center = pt_xyz.mean(axis=0)
        axis = pt_xyz[-1] - pt_xyz[0]
        axis = axis / np.linalg.norm(axis)
        return center, axis, ('Pt-Pt midpoint', float(np.linalg.norm(pt_xyz[-1] - pt_xyz[0])))
    center, axis = principal_axis(xyz)
    return center, axis, ('PCA centroid', None)


def place_inside(cage_atoms, templ_atoms, clash=2.0, jitter=1.0,
                 axial_slide=2.0, attempts=20000, seed=None, verbose=True):
    rng = random.Random(seed)
    cage_xyz = coords_array(cage_atoms)
    tmpl_xyz = coords_array(templ_atoms)

    cage_c, cage_axis, (center_kind, pt_pt) = cage_center_and_axis(cage_atoms)
    tmpl_c, tmpl_axis  = principal_axis(tmpl_xyz)

    if verbose:
        d_cage = np.linalg.norm(cage_xyz - cage_c, axis=1)
        msg = f"  cavity center: {center_kind}; nearest cage atom: {d_cage.min():.2f} A"
        if pt_pt is not None:
            msg += f"; Pt-Pt = {pt_pt:.2f} A"
        print(msg)

    # base orientation: align PFOA long axis with cage long axis
    R_align = rotation_align(tmpl_axis, cage_axis)
    base = (tmpl_xyz - tmpl_c) @ R_align.T

    cutoffs = [clash]
    while cutoffs[-1] > 1.5:
        cutoffs.append(round(cutoffs[-1] - 0.1, 2))

    best_overall = None
    for cut in cutoffs:
        best = None
        for k in range(attempts):
            # rotations: 50% pure around-axis, 25% small tilt, 25% full random
            r = rng.random()
            if r < 0.50:
                R_extra = rotation_axis_angle(cage_axis, rng.uniform(0, 2 * math.pi))
            elif r < 0.75:
                # spin around axis + small tilt off axis (<=20 deg)
                R_spin = rotation_axis_angle(cage_axis, rng.uniform(0, 2 * math.pi))
                # random perpendicular tilt
                perp = np.cross(cage_axis, np.array([1.0, 0.0, 0.0]))
                if np.linalg.norm(perp) < 1e-6:
                    perp = np.cross(cage_axis, np.array([0.0, 1.0, 0.0]))
                perp /= np.linalg.norm(perp)
                R_tilt = rotation_axis_angle(perp, rng.uniform(-math.radians(20), math.radians(20)))
                R_extra = R_tilt @ R_spin
            else:
                R_extra = random_rotation(rng)
            cand = base @ R_extra.T
            # jitter: small radial offset + axial slide
            jx = rng.uniform(-jitter, jitter)
            jy = rng.uniform(-jitter, jitter)
            jz = rng.uniform(-jitter, jitter)
            slide = rng.uniform(-axial_slide, axial_slide) * cage_axis
            cand = cand + (cage_c + np.array([jx, jy, jz]) + slide)
            d = min_pair_dist(cand, cage_xyz)
            if d >= cut:
                if verbose:
                    print(f"  placed: cutoff={cut:.2f} A, min cage-guest dist={d:.2f} A, attempt {k+1}")
                return cand.tolist(), d, cut
            if best is None or d > best[1]:
                best = (cand.tolist(), d)
        if verbose:
            print(f"  no fit at cutoff {cut:.2f} A (best min-dist {best[1]:.2f} A); relaxing.")
        if best_overall is None or best[1] > best_overall[1]:
            best_overall = best
    return best_overall[0], best_overall[1], cutoffs[-1]


# ---------- Counterion placement (merged from seasoning.py) ----------
COUNTERION_CLASH    = 4.0
COUNTERION_BUFFER   = 6.0
COUNTERION_SHELL_W  = 15.0
COUNTERION_ATTEMPTS = 10000


def place_outside(cage_atoms, tmpl_xyz, clash=3.0,
                  buffer=COUNTERION_BUFFER, shell_w=COUNTERION_SHELL_W,
                  attempts=10000, seed=0, verbose=True):
    """Fallback when the guest cannot fit in the cavity: drop it in a random
    shell around the cage (radius = cage_radius + buffer .. + buffer + shell_w),
    rejecting any pose that comes within `clash` of a cage atom.

    Returns (coords_list, min_cage_guest_dist). If no clash-free pose is found
    in `attempts` tries, returns the best-separated candidate.
    """
    rng = random.Random(seed)
    (cx, cy, cz), cage_radius = _geometry_stats(cage_atoms)
    cage_center = np.array([cx, cy, cz])
    cage_xyz = coords_array(cage_atoms)
    tmpl_c = tmpl_xyz.mean(axis=0)
    min_r = cage_radius + buffer
    max_r = min_r + shell_w
    best = None
    for k in range(attempts):
        theta = rng.uniform(0, 2 * math.pi)
        phi = math.acos(rng.uniform(-1, 1))
        r = rng.uniform(min_r, max_r)
        center = cage_center + r * np.array([math.sin(phi) * math.cos(theta),
                                             math.sin(phi) * math.sin(theta),
                                             math.cos(phi)])
        cand = tmpl_xyz - tmpl_c + center
        d = min_pair_dist(cand, cage_xyz)
        if d >= clash:
            if verbose:
                print(f"  placed OUTSIDE: shell r={r:.1f} A, min cage-guest dist={d:.2f} A, attempt {k+1}")
            return cand.tolist(), d
        if best is None or d > best[1]:
            best = (cand.tolist(), d)
    if verbose:
        print(f"  OUTSIDE best-effort: min cage-guest dist={best[1]:.2f} A")
    return best[0], best[1]


def _geometry_stats(atoms):
    cx = sum(a['x'] for a in atoms) / len(atoms)
    cy = sum(a['y'] for a in atoms) / len(atoms)
    cz = sum(a['z'] for a in atoms) / len(atoms)
    r = max(math.sqrt((a['x']-cx)**2 + (a['y']-cy)**2 + (a['z']-cz)**2) for a in atoms)
    return (cx, cy, cz), r


def _mol2_resname(mol2_file):
    with open(mol2_file) as f:
        for line in f:
            if line.startswith("@<TRIPOS>MOLECULE"):
                return f.readline().strip()
    return None


def _clash_with(cand_coords, fixed_atoms, cutoff):
    c2 = cutoff * cutoff
    for nx, ny, nz in cand_coords:
        for a in fixed_atoms:
            dx, dy, dz = nx - a['x'], ny - a['y'], nz - a['z']
            if dx*dx + dy*dy + dz*dz < c2:
                return True
    return False


def _counterion_name_gen(used):
    """BFA, BFB, ..., BFZ, BGA, ..., BZZ (matches seasoning.name_generator)."""
    alpha = string.ascii_uppercase
    for c in alpha:
        name = f"BF{c}"
        if name not in used:
            yield name
    for c2 in alpha:
        if c2 <= 'F':
            continue
        for c3 in alpha:
            name = f"B{c2}{c3}"
            if name not in used:
                yield name


def place_counterions_outside(cage_atoms, current_atoms,
                               templ_pdb, templ_mol2, templ_frcmod,
                               n_anions, start_serial, start_res_seq,
                               seed=None, verbose=True):
    """Place N counterion copies in a shell around the cage.

    `current_atoms` is the running list of fixed atoms (cage + guest +
    previously-placed counterions); new placements are appended in-place.
    Returns (out_pdb_lines, last_serial, last_res_seq, placed_count).
    """
    rng = random.Random(seed if seed is not None else 0)
    templ_atoms, _ = read_pdb_atoms(templ_pdb)
    if not templ_atoms:
        raise RuntimeError(f"Counterion template empty: {templ_pdb}")

    tmpl_resname = _mol2_resname(templ_mol2)
    if not tmpl_resname:
        raise RuntimeError(f"Cannot read residue name from {templ_mol2}")

    cage_center, cage_radius = _geometry_stats(cage_atoms)
    tmpl_center, _ = _geometry_stats(templ_atoms)
    used = set(a['res_name'] for a in current_atoms)

    min_d = cage_radius + COUNTERION_BUFFER
    max_d = min_d + COUNTERION_SHELL_W

    gen = _counterion_name_gen(used)
    last_serial, last_res = start_serial, start_res_seq
    out_lines = []
    placed_count = 0

    for _ in range(n_anions):
        try:
            new_resname = next(gen)
        except StopIteration:
            break
        last_res += 1
        placed = False
        for _attempt in range(COUNTERION_ATTEMPTS):
            theta = rng.uniform(0, 2 * math.pi)
            phi = math.acos(rng.uniform(-1, 1))
            r = rng.uniform(min_d, max_d)
            rx = cage_center[0] + r * math.sin(phi) * math.cos(theta)
            ry = cage_center[1] + r * math.sin(phi) * math.sin(theta)
            rz = cage_center[2] + r * math.cos(phi)
            dx, dy, dz = rx - tmpl_center[0], ry - tmpl_center[1], rz - tmpl_center[2]
            cand = [(ta['x'] + dx, ta['y'] + dy, ta['z'] + dz) for ta in templ_atoms]
            if _clash_with(cand, current_atoms, COUNTERION_CLASH):
                continue
            ion_lines = []
            for i, ta in enumerate(templ_atoms):
                last_serial += 1
                cx, cy, cz = cand[i]
                a = ta.copy()
                a['alt_loc'] = ' '
                a['x'], a['y'], a['z'] = cx, cy, cz
                current_atoms.append(a)
                ion_lines.append(write_atom_line(a, last_serial, last_res,
                                                 new_resname, (cx, cy, cz)))
            out_lines.extend(ion_lines)
            out_lines.append("TER\n")

            # Per-anion {pdb, mol2, frcmod}. Skip writes that would overwrite
            # the user-supplied templates with placement-specific data.
            target_pdb = f"{new_resname}.pdb"
            if os.path.abspath(target_pdb) != os.path.abspath(templ_pdb):
                with open(target_pdb, "w") as f:
                    f.writelines(ion_lines)
                    f.write("TER\nEND\n")
            target_mol2 = f"{new_resname}.mol2"
            # Normalize the counterion mol2's internal resname to new_resname.
            # We must still do this when target_mol2 collides with the template
            # file (e.g. first counterion "BFA" + template named BFA.mol2): if
            # the template's internal resname differs (e.g. OpenBabel left it
            # "UNL"), skipping the write leaves BFA.mol2 carrying resname UNL,
            # which tleap propagates and cntlgen then fails to recognize as a
            # counterion (lumping it into the receptor). Only skip when the file
            # is the template AND its resname already matches.
            same_mol2 = os.path.abspath(target_mol2) == os.path.abspath(templ_mol2)
            if (not same_mol2) or tmpl_resname != new_resname:
                with open(templ_mol2) as f:
                    content = f.read()
                content = re.sub(r'\b' + re.escape(tmpl_resname) + r'\b',
                                 new_resname, content)
                with open(target_mol2, "w") as f:
                    f.write(content)
            target_frcmod = f"{new_resname}.frcmod"
            if os.path.abspath(target_frcmod) != os.path.abspath(templ_frcmod):
                shutil.copy(templ_frcmod, target_frcmod)

            placed_count += 1
            placed = True
            if verbose and (placed_count % 5 == 0 or placed_count == n_anions):
                print(f"   ... counterions placed {placed_count}/{n_anions} ({new_resname})")
            break
        if not placed:
            if verbose:
                print(f"   counterion {new_resname}: no placement after "
                      f"{COUNTERION_ATTEMPTS} attempts; stopping.")
            break

    return out_lines, last_serial, last_res, placed_count


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--cage',    default='bone.pdb',     help='cage PDB (no guest)')
    ap.add_argument('--out',     default='tastybone.pdb',help='output PDB')
    ap.add_argument('--templ',   default=None,
                    help='guest molecule placed INSIDE the cavity; .pdb or .xyz '
                         '(.xyz auto-converted via OpenBabel). Optional and fully '
                         'independent of --counterions: omit it to place no inside '
                         'guest (e.g. counterions only).')
    ap.add_argument('--resname', default='GS1',          help='residue name for placed guest (default GS1)')
    ap.add_argument('--autoparam', action='store_true',
                    help='also run antechamber + parmchk2 to generate <stem>.mol2 and <stem>.frcmod')
    ap.add_argument('--charge',  type=int,   default=0,
                    help='net integer charge for antechamber when --autoparam (default 0)')
    ap.add_argument('--clash',   type=float, default=2.0, help='initial clash cutoff for guest placement (A)')
    ap.add_argument('--jitter',  type=float, default=1.0, help='max +/- radial offset from centroid (A)')
    ap.add_argument('--axial',   type=float, default=2.0, help='max +/- slide along Pt-Pt axis (A)')
    ap.add_argument('--attempts',type=int,   default=20000)
    ap.add_argument('--seed',    type=int,   default=0)
    ap.add_argument('--inside-accept', type=float, default=2.0,
                    help='min acceptable cage-guest distance (A) for INSIDE placement; '
                         'if the best in-cavity pose is closer than this, the cavity is '
                         'deemed too tight and the guest is placed OUTSIDE with a warning '
                         '(default 2.0)')
    ap.add_argument('--outside-clash', type=float, default=3.0,
                    help='min cage-guest distance (A) targeted when falling back to '
                         'outside placement (default 3.0)')
    ap.add_argument('--inside-only', action='store_true',
                    help='disable the outside fallback; keep the best-effort in-cavity '
                         'pose even if it overlaps the cage (legacy behaviour)')
    # Counterion options (merged from seasoning).
    ap.add_argument('--counterions',        type=int, default=0,
                    help='also place N counterion copies around the cage (default 0; off)')
    ap.add_argument('--counterion-templ',   default='BFA.pdb',
                    help='counterion PDB template (default BFA.pdb); resname cycles BFA, BFB, ...')
    ap.add_argument('--counterion-mol2',    default='BFA.mol2',
                    help='counterion MOL2 template (default BFA.mol2)')
    ap.add_argument('--counterion-frcmod',  default='BFA.frcmod',
                    help='counterion FRCMOD template (default BFA.frcmod)')
    args = ap.parse_args()

    # Guest (inside) and counterions (outside) are independent: place a guest
    # only if --templ is given, counterions only if --counterions > 0.
    if not args.templ and args.counterions < 1:
        sys.stderr.write("Nothing to place: give --templ (inside guest) and/or "
                         "--counterions N (outside counterions).\n")
        sys.exit(1)

    cage_atoms, cage_headers = read_pdb_atoms(args.cage)
    if not cage_atoms:
        sys.stderr.write("Missing atoms in cage.\n")
        sys.exit(1)
    last_serial = max((a['serial'] for a in cage_atoms), default=0)
    last_res    = max((a['res_seq'] for a in cage_atoms), default=0)

    guest_lines = []
    guest_atoms = []
    min_d = None
    placement = None
    if args.templ:
        # 1. Resolve the guest template: xyz -> pdb via OpenBabel, pdb passes through.
        templ_path = args.templ
        if not os.path.isfile(templ_path):
            sys.stderr.write(f"Guest template not found: {templ_path}\n")
            sys.exit(1)
        stem, ext = os.path.splitext(os.path.basename(templ_path))
        ext_lower = ext.lower()
        if ext_lower == '.xyz':
            pdb_from_xyz = os.path.join(os.path.dirname(templ_path) or '.', f"{stem}.pdb")
            xyz_to_pdb(templ_path, pdb_from_xyz)
            templ_path = pdb_from_xyz
        elif ext_lower != '.pdb':
            sys.stderr.write(f"Unsupported guest format '{ext}'; use .pdb or .xyz\n")
            sys.exit(1)

        # 2. Optionally parametrize the guest (antechamber + parmchk2).
        mol2 = None
        if args.autoparam:
            print("Generating GAFF2 parameters for guest:")
            mol2, frcmod = run_autoparam(templ_path, stem, args.charge, args.resname)
            print(f"  -> {mol2}\n  -> {frcmod}")

        tmpl_atoms, _ = read_pdb_atoms(templ_path)
        if not tmpl_atoms:
            sys.stderr.write("Missing atoms in guest template.\n")
            sys.exit(1)

        # Align the placed-guest atom names with the generated mol2. OpenBabel
        # writes generic element names (C, C, C, H, ...) into the pdb, but
        # antechamber assigns unique names (C, C1, C2, H, ...) in the same atom
        # order. tleap's loadpdb matches the pdb residue against the loadmol2
        # template BY NAME, so the placed guest must carry the mol2 names or the
        # build fails ("coordination N but only M bonded neighbors").
        if mol2:
            mol2_names = read_mol2_atom_names(mol2)
            if len(mol2_names) == len(tmpl_atoms):
                for a, nm in zip(tmpl_atoms, mol2_names):
                    a['atom_name'] = nm
            else:
                sys.stderr.write(
                    f"WARNING: mol2 atom count ({len(mol2_names)}) != guest atom "
                    f"count ({len(tmpl_atoms)}); keeping OpenBabel names (tleap "
                    f"loadpdb may fail to match the GS1 template).\n")

        print(f"Cage atoms: {len(cage_atoms)}   guest template atoms: {len(tmpl_atoms)}")
        new_coords, min_d, cut_used = place_inside(
            cage_atoms, tmpl_atoms,
            clash=args.clash, jitter=args.jitter, axial_slide=args.axial,
            attempts=args.attempts, seed=args.seed,
        )
        placement = 'inside'
        if min_d < args.inside_accept and not args.inside_only:
            # Cavity too tight to avoid overlap -> place the guest OUTSIDE so it
            # does not crash equilibration. Loud, unmissable warning.
            sys.stderr.write(
                f"\n*** WARNING: cavity of '{args.cage}' is too tight for guest "
                f"'{args.resname}': best in-cavity pose has min cage-guest distance "
                f"{min_d:.2f} A (< --inside-accept {args.inside_accept:.2f} A). "
                f"Placing the guest OUTSIDE the cage instead to avoid an "
                f"overlapping pose that would blow up equilibration. ***\n\n")
            new_coords, min_d = place_outside(
                cage_atoms, coords_array(tmpl_atoms),
                clash=args.outside_clash, attempts=args.attempts, seed=args.seed,
            )
            placement = 'outside'
        elif min_d < cut_used:
            print(f"WARNING: best-effort placement; min cage-guest distance {min_d:.2f} A < target {cut_used:.2f} A")

        # Materialise the guest's placed atoms (so counterion clash check sees them).
        last_res += 1
        guest_res_seq = last_res
        for i, ta in enumerate(tmpl_atoms):
            last_serial += 1
            a = ta.copy()
            a['alt_loc'] = ' '
            cx, cy, cz = new_coords[i]
            a['x'], a['y'], a['z'] = cx, cy, cz
            guest_atoms.append(a)
            guest_lines.append(write_atom_line(a, last_serial, guest_res_seq,
                                               args.resname, (cx, cy, cz)))
    else:
        print(f"Cage atoms: {len(cage_atoms)}   (no inside guest; --templ not given)")

    # Counterions (optional): place N copies in shells around the cage.
    counterion_lines = []
    placed_counterions = 0
    if args.counterions > 0:
        for need in (args.counterion_templ, args.counterion_mol2, args.counterion_frcmod):
            if not os.path.isfile(need):
                sys.stderr.write(f"Counterion template missing: {need}\n")
                sys.exit(1)
        print(f"Placing {args.counterions} counterions around the cage "
              f"(templ={args.counterion_templ}):")
        current = list(cage_atoms) + list(guest_atoms)
        counterion_lines, last_serial, last_res, placed_counterions = \
            place_counterions_outside(
                cage_atoms, current,
                args.counterion_templ, args.counterion_mol2, args.counterion_frcmod,
                args.counterions, last_serial, last_res, seed=args.seed,
            )

    with open(args.out, 'w') as f:
        for h in cage_headers: f.write(h)
        for a in cage_atoms:
            f.write(write_atom_line(a, a['serial'], a['res_seq'],
                                    a['res_name'], (a['x'], a['y'], a['z'])))
        f.write("TER\n")
        if guest_lines:
            f.writelines(guest_lines)
            f.write("TER\n")
        if counterion_lines:
            f.writelines(counterion_lines)
        f.write("END\n")
    parts = []
    if guest_lines:
        if placement == 'outside':
            parts.append(f"1 {args.resname} OUTSIDE [cavity too tight] "
                         f"(min cage-guest dist={min_d:.2f} A)")
        else:
            parts.append(f"1 {args.resname} inside (min cage-guest dist={min_d:.2f} A)")
    if args.counterions > 0:
        parts.append(f"{placed_counterions}/{args.counterions} counterions outside")
    print(f"Wrote {args.out} with " + (" + ".join(parts) if parts else "nothing") + ".")


if __name__ == "__main__":
    main()
