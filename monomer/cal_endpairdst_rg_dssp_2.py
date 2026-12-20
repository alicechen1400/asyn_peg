import argparse
import sys

import numpy as np
import MDAnalysis as mda
from MDAnalysis.analysis.dssp import DSSP
from MDAnalysis.lib.distances import distance_array

def _warn(msg):
    """Write a warning to stderr only — never pollutes stdout / pipes."""
    print(f"[WARNING] {msg}", file=sys.stderr)

def get_endpair_resid_segid(topology):
    """
    Extract the resid/segid of the first and last residues
    in a topology file, using MDAnalysis for broad format support.

    Parameters
    ----------
    top_file : str
        Path to a topology file (psf, pdb, prmtop, gro, etc.)

    Returns
    -------
    tuple
        (first_resid, first_segid, last_resid, last_segid)
    """
    u = mda.Universe(topology)

    residues = u.residues
    if len(residues) == 0:
        raise ValueError(f"No residues found in {topology}")

    first_res = residues[0]
    last_res = residues[-1]

    # segid may not exist in all formats (e.g. plain PDB/GRO without segments)
    first_segid = first_res.segid if hasattr(first_res, "segid") else None
    last_segid = last_res.segid if hasattr(last_res, "segid") else None

    endpairs=(first_res.resid, first_segid, last_res.resid, last_segid)

    return endpairs

def calc_dist(topology, trajectory, endpairs):
    u = mda.Universe(topology, trajectory)
    residi, segidi, residf, segidf = endpairs

    if segidi is None:
        sel_first = f'resid {residi} and name CA'
    else:
        sel_first = f'segid {segidi} and resid {residi} and name CA'

    if segidf is None:
        sel_last = f'resid {residf} and name CA'
    else:
        sel_last = f'segid {segidf} and resid {residf} and name CA'

    first_atom = u.select_atoms(sel_first)
    last_atom  = u.select_atoms(sel_last)
    sel_first = f'segid {segidi} and resid {residi}'
    sel_last  = f'segid {segidf} and resid {residf}'

    if len(first_atom) != 1 or len(last_atom) != 1:
        raise ValueError(f'Found {len(first_atom)} atoms for first atom selection and found {len(last_atom)} atoms for last atom')

    n_expected = len(u.trajectory)

    endpairdist_all = []
    frames = []
    for ts in u.trajectory:
        dist = distance_array(first_atom.positions, last_atom.positions, box=u.dimensions)[0, 0]
        endpairdist_all.append(dist)
        frames.append(ts.frame)

    if len(frames) != n_expected:
        _warn(f"calc_dist: expected {n_expected} frames, got {len(frames)} "
              f"({n_expected - len(frames)} dropped)")

    return frames, np.array(endpairdist_all, dtype=float)

def calc_rg(topology, trajectory, resid_range=None):
    u = mda.Universe(topology, trajectory)
    if resid_range is not None:
        selection = f'protein and resid {resid_range}'
    else:
        selection = 'protein'

    protein = u.select_atoms(selection)

    if len(protein) == 0:
        raise ValueError(f"No atoms found for Rg selection: {selection}")

    n_expected = len(u.trajectory)

    rg_all = []
    for ts in u.trajectory:
        rg_all.append(protein.radius_of_gyration())

    if len(rg_all) != n_expected:
        _warn(f"calc_rg: expected {n_expected} frames, got {len(rg_all)} "
              f"({n_expected - len(rg_all)} dropped)")

    return rg_all

def calc_dssp(topology, trajectory, selection='protein', resid_range=None):
    u = mda.Universe(topology, trajectory)

    if resid_range is not None:
        full_selection = f"({selection}) and resid {resid_range}"
    else:
        full_selection = selection

    selection_dssp = u.select_atoms(full_selection)

    if len(selection_dssp) == 0:
        raise ValueError(f"No atoms found for the selection: {full_selection}")

    n_res_expected = len(selection_dssp.residues)
    n_frames_expected = len(u.trajectory)

    dssp = DSSP(selection_dssp)
    dssp.run()

    codes = dssp.results.dssp          # shape (n_frames, n_residues)
    n_frames, n_residues = codes.shape

    if n_frames == 0:
        print(f"  [!] Selection '{full_selection}': no frames analysed – skipping.")
        return full_selection, None, None, None

    if n_frames != n_frames_expected:
        _warn(f"calc_dssp: expected {n_frames_expected} frames, "
              f"DSSP analysed {n_frames} ({n_frames_expected - n_frames} dropped)")

    if n_residues != n_res_expected:
        _warn(f"calc_dssp: selection had {n_res_expected} residues, "
              f"DSSP returned {n_residues} ({n_res_expected - n_residues} dropped)")

    resids = selection_dssp.residues.resids

    if len(resids) != n_residues:
        _warn(f"calc_dssp: resids array length ({len(resids)}) doesn't match "
              f"DSSP residue axis ({n_residues}) — residue labels may be misaligned")

    helicity = np.sum(codes == "H", axis=1) / n_residues
    beta     = np.sum(codes == "E", axis=1) / n_residues

    print(f"  [+] Selection '{full_selection}': {n_residues} residues, {n_frames} frames")
    return full_selection, resids, helicity, beta

def _write_dat(output_file: str,
               frames: list,
               endpair_distances: list,
               rg_values: list, 
               helicity_values: list,
               beta_propensities: list):
    """
    Write a column-aligned output file for trajectory analysis metrics.

    Columns: frame  endpair_distance  helicity  beta_sheet_propensity  radius_of_gyration
    """
    n_frames = len(frames)
    if not (n_frames == len(endpair_distances) == len(rg_values) == len(helicity_values) == len(beta_propensities)):
        raise ValueError(
            f"Number of frames don't match.\nFrame counter: {n_frames}\n"
            f"Number of endpair distance frames: {len(endpair_distances)}\n"
            f"Number of helicity frames: {len(helicity_values)}\n"
            f"Number of beta sheet frames: {len(beta_propensities)}"
        )
    
    
    W = 24   # Wider column width to comfortably fit the long header names

    # Header: np.savetxt prepends "# " (2 chars), so the first field is W-2 wide
    headers = [
        f"{'frame':>{W - 2}}",
        f"{'endpair_distance':>{W}}",
        f"{'radius_of_gyration':>{W}}",
        f"{'helicity':>{W}}",
        f"{'beta_sheet_propensity':>{W}}"     
    ]

    header_string = " ".join(headers)

    # Combine all individual 1D lists into a single 2D matrix (columns side-by-side)
    data = np.column_stack([
        np.array(frames, dtype=float),
        np.array(endpair_distances, dtype=float),
        np.array(rg_values, dtype=float),
        np.array(helicity_values, dtype=float),
        np.array(beta_propensities, dtype=float),
    ])

    # Format string: 
    # - Frame column gets 0 decimal places (%W.0f)
    # - All metric columns get 6 decimal places (%W.6f)
    format_styles = [f"%{W}.0f"] + [f"%{W}.6f"] * 4

    # Save to file
    np.savetxt(output_file, data, header=header_string, fmt=format_styles)

    print(f"  [✓] Saved {output_file} ({n_frames} frames recorded)")


def run(
    topology: str,
    trajectory: str,
    resid_range: str  = None,
    outputfile: str = "dssp_endpdist_rg.dat",
):
    u=mda.Universe(topology, trajectory)

    print("Extracting endpairs...")
    endpairs = get_endpair_resid_segid(topology)
    print(f"\nEndpairs extracted")

    print(f"\nCalculating endpair distance...")
    frames, endpairdist_all = calc_dist(topology, trajectory, endpairs)
    print(f"\nEndpair distance calculated")

    print(f"\nCalculating radius of gyration...")
    rg_all = calc_rg(topology, trajectory, resid_range)
    print(f"\nRadius of gyraton calculated")

    print(f"\nCalculating helicitiy and beta sheet propensities...")
    selection, resids, helicity, beta = calc_dssp(topology, trajectory, resid_range=resid_range)
    print(f"\nHelicity and beta sheet propensities calculated")

    print(f"\nWriting output files ...")
    _write_dat(outputfile, frames, endpairdist_all, rg_all, helicity, beta)
    print("\nAll done.")

    
def _cli():
    p = argparse.ArgumentParser(
        description="Per-residue DSSP helicity and beta-sheet content"
    )
    p.add_argument("--top",      default="conf.psf",     help="Topology file (default: conf.psf)")
    p.add_argument("--traj",     default="system.xtc",   help="Trajectory file (default: system.xtc)")
    p.add_argument("--out",     default="dssp_endpair_rg.dat", help="Output file name")
    p.add_argument("--resid",  default=None,
                   help="Residue range, e.g. '1:38' or '98:141'. "
                        "Omit for full protein (default)")
    a = p.parse_args()


    run(
        topology=a.top,
        trajectory=a.traj,
        resid_range=a.resid,
        outputfile=a.out,
    )


if __name__ == "__main__":
    _cli()
