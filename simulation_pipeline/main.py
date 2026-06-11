"""
main.py — IDP coexistence simulation pipeline

Workflow:
  1. prepare_NPT_mixed   — build a LAMMPS data file with N1+N2 chains on a grid
  2. compress_NPT        — run NPT compression to reach liquid density
  3. prepare_slab_mixed  — extract the last frame and build a slab geometry
  4. run_NVT_mixed       — submit NVT slab simulations at each temperature

Usage:
  python main.py <seq1.fasta> <seq2.fasta> <path/to/lmp_executable>
"""

import math
import os
import sys
from pathlib import Path

import numpy as np


# One-letter amino acid code → integer type for LAMMPS
SEQ2NUM = {
    'M': 1,  'G': 2,  'K': 3,  'T': 4,  'R': 5,
    'A': 6,  'D': 7,  'E': 8,  'Y': 9,  'V': 10,
    'L': 11, 'Q': 12, 'W': 13, 'F': 14, 'S': 15,
    'H': 16, 'N': 17, 'P': 18, 'C': 19, 'I': 20,
}


def _read_fasta(file_path):
    """Return the concatenated sequence string from a FASTA file."""
    residues = []
    with open(file_path, 'r') as fh:
        for line in fh:
            if not (line.startswith('#') or line.startswith('>')):
                residues.append(line.strip())
    return ''.join(residues)


def prepare_NPT_mixed(file_path1, file_path2, N1=32, N2=32):
    """
    Build a LAMMPS data file with N1 copies of protein 1 and N2 copies of
    protein 2 arranged on a 3-D grid.

    Parameters
    ----------
    file_path1 : str  — FASTA file for protein 1
    file_path2 : str  — FASTA file for protein 2
    N1         : int  — number of chains of protein 1 (default 32)
    N2         : int  — number of chains of protein 2 (default 32)

    Returns
    -------
    tuple : (combined_seq_name, seq_len1, seq_len2, total_atoms, N1, N2)
    """
    sequence1 = _read_fasta(file_path1)
    sequence2 = _read_fasta(file_path2)
    seq_name1 = Path(file_path1).stem
    seq_name2 = Path(file_path2).stem
    combined_seq_name = f"{seq_name1}_{seq_name2}"

    print(f"sequence1: {sequence1}")
    print(f"sequence2: {sequence2}")

    mapped_sequence1 = [SEQ2NUM.get(aa, 0) for aa in sequence1]
    mapped_sequence2 = [SEQ2NUM.get(aa, 0) for aa in sequence2]
    seq_len1 = len(mapped_sequence1)
    seq_len2 = len(mapped_sequence2)

    total_atoms = seq_len1 * N1 + seq_len2 * N2
    total_bonds = (seq_len1 - 1) * N1 + (seq_len2 - 1) * N2
    total_chains = N1 + N2

    # Grid layout: pack all chains into a cubic grid
    grid_dim = math.ceil(total_chains ** (1 / 3.0))
    max_chain_len = max(seq_len1, seq_len2) * 3.81   # Å, fully extended
    grid_spacing = max_chain_len * 1.1               # add 10 % buffer
    box_size = grid_dim * grid_spacing

    config_path = f'config_NPT_{combined_seq_name}.dat'
    with open(config_path, 'w') as config:
        config.write(f"LAMMPS Script for IDP mix {combined_seq_name}\n\n")
        config.write(f"{total_atoms} atoms\n")
        config.write(f"{total_bonds} bonds\n")
        config.write("20 atom types\n")
        config.write("1 bond types\n\n")
        config.write(f"{-box_size/2:.4f} {box_size/2:.4f} xlo xhi\n")
        config.write(f"{-box_size/2:.4f} {box_size/2:.4f} ylo yhi\n")
        config.write(f"{-box_size/2:.4f} {box_size/2:.4f} zlo zhi\n")

        # --- Atoms ---
        config.write("\n\nAtoms\n\n")
        atom_id = 0
        mol_id = 0
        ix, iy, iz = 0, 0, 0
        start_coord = -box_size / 2.0 + grid_spacing / 2.0

        def _write_chain(sequence, seq_len):
            nonlocal atom_id, mol_id, ix, iy, iz
            mol_id += 1
            x_start = start_coord + ix * grid_spacing
            y_start = start_coord + iy * grid_spacing
            z_start = start_coord + iz * grid_spacing
            for j, atype in enumerate(sequence):
                atom_id += 1
                config.write(
                    f"{atom_id} {mol_id} {atype} 0 "
                    f"{x_start + j * 3.81:.3f} {y_start:.3f} {z_start:.3f}\n"
                )
            # Advance grid position
            ix += 1
            if ix >= grid_dim:
                ix = 0
                iy += 1
                if iy >= grid_dim:
                    iy = 0
                    iz += 1

        for _ in range(N1):
            _write_chain(mapped_sequence1, seq_len1)
        for _ in range(N2):
            _write_chain(mapped_sequence2, seq_len2)

        # --- Bonds ---
        config.write("\n\nBonds\n\n")
        bond_id = 0

        for i in range(N1):
            start = i * seq_len1
            for k in range(seq_len1 - 1):
                bond_id += 1
                a1 = start + k + 1
                config.write(f"{bond_id} 1 {a1} {a1 + 1}\n")

        offset = seq_len1 * N1
        for i in range(N2):
            start = offset + i * seq_len2
            for k in range(seq_len2 - 1):
                bond_id += 1
                a1 = start + k + 1
                config.write(f"{bond_id} 1 {a1} {a1 + 1}\n")

    sim_dir = f'NPT_{combined_seq_name}'
    os.system(f'rm -rf {sim_dir} && mkdir {sim_dir}')
    os.system(f'mv {config_path} {sim_dir}/')
    os.system(f'cp potential.param {sim_dir}/')

    return combined_seq_name, seq_len1, seq_len2, total_atoms, N1, N2


def compress_NPT(seq_name, Lammps, T=100, n=30000):
    """
    Run NPT compression to bring the dilute box to liquid density.

    Parameters
    ----------
    seq_name : str   — combined protein name (used for file/dir naming)
    Lammps   : str   — path to the LAMMPS executable
    T        : float — target temperature in K (default 100)
    n        : int   — number of NPT compression steps (default 30000)
    """
    lmp_file = f'NPT_compress_{seq_name}.in'
    os.system(f'cp NPT_compress_template.in {lmp_file}')

    with open(lmp_file, 'r+') as f:
        content = f.read()
        f.seek(0)
        f.write(f'variable myTemp equal {T:.0f}\n')
        f.write(f'variable compressedStep equal {n:.0f}\n')
        f.write(f'variable protein string {seq_name}\n\n')
        f.write(content)

    sim_dir = f'NPT_{seq_name}'
    os.system(f'mv {lmp_file} {sim_dir}/')

    original_cwd = os.getcwd()
    os.chdir(sim_dir)
    os.system(f'srun {Lammps} -in {lmp_file} > tmp.log')

    log_file = f'{seq_name}_{T:.0f}_compressed.log'
    density = 0.0
    with open(log_file, 'r') as f:
        for line in f:
            parts = line.split()
            if len(parts) == 5 and parts[0] == str(n):
                density = float(parts[-1])
                break

    print(f'NPT compression at {T:.0f} K done. Density = {density:.5f} g/cm³')
    os.chdir(original_cwd)


def prepare_slab_mixed(seq_name, seq_len1, seq_len2, total_atoms, N1=32, N2=32):
    """
    Extract the last compressed frame and write a slab LAMMPS data file.
    The box is extended 4.6× in x so the slab sits in vacuum on both sides.

    Parameters
    ----------
    seq_name    : str — combined protein name
    seq_len1    : int — residues in protein 1
    seq_len2    : int — residues in protein 2
    total_atoms : int — total number of beads
    N1, N2      : int — chain counts
    """
    sim_dir = f'NPT_{seq_name}'
    trajectory_file = f'{sim_dir}/compressed_{seq_name}_100.lammpstrj'

    if not os.path.exists(trajectory_file) or os.path.getsize(trajectory_file) == 0:
        print("--- ERROR ---")
        print(f"Trajectory file not found or empty: {trajectory_file}")
        print("The NPT compression step likely failed. Check for OOM errors.")
        sys.exit(1)

    original_cwd = os.getcwd()
    os.chdir(sim_dir)

    # Pull the last frame
    os.system(f'tail -n {total_atoms + 9} compressed_{seq_name}_100.lammpstrj > lastFrame.dat')
    with open('lastFrame.dat') as fh:
        content = fh.readlines()

    xlo, xhi = float(content[5].split()[0]), float(content[5].split()[1])
    ylo, yhi = float(content[6].split()[0]), float(content[6].split()[1])
    zlo, zhi = float(content[7].split()[0]), float(content[7].split()[1])

    mid_x = (xlo + xhi) / 2
    mid_y = (ylo + yhi) / 2
    mid_z = (zlo + zhi) / 2
    dim_x = abs(xhi - xlo)
    dim_y = abs(yhi - ylo)
    dim_z = abs(zhi - zlo)
    print(f"Box dimensions: {dim_x:.2f} x {dim_y:.2f} x {dim_z:.2f} Å")

    os.system(f'tail -n {total_atoms} compressed_{seq_name}_100.lammpstrj > lastFrame.dat')
    pos_data = np.loadtxt('lastFrame.dat')
    os.chdir(original_cwd)

    total_bonds = (seq_len1 - 1) * N1 + (seq_len2 - 1) * N2
    with open(f'slab_config_{seq_name}.dat', 'w') as config:
        config.write(f"LAMMPS Script for IDP {seq_name}\n\n")
        config.write(f"{total_atoms} atoms\n")
        config.write(f"{total_bonds} bonds\n\n")
        config.write("20 atom types\n")
        config.write("1 bond types\n\n")
        # Extend box in x by 4.6× to create vacuum regions
        config.write(f"{-2.3 * dim_x:.4f} {2.3 * dim_x:.4f} xlo xhi\n")
        config.write(f"{-dim_y/2:.4f} {dim_y/2:.4f} ylo yhi\n")
        config.write(f"{-dim_z/2:.4f} {dim_z/2:.4f} zlo zhi\n")

        config.write("\n\nAtoms\n\n")
        for i in range(total_atoms):
            k = i + 1
            config.write(
                f"{k} {int(pos_data[i,1])} {int(pos_data[i,2])} 0 "
                f"{pos_data[i,-3] - mid_x:.3f} "
                f"{pos_data[i,-2] - mid_y:.3f} "
                f"{pos_data[i,-1] - mid_z:.3f}\n"
            )

        config.write("\n\nBonds\n\n")
        bond_id = 0
        for i in range(N1):
            start = i * seq_len1
            for k in range(seq_len1 - 1):
                bond_id += 1
                a1 = start + k + 1
                config.write(f"{bond_id} 1 {a1} {a1 + 1}\n")
        offset = seq_len1 * N1
        for i in range(N2):
            start = offset + i * seq_len2
            for k in range(seq_len2 - 1):
                bond_id += 1
                a1 = start + k + 1
                config.write(f"{bond_id} 1 {a1} {a1 + 1}\n")


def run_eqm_mixed(seq_name, total_atoms, T):
    """
    Submit a single NVT equilibration slab job.

    Parameters
    ----------
    seq_name    : str   — combined protein name
    total_atoms : int   — total number of beads
    T           : float — temperature in K
    """
    sim_dir = f'NVT_{seq_name}'
    original_cwd = os.getcwd()
    os.system(f'rm -rf {sim_dir} && mkdir {sim_dir}')

    sim_dir_T = f'{sim_dir}/{T:.0f}K'
    os.makedirs(sim_dir_T, exist_ok=True)

    lmp_file = 'eqm_slab.in'
    os.system(f'cp nvt_equil.in {lmp_file}')
    with open(lmp_file, 'r+') as f:
        content = f.read()
        f.seek(0)
        f.write(f'variable myTemp equal {T:.0f}\n')
        f.write(f'variable numAtom equal {total_atoms}\n')
        f.write(f'variable IDP string {seq_name}\n\n')
        f.write(content)

    os.system(f'mv {lmp_file} {sim_dir_T}')
    os.system(f'cp potential.param {sim_dir_T}')
    os.system(f'cp slab_config_{seq_name}.dat {sim_dir_T}')

    sh_file = 'job.sh'
    os.system(f'cp job_slab_eqm.sh {sh_file}')
    with open(sh_file, 'r+') as f:
        content = f.read()
        f.seek(0)
        f.write('#!/bin/bash\n')
        f.write(f'#SBATCH --job-name={T:.0f}-{seq_name}\n\n')
        f.write(content)
    os.system(f'mv {sh_file} {sim_dir_T}')

    os.chdir(sim_dir_T)
    os.system('sbatch job.sh')
    os.chdir(original_cwd)


def run_NVT_mixed(seq_name, total_atoms, T):
    """
    Submit a single NVT production slab job.

    Parameters
    ----------
    seq_name    : str   — combined protein name
    total_atoms : int   — total number of beads
    T           : float — temperature in K
    """
    sim_dir = f'NVT_{seq_name}'
    original_cwd = os.getcwd()
    os.system(f'rm -rf {sim_dir} && mkdir {sim_dir}')

    sim_dir_T = f'{sim_dir}/{T:.0f}K'
    os.makedirs(sim_dir_T, exist_ok=True)

    lmp_file = 'NVT_slab.in'
    os.system(f'cp NVT_slab_template.in {lmp_file}')
    with open(lmp_file, 'r+') as f:
        content = f.read()
        f.seek(0)
        f.write(f'variable myTemp equal {T:.0f}\n')
        f.write(f'variable numAtom equal {total_atoms}\n')
        f.write(f'variable IDP string {seq_name}\n\n')
        f.write(content)

    os.system(f'mv {lmp_file} {sim_dir_T}')
    os.system(f'cp potential.param {sim_dir_T}')
    os.system(f'cp slab_config_{seq_name}.dat {sim_dir_T}')

    sh_file = 'job.sh'
    os.system(f'cp job_slab_NVT_template.sh {sh_file}')
    with open(sh_file, 'r+') as f:
        content = f.read()
        f.seek(0)
        f.write('#!/bin/bash\n')
        f.write(f'#SBATCH --job-name={T:.0f}-{seq_name}\n\n')
        f.write(content)

    os.system(f'mv {sh_file} {sim_dir_T}')
    os.chdir(sim_dir_T)
    os.system('sbatch job.sh')
    os.chdir(original_cwd)


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------
if __name__ == "__main__":
    if len(sys.argv) != 5:
        print("Usage: python main.py <seq1.fasta> <seq2.fasta> <path/to/lammps> <temperature_K>")
        sys.exit(1)

    filename1 = sys.argv[1]
    filename2 = sys.argv[2]
    Lammps    = sys.argv[3]
    T_run     = float(sys.argv[4])

    N1, N2 = 64, 64

    # Step 1 — build NPT data file
    seq_name, seq_len1, seq_len2, total_atoms, N1, N2 = \
        prepare_NPT_mixed(filename1, filename2, N1, N2)

    # Step 2 — compress to liquid density
    compress_NPT(seq_name, Lammps, T=100, n=100000)

    # Step 3 — build slab geometry from last compressed frame
    prepare_slab_mixed(seq_name, seq_len1, seq_len2, total_atoms, N1, N2)

    # Step 4 — run NVT slab simulation at the requested temperature
    run_NVT_mixed(seq_name, total_atoms, T_run)