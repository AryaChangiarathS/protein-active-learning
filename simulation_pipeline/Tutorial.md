# Two-Component IDP Coexistence Simulation


## Usage

```bash
python main.py <seq1.fasta> <seq2.fasta> <path/to/lammps> <temperature_K>
```

Example:

```bash
python main.py A0PJZ3.fasta FUS.fasta ~/.local/bin/lmp_viscPkg 300
```

Or submit to SLURM (edit the top four variables first):

```bash
sbatch submit_pipeline.sh
```

---

## What the script does

### Step 1 — `prepare_NPT_mixed`

Reads both FASTA files and builds a LAMMPS data file with 64 chains of each protein arranged on a 3-D grid. Chains are stretched along the x-axis with 3.81 Å bead spacing (Cα–Cα distance). The box is sized so no two chains overlap.

Output directory: `NPT_<seq1>_<seq2>/`
Output file: `config_NPT_<seq1>_<seq2>.dat`

### Step 2 — `compress_NPT`

Runs LAMMPS under NPT conditions at 100 K to compress the dilute box to dense density (~0.3–0.5 g/cm³). Uses 100,000 steps.

### Step 3 — `prepare_slab_mixed`

Extracts the last frame from the NPT trajectory and builds a slab geometry. The box x-dimension is extended to 4.6× its compressed size, creating vacuum regions on both sides of the condensed slab. Atom coordinates are recentered at the origin.

Output file: `slab_config_<seq1>_<seq2>.dat`

### Step 4 — `run_NVT_mixed`

Creates a simulation directory for the requested temperature, populates it with the LAMMPS input file, slab config, force field, and SLURM job script, then submits the job.

Output directory: `NVT_<seq1>_<seq2>/<T>K/`

---

## Input file format

Standard FASTA. Only the 20 standard amino acid single-letter codes are supported.

```
>ProteinA
MGKTRADEYVLQWFSHNPCI
```

---

## Key parameters (edit in `main.py`)

| Parameter | Default | Description |
|-----------|---------|-------------|
| `N1`, `N2` | 64, 64 | Chains per protein type |
| `T` (compress) | 100 K | NPT compression temperature |
| `n` (compress) | 100,000 | NPT compression steps |
| `T_run` | from CLI | NVT production temperature |

---
