# IDP Coexistence Simulation Pipeline

A Python pipeline for setting up and running coarse-grained liquid–liquid phase separation (LLPS) simulations of two IDPs using [LAMMPS](https://www.lammps.org/).

## Workflow overview

```
seq1.fasta + seq2.fasta
        │
        ▼
1. prepare_NPT_mixed   → config_NPT_<name>.dat   (grid of N1+N2 chains)
        │
        ▼
2. compress_NPT        → compressed_<name>_100.lammpstrj
        │
        ▼
3. prepare_slab_mixed  → slab_config_<name>.dat  (slab in vacuum)
        │
        ▼
4. run_NVT_mixed       → NVT_<name>/<T>K/        (SLURM jobs)
```

---

## Repository layout

```
.
├── main.py                        # Main pipeline script
├── potential.param                # Mpipi bead–bead interaction parameters
├── NPT_compress_template.in       # LAMMPS input template for NPT compression
├── NVT_slab_template.in           # LAMMPS input template for NVT slab runs
├── nvt_equil.in                   # LAMMPS input template for NVT equilibration
├── job_slab_NVT_template.sh       # SLURM job script template for NVT runs
├── job_slab_eqm.sh                # SLURM job script template for equilibration
├── submit_pipeline.sh             # Top-level SLURM script that calls main.py
└── examples/
    ├── seq1.fasta                 # Example sequence 1
    └── seq2.fasta                 # Example sequence 2
```

---

## Input file format

Sequence files are standard FASTA.

```
>ProteinA
MGKTRADEYVLQWFSH
NPCI
```

Only the 20 standard amino acid single-letter codes are supported.

---

## Key parameters (edit in `main.py`)

| Parameter | Default | Description |
|-----------|---------|-------------|
| `N1`, `N2` | 64, 64 | Number of chains per protein type |
| `T` (compress) | 100 K | Temperature for NPT compression |
| `n` (compress) | 100,000 | NPT compression steps |
| `T_run` | from CLI | NVT production temperature (K) |

---

## Output files

| File/Directory | Contents |
|----------------|----------|
| `NPT_<name>/config_NPT_<name>.dat` | Initial LAMMPS data file |
| `NPT_<name>/compressed_<name>_100.lammpstrj` | NPT trajectory |
| `slab_config_<name>.dat` | Slab geometry data file |
| `NVT_<name>/<T>K/` | NVT simulation directory |

---

## Citation

If you use this pipeline, please cite the Mpipi force field paper:

> Joseph et al., *Nature Computational Science* **2021**, 1, 732–743.

---

## License

MIT