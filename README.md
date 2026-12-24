# RNA 3D structure scoring

A Python pipeline that learns which distances between RNA bases are common in known 3D structures, then uses this knowledge to score other structures. Group project, Master's degree in Bioinformatics (GENIOMHE), Université Paris-Saclay, 2025.

## How it works

1. **Train:** measure the distances between C3' atoms in known RNA structures, for the 10 possible base pairs.
2. **Convert to energy:** compare each observed frequency with a reference: `score = -log(observed / reference)`. A low score means a common distance.
3. **Score:** add the energies of all base pairs in a structure, with linear interpolation between distance bins.

![Energy profile for the A-U pair](TP_RNA/output/plots/AU_potential.png)

## Quick start

Python 3.8 or newer.

```bash
pip install numpy biopython matplotlib pandas

# 1. Train the potentials
python TP_RNA/scripts/Train_potential.py TP_RNA/data/pdb_train --out-dir TP_RNA/output/potentials

# 2. Score the test structures
python TP_RNA/scripts/score_structure.py TP_RNA/data/pdb_test --potentials-dir TP_RNA/output/potentials --csv-output TP_RNA/output/profiles/scores.csv

# 3. Plot the energy profiles
python TP_RNA/scripts/plot_potential.py --potentials-dir TP_RNA/output/potentials --output-dir TP_RNA/output/plots
```

## Repository structure

| Folder | Content |
| --- | --- |
| `TP_RNA/scripts/` | Training, scoring and plotting scripts |
| `TP_RNA/data/` | Public PDB structures (6 for training, 2 for testing) |
| `TP_RNA/output/` | Trained potentials, scores and plots |
| `future_directions/` | Extra pipeline to clean PDB files and measure contacts and clashes |

To run the extra pipeline:

```bash
cd future_directions
python scripts/clean_pdb.py
python scripts/build_splits.py
python scripts/compute_clashes_contacts.py
python scripts/plot_basic_stats.py
```

## Limitations

- The training set is very small (6 structures), so the potentials show the method and are not ready for real predictions.
- Only pairs closer than 20 Å are scored, as in the training step. For NMR files with several models, only the first model is used.
- Scores are not normalised by length, so structures of different sizes cannot be compared directly.

## Authors

- **Aya Ben Taghaline:** training, scoring and plotting scripts
- **Ali Ammar:** PDB cleaning, contact and clash analysis (`future_directions/`)
- **Priyasha Paul** and **Salma** (SalmaM2): project contributors
