# SOX17 Structural Analysis in Pulmonary Arterial Hypertension

Computational companion to *Mechanistic Validation and Structural Analysis of PAH-Associated SOX17 for Real-World Relevance* (IEEE ICHI 2026). It documents the 300 ns OpenMM simulations of wild-type SOX17 (WT), W106L, and P139L, and the analysis behind Figures 4–7. [Paper](https://doi.org/10.1109/ICHI69079.2026.00077)

## Project files

| Path | Contents |
| --- | --- |
| [simulation/](simulation/) | OpenMM drivers, archived AMBER99SB and TIP3P force-field files, and the three AlphaFold Server inputs |
| [analysis/](analysis/) | Energy extraction and the scripts for the four analysis figures |
| [structures/](structures/) | First recorded OpenMM frame and final 300 ns frame for each variant |
| [results/energy_logs/](results/energy_logs/) and [results/energy_csv/](results/energy_csv/) | Processed OpenMM logs and total energy values in kcal/mol |
| [results/figures/](results/figures/) | Saved plots matched to Figures 4–7 in the paper |

## Simulation inputs and snapshots

| Variant | AlphaFold Server input | OpenMM driver | Snapshots |
| --- | --- | --- | --- |
| WT | [model_0](simulation/data/fold_sox17_wt_model_0.cif) | [simulate_wt.py](simulation/simulate_wt.py) | [0 ns](structures/wt/start_0ns.pdb) · [300 ns](structures/wt/end_300ns.pdb) |
| W106L | [model_0](simulation/data/fold_sox17_w106l_model_0.cif) | [simulate_w106l.py](simulation/simulate_w106l.py) | [0 ns](structures/w106l/start_0ns.pdb) · [300 ns](structures/w106l/end_300ns.pdb) |
| P139L | [model_1](simulation/data/fold_sox17_p139l_model_1.cif) | [simulate_p139l_model_1.py](simulation/simulate_p139l_model_1.py) | [0 ns](structures/p139l/start_0ns.pdb) · [300 ns](structures/p139l/end_300ns.pdb) |

The snapshots correspond to simulation steps 0 and 100,000,000 at a 3 fs integration step. The 0 ns snapshot is the first recorded OpenMM frame after structure preparation and minimization. The original CIFs, prepared structures, and derived files are covered by the AlphaFold Server output terms. [Output provenance and terms](ALPHAFOLD_OUTPUT_TERMS.txt)

The archived PDB headers identify **OpenMM 8.1.1**. The drivers use PDBFixer, AMBER99SB and TIP3P parameters, a 300 K Langevin integrator, and `NoCutoff`. The archived coordinate inputs contain no water atoms, and the drivers have no solvent-addition step. Section II-B of the paper mentions solvation.

For a simulation run, set up a Linux environment on an allocated NVIDIA GPU node. The original PDBFixer build and CUDA driver version were unrecorded. This is a setup recipe based on the archived OpenMM version.

```bash
mamba create -n sox17-simulation -c conda-forge python=3.10 openmm=8.1.1 pdbfixer
mamba run -n sox17-simulation python -m openmm.testInstallation
```

Run the intended driver from within `simulation/`. The drivers use the archived eight-device list by default. For a single visible GPU, set `SOX17_CUDA_DEVICE_INDEX=0`. The following example starts a full P139L production run.

```bash
cd simulation
SOX17_CUDA_DEVICE_INDEX=0 mamba run -n sox17-simulation python simulate_p139l_model_1.py
```

The drivers write coordinates, energies, and checkpoints under `simulation/`. They resume automatically from a compatible checkpoint found in the variant's output folders. Use a fresh working copy for a fresh run.

## Analysis and figures

| Paper figure | Script | Archived source |
| --- | --- | --- |
| [4 · Total energy](results/figures/figure4_total_energy.png) | [plot_energy.py](analysis/plot_energy.py) | `energy_together_moving_avg_v2.py` |
| 5 · RMSD | [plot_rmsd.py](analysis/plot_rmsd.py) | `RMSD_v2.py` |
| 6 · RMSF | [plot_rmsf.py](analysis/plot_rmsf.py) | `RMSF.py` |
| 7 · Radius of gyration | [plot_radius_of_gyration.py](analysis/plot_radius_of_gyration.py) | `Radius_of_Gyration_v2.py` |

Use Python 3.12 and the [analysis requirements](requirements.txt). The archived environment records NumPy 2.3.1 and pandas 2.3.0, and the saved figures record Matplotlib 3.10.0. MDAnalysis 2.10.0 is the version selected for this setup. The older virtual environment in the source project contains Windows binaries.

To redraw Figure 4 from the included CSVs, run from the project root.

```bash
python3.12 -m venv .venv-sox17
source .venv-sox17/bin/activate
python -m pip install -r requirements.txt
python analysis/plot_energy.py
```

New plots are written to `analysis_outputs/`. [extract_energy.py](analysis/extract_energy.py) converts the included processed energy logs to CSVs in `analysis_outputs/energy_csv/`. The archived Figure 4 code uses a centered 10-frame moving average. The paper caption describes the window as trailing.

Full RMSD, RMSF, and radius-of-gyration calculations use the 1,001 archived PDB frames per variant. The scripts read `all_frames_distances/all_wt_frames/`, `all_frames_distances/all_w106l_frames/`, and `all_frames_distances/all_p139l_frames/` with the original `output_<step>.pdb` filenames. Put the complete frame directories there to run these analyses. The six endpoint PDBs are for structural inspection. Full trajectories and restart files reside in the research archive.

This computational package contains the saved plots for Figures 4–7 and the structures for inspecting the endpoints in Figure 3. The experimental measurements behind Figure 2 and the original Figure 3 rendering sessions reside outside this project.

## Citation

```bibtex
@inproceedings{chen2026mechanistic,
  title={Mechanistic Validation and Structural Analysis of {PAH}-Associated {SOX17} for Real-World Relevance},
  author={Chen, Lingtao and Deng, Yuling and Dai, Zhiyu and Niu, Shuteng and Tao, Cui and Nasif, Kazi Fahim Ahmad and Deng, Bobin and Xie, Yixin},
  booktitle={2026 IEEE 14th International Conference on Healthcare Informatics (ICHI)},
  pages={574--581},
  year={2026},
  organization={IEEE},
  doi={10.1109/ICHI69079.2026.00077}
}
```
