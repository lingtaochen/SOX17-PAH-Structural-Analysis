import MDAnalysis as mda
import numpy as np
from MDAnalysis.analysis import rms, align
import os
from pathlib import Path
import re
import matplotlib.pyplot as plt
from itertools import groupby
from operator import itemgetter

project_root = Path(__file__).resolve().parents[1]

# Control variables for threshold lines
SHOW_95TH_PERCENTILE = True
SHOW_90TH_PERCENTILE = False
SHOW_MEAN_1SD = False
SHOW_MEAN_1_5SD = True
SHOW_MEAN_2SD = False

output_dir = project_root / "analysis_outputs" / "RMSF_plots"
os.makedirs(output_dir, exist_ok=True)

plt.rcParams.update({
    'font.weight': 'bold',  # Global font weight
    'font.size': 22,  # Base font size
    'axes.labelsize': 20,  # X and Y labels
    'axes.labelweight': 'bold',  # X and Y label weight
    'xtick.labelsize': 20,  # X-axis tick labels
    'ytick.labelsize': 20,  # Y-axis tick labels
    'legend.fontsize': 20,  # Legend
    'axes.titlesize': 20,  # Title
    'axes.titleweight': 'bold'  # Title weight
})


def sort_pdb_files(file_list):
    return sorted(file_list, key=lambda x: int(re.findall(r'\d+', x)[0]))


# Set parent directory that contains subfolders like 200ns_1, 200ns_2, etc.
parent_folder = project_root / "all_frames_distances"
if not parent_folder.is_dir():
    raise FileNotFoundError(f"Full PDB frame series required at {parent_folder}. See README.md.")

# Iterate through each subfolder
for subfolder in sorted(os.listdir(parent_folder)):

    #if subfolder != "all_wt_frames":
    #    print("skip non all_wt_frames")
    #    continue
    if "132" in subfolder:
        continue

    if not subfolder.startswith("all_"):
        continue

    folder_path = os.path.join(parent_folder, subfolder)
    if not os.path.isdir(folder_path):
        continue

    pdb_files = [f for f in os.listdir(folder_path) if f.endswith('.pdb')]
    if not pdb_files:
        continue

    sorted_pdb_files = sort_pdb_files(pdb_files)

    reference = mda.Universe(os.path.join(folder_path, sorted_pdb_files[0]))

    pdb_file_paths = [os.path.join(folder_path, pdb) for pdb in sorted_pdb_files]
    universe = mda.Universe(pdb_file_paths[0], pdb_file_paths[1:], format="PDB")

    # Align trajectory
    aligner = align.AlignTraj(universe, reference, select="protein and name CA", in_memory=True)
    aligner.run()

    # Calculate RMSF
    rmsf = rms.RMSF(universe.select_atoms("protein and name CA"))
    rmsf.run()

    # Calculate threshold values
    mean_rmsf = np.mean(rmsf.results.rmsf)
    std_rmsf = np.std(rmsf.results.rmsf)

    threshold_95th = np.percentile(rmsf.results.rmsf, 95)
    threshold_90th = np.percentile(rmsf.results.rmsf, 90)
    threshold_mean_1sd = mean_rmsf + 1.0 * std_rmsf
    threshold_mean_1_5sd = mean_rmsf + 1.5 * std_rmsf
    threshold_mean_2sd = mean_rmsf + 2.0 * std_rmsf

    # Use mean + 1.5*SD as the primary threshold (for unstable region detection)
    threshold = threshold_mean_1_5sd
    high_rmsf_residues = np.where(rmsf.results.rmsf > threshold)[0]

    groups = []
    for k, g in groupby(enumerate(high_rmsf_residues), lambda ix: ix[0] - ix[1]):
        groups.append(list(map(itemgetter(1), g)))

    print(f"\nSubfolder: {subfolder}")
    for group in groups:
        print(f"Unstable region: Residues {group[0] + 1} to {group[-1] + 1}")

    # Save unstable regions to a text file
    txt_output_path = os.path.join(output_dir, f"unstable_regions_{subfolder}.txt")
    with open(txt_output_path, 'w') as f:
        f.write(f"Unstable regions in {subfolder} (threshold = {threshold:.3f} Å):\n")
        for group in groups:
            start_res = group[0] + 1
            end_res = group[-1] + 1
            line = f"Residues {start_res} to {end_res}\n"
            print(line.strip())
            f.write(line)

    # Plot RMSF with control variable-based threshold lines
    plt.figure(figsize=(10, 6))
    plt.plot(range(1, len(rmsf.results.rmsf) + 1), rmsf.results.rmsf, label='RMSF')

    # Add threshold lines based on control variables
    if SHOW_95TH_PERCENTILE:
        plt.axhline(y=threshold_95th, color='purple', linestyle='--',
                    label=f'95th Percentile ({threshold_95th:.3f} Å)')

    if SHOW_90TH_PERCENTILE:
        plt.axhline(y=threshold_90th, color='orange', linestyle='--',
                    label=f'90th Percentile ({threshold_90th:.3f} Å)')

    if SHOW_MEAN_1SD:
        plt.axhline(y=threshold_mean_1sd, color='green', linestyle='--',
                    label=f'Mean + 1σ ({threshold_mean_1sd:.3f} Å)')

    if SHOW_MEAN_1_5SD:
        plt.axhline(y=threshold_mean_1_5sd, color='red', linestyle='--',
                    label=f'Mean + 1.5σ ({threshold_mean_1_5sd:.3f} Å)')

    if SHOW_MEAN_2SD:
        plt.axhline(y=threshold_mean_2sd, color='blue', linestyle='--',
                    label=f'Mean + 2σ ({threshold_mean_2sd:.3f} Å)')

    plt.xlabel('Residue Number')
    plt.ylabel('RMSF (Å)')
    title = f'RMSF - {subfolder.split("_")[1].upper()}'
    plt.title(title)
    plt.legend(fontsize=16, loc='best')
    #plt.legend(fontsize=12, loc='best', framealpha=0.5)
    plt.ylim(0, 18)
    plt.savefig(f'{output_dir}/result_rmsf_plot_{subfolder}.png', dpi=300, bbox_inches='tight')
    plt.close()
