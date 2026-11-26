import MDAnalysis as mda
import numpy as np
import os
from pathlib import Path
import re
import matplotlib.pyplot as plt

project_root = Path(__file__).resolve().parents[1]

output_dir = project_root / "analysis_outputs" / "RG_plots"
os.makedirs(output_dir, exist_ok=True)

y_min = 24
y_max = 40

# --- FONT SIZE & WEIGHT MODIFICATION ---
plt.rcParams.update({
    'font.weight': 'bold',
    'font.size': 22,
    'axes.labelsize': 20,
    'axes.labelweight': 'bold',
    'xtick.labelsize': 20,
    'ytick.labelsize': 20,
    'legend.fontsize': 20,
    'axes.titlesize': 20,
    'axes.titleweight': 'bold'
})
# ----------------------------------------

def sort_pdb_files(file_list):
    return sorted(file_list, key=lambda x: int(re.findall(r'\d+', x)[0]))

# --- TIME SETTING ---
time_per_frame_ns = 0.3  # each frame = 0.3 ns
# --------------------

parent_folder = project_root / "all_frames_distances"
if not parent_folder.is_dir():
    raise FileNotFoundError(f"Full PDB frame series required at {parent_folder}. See README.md.")

for subfolder in sorted(os.listdir(parent_folder)):

    if "132" in subfolder:
        continue

    if not subfolder.startswith("all_"):
        continue

    subfolder_path = os.path.join(parent_folder, subfolder)
    if not os.path.isdir(subfolder_path):
        continue

    pdb_files = [f for f in os.listdir(subfolder_path) if f.endswith('.pdb')]
    if not pdb_files:
        continue

    sorted_pdb_files = sort_pdb_files(pdb_files)

    rg_values = []

    for pdb_file in sorted_pdb_files:
        universe = mda.Universe(os.path.join(subfolder_path, pdb_file))
        protein_ca = universe.select_atoms("protein and name CA")
        rg = protein_ca.radius_of_gyration()
        rg_values.append(rg)

    rg_values = np.array(rg_values)

    # --- CONVERT FRAMES → TIME (ns) ---
    time_ns = np.arange(len(rg_values)) * time_per_frame_ns
    # ---------------------------------

    mean_rg = np.mean(rg_values)
    std_rg = np.std(rg_values)
    threshold_high = mean_rg + 1.5 * std_rg
    threshold_low = mean_rg - 1.5 * std_rg

    high_rg_frames = np.where(rg_values > threshold_high)[0]
    low_rg_frames = np.where(rg_values < threshold_low)[0]

    print(f"\nSubfolder: {subfolder}")
    print(f"Average Rg: {mean_rg:.3f} Å")
    print(f"Rg Standard Deviation: {std_rg:.3f} Å")

    plt.figure(figsize=(10, 6))

    # --- PLOT USING TIME (ns) ---
    plt.plot(time_ns, rg_values, linewidth=2)
    # ---------------------------

    plt.axhline(y=threshold_high, color='r', linestyle='--',
                label=f'High Threshold ({threshold_high:.3f} Å)')
    plt.axhline(y=threshold_low, color='b', linestyle='--',
                label=f'Low Threshold ({threshold_low:.3f} Å)')
    plt.axhline(y=mean_rg, color='g', linestyle='-',
                linewidth=1, label=f'Mean ({mean_rg:.3f} Å)')

    plt.ylim(y_min, y_max)

    # --- UPDATED AXIS LABEL ---
    plt.xlabel('Time (ns)')
    plt.ylabel('Radius of Gyration (Å)')
    # -------------------------

    title = f'Rg - {subfolder.split("_")[1].upper()}'
    plt.title(title)
    plt.legend(fontsize=19, loc='best')

    plt.savefig(f'{output_dir}/rg_plot_{subfolder}.png',
                dpi=300, bbox_inches='tight')
    plt.close()
