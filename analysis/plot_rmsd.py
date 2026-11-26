import MDAnalysis as mda
import numpy as np
from MDAnalysis.analysis import rms, align
import os
from pathlib import Path
import re
import matplotlib.pyplot as plt

project_root = Path(__file__).resolve().parents[1]

# =========================
# Control variables
# =========================
SHOW_95TH_PERCENTILE = True
SHOW_90TH_PERCENTILE = False
SHOW_MEAN_1SD = False
SHOW_MEAN_1_5SD = True
SHOW_MEAN_2SD = False

# Each frame corresponds to 0.3 ns
TIME_PER_FRAME_NS = 0.3

output_dir = project_root / "analysis_outputs" / "RMSD_plots"
os.makedirs(output_dir, exist_ok=True)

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


def sort_pdb_files(file_list):
    return sorted(file_list, key=lambda x: int(re.findall(r'\d+', x)[0]))


def calculate_and_plot(rmsd_values, subfolder, suffix="", ymin=None, ymax=None):
    """Calculate statistics and create plot for given RMSD values"""

    mean_rmsd = np.mean(rmsd_values)
    std_rmsd = np.std(rmsd_values)

    percentile_95 = np.percentile(rmsd_values, 95)
    percentile_90 = np.percentile(rmsd_values, 90)
    threshold_1sd = mean_rmsd + 1.0 * std_rmsd
    threshold_1_5sd = mean_rmsd + 1.5 * std_rmsd
    threshold_2sd = mean_rmsd + 2.0 * std_rmsd

    print(f"  {suffix}Average RMSD: {mean_rmsd:.3f} Å")
    print(f"  {suffix}RMSD Standard Deviation: {std_rmsd:.3f} Å")

    # =========================
    # Time axis in nanoseconds
    # =========================
    if suffix == "[Without Ref] ":
        time_ns = np.arange(1, len(rmsd_values) + 1) * TIME_PER_FRAME_NS
    else:
        time_ns = np.arange(len(rmsd_values)) * TIME_PER_FRAME_NS

    # Plot
    plt.figure(figsize=(10, 6))
    plt.plot(time_ns, rmsd_values, label='RMSD')

    # Threshold lines
    if SHOW_95TH_PERCENTILE:
        plt.axhline(y=percentile_95, color='r', linestyle='--',
                    label=f'95th Percentile ({percentile_95:.3f} Å)')
        print(f"  {suffix}95th Percentile: {percentile_95:.3f} Å")

    if SHOW_90TH_PERCENTILE:
        plt.axhline(y=percentile_90, color='orange', linestyle='--',
                    label=f'90th Percentile ({percentile_90:.3f} Å)')
        print(f"  {suffix}90th Percentile: {percentile_90:.3f} Å")

    if SHOW_MEAN_1SD:
        plt.axhline(y=threshold_1sd, color='green', linestyle='--',
                    label=f'Mean + 1 SD ({threshold_1sd:.3f} Å)')
        print(f"  {suffix}Mean + 1 SD: {threshold_1sd:.3f} Å")

    if SHOW_MEAN_1_5SD:
        plt.axhline(y=threshold_1_5sd, color='purple', linestyle='--',
                    label=f'Mean + 1.5 SD ({threshold_1_5sd:.3f} Å)')
        print(f"  {suffix}Mean + 1.5 SD: {threshold_1_5sd:.3f} Å")

    if SHOW_MEAN_2SD:
        plt.axhline(y=threshold_2sd, color='blue', linestyle='--',
                    label=f'Mean + 2 SD ({threshold_2sd:.3f} Å)')
        print(f"  {suffix}Mean + 2 SD: {threshold_2sd:.3f} Å")

    plt.xlabel('Time (ns)')
    plt.ylabel('RMSD (Å)')

    if suffix == "[Without Ref] ":
        title = f'RMSD - {subfolder.split("_")[1].upper()} (Without Reference)'
        filename = f'{output_dir}/rmsd_plot_{subfolder}_no_ref.png'
    else:
        title = f'RMSD - {subfolder.split("_")[1].upper()}'
        filename = f'{output_dir}/rmsd_plot_{subfolder}_with_ref.png'

    plt.title(title)
    plt.legend()
    plt.ylim(ymin, ymax)

    plt.savefig(filename, dpi=300, bbox_inches='tight')
    plt.close()


# =========================
# Main loop
# =========================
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

    reference = mda.Universe(os.path.join(subfolder_path, sorted_pdb_files[0]))
    ref_coordinates = reference.select_atoms("protein and name CA").positions.copy()

    rmsd_values = []
    for pdb_file in sorted_pdb_files:
        mobile = mda.Universe(os.path.join(subfolder_path, pdb_file))
        mobile_ca = mobile.select_atoms("protein and name CA")
        reference_ca = reference.select_atoms("protein and name CA")

        mobile_coords = mobile_ca.positions - mobile_ca.center_of_mass()
        ref_coords = ref_coordinates - reference_ca.center_of_mass()

        R, _ = align.rotation_matrix(mobile_coords, ref_coords)
        aligned_coords = np.dot(mobile_coords, R.T)
        rmsd_val = rms.rmsd(aligned_coords, ref_coords, superposition=False)
        rmsd_values.append(rmsd_val)

    rmsd_values = np.array(rmsd_values)

    print(f"\nSubfolder: {subfolder}")
    print("=" * 60)

    print("\n[WITH REFERENCE FRAME]")
    calculate_and_plot(
        rmsd_values,
        subfolder,
        suffix="[With Ref] ",
        ymin=25,
        ymax=40
    )
