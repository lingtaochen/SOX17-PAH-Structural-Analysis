import os
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

project_root = Path(__file__).resolve().parents[1]

# Define the directory containing the CSV files
input_dir = project_root / "results" / "energy_csv"
output_dir = project_root / "analysis_outputs" / "energy_plots"

# Create the output directory for plots if it doesn't exist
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

# Frame → time conversion
NS_PER_FRAME = 0.3  # each frame = 0.3 ns

# Define the range of frames to plot
start_frame = 0
end_frame = None

# Moving average window size
window_size = 10

# Color mapping by mutation
color_map = {
    "WT": "tan",
    "W106L": "skyblue",
    "P139L": "plum"
}

# Helper function to extract mutation name from filename
def extract_label(filename):
    fname = filename.lower()
    if "wt" in fname:
        return "WT"
    elif "w106l" in fname:
        return "W106L"
    elif "p139l" in fname:
        return "P139L"
    else:
        return None

# Store data from all CSV files
all_data = []

# Read all CSV files
for filename in os.listdir(input_dir):
    if "132" in filename.lower():  # skip H132D
        continue
    if filename.endswith(".csv"):
        label = extract_label(filename)
        if label is None:
            continue

        filepath = os.path.join(input_dir, filename)
        df = pd.read_csv(filepath)

        # Filter by frame range
        if end_frame is not None:
            df = df[(df["Frame"] >= start_frame) & (df["Frame"] <= end_frame)]
        else:
            df = df[df["Frame"] >= start_frame]

        # Convert frame to time (ns)
        df["Time (ns)"] = df["Frame"] * NS_PER_FRAME

        # Moving average
        df["Moving_Average"] = (
            df["Total Energy (kcal/mol)"]
            .rolling(window=window_size, center=True)
            .mean()
        )

        all_data.append((label, df))

# Plot: All mutations (moving average only)
plt.figure(figsize=(12, 7))

for label, df in all_data:
    plt.plot(
        df["Time (ns)"],
        df["Moving_Average"],
        label=label,
        linewidth=2,
        color=color_map[label]
    )

plt.xlabel("Time (ns)")
plt.ylabel("Total Energy (kcal/mol)")
plt.title(f"Total Energy vs Time (Moving Average = {window_size})")
plt.legend(loc="best")
plt.grid(True, alpha=0.3)
plt.tight_layout()

# Save plot
plot_filepath = os.path.join(
    output_dir, f"energy_combined_moving_avg_{window_size}.png"
)
plt.savefig(plot_filepath, dpi=300)
plt.close()
