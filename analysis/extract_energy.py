import os
from pathlib import Path
import csv

project_root = Path(__file__).resolve().parents[1]

# Constants
KJ_TO_KCAL = 0.239005736

# Define the input and output directories
input_dir = project_root / "results" / "energy_logs"
output_dir = project_root / "analysis_outputs" / "energy_csv"

# Create the output directory if it doesn't exist
os.makedirs(output_dir, exist_ok=True)

# Process each .txt file in the input directory
for filename in os.listdir(input_dir):
    if filename.endswith(".txt"):
        input_filepath = os.path.join(input_dir, filename)
        output_filename = filename.replace(".txt", ".csv")
        output_filepath = os.path.join(output_dir, output_filename)

        # Open the input file for reading
        with open(input_filepath, "r") as infile:
            # Skip the header line
            next(infile)

            # Prepare to write the output CSV file
            with open(output_filepath, "w", newline="") as outfile:
                csv_writer = csv.writer(outfile)
                # Write the header for the CSV file
                csv_writer.writerow(["Frame", "Total Energy (kcal/mol)"])

                # Process each line in the input file
                for line in infile:
                    # Split the line by commas
                    columns = line.strip().split(',')
                    # Extract the Step and Total Energy values
                    step = int(columns[1]) // 100000  # Convert Step to Frame
                    total_energy_kcal = float(columns[4]) * KJ_TO_KCAL  # Convert kJ/mole to kcal/mol
                    # Write the extracted and converted values to the CSV file
                    csv_writer.writerow([step, total_energy_kcal])

print(f"All energy files have been processed and saved to the {output_dir} folder.")
