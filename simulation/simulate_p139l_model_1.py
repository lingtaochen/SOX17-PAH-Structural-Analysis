# add energy and 

from openmm.app import *
from openmm import *
from openmm.unit import *
from sys import stdout
import os
import pdbfixer

# Set the CUDA platform to enable GPU acceleration
platform = Platform.getPlatformByName('CUDA')

# Preserve the archived GPU assignment unless the job specifies a device list.
properties = {"DeviceIndex": os.environ.get("SOX17_CUDA_DEVICE_INDEX", "0,1,2,3,4,5,6,7")}

# Load the CIF file and fix it using PDBFixer
# mutation change
fixer = pdbfixer.PDBFixer(filename='data/fold_sox17_p139l_model_1.cif')
fixer.findMissingResidues()
fixer.findMissingAtoms()
fixer.addMissingAtoms()
fixer.addMissingHydrogens()

# Write the fixed structure to a temporary PDB file
# mutation change
with open('fixed_structure_p139l_m1.pdb', 'w') as f:
    PDBFile.writeFile(fixer.topology, fixer.positions, f)

# Load the fixed PDB file
# mutation change
pdb = PDBFile('fixed_structure_p139l_m1.pdb')

# Create a system using a force field
forcefield = ForceField('amber99sb.xml', 'tip3p.xml')  # Adjust the force field files as necessary

# Create the system from the fixed PDB file
system = forcefield.createSystem(pdb.topology, nonbondedMethod=NoCutoff,
                                 nonbondedCutoff=1*nanometer, constraints=HBonds)

integrator = LangevinIntegrator(300*kelvin, 1/picosecond, 0.003*picoseconds)
simulation = Simulation(pdb.topology, system, integrator, platform, properties)
simulation.context.setPositions(pdb.positions)

# Output directory for PDB files
# mutation change - 4 of them
output_pdb_directory = os.path.join("output_pdb_files", 'fold_sox17_p139l_model_1')
output_dcd_directory = os.path.join("output_dcd_files", 'fold_sox17_p139l_model_1')
output_energy_directory = os.path.join("output_energy_files", 'fold_sox17_p139l_model_1')
checkpoint_directory = os.path.join("output_pdb_files", 'fold_sox17_p139l_model_1_checkpoint')
os.makedirs(output_pdb_directory, exist_ok=True)
os.makedirs(output_dcd_directory, exist_ok=True)
os.makedirs(output_energy_directory, exist_ok=True)
os.makedirs(checkpoint_directory, exist_ok=True)

# Set up simulation parameters
steps = 500500000
report_interval = 500000
checkpoint_interval = 500000

steps = 100100000
report_interval = 100000
checkpoint_interval = 100000

# Minimize energy and set initial velocities
simulation.minimizeEnergy()
simulation.context.setVelocitiesToTemperature(300*kelvin)

# Check if there are checkpoint files to resume from
checkpoint_files = [filename for filename in os.listdir(checkpoint_directory) if filename.startswith('checkpoint_')]
if checkpoint_files:
    # Extract the step number from the checkpoint file names
    step_numbers = [int(''.join(filter(str.isdigit, filename))) for filename in checkpoint_files]
    current_step = max(step_numbers)
    checkpoint_filename = os.path.join(checkpoint_directory, f'checkpoint_{current_step}.chk')
    print(f"Resuming simulation from step {current_step} using {checkpoint_filename}")
    simulation.loadCheckpoint(checkpoint_filename)  # Load the latest checkpoint
else:
    current_step = 0
    print("Starting a new simulation")

# Report state data every report_interval steps
simulation.reporters.append(StateDataReporter(stdout, report_interval, step=True, potentialEnergy=True, temperature=True, volume=True, density=True, progress=True, remainingTime=True, speed=True, totalSteps=steps))

energy_file_path = os.path.join(output_energy_directory, 'energy.txt')
energy_file = open(energy_file_path, 'a')

#dcd_reporter = DCDReporter(os.path.join(output_dcd_directory, 'trajectory.dcd'), report_interval)
#simulation.reporters.append(dcd_reporter)

# Save coordinates at specific steps
for step in range(current_step, steps, report_interval):
    pdb_reporter = PDBReporter(os.path.join(output_pdb_directory, f'output_{step}.pdb'), report_interval)
    pdb_reporter.report(simulation, simulation.context.getState(getPositions=True))

    # DCD reporter
    dcd_reporter = DCDReporter(os.path.join(output_dcd_directory, f'output_{step}.dcd'), report_interval)
    dcd_reporter.report(simulation, simulation.context.getState(getPositions=True))
    
    # Energy reporter
    #energy_file = open(os.path.join(output_energy_directory, f'energy_{step}.txt'), 'w')
    #energy_reporter = StateDataReporter(energy_file, 1, step=True, potentialEnergy=True, kineticEnergy=True, totalEnergy=True)
    
    energy_reporter = StateDataReporter(energy_file, 1, step=True, potentialEnergy=True, kineticEnergy=True, totalEnergy=True, temperature=True, volume=True, density=True, progress=True, remainingTime=True, speed=True, totalSteps=steps)

    energy_reporter.report(simulation, simulation.context.getState(getEnergy=True))
    #energy_file.close()
    
    simulation.step(report_interval)

    checkpoint_filename = os.path.join(checkpoint_directory, f'checkpoint_{step+report_interval}.chk')  # Save checkpoint in the subfolder
    simulation.saveCheckpoint(checkpoint_filename)
    print(f"Saved checkpoint at step {step+report_interval} in {checkpoint_directory}")


energy_file.close()

# Save final checkpoint
# mutation change
simulation.saveCheckpoint('final_checkpoint_p139l_m1.chk')
print(f"Simulation completed. Final checkpoint saved.")
