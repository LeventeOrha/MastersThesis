import build_planets as bp
import Analyse as an
import os
import shutil
import subprocess
import Animation as anim
import sys

impact_name = sys.argv[1]  # Name of the impact simulation sys.argv[1]
N_tot = 1e4
v_imp =  float(sys.argv[3])

analyse_params = "./datafiles/Analyse_params.dat" # Parameters file for analysis
n_steps = 2150 # Number of steps for Gasoline run
results_file = "./Results.md" # f"./Results/{impact_name}/Results.md" # "Results.md" # File to store results summary f"./Results/{impact_name}/Results.md"

notify = True # Whether to send notification when done
gasoline = f"/uio/hume/student-u07/leventeo/Thesis/gasoline/gasoline_{sys.argv[2]}" # Path to Gasoline executable {sys.argv[2]}
input_file = "./build_planet_params.dat" # Input file for planet building and impact setup
gas_input_file = "impact.00000" # Input file for Gasoline

# Number of processes to run mpi on
hostname = subprocess.run(["hostname"], capture_output=True)
if "hyades" in f"{hostname.stdout}":
    num_proc = os.cpu_count() // 2 # use half to Hyades5 - OTHERWISE SEGMENTATION FAULT
else:
    num_proc = os.cpu_count() - 1 # Leave one for free to use

# Creating directories for the run - asking to analyse if the directory already exists
if not os.path.exists(f"./Results/{impact_name}"):
    os.mkdir(f"./Results/{impact_name}")
    os.mkdir(f"./Results/{impact_name}/datafiles")
else:
    answer = input(f"Run with name {impact_name} already exists. Want me to animate and analyse it? (y/n/c) ")
    if answer == "y":
        print("Creating animation of the impact...")
        files = anim.animate_results(gas_input_file, impact_name)

        print("Analysing the results...")
        M_pi_t = 0.9314
        R_pi_t = 0.9683
        M_pi_i = 0.1385
        R_pi_i = 0.5310
        print(f"Defaulting to values:\n Mass of pre-impact target: {M_pi_t}\n Radius of pre-impact target: {R_pi_t}\n Mass of pre-impact impactor: {M_pi_i}")
        if input("Do you want to input different values? (y/n) ") == "y":
            M_pi_t = float(input("Mass of pre-impact target: "))
            R_pi_t = float(input("Radius of pre-impact target: "))
            M_pi_i = float(input("Mass of pre-impact impactor: "))
            R_pi_i = float(input("Radius of pre-impact impactor: "))
        an.analyse(files[-1], M_pi_t, R_pi_t, M_pi_i, R_pi_i, f = 0.8, res_file="")
        exit()
    if answer == "c":
        exit()

# Write starter for results file
with open(results_file, 'a') as res:
    res.write(f"| {impact_name:15} |")

# Generate the planets, relax them and set up the impact
print("Starting with building the planets and setting up the impact...")
# M_pi_t, R_pi_t, M_pi_i = bp.build_planets(input_file, results_file=results_file, distr="same-mass")
M_pi_t, R_pi_t, M_pi_i, R_pi_i = bp.build_planets(N_tot, v_imp, res_file = results_file)

# Creating directories and setup for Gasoline
print("Creating directories and setting up for Gasoline run...")
# Get input filename
with open(input_file, 'r') as inp:
    for line in inp:
        if "output" in line:
            gas_input_file = line.split('=')[1].strip()
            break

# Move the input file to the needed place
for file in os.listdir("./"):
    if gas_input_file in file:
        shutil.move(file, f"./Results/{impact_name}/datafiles/{file}")

# Copy the parameters file (with some modifications)
with open("./datafiles/Impact.param", 'rt') as inp:
    with open(f"./Results/{impact_name}/datafiles/Impact.param", 'wt') as out:
        for line in inp:
            if "achInFile" in line:
                line = f"achInFile = {gas_input_file}\n" # Input filename
            if "achOutName" in line:
                line = f"achOutName = {impact_name}\n" # Ouput file name
            if "nSteps" in line:
                line = f"nSteps = {n_steps}\n" # Number of steps to take
            out.write(line)

# Run the impact itself
# Building command
run_gas = f"mpirun -np {num_proc} "
run_gas += f"{gasoline} "
run_gas += f"-s 64 "
run_gas += f"-o Results/{impact_name}/{impact_name} "
run_gas += f"-I Results/{impact_name}/datafiles/{gas_input_file} "
run_gas += f"Results/{impact_name}/datafiles/Impact.param"

# Printing out the command (to be sure)
print(f"Running Gasoline: \n{run_gas}\n")

def tail_last_line(file):
    try:
        with open(file, "rt") as f:
            for line in f:
                pass
            line = line.strip().split(' ')[0]
    except FileNotFoundError:
        line = '0'
    line = line.strip()
    try:
        line = float(line) * 10
        line = int(line)
    except ValueError:
        pass
    return line

# Running Gasoline
try: # Catching keyboard interrupt to continue to analysis if Gasoline takes too long 
    if os.path.exists(gasoline):
        import sys
        import time
        # subprocess.run(run_gas.split(" "))
        start = time.perf_counter()
        proc = subprocess.Popen(run_gas.split(" "), stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

        while proc.poll() is None:
            num = tail_last_line(f"./Results/{impact_name}/{impact_name}.log")
            sys.stdout.write(f"\rTime step {num:6} done")
            sys.stdout.flush()
            time.sleep(0.2)
        end = time.perf_counter()

        elapsed = end - start
        sys.stdout.write(f"\rGasoline finished in {elapsed:.2f} seconds!\n")
        with open("gas_time.dat", "wt") as time_out:
            time_out.write(f"N_p: {N_tot}\ntime: {elapsed} seconds")
    else:
        raise FileNotFoundError(f"Gasoline executable not found at {gasoline}. Please check the path.")
except KeyboardInterrupt:
    print("Gasoline run interrupted by user. Continuing to analysis and animation...")

# Create animation of the impact
print("Creating animation of the impact...")
files = anim.animate_results(gas_input_file, impact_name)

# Analyse the results and calculate final Moon mass
print("Analysing the results...\n")
an.analyse(files[-1], M_pi_t, R_pi_t, M_pi_i, R_pi_i, f = 0.8, res_file = results_file)

if notify:
    os.system(f"echo '{impact_name} simulation done!' | mail -s 'Simulation complete' leventeorha@gmail.com")