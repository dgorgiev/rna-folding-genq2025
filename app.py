#########  THIS FILE WILL BE REPLACED  #########

import json
import numpy as np
import main as main

# --- Load the input.json ---
input_file_name = "input.json"
with open(input_file_name) as f:
    input_data = json.load(f)

# --- Load the CSV dataset correctly ---
csv_path = "Challenge 3 - Additional Files/mrna_sequence_dataset.csv"
data = np.genfromtxt(csv_path, delimiter=";", dtype=str, skip_header=1)

# --- Pass everything to main.py ---
extra_arguments = input_data.get("extra_arguments", {})
solver_params = input_data.get("solver_params", {})

result = main.run(data, solver_params, extra_arguments)

print(result)

################################################
#########    DO NOT UNTIL FROM HERE    #########
################################################
