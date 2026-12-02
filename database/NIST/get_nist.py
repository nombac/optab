from nist_levels import convert_csv, read_csv
import csv
import re
import requests
import os
import tqdm

# Set the minimum and maximum values for 'aaa'
amin = 1
amax = 92

# Set the directory paths for the input CSV and output text files
output_directory = "levels"

# Create the output directory if it doesn't exist
if not os.path.exists(output_directory):
    os.makedirs(output_directory)

# Calculate the total iterations for the progress bar
total_iterations = sum(range(amin, amax + 1))

# Loop through the range of 'aaa' from amin to amax
with tqdm.tqdm(total=total_iterations) as pbar:
    for aaa in range(amin, amax + 1):
        for bb in range(aaa):
            # Generate output file paths using os.path.join
            output_states_path = os.path.join(output_directory, f"nist_{aaa:03d}.{bb:02d}.states")
            output_ionize_path = os.path.join(output_directory, f"nist_{aaa:03d}.{bb:02d}.ionize")

            # Construct the URL for the request
            url = f"https://physics.nist.gov/cgi-bin/ASD/energy1.pl?de=0&spectrum=Z%3D{aaa}+{bb}&submit=Retrieve+Data&units=0&format=2&output=0&page_size=15&average_out=1&multiplet_ordered=1&conf_out=on&term_out=on&level_out=on&g_out=on&temp="
            response = requests.get(url, timeout=60)

            response.raise_for_status()
            output_csv_path = os.path.join(output_directory, f"nist_{aaa:03d}.{bb:02d}.tmp")
            with open(output_csv_path, 'w') as file:
                file.write(response.text)
            convert_csv(output_csv_path, output_states_path, output_ionize_path, aaa, bb)

            # Update the progress bar
            pbar.set_description(f"Processing aaa={aaa}, bb={bb}")
            pbar.update(1)

# Convert fetched files to an HDF5 file for Optab
import subprocess
subprocess.check_call(["bash", "get_nist_atomic.sh"])
subprocess.check_call(["../src/convert_nist_h5"])
