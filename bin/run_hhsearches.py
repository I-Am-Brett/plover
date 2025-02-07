import argparse
import subprocess
import os
import pandas as pd

parser = argparse.ArgumentParser(description='Run hhsearch, if needed')
parser.add_argument('--input', type=str, required=True, help='Input hmm file')
parser.add_argument('--output', type=str, required=True, help='Output hhr file')
parser.add_argument('--database', type=str, required=True, help="Database location")
args = parser.parse_args()
print("doing" + args.input)

# Check if files exist. If input or database don't exist: fail the script. If output does exist, succeed the script. Otherwise: run the script.
if not os.path.isfile(args.input):
    print("Input file does not exist")
    exit(1)
if os.path.isfile(args.output):
    print("Output file already exists")
    exit(0)
database_suffixes = ['_a3m.ffdata','_a3m.ffindex','_cs219.ffdata','_cs219.ffindex','_hmm.ffdata','_hmm.ffindex']
for suffix in database_suffixes:
    if not os.path.isfile(args.database + suffix):
        print("Database file does not exist")
        exit(1)


# Run the subprocess command
#hhsearch -d {database} -i {input} -blasttab {output}
subprocess.run(["hhsearch", "-d", args.database, "-i", args.input, "-blasttab", args.output])

# Open the output file, in the column format 'names=["query", "target", "pident", "length", "mismatch", "gapopen", "qstart", "qend", "tstart", "tend", "eval", "bitscore"]'
# Delete all rows with an eval > 1E-10
# Delete all columns except for 'query', 'target'
# Save the output file over the original file

df = pd.read_csv(args.output, sep="\t", header=None, names=["query", "target", "pident", "length", "mismatch", "gapopen", "qstart", "qend", "tstart", "tend", "eval", "bitscore"])
df = df[df["eval"] <= 1E-10]
df = df[["query", "target"]]
df.to_csv(args.output, sep="\t", index=False, header=False)
