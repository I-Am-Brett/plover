import math
from snakemake.workflow import workflow
import os
import glob
import warnings


################################
##### ASSIGN CONFIG VARIABLES #####
################################

# output_directory
output_directory = os.path.join(config['output_directory'])
os.makedirs(output_directory, exist_ok=True)

# nucleotides
if os.path.exists(os.path.join(output_directory, 'nucleotide_list.txt')):
    with open(os.path.join(output_directory, 'nucleotide_list.txt'), 'r') as f:
        nucleotides = [line.strip() for line in f]
else:
    nucleotides = config['nucleotides']
    with open(os.path.join(output_directory, 'nucleotide_list.txt'), 'w') as f:
        for item in nucleotides:
            f.write("%s\n" % item)

# max_cpus
max_cpus = config.get('max_cpus', 32)
if isinstance(max_cpus, int) and max_cpus > 0:
    pass
else:
    raise ValueError("max_cpus must be a positive integer")
    exit(1)

# max_mem
max_mem = config.get('max_mem', 1000) # in GB
if isinstance(max_mem, int) and max_mem > 0:
    pass
else:
    raise ValueError("max_mem must be a positive integer")
    exit(1)

# hosts
if os.path.exists(os.path.join(output_directory, 'hosts.txt')):
    with open(os.path.join(output_directory, 'hosts.txt'), 'r') as f:
        hosts = [line.strip() for line in f]
else:
    hosts = config.get('hosts', '')
    with open(os.path.join(output_directory, 'hosts.txt'), 'w') as f:
        for item in hosts:
            f.write("%s\n" % item)

# markers
if os.path.exists(os.path.join(output_directory, 'markers.txt')):
    with open(os.path.join(output_directory, 'markers.txt'), 'r') as f:
        markers = [line.strip() for line in f]
else:
    markers = config.get('markers', '')
    with open(os.path.join(output_directory, 'markers.txt'), 'w') as f:
        for item in markers:
            f.write("%s\n" % item)

# min_genes
min_genes = config['min_genes']
if isinstance(min_genes, int):
    if min_genes <= 0:
        raise ValueError("min_genes must be a positive integer")
        exit(1)
    else:
        pass
elif min_genes == "all":
    pass
else:
    raise ValueError("min_genes must be an integer or 'all'")
    exit(1)

# gene_tree_tool
gene_tree_tool = config.get('gene_tree_tool', 'iqtree')
if gene_tree_tool not in ['fasttree','iqtree',"auto"]:
    raise ValueError("gene_tree_tool must be 'fasttree' or 'iqtree'")
    exit(1)

# gene_prediction_tool
gene_prediction_tool = config.get('gene_prediction_tool', 'prokka')
if gene_prediction_tool not in ['prokka', 'orf-finder', 'auto']:
    raise ValueError("gene_prediction_tool must be 'prokka', 'orf-finder' or 'auto'")
    exit(1)

# homology_search
homology_search = config.get('homology_search', 'full')
if homology_search not in ['fast', 'full']:
    raise ValueError("homology_search must be 'fast' or 'full'")
    exit(1)

# exclude_empathi
exclude_empathi = config.get('exclude_empathi', False)
if not isinstance(exclude_empathi, bool):
    raise ValueError("exclude_empathi must be true or false")
    exit(1)

# multi_copy_genes
multi_copy_genes = config.get('multi_copy_genes', True) 
if not isinstance(multi_copy_genes, bool):
    raise ValueError("multi_copy_genes must be true or false")
    exit(1)

# gpus
use_gpus = config.get('use_gpus', False)  # Default: False
if not isinstance(use_gpus, bool):
    raise ValueError("use_gpus must be true or false")
    exit(1)

# organism_group
organism_group = config['organism_group']
if organism_group in ['bacteria', 'plasmid']:
    organism_group = 'Bacteria'
elif organism_group == 'viral':
    organism_group = 'Viruses'
else:
    raise ValueError("organism_group must be 'bacteria', 'viral' or 'plasmid'")
    exit(1)

# max_chunks
max_chunks = config.get('max_chunks', 100) 
if isinstance(max_chunks, int) and max_chunks > 0:
    if max_chunks > 4000:
        print(f"Warning: max_chunks ({max_chunks}) is set to a very high value (> 4000). This may (A). cause memory issues, (B). make Snakemake take a very long time during the initial 'Building DAG of jobs...' step, and (C). become a speed bottleneck if submitting jobs to a HPC cluster")
        print("Consider whether you actually need to set this value so high.")
        pass
    else:
        pass
else:
    raise ValueError("max_chunks must be a positive integer")
    exit(1)

# outgroup
outgroup = config.get('outgroup', "N/A")  # Default: False
if outgroup != "N/A":
    if not isinstance(outgroup, str):
        raise ValueError("outgroup must be a string")
        exit(1)
    outgroup = config['outgroup']
    if outgroup not in nucleotides:
        raise ValueError(f"Outgroup {outgroup} not found in nucleotide list.")
        exit(1)
    outgroup_cmd = f"--outgroup {outgroup}"
else:
    warnings.warn(
        "No outgroup provided. It is highly recommended to provide an outgroup to not "
        "only help with rooting the tree, but also improve the overall accuracy of the tree."
    )
    outgroup_cmd = ""

if os.path.exists(os.path.join(output_directory, 'plover_metadata', 'config.txt')):
    # Read it and see if it matches the current config.
    with open(os.path.join(output_directory, 'plover_metadata', 'config.txt'), 'r') as f:
        lines = f.readlines()
        for line in lines:
            if line.startswith("min_genes:"):
                stored = int(line.split(":")[1].strip())
                if stored != min_genes:
                    warnings.warn(
                        f"`min_genes` has changed from its original value ({stored}) to {min_genes}. "
                        "Please verify that this is intended."
                    )
            elif line.startswith("gene_tree_tool:"):
                stored = line.split(":")[1].strip()
                if stored != gene_tree_tool:
                    warnings.warn(
                        f"`gene_tree_tool` has changed from '{stored}' to '{gene_tree_tool}'. "
                        "Please verify that this is intended."
                    )
            elif line.startswith("gene_prediction_tool:"):
                stored = line.split(":")[1].strip()
                if stored != gene_prediction_tool:
                    warnings.warn(
                        f"`gene_prediction_tool` has changed from '{stored}' to '{gene_prediction_tool}'. "
                        "Please verify that this is intended."
                    )
            elif line.startswith("homology_search:"):
                stored = line.split(":")[1].strip()
                if stored != homology_search:
                    raise ValueError(
                        f"`homology_search` has changed from '{stored}' to '{homology_search}'. "
                        "This must remain consistent across Plover runs."
                    )
            elif line.startswith("exclude_empathi:"):
                stored = line.split(":")[1].strip()
                if stored != str(exclude_empathi):
                    warnings.warn(
                        f"`exclude_empathi` has changed from '{stored}' to '{exclude_empathi}'. "
                        "Please verify that this is intended."
                    )
            elif line.startswith("multi_copy_genes:"):
                stored = line.split(":")[1].strip()
                if stored != str(multi_copy_genes):
                    warnings.warn(
                        f"`multi_copy_genes` has changed from '{stored}' to '{multi_copy_genes}'. "
                        "Please verify that this is intended."
                    )
            elif line.startswith("organism_group:"):
                stored = line.split(":")[1].strip()
                if stored != organism_group:
                    warnings.warn(
                        f"`organism_group` has changed from '{stored}' to '{organism_group}'. "
                        "Please verify that this is intended."
                    )
            elif line.startswith("outgroup:"):
                stored = line.split(":")[1].strip()
                if stored != outgroup:
                    warnings.warn(
                        f"`outgroup` has changed from '{stored}' to '{outgroup}'. "
                        "Please verify that this is intended."
                    )
else:
    os.makedirs(os.path.join(output_directory, 'plover_metadata'), exist_ok=True)
    with open(os.path.join(output_directory, 'plover_metadata', 'config.txt'), 'w') as f:
        f.write(f"output_directory: {output_directory}\n")
        f.write(f"nucleotides: {os.path.join(output_directory, 'nucleotide_list.txt')}\n")
        f.write(f"min_genes: {min_genes}\n")
        f.write(f"gene_tree_tool: {gene_tree_tool}\n")
        f.write(f"gene_prediction_tool: {gene_prediction_tool}\n")
        f.write(f"homology_search: {homology_search}\n")
        f.write(f"exclude_empathi: {exclude_empathi}\n")
        f.write(f"multi_copy_genes: {multi_copy_genes}\n")
        f.write(f"organism_group: {organism_group}\n")
        f.write(f"outgroup: {outgroup}\n")
        f.write(f"hosts: {os.path.join(output_directory, 'hosts.txt')}\n")
        f.write(f"markers: {os.path.join(output_directory, 'markers.txt')}\n")

if len(hosts) == 0:
    hosts_argument = ""
else:
    hosts_argument = f"--hosts {os.path.join(output_directory, 'hosts.txt')}"

if len(markers) == 0:
    markers_argument = ""
else:
    markers_argument = f"--markers {os.path.join(output_directory, 'markers.txt')}"

 # Print the config variables
print("\n─────────────────")
print("Config variables")
print("─────────────────\n")
print(f"gene_prediction_tool : {gene_prediction_tool}")
print(f"gene_tree_tool       : {gene_tree_tool}")
print(f"gpus                 : {use_gpus}")
print(f"homology_search      : {homology_search}")
print(f"exclude_empathi      : {exclude_empathi}")
print(f"max_chunks           : {max_chunks}")
print(f"max_cpus             : {max_cpus}")
print(f"max_mem              : {max_mem} GB")
print(f"min_genes            : {min_genes}")
print(f"multi_copy_genes     : {multi_copy_genes}")
print(f"nucleotides          : {len(nucleotides)} nucleotides provided")
print(f"organism_group       : {organism_group}")
print(f"outgroup             : {outgroup}")
print(f"output_directory     : {output_directory}") 


############################################
##### GET SNAKEMAKE WORKING DIR VARIABLES #####
############################################

# Get the locations of Plover's' internal workflow directories
snakemake_dir = f'{workflow.basedir}/bin'
snakemake_envs = f'{workflow.basedir}/envs'
taxonomies = f'{workflow.basedir}/taxonomies'
external_tools = f'{workflow.basedir}/external_tools'

# Get reoccurring output_directory variables
done_dir = f'{output_directory}/plover_metadata/done'
log_dir = f'{output_directory}/plover_metadata/logs'
benchmarks_dir = f'{output_directory}/plover_metadata/benchmarks'


##########################################
##### Scripts that are used in multiple modules #####
##########################################

create_chunks = f'{snakemake_dir}/misc/make_chunks.py'

def get_largest_size(chunk_filepath, specific_file=None):
    largest_size = 0
    with open(chunk_filepath, 'r') as f:
        for line in f:
            current_size = os.path.getsize(f"{line.strip()}{specific_file}" if specific_file else line.strip())
            if current_size > largest_size:
                largest_size = current_size
    return largest_size

def get_mem_mb_chunk(wildcards, input, multiplier, default, input_name):
    try:
        chunk_file = getattr(input, input_name)
    except AttributeError:
        raise ValueError(f"Input {input_name} not found in {input}. Available inputs: {list(input.keys())}")
    largest_size = get_largest_size(chunk_file)
    # Return the (largest_size * {multiplier}) rounded up to the next GB (in MB), or {default} MB, whichever is larger
    required_mb = max(int(math.ceil((largest_size * multiplier) / (1024 * 1024))), default)
    current_mem = min(required_mb, max_mem * 1024)
    return current_mem

def get_mem_mb_chunk_not_direct(wildcards, input, multiplier, default, input_name, specific_file):
    try:
        chunk_file = getattr(input, input_name)
    except AttributeError:
        raise ValueError(f"Input {input_name} not found in {input}. Available inputs: {list(input.keys())}")
    largest_size = get_largest_size(chunk_file, specific_file=specific_file)
    # Return the (largest_size * {multiplier}) rounded up to the next GB (in MB), or {default} MB, whichever is larger
    required_mb = max(int(math.ceil((largest_size * multiplier) / (1024 * 1024))), default)
    current_mem = min(required_mb, max_mem * 1024)
    return current_mem

def get_mem_mb_crawler(wildcards, input, root_path, extension, multiplier, default):
    # Identify how much RAM is needed for this particular chunk
    total_size = 0
    for root, dirs, files in os.walk(root_path):
        for file in files:
            if file.endswith(extension):
                filepath = os.path.join(root, file)
                current_size = os.path.getsize(filepath)
                total_size += current_size
    # Return the (largest_size * {multiplier}) rounded up to the next GB (in MB), or {default} MB, whichever is larger
    required_mb = max(int(math.ceil((total_size * multiplier) / (1024 * 1024))), default)
    current_mem = min(required_mb, max_mem * 1024)
    return current_mem

def get_mem_mb_single_file(wildcards, input, filepath, multiplier, default):
    # Identify how much RAM is needed for this particular chunk
    current_size = os.path.getsize(filepath)
    # Return the (largest_size * {multiplier}) rounded up to the next GB (in MB), or {default} MB, whichever is larger
    required_mb = max(int(math.ceil((current_size * multiplier) / (1024 * 1024))), default)
    current_mem = min(required_mb, max_mem * 1024)
    return current_mem

def get_gpu_count(wildcards, input, use_gpus):
    # Identify how many GPUs are needed for this particular chunk
    if use_gpus:
        gpu_count = 1
    else:
        gpu_count = 0
    return gpu_count

def get_threads_chunk(wildcards, input, threshold, default, input_name):
    # Identify how many threads are needed for this particular chunk
    chunk_file = getattr(input, input_name)
    largest_size = get_largest_size(chunk_file)
    largest_size_mb = largest_size / (1024 * 1024)
    # Return the (largest_size / {threshold}) rounded up to the next GB (in MB), or {default} MB, whichever is larger
    return min(max(int(math.ceil(largest_size_mb / threshold)), default), max_cpus)  # Limit to a maximum of 32 threads

###############################
##### IMPORT PLOVER MODULES #####
###############################
        
rule all:
    input:
        f'{done_dir}/plover.done'

include: f'{workflow.basedir}/plover_modules/setup.smk'
include: f'{workflow.basedir}/plover_modules/gene_prediction.smk'
include: f'{workflow.basedir}/plover_modules/homology_detection.smk'
include: f'{workflow.basedir}/plover_modules/gene_cluster_reduction.smk'
include: f'{workflow.basedir}/plover_modules/gene_tree_prediction.smk'
include: f'{workflow.basedir}/plover_modules/species_tree_generation.smk'
