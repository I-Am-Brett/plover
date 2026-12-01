import math
from snakemake.workflow import workflow
import os
import glob
import warnings


################################
##### ASSIGN CONFIG VARIABLES #####
################################

# output_directory
# Resolved to an absolute path. Several rules build symlinks whose target lives inside the
# output directory while the link itself does too, so a relative output_directory produced
# a link pointing at <output_dir>/<output_dir>/... - dangling, and only noticed later when
# something tried to read through it.
output_directory = os.path.abspath(config['output_directory'])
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

# homology_search
homology_search = config.get('homology_search', 'full')
if homology_search not in ['fast', 'full']:
    raise ValueError("homology_search must be 'fast' or 'full'")
    exit(1)

# aligner
# famsa: FAMSA on the whole proteins, then BMGE. bratt: BRATT aligns only the domain a cluster's
# genes share, using the HMMs and HMMER hits from homology detection, so it needs
# homology_search: full.
aligner = config.get('aligner', 'famsa')
if aligner not in ['famsa', 'bratt']:
    raise ValueError("aligner must be 'famsa' or 'bratt'")
    exit(1)
if aligner == 'bratt' and homology_search != 'full':
    raise ValueError("aligner: bratt needs homology_search: full (it uses the HMMs that only the full search builds)")
    exit(1)

# bratt_max_short_residues
# BRATT removes genes left with this many residues or fewer after trimming (0 keeps every gene).
bratt_max_short_residues = config.get('bratt_max_short_residues', 5)
if not isinstance(bratt_max_short_residues, int) or isinstance(bratt_max_short_residues, bool) or bratt_max_short_residues < 0:
    raise ValueError("bratt_max_short_residues must be a non-negative integer")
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

# mpi_launcher
# Prefix used to launch MPI jobs. The thread count is appended, so the default expands to
# `mpiexec -np 32 generax ...`. Sites with tight SLURM/MPI integration typically want
# `srun -n`. Set to "" to run the binary directly with no launcher.
mpi_launcher = config.get('mpi_launcher', 'mpiexec -np')
if not isinstance(mpi_launcher, str):
    raise ValueError("mpi_launcher must be a string")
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

if os.path.exists(os.path.join(output_directory, 'plover_metadata', 'config.txt')):
    # Read it and see if it matches the current config.
    with open(os.path.join(output_directory, 'plover_metadata', 'config.txt'), 'r') as f:
        lines = f.readlines()
        for line in lines:
            if line.startswith("min_genes:"):
                stored_value = line.split(":", 1)[1].strip()
                stored = stored_value if stored_value == "all" else int(stored_value)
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
            elif line.startswith("aligner:"):
                stored = line.split(":")[1].strip()
                if stored != aligner:
                    warnings.warn(
                        f"`aligner` has changed from '{stored}' to '{aligner}'. "
                        "Please verify that this is intended."
                    )
            elif line.startswith("homology_search:"):
                stored = line.split(":")[1].strip()
                if stored != homology_search:
                    raise ValueError(
                        f"`homology_search` has changed from '{stored}' to '{homology_search}'. "
                        "This must remain consistent across Plover runs."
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
else:
    os.makedirs(os.path.join(output_directory, 'plover_metadata'), exist_ok=True)
    with open(os.path.join(output_directory, 'plover_metadata', 'config.txt'), 'w') as f:
        f.write(f"output_directory: {output_directory}\n")
        f.write(f"nucleotides: {os.path.join(output_directory, 'nucleotide_list.txt')}\n")
        f.write(f"min_genes: {min_genes}\n")
        f.write(f"gene_tree_tool: {gene_tree_tool}\n")
        f.write(f"aligner: {aligner}\n")
        f.write(f"homology_search: {homology_search}\n")
        f.write(f"multi_copy_genes: {multi_copy_genes}\n")
        f.write(f"organism_group: {organism_group}\n")

 # Print the config variables
print("\n─────────────────")
print("Config variables")
print("─────────────────\n")
print(f"aligner              : {aligner}")
print(f"gene_tree_tool       : {gene_tree_tool}")
print(f"gpus                 : {use_gpus}")
print(f"homology_search      : {homology_search}")
print(f"max_chunks           : {max_chunks}")
print(f"max_cpus             : {max_cpus}")
print(f"max_mem              : {max_mem} GB")
print(f"min_genes            : {min_genes}")
print(f"multi_copy_genes     : {multi_copy_genes}")
print(f"nucleotides          : {len(nucleotides)} nucleotides provided")
print(f"organism_group       : {organism_group}")
print(f"output_directory     : {output_directory}") 


############################################
##### GET SNAKEMAKE WORKING DIR VARIABLES #####
############################################

# Get the locations of Plover's' internal workflow directories
snakemake_dir = f'{workflow.basedir}/bin'
snakemake_envs = f'{workflow.basedir}/envs'
external_tools = f'{workflow.basedir}/external_tools'

# Get reoccurring output_directory variables
done_dir = f'{output_directory}/plover_metadata/done'
log_dir = f'{output_directory}/plover_metadata/logs'
benchmarks_dir = f'{output_directory}/plover_metadata/benchmarks'

# Exact CPU time and peak memory per command. Snakemake's benchmark: directive gets wall time
# right, but it samples the process tree (every 0.5 s for 15 s, then every 30 s) and only counts
# processes alive at a sample, so the many short tools a chunk runs one after another are mostly
# missed. GNU time reads the kernel's rusage for the command and every descendant it waited for.
# One line per wrapped command, appended to the rule's .rusage file next to its benchmark file:
#   wall_s user_s sys_s max_rss_kb exit_status
timed = "/usr/bin/time -a -f '%e %U %S %M %x' -o"


##########################################
##### Scripts that are used in multiple modules #####
##########################################

create_chunks = f'{snakemake_dir}/misc/make_chunks.py'

def get_largest_size(chunk_filepath, specific_file=None):
    # Returns 0 if the chunk file or anything it lists is not on disk yet, so that callers
    # fall back to their default. This happens during `--dry-run`, where none of the
    # upstream outputs exist. Letting the FileNotFoundError escape leaves Snakemake with a
    # <TBD> resource, which its scheduler then fails to compare against an integer.
    largest_size = 0
    if not os.path.exists(chunk_filepath):
        return largest_size
    with open(chunk_filepath, 'r') as f:
        for line in f:
            target = f"{line.strip()}{specific_file}" if specific_file else line.strip()
            if not target or not os.path.exists(target):
                continue
            current_size = os.path.getsize(target)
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
    # Identify how much RAM is needed for this particular chunk.
    # Several rules size themselves from a file that is not among their own inputs, which
    # does not exist yet during a dry run. Snakemake only defers a missing file to <TBD>
    # when it IS an input, and otherwise re-raises, which used to abort `--dry-run`
    # entirely. Fall back to the default: by the time the job is actually scheduled its
    # dependencies have run and the file is there, so real runs still size correctly.
    if not os.path.exists(filepath):
        return min(default, max_mem * 1024)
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
