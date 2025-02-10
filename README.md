# PLOVER GUIDE
## In this guide
1. Installation guide
2. Running guide
    <ol start="A" type="A">
        <li>What are configfiles and how do I make them</li>
        <li>What is the min-genes variable?</li>
        <li>What is the gene_tree_type variable?</li>
        <li>What is the gene_prediction variable?</li>
        <li>What is the multi_copy_genes variable?</li>
    </ol>
3. Things have gone wrong (common issues)
    <ol start="A" type="A">
        <li>LockException</li>
    </ol>
4. Nerdy details 

![Plover diagram. Three main processes: gene prediction and homology search; gene tree prediction; and species tree generation](bin/Plover.png)

## Installation
{SOMETHING ABOUT HAVING SNAKEMAKE XYZ ON CONDA}

download Plover using the command:
```
git clone https://github.com/wwood/plover.git
```

## Running
Run Plover using the command
```
{path/to/plover/directory/location}/plover --config {path/to/configfile}.yaml  
```

### What are configfiles and how do I make them?
Configfiles are the "instructions" for Snakemake, which is the tool Plover is made with. They are what makes your use of Plover different to mine, by modifying variables like "which species to use", "which tool to use to make the gene trees", and "where to save the Plover results to".

The Plover configfile uses the following variables:
- gene_prediction
- min_genes
- output_directory
- gene_tree_type
- multi_copy_genes
- nucleotides
```
*example usage:*
gene_prediction: prokka/orffinder
min_genes: 3
output_directory: path/to/where/I/want/Plover/results
gene_tree_type: fasttree/iqtree
multi_copy_genes: True/False
nucleotides:
- path/to/flu/genome.fna
- path/to/covid/genome.fna
- path/to/common_cold/genome.fna
- path/to/ecoli/genome.fna
```

You can make it yourself in any text editor and save as a .yaml file or edit the "draft_config.yaml" file. The key takeaways for formatting are:
- Every variable is on a new line.
- The variables organism_group, min_genes, output_directory, and gene_tree_type are followed immediately after the colons (:)
- Genome files are typed after the "nucleotides:" text, one new line per genome, with a "- " at the start.

### What is the min_genes variable?
Plover uses a min_genes variable to avoid making repetitive gene trees.
The way Plover works is to cluster shared genes together, make gene trees from these shared genes, and coalesce them into a single species tree.

However, by design, Plover does not make every single gene tree available. Closely-related species will have many more shared genes than distantly-related species. 

I.E.: SpeciesA has 50 shared genes with SpeciesB, but only 10 shared genes with SpeciesC, and there are no shared genes between SpeciesB and Species C.

From a biological perspective, the majority of the 50 genes shared by Species A and SpeciesB will tell the same story about how those species are related. To reduce the runtime, Plover only selects a few of these genes by selecting the genes that cover the most pairs of species. The min_genes variable is the bare minimum number of shared genes between two species to include in the gene tree making process. 

As a general rule, more genes are better, as you get more information, but at the cost of runtime and resources. If you would like to include all genes, just set the min_genes to a ridiculously high number (e.g.: 1,000,000). This is because Plover will just include all the genes available if it won't otherwise meet the min_genes.

Importantly, min_genes isn't a hard-defined number of how many gene trees you will make. Using the above example, if we selected a min_genes of 10, we would use the 10 shared genes between SpeciesA and C to get the min_genes for that pair. However, we would also need to select 10 more genes from the SpeciesA and B pair to get them to the min_gene threshold. So a min_genes of 10 would actually require 20 genes. Similarly, if we select a min_genes of 15, we would use all 10 of the SpeciesA to C genes, and 15 of the SpeciesA to B genes, bringing us to 25 genes from a min_genes of 15.

What's important to consider is the organisms you're looking at. Organisms like bacteria or eukaryotes will have a lot of shared genes, so setting the min_genes to a high number like 50 or even 100 is beneficial. However, if you're looking at viruses, this number might want to come down a lot. While there are certainly some viruses with over 100 genes, many of them are only in the single digits. So using a smaller number like 3 or 4 would suffice as well. At the same time though, at such a small number, you might as well just include all the genes if it won't add too much time.

As annoying as it might be, there is no right answer to how many min_genes to select. 

### What is the gene_tree_type variable?
Plover includes two options for making gene trees: IQ-Tree, or FastTree. 

For accuracy, IQ-Tree is recommended (gene_tree_type: iqtree).

For speed, especially if working with large datasets (>2000 species with conserved genes), FastTree is recommended (gene_tree_type: fasttree).

### What is the gene_prediction variable?
Plover has two options for predicting genes from the genome sequences: Prokka and ORF-finder. 

In most cases, Prokka works well enough to predict genes. From internal testing, ORF-finder is better when working with RNA viruses, or any virus you know that transcribes very few polyproteins, which are then cleaved into different smaller proteins afterwards. Prokka tends to just predict the polyprotein, which can be difficult to compare and detect homology with other viruses, whereas ORF-finder has been found to detect many more, small, sequences to compare against.

### What is the multi_copy_genes variable?
Plover has the option to exclude multi-copy genes (multiple genes from the same family appearing in the same species' genome).

Generally, excluding multi-copy genes aren't that helpful at improving the final species tree, and for viruses, just really limits what genes you have available to use.

## Things have gone wrong (common issues)?
### LockException
```
Building DAG of jobs...
LockException:
Error: Directory cannot be locked. Please make sure that no other Snakemake process is trying to create the same files in the following directory:
{path/to/directory}
If you are sure that no other instances of snakemake are running on this directory, the remaining lock was likely caused by a kill signal or a power loss. It can be removed with the --unlock argument.
```
This is an error made by Snakemake itself. It tends to happen when you 'unexpectedly' turn off Plover while one of the jobs are still running. Most jobs die with Plover, but sometimes it will keep carrying on until it finishes the active job.
Snakemake doesn't really like to see jobs have still been running since it shut down, so it needs confirmation that things are still working as normal.
To fix this, just add the following.
```
{path/to/plover/directory}/plover --config {path/to/config.yaml} --unlock
```
The --unlock tells Snakemake to ignore what's happened. Then you're free to run Plover again as normal with
```
{path/to/plover/directory}/plover --config {path/to/config.yaml} 
```

## Nerdy stuff
### Conda environment location / why use a wrapper?
This tool uses a lot of conda environments that need to be downloaded and installed by Snakemake to run. Snakemake knows how to handle this process itself, but by default it will download the conda environments to the current working directory. This can be annoying as it requires having to download and install the environments every single time you use Plover (if you're running it from different working directories), which is both time-consuming, and clutters your conda environments list when using:
``` 
conda info --envs
``` 

However, you can tell snakemake where to download and install the conda environments to by using the snakemake option:
```
snakemake ... --use-conda --conda-prefix path/to/directory/location
```

To avoid having to do that every single time you need to run Plover, we've made the Plover wrapper (the file that is just named plover). This file automatically downloads and installs the conda environments to a folder called "conda_envs" in the Plover directory.

**Explaining the wrapper a little bit...**

In terms of what code Plover actually depends on, it would be the Plover_Backend.smk file. This is the Snakemake pipeline that says "starting from the nucleotide files: find any and all ORFs, identify gene families; create gene trees; and use those to make the species tree". This pipeline uses both pre-existing conda tools (e.g.: IQ-Tree) but also lots of scripts we've made for parsing/analysing the outputs between these tools.

The wrapper just says: "run the Plover_Backend.smk file using the user inputs, but automatically add the '--use-conda' and '--conda-prefix' arguments in". 

This is designed so that you don't have to worry about setting those arguments every single time you run Plover. If you would like to modify the location of Plover's conda environment installations, feel free to edit the Plover wrapper to manually set a directory path, or just run the Plover_Backend.smk file while adding in those options. 

*Editing the wrapper*: Make the following modification:
```
Original:
CONDA_PREFIX="$SCRIPT_DIR/conda_envs" ## EDIT ME IF HARD_CODED PATH IS WANTED

Modified:
CONDA_PREFIX="path/to/hard/coded/directory" ## EDIT ME IF HARD_CODED PATH IS WANTED
```

*Using the Snakemake_Backend.smk*: Run with the following command
```
snakemake --snakefile {Path/to/Plover_Backend.smk} --configfile {path/to/configfile} --profile {Snakemake profile if set up... should be optional depending on your setup} --cores {number of cores to use} --use-conda --conda-prefix {path/to/conda/envs/location}
```
Optionally, you can exclude the --conda-prefix argument all-together. However, as said before, this will mean the environments will be downloaded and installed to the current working directory (if they're not already there) every single time you run Plover. 
