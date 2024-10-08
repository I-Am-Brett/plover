# PLOVER GUIDE



## Nerdy stuff
### CONDA ENVIRONMENT LOCATION / WHY WE USE A WRAPPER
This tool uses a lot of conda environments that need to be downloaded and installed by Snakemake to run. Snakemake knows how to handle this process itself, but by default it will download the conda environments to the current working directory. This can be annoying as it requires having to download and install the environments every single time you use Plover (if you're running it from different working directories), which is both time-consuming, and clutters your conda environments list when using:
``` 
conda info --envs
``` 

However, you can tell snakemake where to download and install the conda environments to by using the snakemake option:
```
snakemake ... --use-conda --conda-prefix path/to/directory/location
```

To avoid having to do that every single time you need to run Plover, we've made the Plover wrapper (the file that is just named Plover). This file automatically downloads and installs the conda environments to a folder called "conda_envs" in the Plover directory.

**Explaining the wrapper a little bit...**

In terms of what code Plover actually depends on, it would be the Plover_Backend.smk file. This is the Snakemake pipeline that says "starting from the proteome files: find gene families; create gene trees; and use those to make the species tree". This pipeline uses both pre-existing conda tools (e.g.: IQ-Tree) but also lots of scripts we've made for parsing/analysing the outputs between these tools.

The wrapper just says: "run the Plover_Backend.smk file using the user inputs, but automatically add the "--use-conda" and "--conda-prefix" arguments in. 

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