import math
from snakemake.workflow import workflow
import os
import warnings

simulations_output = config['simulations_output']
iterations_to_run = config.get('iterations', 100)

# Plover's env files live one level up from this snakefile.
snakemake_envs = os.path.join(os.path.dirname(workflow.basedir), 'envs')


rule all:
    input:
        f"{simulations_output}/"+"done/all_iterations.done",

checkpoint prepare_ALF_parameters:
    input:
        draft_alf_parameters = "/home/n10461116/work/Brett/4_PositiveControls/simulated/draft_parameters.txt",
    output:
        folder = directory(f"{simulations_output}/iterations"),
        prepare_params_done = touch(f"{simulations_output}/done/prepare_ALF_parameters.done"),
    conda:
        f"{snakemake_envs}/plover_scripts.yml"
    log:
        f"{simulations_output}/log/prepare_ALF_parameters.log"
    resources:
        mem_mb = 10000,
        runtime = "1h",
    threads: 1
    params:
        iterations = iterations_to_run,
        output_folder = f"{simulations_output}",
    shell:
        """
        python /home/n10461116/work/Brett/4_PositiveControls/simulated/create_output_parameters.py --output {params.output_folder} --draft-params {input.draft_alf_parameters}  --randomise-params --iterations {params.iterations}
        """

def detect_ALF_iterations(wildcards):
    checkpoint_output = checkpoints.prepare_ALF_parameters.get(**wildcards).output[0]
    iterations = expand(f"{simulations_output}/done/iterations/"+"{iteration}/iteration.done", iteration = glob_wildcards(os.path.join(checkpoint_output, f""+"{iteration}/iteration_parameters.txt")).iteration)
    return [iteration for iteration in iterations]

checkpoint ALF:
    input:
        parameters = f"{simulations_output}/iterations/"+"{iteration}/iteration_parameters.txt",
    output:
        ALF_working_folder = directory(f"{simulations_output}/iterations/"+"{iteration}/ALF/test_simulation"),
        done = touch(f"{simulations_output}/done/iterations/"+"{iteration}/ALF.done"),
    conda:
        f"{snakemake_envs}/plover_scripts.yml"
    log:
        f"{simulations_output}/log/iterations/"+"{iteration}/ALF.log"
    resources:
        mem_mb = 50000,
        runtime = "5h",
    threads: 1
    params:
        ALF_executable = "/home/n10461116/git/ALF/bin/alfsim",
        ALF_output = f"{simulations_output}/iterations/"+"{iteration}/ALF",
    shell:
        """
        rm -rf {params.ALF_output}
        mkdir -p {params.ALF_output}
        {params.ALF_executable} -o {params.ALF_output} {input.parameters} &> {log}
        """

def check_ALF_status(wildcards):
    checkpoint_output = checkpoints.ALF.get(**wildcards).output[0]
    if os.path.exists(os.path.join(checkpoint_output, "GeneTrees")):
        return f"{simulations_output}/done/iterations/"+"{iteration}/comparisons.done"
    else:
        return f"{simulations_output}/done/iterations/"+"{iteration}/ALF_failed.done"
        

rule prepare_genes:
    input:
        f"{simulations_output}/done/iterations/"+"{iteration}/ALF.done",
    output:
        done = touch(f"{simulations_output}/done/iterations/"+"{iteration}/prepare_genes.done"),
        #done2 = touch(f"{simulations_output}/iterations/"+"{iteration}/plover/plover_metadata/done/1_proteomes.done"),
    conda:
        f"{snakemake_envs}/plover_scripts.yml"
    log:
        f"{simulations_output}/log/iterations/"+"{iteration}/prepare_genes.log"
    resources:
        mem_mb = 10000,
        runtime = "1h",
    threads: 1
    params:
        genes_dir = f"{simulations_output}/iterations/"+"{iteration}/ALF/test_simulation/DB",
        output = f"{simulations_output}/iterations/"+"{iteration}/plover/1_proteomes.fasta",
        plover_folder = f"{simulations_output}/iterations/"+"{iteration}/plover",
    shell:
        """
        mkdir -p {params.plover_folder}
        python /home/n10461116/git/plover/bin/predict_genes/rename_proteomes.py --proteome-files {params.genes_dir} > {params.output} 2> {log}
        python /home/n10461116/work/Brett/4_PositiveControls/simulated/fake_plover_config.py --output {params.plover_folder} 
        """

rule run_plover:
    input:
        f"{simulations_output}/done/iterations/"+"{iteration}/prepare_genes.done",
        f"{simulations_output}/iterations/"+"{iteration}/plover/plover_metadata/done/1_proteomes.done",
    output:
        done = touch(f"{simulations_output}/done/iterations/"+"{iteration}/plover.done"),
    conda:
        "Plover"
    log:
        f"{simulations_output}/log/iterations/"+"{iteration}/plover.log"
    resources:
        mem_mb = 10000,
        runtime = "2d",
    threads: 1
    params:
        plover_config = f"{simulations_output}/iterations/"+"{iteration}/plover/config.yaml",
    shell:
        """
        ~/git/plover/plover --config {params.plover_config} --profile aqua &> {log}
        """

rule intermediary_4_now:
    input:
        f"{simulations_output}/done/iterations/"+"{iteration}/plover.done",
    output:
        done = touch(f"{simulations_output}/done/iterations/"+"{iteration}/comparisons.done"),

rule ALF_failed:
    input:
        f"{simulations_output}/done/iterations/"+"{iteration}/ALF.done",
    output:
        done = touch(f"{simulations_output}/done/iterations/"+"{iteration}/ALF_failed.done"),

rule helper_for_ALF_failing:
    input:
          check_ALF_status
    output:
        done = touch(f"{simulations_output}/done/iterations/"+"{iteration}/iteration.done")

rule consolidate_iterations:
    input:
        detect_ALF_iterations
    output:
        done = touch(f"{simulations_output}/done/all_iterations.done"),
