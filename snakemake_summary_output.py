#!/usr/bin/env python3
import argparse
import os
import re
import time
from rich.panel import Panel
from rich.layout import Layout
from rich.console import Console
from rich.table import Table
from rich.live import Live

# Hardcoded rule order
RULE_ORDER = [
    'make_gene_prediction_chunks',
    'gene_prediction',
    'gene_predictions_done',
    'rename_and_concatenate_proteomes',
    'mmseqs2_orthology_cluster',
    'plm_cluster',
    'reformat_plm_clusters',
    'symlink_plm',
    'homology_detection_finished',
    'reduce_cluster_count_choosing',
    'explode_chosen_genes',
    'make_gene_cluster_reduction_chunks',
    'align_gene_families',
    'trim_gene_family_alignments',
    'predict_gene_trees',
    'gene_trees_done',
    'refine_gene_tree_folder',
    'validate_gene_trees',
    'generate_speciesrax_families',
    'speciesrax',
    'copy_species_tree',
    'test_monophyleticity',
    "all"
]

# Regex patterns
RULE_RE = re.compile(r'^(?:localrule|rule|checkpoint)\s+(\w+):')
JOBID_RE = re.compile(r'^\s*jobid:\s*(\d+)')
FINISH_RE = re.compile(r'^Finished job\s+(\d+)\.')

def parse_args():
    parser = argparse.ArgumentParser(description="Monitor a Snakemake log and display rule status.")
    parser.add_argument("--logfile", required=True, help="Plover full log location.")
    parser.add_argument("--output-dir", required=True, help="Plover's working directory.")
    parser.add_argument("--interval", type=float, default=1.0, help="Refresh interval in seconds.")
    return parser.parse_args()

def generate_layout(rule_counts, log_path, output_dir):
    layout = Layout()
    header = Panel(
        f"Snakemake Dashboard\nOutput Directory: {output_dir}\nLog file: {log_path}",
        title="Status Overview",
        expand=False,
    )
    completed = []
    running = []
    todo = []
    for rule in RULE_ORDER:
        data = rule_counts[rule]
        total = data["total"]
        done = data["completed"]
        if total > 0 and done >= total:
            completed.append(rule)
        elif total > 0:
            running.append((rule, done, total))
        else:
            todo.append(rule)

    completed_panel = Panel("\n".join(f"[green]{r}[/green]" for r in completed) or "[green]─[/green]", title="Completed", border_style="green")
    running_table = Table(show_header=False, box=None, pad_edge=False)
    running_panel = Panel(running_table, title="Running", border_style="cyan")
    running_table.add_column("Rule", style="cyan")
    running_table.add_column("Progress", justify="right", style="cyan")
    for rule, done, total in running:
        pct = int(done / total * 100)
        running_table.add_row(rule, f"{done}/{total} ({pct}%)")
    todo_panel = Panel("\n".join(f"[red]{r}[/red]" for r in todo) or "[red]─[/red]", title="To Do", border_style="red")

    layout.split(
        Layout(header, name="header", size=5),
        Layout(name="body", ratio=1)
    )
    layout["body"].split_row(
        Layout(completed_panel),
        Layout(running_panel),
        Layout(todo_panel)
    )
    return layout

def monitor_log(log_path, output_dir, interval):
    done_dir = os.path.join(output_dir, "plover_metadata", "done")
    DONE_FILE_MAP = {
        'make_gene_prediction_chunks': f'{done_dir}/0_gene_prediction/chunks.done',
        'gene_prediction': f'{done_dir}/0_gene_prediction/all_gene_prediction.done',
        'gene_predictions_done': f'{done_dir}/0_gene_prediction/all_gene_prediction.done',
        'rename_and_concatenate_proteomes': f'{done_dir}/1_proteomes.fasta.done',
        'mmseqs2_orthology_cluster': f'{done_dir}/2_shared_genes_detection/mmseqs2.done',
        'symlink_mmseqs2': f'{done_dir}/3_final_homolog_clusters_symlink_mmseqs2.done',
        'plm_cluster': f"{done_dir}/2_shared_genes_detection/plm_cluster.done",
        'reformat_plm_clusters': f'{done_dir}/2_shared_genes_detection/plm_cluster_reformat.done',
        'symlink_plm': f'{done_dir}/3_final_homolog_clusters_symlink_plm.done',
        'homology_detection_finished': f'{done_dir}/3_final_homolog_clusters.done',
        'reduce_cluster_count_choosing': f"{done_dir}/4_reduce_gene_families.done",
        'explode_chosen_genes': f'{done_dir}/5_chosen_shared_genes/exploded.done',
        'make_gene_cluster_reduction_chunks': f"{done_dir}/5_chosen_shared_genes/chunks.done",
        'align_gene_families': f'{done_dir}/8_all_gene_trees_done.done',
        'trim_gene_family_alignments': f'{done_dir}/8_all_gene_trees_done.done',
        'predict_gene_trees': f'{done_dir}/8_all_gene_trees_done.done',
        'gene_trees_done': f'{done_dir}/8_all_gene_trees_done.done',
        'refine_gene_tree_folder': f'{done_dir}/8_all_gene_trees_done.done',
        'validate_gene_trees': f'{done_dir}/8_all_gene_trees_made_binary.done',
        'generate_speciesrax_families': f'{done_dir}/9_speciesrax_families.done',
        'speciesrax': f'{done_dir}/10_speciesrax.done',
        'copy_species_tree': f'{done_dir}/10_species_tree_copied.done',
        'test_monophyleticity': f'{done_dir}/11_monophyleticity_test.done',
        'all': f'{done_dir}/11_monophyleticity_test.done'
    }

    jobid_map = {}
    rule_counts = {}
    for rule, done_file in DONE_FILE_MAP.items():
        rule_counts[rule] = {"total": 0, "completed": 0}
        if os.path.exists(done_file):
            rule_counts[rule]["completed"] = 1
            rule_counts[rule]["total"] = 1
    for rule in RULE_ORDER:
        if rule not in rule_counts:
            rule_counts[rule] = {"total": 0, "completed": 0}

    while not os.path.exists(log_path):
        time.sleep(0.1)

    seen_dag_start = False
    current_rule = None

    with open(log_path, 'r') as f, Live(console=Console(), refresh_per_second=4) as live:
        f.seek(0, os.SEEK_SET)
        while True:
            line = f.readline()
            if not line:
                layout = generate_layout(rule_counts, log_path, output_dir)
                live.update(layout)
                time.sleep(interval)
                continue

            if not seen_dag_start:
                if "Building DAG of jobs..." in line:
                    seen_dag_start = True
                continue

            m = RULE_RE.match(line)
            if m:
                current_rule = m.group(1)
                continue

            m2 = JOBID_RE.match(line)
            if m2 and current_rule:
                jobid_map[m2.group(1)] = current_rule
                rule_counts[current_rule]["total"] += 1
                continue

            m3 = FINISH_RE.match(line)
            if m3:
                jobid = m3.group(1)
                rule = jobid_map.get(jobid)
                if rule:
                    rule_counts[rule]["completed"] += 1
                continue

            layout = generate_layout(rule_counts, log_path, output_dir)
            live.update(layout)

def main():
    args = parse_args()
    monitor_log(args.logfile, args.output_dir, args.interval)

if __name__ == "__main__":
    main()
