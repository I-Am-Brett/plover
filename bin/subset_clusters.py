#!/usr/bin/env python3

###############################################################################
#
#    Copyright (C) 2023 Ben Woodcroft
#
#    This program is free software: you can redistribute it and/or modify
#    it under the terms of the GNU General Public License as published by
#    the Free Software Foundation, either version 3 of the License, or
#    (at your option) any later version.
#
#    This program is distributed in the hope that it will be useful,
#    but WITHOUT ANY WARRANTY; without even the implied warranty of
#    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#    GNU General Public License for more details.
#
#    You should have received a copy of the GNU General Public License
#    along with this program.  If not, see <http://www.gnu.org/licenses/>.
#
###############################################################################

__author__ = "Ben Woodcroft"
__copyright__ = "Copyright 2023"
__credits__ = ["Ben Woodcroft"]
__license__ = "GPL3"
__maintainer__ = "Ben Woodcroft"
__email__ = "benjwoodcroft near gmail.com"
__status__ = "Development"

import argparse
import logging
import sys
import os
import heapq
import networkx as nx

sys.path = [os.path.join(os.path.dirname(os.path.realpath(__file__)),'..')] + sys.path

# Stolen from https://github.com/lh3/readfq/blob/master/readfq.py
def readfq(fp): # this is a generator function
    last = None # this is a buffer keeping the last unprocessed line
    while True: # mimic closure; is it a bad idea?
        if not last: # the first record or a record following a fastq
            for l in fp: # search for the start of the next record
                if l[0] in '>@': # fasta/q header line
                    last = l[:-1] # save this line
                    break
        if not last: break
        name, seqs, last = last[1:].partition(" ")[0], [], None
        for l in fp: # read the sequence
            if l[0] in '@+>':
                last = l[:-1]
                break
            seqs.append(l[:-1])
        if not last or last[0] != '+': # this is a fasta record
            yield name, ''.join(seqs), None # yield a fasta record
            if not last: break
        else: # this is a fastq record
            seq, leng, seqs = ''.join(seqs), 0, []
            for l in fp: # read the quality
                seqs.append(l[:-1])
                leng += len(l) - 1
                if leng >= len(seq): # have read enough quality
                    last = None
                    yield name, seq, ''.join(seqs); # yield a fastq record
                    break
            if last: # reach EOF before reading enough quality
                yield name, seq, None # yield a fasta record instead
                break

# Modified from https://stackoverflow.com/questions/21973126/set-cover-or-hitting-set-numpy-least-element-combinations-to-make-up-full-set
def greedy_set_cover(subsets, parent_set, pair_id_to_genome_ids, genome_pair_to_id):
    parent_set = set(parent_set)
    max = len(parent_set)
    # create the initial heap. Note 'subsets' can be unsorted,
    # so this is independent of whether remove_redunant_subsets is used.
    heap = []
    for s in subsets:
        # Python's heapq lets you pop the *smallest* value, so we
        # want to use max-len(s) as a score, not len(s).
        # len(heap) is just proving a unique number to each subset,
        # used to tiebreak equal scores.
        heapq.heappush(heap, [max-len(s), len(heap), s])
    results = []
    result_set = set()
    while result_set < parent_set:
        logging.info('set_cover: len of result_set is {0}'.format(len(result_set)))
        best = []
        unused = []
        while heap:
            score, count, s = heapq.heappop(heap)
            if not best:
                best = [max-len(s - result_set), count, s]
                continue
            if score >= best[0]:
                # because subset scores only get worse as the resultset
                # gets bigger, we know that the rest of the heap cannot beat
                # the best score. So push the subset back on the heap, and
                # stop this iteration.
                heapq.heappush(heap, [score, count, s])
                break
            score = max-len(s - result_set)
            if score >= best[0]:
                unused.append([score, count, s])
            else:
                unused.append(best)
                best = [score, count, s]
        add_set = best[2]
        logging.info('set_cover: len of add_set is {0} score was {1}'.format(len(add_set), best[0]))
        results.append(add_set)

        # The result_set is the pairwise combination of genomes in the results,
        # not just adding the links in the just chosen set.
        # result_set.update(add_set)
        result_set = set()
        genomes_in_set = set()
        for result in results:
            for pair_id in result:
                genome1_id, genome2_id = pair_id_to_genome_ids[pair_id]
                genomes_in_set.add(genome1_id)
                genomes_in_set.add(genome2_id)
        for genome1_id in genomes_in_set:
            for genome2_id in genomes_in_set:
                if genome1_id < genome2_id:
                    result_set.add(genome_pair_to_id[(genome1_id, genome2_id)])
        logging.info("set_cover: result_set now has %d genome pairs" % len(result_set))

        # subsets that were not the best get put back on the heap for next time.
        while unused:
            heapq.heappush(heap, unused.pop())
    return results

if __name__ == '__main__':
    parent_parser = argparse.ArgumentParser()
    parent_parser.add_argument('--debug', help='output debug information', action="store_true")
    #parent_parser.add_argument('--version', help='output version information and quit',  action='version', version=repeatm.__version__)
    parent_parser.add_argument('--quiet', help='only output errors', action="store_true")

    parent_parser.add_argument('--cluster-fasta-files', help='cluster files', nargs='+', required=True)
    parent_parser.add_argument('--min-genes', help='Do the set cover problem this many times, ensuring that there is at least this many genes linking the entire set of genomes', type=int, required=True)

    args = parent_parser.parse_args()

    # Setup logging
    if args.debug:
        loglevel = logging.DEBUG
    elif args.quiet:
        loglevel = logging.ERROR
    else:
        loglevel = logging.INFO
    logging.basicConfig(level=loglevel, format='%(asctime)s %(levelname)s: %(message)s', datefmt='%Y/%m/%d %I:%M:%S %p')

    # Read in clusters from clusters directory
    clusters = {}
    for cluster_fasta_file in args.cluster_fasta_files:
        logging.debug("Reading %s" % cluster_fasta_file)
        with open(cluster_fasta_file) as f:
            clusters[cluster_fasta_file] = set([name.split('_')[0] for name, seq, qual in readfq(f)])
    
    # Save a copy for reporting at the end
    original_clusters = clusters.copy()

    # Find the smallest set of cluster files that cover all sequences
    # This is a set cover problem, which is NP-hard, so we use a greedy algorithm
    # https://en.wikipedia.org/wiki/Set_cover_problem

    # The parent set is the pairwise combination of all genomes
    all_genomes = set()
    for cluster in clusters.values():
        all_genomes.update(cluster)
    all_genomes = list(sorted(all_genomes)) # Sort so int ID and str ID don't disagree on the sort

    counter = 0
    genome_pair_to_id = {}
    genome_ids_pair_to_id = {}
    pair_id_to_genome_ids = {}
    parent_set_ids = set()
    for genome1_id, genome1 in enumerate(all_genomes):
        for genome2_id, genome2 in enumerate(all_genomes):
            if genome1_id < genome2_id:
                genome_pair_to_id[(genome1, genome2)] = counter
                genome_ids_pair_to_id[(genome1_id, genome2_id)] = counter
                parent_set_ids.add(counter)
                pair_id_to_genome_ids[counter] = (genome1_id, genome2_id)
                counter += 1

    logging.info("Parent set has %d genome pairs" % len(parent_set_ids))

    all_chosen_genes = set()
    observed_min_genes = 0 # If there are no

    # while minimum number of edge coverages is < args.min_genes
    for i in range(args.min_genes):
        iteration = i + 1

        # Determine the number of connected components.
        graph = nx.Graph()
        for fasta, cluster in clusters.items():
            for genome1 in cluster:
                for genome2 in cluster:
                    if genome1 < genome2:
                        if graph.has_edge(genome1, genome2):
                            graph[genome1][genome2]['clusters'] += [fasta]
                        else:
                            graph.add_edge(genome1, genome2, clusters=[fasta])
        connected_components = list(nx.connected_components(graph))
        logging.info("Found %d connected components" % len(connected_components))
        if len(connected_components) == 1:
            observed_min_genes += 1
        genomes_remaining = set([n for n in graph])
        logging.info("Genomes remaining out of %d total: %d" % (len(all_genomes), len(genomes_remaining)))

        # Process each connected component separately
        for i, connected_component in enumerate(connected_components):
            connected_component_cluster_fastas = set()
            for edge in graph.subgraph(connected_component).edges(data=True):
                connected_component_cluster_fastas.update(edge[2]['clusters'])
            logging.info("Connected component #%d has %d cluster files" % (
                i,
                len(connected_component_cluster_fastas)
            ))

            # The subsets are the pairwise combination of all genomes within each cluster
            all_subsets = {}
            for cluster_file in connected_component_cluster_fastas:
                cluster = clusters[cluster_file]
                subset = set()
                for genome1 in cluster:
                    for genome2 in cluster:
                        if genome1 < genome2:
                            subset.add(genome_pair_to_id[(genome1, genome2)])
                all_subsets[cluster_file] = subset

            logging.info("Found %d subsets to choose from" % len(all_subsets))

            # Get the parent set of genome pair ids for this connected component
            connected_component_parent_set_ids = set()
            for genome1 in connected_component:
                for genome2 in connected_component:
                    if genome1 < genome2:
                        connected_component_parent_set_ids.add(genome_pair_to_id[(genome1, genome2)])

            # Find the smallest set of cluster files that cover all sequences
            chosens = greedy_set_cover(all_subsets.values(), connected_component_parent_set_ids, pair_id_to_genome_ids, genome_ids_pair_to_id)
            logging.info("In set cover #%d, chose %d gene(s)" % (iteration, len(chosens)))
            # chosens is a list of sets of genome pairs, we need the corresponding list of genes
            for chosen in chosens:
                possible_genes = [cluster_fasta_file for cluster_fasta_file, pairwise in all_subsets.items() if pairwise == chosen and cluster_fasta_file not in all_chosen_genes]
                # take the first one, in the case or gene families chosen which
                # cover the same set of genomes. It doesn't matter which we choose
                # unless we start to choose genes based on how good the tree is
                # likely to be or something.
                all_chosen_genes.add(possible_genes[0])

                # Remove the chosen cluster from the clusters list, as we don't want
                # to choose it again
                clusters.pop(possible_genes[0])

    logging.info("In total, chose %d cluster files" % len(all_chosen_genes))
    genome_copies = {}
    for cluster_fasta_file in all_chosen_genes:
        for genome in original_clusters[cluster_fasta_file]:
            genome_copies[genome] = genome_copies.get(genome, 0) + 1
    logging.info("Min genome coverage was {}, Max genome coverage was {}, average was {:.1f}".format(
        min(genome_copies.values()),
        max(genome_copies.values()),
        sum(genome_copies.values()) / len(genome_copies.values())
    ))
    print('\n'.join(all_chosen_genes))
