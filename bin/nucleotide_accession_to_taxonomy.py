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

import json
from Bio import Entrez
Entrez.email = 'wwood_budgerigar_github@github.com'

import pytaxonkit

sys.path = [os.path.join(os.path.dirname(os.path.realpath(__file__)),'..')] + sys.path


if __name__ == '__main__':
    parent_parser = argparse.ArgumentParser()
    parent_parser.add_argument('--debug', help='output debug information', action="store_true")
    #parent_parser.add_argument('--version', help='output version information and quit',  action='version', version=repeatm.__version__)
    parent_parser.add_argument('--quiet', help='only output errors', action="store_true")

    # bin/explode_clusters.py --mmseqs-clusters {input.clusters} --proteome {input.proteomes} --output-directory {output.cluster_dir}
    parent_parser.add_argument('--nuc-ids', help='file containing nucleotide IDs', required=True)

    args = parent_parser.parse_args()

    # Setup logging
    if args.debug:
        loglevel = logging.DEBUG
    elif args.quiet:
        loglevel = logging.ERROR
    else:
        loglevel = logging.INFO
    logging.basicConfig(level=loglevel, format='%(asctime)s %(levelname)s: %(message)s', datefmt='%Y/%m/%d %I:%M:%S %p')

    nuc_ids = []
    for line in open(args.nuc_ids):
        acc = line.strip()
        if acc != '':
            nuc_ids.append(acc)
            # if len(nuc_ids) > 3:
            #     break

    def accession2taxid(acc: str, db="nucleotide") -> str:
        handle = Entrez.esearch(db=db, term=acc)
        try:
            record = Entrez.read(handle)
            gi = record["IdList"][0]
            handle = Entrez.esummary(db=db, id=gi, retmode="json")
            result = json.load(handle)["result"]
            taxid = result[gi]["taxid"]
            return taxid
        except:
            return None

    accession_taxid = {}
    num_fail = 0

    for nuc_id in nuc_ids:
        taxid = accession2taxid(nuc_id)
        if taxid is not None:
            accession_taxid[nuc_id] = taxid
        else:
            logging.debug(f'Failed to find tax_id for {nuc_id}')
            num_fail += 1
    logging.info(f'Found taxonomy for {len(accession_taxid)} accessions')

    tax_id_df = pytaxonkit.lineage(accession_taxid.values(), formatstr='{k};{p};{c};{o};{f};{g};{s}')

    tax_id_to_lineage = {}
    for _, row in tax_id_df.iterrows():
        tax_id_to_lineage[row['TaxID']] = row['Lineage']

    for nuc_id, tax_id in accession_taxid.items():
        if tax_id in tax_id_to_lineage:        
            lineage = tax_id_to_lineage[tax_id]
            lineage2 = lineage.split(';')
            prefixes = ['d__', 'p__', 'c__', 'o__', 'f__', 'g__', 's__']
            lineage3 = []
            for prefix, name in zip(prefixes, lineage2):
                lineage3.append(prefix + name)
            print('\t'.join([nuc_id, str(tax_id), '; '.join(lineage3)]))
        else:
            logging.error(f'Failed to find lineage for {nuc_id} with tax_id {tax_id}')

    logging.info(f'Failed to find taxonomy for {num_fail} accessions')