#!/usr/bin/env Rscript

library("ape")
library("argparse")

parser <- ArgumentParser()
parser$add_argument("--tree-files", help="List the tree files to validate", required=TRUE)
args <- parser$parse_args()

trees <- list.files(path = args$tree_files, pattern = "*.contree.pruned", full.names = TRUE, recursive = TRUE)
print(trees)

for (tree in trees) {
    treefile <- read.tree(tree)
    if(!is.binary(treefile)){
        print("non-binary tree")
        treefile <- multi2di(treefile)
        write.tree(treefile, file=tree)
    } 
}