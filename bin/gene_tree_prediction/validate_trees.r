#!/usr/bin/env Rscript

library("ape")
library("argparse")
library("progress")

parser <- ArgumentParser()
parser$add_argument("--tree-files", help="List the tree files to validate", required=TRUE)
parser$add_argument("--justOne", help="Just validate one tree", action="store_true")
args <- parser$parse_args()

if (args$justOne) {
    trees <- c(args$tree_files)
} else {
    trees <- list.files(path = args$tree_files, pattern = "*.treefile", full.names = TRUE, recursive = TRUE)
}
# trees <- list.files(path = args$tree_files, pattern = "*.contree.pruned", full.names = TRUE, recursive = TRUE)
# print(trees)
pb <- progress_bar$new(total = length(trees), format = "[:bar] :percent ETA: :eta")

for (tree in trees) {
    treefile <- read.tree(tree)
    if(!is.binary(treefile)){
        treefile <- multi2di(treefile)
        write.tree(treefile, file=tree)
    } 
    pb$tick()
}