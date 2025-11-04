# your function that returns a DataFrame: genes x species with 0/1
from make_gene_matrix import make_matrix

#1     # Logging
    level = getattr(logging, args.log_level.upper(), logging.INFO)
    logging.basicConfig(
        level=level,
        format="%(asctime)s %(levelname)s: %(message)s",
        datefmt="%Y/%m/%d %I:%M:%S %p",
    )

    # Build matrix (genes x species, 0/1)
    logging.info("Building gene presence/absence matrix…")
    matrix, nucleotides = make_matrix(args.genes, args.genes_key, args.species)