# Paired SimPhy data

The six folders contain a true species tree, 1,000 single-copy gene trees, metadata and RF results. Files ending in .tar.gz are the corresponding raw SimPhy outputs, including the command and simulation parameters. The normalized Newick files preserve the dataset's numeric labels. Use the normalized files with the supplied constraint sets. Gene-tree order is the same as in [gene-level RF](gene_rf.tsv).

| Taxa | Ne | Seed | Trees and metadata | Raw archive |
|---:|---:|---:|---|---|
| 200 | 100000 | 20262300 | [Folder](s0200_ne100000/) | [Archive](s0200_ne100000.tar.gz) |
| 200 | 300000 | 20262300 | [Folder](s0200_ne300000/) | [Archive](s0200_ne300000.tar.gz) |
| 200 | 1000000 | 20262300 | [Folder](s0200_ne1000000/) | [Archive](s0200_ne1000000.tar.gz) |
| 1000 | 100000 | 20263100 | [Folder](s1000_ne100000/) | [Archive](s1000_ne100000.tar.gz) |
| 1000 | 300000 | 20263100 | [Folder](s1000_ne300000/) | [Archive](s1000_ne300000.tar.gz) |
| 1000 | 1000000 | 20263100 | [Folder](s1000_ne1000000/) | [Archive](s1000_ne1000000.tar.gz) |

The three conditions at each size have the same species tree, including branch lengths. The design uses pure birth, one sample per species per locus and no duplication, loss, transfer or gene conversion. Species-tree branches are in generations. Gene-tree branches are in expected substitutions per site. See each manifest for the exact SimPhy command and checksums. The archived input data do not require SimPhy to be installed.

[RF summaries](rf_summary.tsv) and [pairing checks](matched.json) describe the input distribution. The unrooted normalized Robinson-Foulds distance divides the symmetric difference in nontrivial splits by 2(n-3). Each standard deviation is over genes within a condition. The six conditions share two underlying species trees.

The simulator and its external virtual machine assets are not redistributed. [Generation driver](generate.py), [import code](import_simphy.py) and [validation](verify_data.py) document the workflow. Use a separate destination for new simulations.
