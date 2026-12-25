# True-tree quartet agreement

[quartets.tsv](quartets.tsv) reports F, the total number of gene quartets agreeing with the generating species tree, and Q = F / (g times n choose 4). Here g = 1,000 complete binary gene trees per condition. Each dataset folder records the reference topology and checks on the full input, the first gene, half inputs and self-comparison. [Validation](validation.json) records the original scoring checks. [The packaged input check](../../simulation/input_check.py) can re-evaluate the full score with the compiled first8 probe.
