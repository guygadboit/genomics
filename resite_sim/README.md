# resite_sim

## Overview

A "BsaI restriction enzyme site" is the 6 nucleotide sequence GGTCTC, or its reverse complement, GAGACC. A BsmBI site is CGTCTC or GAGACG. A genome's "restriction map" is the list of where all such sites appear in a given genome.

This program[^1] predicts the locations of naturally-occurring BsaI/BsmBI sites in a genome by simulating silent point mutations from a close known relative.

Its purpose is to estimate the probability of a virus having the "restriction map" it does naturally.

## Method and Results

The program first counts the nucleotide distribution across all the related genomes it's considering (by default RaTG13 and BANAL-20-52 as these are the two closest known relatives of SARS-CoV-2):

    T: 19150 32.08%
    A: 17860 29.92%
    G: 11684 19.57%
    C: 10999 18.43%

Then, for each related genome, it uses an alignment to count the number of silent mutations that exist between that genome and that of SARS-CoV-2. Call that number $N$.

It then applies silent mutations to the related genome, picking substitute nucleotides from the distribution it counted above, and locations at random, but rejecting any mutations that are not silent. It repeats this until it has applied all $N$ silent mutations.

This process generates one line of the output file (by default called `results.txt`) as follows:

    # Trials: 10000 Muts: 0 (0 means auto) Edits: 3
    # Results from a Spacing Trial
    name count max_length unique acceptable interleaved muts_in_sites total_sites total_singles num_muts added removed OR genome_len positions
    RaTG13 8 9739 true false true 0 0 0 948 3 2 0 29855 [701,10440,15113,17325,22918,24493,28801]
    RaTG13 12 5362 true true true 0 0 0 948 5 0 0 29855 [4588,7695,10440,10518,11644,11994,17325,17968,18463,22918,24493]
    RaTG13 10 5852 true true true 0 0 0 948 5 2 0 29855 [568,4588,10440,12419,17968,22918,23011,24493,26250]

The output is then best summarized by running `python3 analyse.py -e 6 results.txt`. This will tell you the proportion of mutants from each starting point that satisfy the "DEFUSE criteria" of 6 segments (i.e. 5 sites) with a maximum length each of 8000 nucleotides.

    RaTG13: 21/10000 0.21%
    BANAL-20-52: 12/10000 0.12%

    Average numbers of sites and averages added and removed
    RaTG13: 948 muts 9.73 sites 3.68 added 0.95 removed
    BANAL-20-52: 763 muts 7.42 sites 2.86 added 0.44 removed

## Limitations

This method estimates the restriction map by mutating from a single related genome. It doesn't take into account the recombinant history of coronavirus genomes, especially those found in the region where SARS-CoV-2 emerged. An alternative method[^2] addresses that limitation.

## Conclusion

This program predicts that the restriction map of SARS-CoV-2 would be expected to match the DEFUSE criteria (5 sites and a maximum segment length of 8000) naturally with a probability of about 10%. 

[^1]: [https://github.com/guygadboit/genomics/tree/master/resite_sim](https://github.com/guygadboit/genomics/tree/master/resite_sim)
[^2]: [https://github.com/guygadboit/genomics/tree/master/resite_calc](https://github.com/guygadboit/genomics/tree/master/resite_calc)
