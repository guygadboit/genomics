# Does an endonuclease fingerprint indicate a synthetic origin of SARS-CoV-2?

Guy Gadboit

## Abstract

A "BsaI restriction enzyme site" is the 6 nucleotide sequence GGTCTC, or its reverse complement, GAGACC. A BsmBI site is CGTCTC or GAGACG. A genome's "restriction map" is the list of where all such sites appear in a given genome.

It has been suggested that the restriction map of SARS-CoV-2, and the number of silent mutations in the sites, are evidence of a synthetic origin.[^1]

My purpose here is to estimate the probability of SARS-CoV-2's restriction map having arisen naturally. I have addressed the question of the number of silent mutations in the sites previously here.[^2]

## Summary of Results

Simulating silent point mutations from the closest known relatives of SARS-CoV-2 (RaTG13 and BANAL-20-52) gives a probability of a restriction map with a maximum of 8 segments of **4.7%**, and of an exact match to the DEFUSE draft (where exactly 6 sites were mentioned rather than the looser requirement of 5-8 in Bruttel et al.) of **0.23%**.

A similar analysis, but which takes into account the history of recombination in the genome of SARS-CoV-2, gives a much higher probability of a restriction map with 5-8 segments of **79%**, and of exactly 6 segments of **20%**.

## Simulating Point Mutations without Recombination

This was done with the `resite_sim` program[^3]

### Method and Results

The program first counts the nucleotide distribution across all the related genomes it's considering:

    T: 57202 31.99%
    A: 53358 29.84%
    G: 35111 19.64%
    C: 33133 18.53%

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

    RpYN06: 3/32000 0.009375%
    BtSY2: 88/32000 0.275%
    BANAL-20-236: 76/32000 0.2375%
    BANAL-20-52: 70/32000 0.2188%
    BANAL-20-103: 469/32000 1.466%
    RaTG13: 75/32000 0.2344%

    Average numbers of sites and averages added and removed
    RpYN06: 583 muts 10.49 sites 2.27 added 0.78 removed
    BtSY2: 1896 muts 11.86 sites 5.68 added 1.82 removed
    BANAL-20-236: 585 muts 8.53 sites 2.11 added 0.58 removed
    BANAL-20-52: 763 muts 7.41 sites 2.86 added 0.45 removed
    BANAL-20-103: 549 muts 7.63 sites 2.07 added 0.44 removed
    RaTG13: 948 muts 9.73 sites 3.68 added 0.95 removed

## Number of sites in natural sarbecoviruses

`resite_sim` can also be used with the `-show` option just to show the restriction maps in an alignment of genomes.

    Wuhan-Hu-1: 6 segments; max len is 7578; unique sticky ends; positions: 2193 (BsmBI), 9751 (BsmBI), 17329 (BsmBI), 17972 (BsaI), 24102 (BsaI), OK Exact
    Ra22QT137: 9 segments; max len is 6545; unique sticky ends; positions: 6546 (BsaI), 9708 (BsmBI), 10401 (BsaI), 11605 (BsaI), 15601 (BsmBI), 17286 (BsmBI), 23147 (BsmBI), 24382 (BsmBI),
    Ra22QT106: 9 segments; max len is 6545; unique sticky ends; positions: 6546 (BsaI), 9708 (BsmBI), 10401 (BsaI), 11605 (BsaI), 15601 (BsmBI), 17286 (BsmBI), 23147 (BsmBI), 24382 (BsmBI),
    Ra22QT135: 9 segments; max len is 6545; unique sticky ends; positions: 6546 (BsaI), 9708 (BsmBI), 10401 (BsaI), 11605 (BsaI), 15601 (BsmBI), 17286 (BsmBI), 23147 (BsmBI), 24382 (BsmBI),
    ...

This can be used to assess what a typical number of sites is natural genomes. Using an alignment of 452 SARS1- and SARS2- related coronaviruses, these are the results:

![Number of sites in natural sarbecoviruses](./num_sites.svg)

The average is 12.55 segments, and, including SARS-CoV-2, only two genomes in this collection have exactly 6.

## Gain of sites under mutational drift

Since 5 sites is a low number, we would expect random silent mutations to result in "regression to the mean". We can test this using the the `-m` option and starting with SARS-CoV-2 itself.

![Number passing DEFUSE criteria with number of silent mutations from Wuhan-Hu-1](./muts_from_wh1.svg)

This shows the number of test genomes (out of 10000 in each case) that pass the DEFUSE criteria after 900, 1000, 1100, etc. random silent mutations are added.

## Effect of mutations in the human population

We have modelled the effect of accumulating silent mutations. What has actually happened in the human population? Most mutations there are non-silent (there are 35 silent and 130 non-silent mutations between Wuhan-Hu-1, and samples of PJ.2.1 from GISAID at the end of 2026).

Looking at 32000 randomly selected GISAID sequences from 2020 with fewer than 5 'N's or 5 deletions, this is the distribution of those still passing the DEFUSE criteria with number of mutations:

![Number passing DEFUSE criteria with number of mutations from Wuhan-Hu-1](./gisaid.svg)

The average number of sites in this sample is 4.79, and the number passing the DEFUSE criteria is 11798/32000 (36.9%).

Although we would expect the number of sites eventually to increase under mutational drift (regression to the mean) there are still too few mutations in the human population for this to have been observed. In fact, PJ.2.1 only has 3 sites or 4 segments, and a maximum segment length of 15770.

It lost the BsmBI site (GAGACG) at 9751 due to a non-silent mutation (ORF1a:R3164H):

                                                  vvvvvv
    Wuhan-Hu-1      TTTCTATTGGTTCTTTAGTAATTACCTAAAGAGACGTGTAGTCTTTAATGGTGTTTCCTT	9780
    PJ.2.1          TTTCTATTGGTTCTTTAGTAATTACCTAAAGAGACATGTAGTCTTTAATGGTGTTTCCTT	9780
                    *********************************** ************************
    Wuhan-Hu-1      HFFFYYYWWWFFFFFFSSSNNNYYYLLLKKKRRRRRRVVVVVVFFFNNNGGGVVVSSSFF
    PJ.2.1          HFFFYYYWWWFFFFFFSSSNNNYYYLLLKKKRRRHHHVVVVVVFFFNNNGGGVVVSSSFF

And also the BsmBI site (also GAGACG) at 17329, with a silent G-&gt;T mutation:

                                                                    vvvvvv
    Wuhan-Hu-1      AATTCAACATTAGAACAGTATGTCTTTTGTACTGTAAATGCATTGCCTGAGACGACAGCA	17340
    PJ.2.1          AATTCAACATTAGAACAGTATGTCTTTTGTACTGTAAATGCATTGCCTGAGACTACAGCA	17340
                    ***************************************************** ******
    Wuhan-Hu-1      NNNSSSTTTLLLEEEQQQYYYVVVFFFCCCTTTVVVNNNAAALLLPPPEEETTTTTTAAA
    PJ.2.1          NNNSSSTTTLLLEEEQQQYYYVVVFFFCCCTTTVVVNNNAAALLLPPPEEETTTTTTAAA

(This is using EPI_ISL_20604995 as the sample of PJ.2.1)

In the Wuhan-Hu-1 genome, there are 85535 possible silent mutations outside BsaI/BsmBI sites and 192 in them. Therefore one silent mutation out of 35 in a site between Wuhan-Hu-1 and PJ.2.1 is unexpected, with an odds ratio of 13.1, however not statistically significant (p=0.076, Fisher's Exact Test). I do not see a better explanation for this than blind luck.

Considering other dominant variants at the time of writing, XFG (36 silent, 98 non-silent mutations, EPI_ISL_20223481) has the same restriction map as Wuhan-Hu-1, as does JN.1 (17 silent, 81 non-silent mutations, EPI_ISL_20228856). Neither has lost or gained any BsaI/BsmBI sites.

## Estimating with Recombination

This was done with the `resite_calc` program[^4]. This predicts the locations of naturally-occurring BsaI/BsmBI sites in a genome by comparing it to a collection of its known relatives, under the assumption of a history of recombination and random point mutation.

Its purpose is to estimate the probability of a virus having the restriction map it does naturally, and also to indicate which BsaI/BsmBI sites may be candidates for having been manipulated artificially for the purposes of genetic engineering.

## Method

The input to the program is an alignment of the genome whose sites you are predicting with its relatives. By default it predicts the sites in the first genome in the alignment (i.e. with index 0) but you can predict others with the `-ref` option.

It starts by finding all the loci where the reference genome either has a site or a sequence of nucleotides that could be transformed into one with silent mutations.

Then it looks at what each related virus in the alignment has at each location, and how closely it matches the virus being predicted in the 50-nucleotide window either side of it (but excluding the site itself unless `-censor` is set to false).

The more closely related a virus is (the fewer mutations in that window), the more likely the one we are predicting is to have inherited that section from it (or from something similar to it) relatively recently by recombination.

The number of silent mutations in the window also gives us a number to expect in the site itelf, and thus how likely we are either to lose or gain a site there.

If a close relative *has* a site in a particular location, then its contribution is based on the probability that it would have been lost in the genome being predicted due to mutational drift.

If it *doesn't* have a site, then its contribution is based on the probability that one would be gained by silent mutation.

The contribution from each relative is weighted inverse-exponentially by how closely related it is. The motivation for this is that if one virus is closer than another by say 10 silent mutations, then for the more distant relative to have contributed that section by recombination instead of the more closely-related one would require 10 *chance reversions*.

The program calculates $\bar{p}$ for each locus, which is an estimate of the probability of having a BsaI/BsmBI site there naturally, as follows:

```math
\bar{p} = \frac{\sum_i w_i\, p_i}{\sum_i w_i},
\qquad
w_i = r_i^{N_i},
\qquad
p_i =
\begin{cases}
	(1-r_i)^{s_i} & \text{if } \text{got}_i \\
	r_i^{t_i}(1-r_i)^{6-t_i} & \text{otherwise}^1 \\
\end{cases}

```

$i$ ranges over the related viruses
$\text{got}_i$ true if the $i$-th member has a site at this location
$r_i$ silent mutation rate in the window
$s_i$ the number of mutations that would remove a site
$t_i$ the number of mutations required to add a site
$N_i$ the number of actual silent mutations in the window

<sup>1</sup> In the rare cases where more than one site is possible with silent mutations (e.g. sometimes GAGACC and GAGACG) we sum over those, but I haven't written the formula for that for simplicity.

### Beta Function

The program can be run with, for example, `-beta 1,79` to specify Beta-function coefficients `α` and `β` to modify the estimation of $r_i$ in the formula above as follows:

		pMut := (float64(totalActual) + α) / (float64(len(possibleMuts)) + α + β)

### Montecarlo

If run with `-mc` the program generates an estimate of the probability of having 5 sites (i.e. 6 segments) with each segment shorter than 8k nucleotides (these are referred to in the output as "the DEFUSE criteria"), and the probability of having between 5 and 8 segments (the looser criterion used in the Bruttel et al. preprint[^1]).

It does this by picking a random number in the open interval [0.0, 1.0) for each locus. If the random number is <= $\bar{p}$ for that locus then the site is included. The resulting genome is tested for the number of sites and their maximum length. This is repeated 100000 times (configurable with the `-its` parameter) to build up an estimate of how likely it is that the conditions are satisfied.

### Results

The following results are all generated by running with `go run -- *.go -beta 1,79 -mc`, on the default alignment (which comes from Hassanin et al. 2024[^5] plus BtSY2[^6], chosen to be the same data set used in Hensel 2025[^7].

The program first outputs the results of the Montecarlo estimation:

    Montecarlo
    ==========
    Average number of sites: 6.291890
    Fraction passing DEFUSE criteria: 0.202250
    Fraction passing 5-8 segments: 0.791280

This tells us that the probability that the genome would pass the DEFUSE criteria naturally is estimated to be 0.20.

The program then outputs each locus, together with whether the reference has a site there, how many relatives do, how many relatives have the same thing the reference does, how many silent alternatives there are there, and the overall $\bar{p}$ for whether to expect a site there. This table is sorted by $\bar{p}$, so the interesting part is at the bottom:

    24102 true 112 55 4 0.9339
    17972 true 60 30 4 0.9367
    17329 true 10 5 8 0.9426
    2193 true 16 8 4 0.9587
    9751 true 38 19 12 0.9653

Here we can see that all five of the actual BsaI/BsmBI sites in SARS-CoV-2 are predicted with high accuracy.

The program then outputs the following functions of $\bar{p}$ across the genome:

    type Counts struct {
        correct  []float64 // P for correctly predicted sites
        totalP   float64
        totalOff float64 // total P in places that aren't actually sites
        totalOn  float64 // total P in places that are
        actual   int     // number of actual sites
        totalNew float64 // total number of sites not shared by any originals
        success  float64 // total P for predicted sites / actual number
    }

    Number of sites expected: 6.291757 (actual 5)
    Total of non-sites: 1.554544
    Total of new sites: 0.401989
    Overall prediction success: 0.947443

This tells us that under natural evolution, we expect to find about 6 sites, that the actual genome appears to have had 1.55 sites "removed", and that we expect it to have gained 0.4 sites in places where none of the relatives have sites (due to mutational drift).

The prediction success of actual sites shows us the $\bar{p}$ for each actual site, and these are just multiplied together get the "cumulative" column.

    Prediction success of actual sites (per site and cumulative)
    1: 0.965276 0.965276
    2: 0.958688 0.925399
    3: 0.942576 0.872258
    4: 0.936740 0.817079
    5: 0.933934 0.763098

The program then summarizes which related viruses contributed the most weight, and a detailed breakdown of each locus. In that section a `*` is used to indicate when a site was actually present. For example (top few rows only shown):

    Location 2193 (window 50) GAGACG*
    RpBANAL103*          0.499693 2 0.020833
    RpYN06*              0.499693 2 0.020833
    RacCS203*            0.000140 5 0.041379
    RmYN02*              0.000140 5 0.041379
    RpYN2021             0.000015 6 0.048611

This tells us that in location 2193, SARS-CoV-2 has GAGACG, which *is* a site (denoted by the `*`)

The following rows show us that RpBANAL103 also has the site there (from the `*` after its name), that it contributed about half of the total weight of $\bar{p}$ at this locus, that there were two mutations in the 50-nt window either side of the site, and that the mutation rate in the window was 0.020833.

Looking further down the list, in this case the first relative that didn't have a site there was RpYN2021, but it only contributed 0.000015 of $\bar{p}$, because it was so much more distant, at 6 mutations in the window. In other words, it is much less likely that that region of SARS-CoV-2 is more recently related to that region of RpYN2021 by recombination than that is to RpBANAL103 or RpYN06.

The best candidate for a potentially removed site is the sequence GGCCTC (not a site, but RaTG13 has one there) at 11648. As you can see, although RaTG13 has the site, two equally closely-related relatives in the window don't have one. So this is not compelling evidence of manipulation:

    Location 11648 (window 50) GGCCTC
    RaTG13*              0.297341 2 0.021429
    RpPrC31              0.297341 2 0.021429
    RacCS203             0.297341 2 0.021429
    RpBANAL103*          0.015103 3 0.028571
    RmBANAL247*          0.015103 3 0.028571
    RmaBANAL236*         0.015103 3 0.028571
    MjGuangdong          0.015103 3 0.028571
    RmBANAL52*           0.015103 3 0.028571
    RmYN02               0.015103 3 0.028571
    RpYN06               0.015103 3 0.028571
    Ra22QT77*            0.001024 4 0.035461
    RshSTT200*           0.001024 4 0.035461
    RpYN2021*            0.000094 5 0.042857
    Rp22DB159*           0.000094 5 0.042857
    RpJCC9               0.000010 6 0.050000
    BtSY2*               0.000010 6 0.050000
    RpVZXC21*            0.000000 8 0.064286
    RpHN2021A            0.000000 8 0.064286
    RpVZC45*             0.000000 8 0.064286
    RpHN2021G            0.000000 8 0.063830

### Limitations

Point mutations are all considered equally likely, but in reality particular transitions (like C to T) are more probable than others. You could also use a more sophisticated phylogenetic reconstruction .

## Conclusion

The recombination analysis predicts the actual sites in SARS-CoV-2 extremely well, but the program does predict that there should be 6 sites rather than only 5. It is possible therefore that one site was removed artificially with a silent point mutation.

However this is certainly far from conclusive evidence that that happened, and 1/5 of the genomes in the Montecarlo test pass the DEFUSE criteria already. So even with a 100% expectation of the pattern arising under a lab origin scenario, you do not obtain a large Bayes Factor for lab origin.

It is notable that the recombination analysis gives a much higher expectation of the pattern's having occurred naturally than the approach of only simulating point mutations from nearby relatives.


[^1]: [https://doi.org/10.1101/2022.10.18.512756](https://doi.org/10.1101/2022.10.18.512756)
[^2]: [https://github.com/guygadboit/genomics/blob/master/fisher_silent_muts/doc/silent_muts.pdf](https://github.com/guygadboit/genomics/blob/master/fisher_silent_muts/doc/silent_muts.pdf)
[^3]: [https://github.com/guygadboit/genomics/tree/master/resite_sim](https://github.com/guygadboit/genomics/tree/master/resite_sim)
[^4]: [https://github.com/guygadboit/genomics/tree/master/resite_calc](https://github.com/guygadboit/genomics/tree/master/resite_calc)
[^5]: [https://doi.org/10.1111/mec.17486](https://doi.org/10.1111/mec.17486)
[^6]: [https://pubmed.ncbi.nlm.nih.gov/37429936/](https://pubmed.ncbi.nlm.nih.gov/37429936/)
[^7]: [https://arxiv.org/abs/2510.23833](https://arxiv.org/abs/2510.23833)
