Assessing model adequacy is an important part of any analysis and is easy to do for a **polyfreqs** run. The probability distributions used are the beta and the binomial, so generating new samples is straightforward in R. We'll start by reading in the MCMC output as a table. Next, we run the `polyfreqs_pps()` function using our total reads (`t_reads`) and reference reads (`r_reads`) data from the original **polyfreqs** run.

```r
p_table <- read.table("polyfreqs_100k-mcmc.out", header=T, row.names=1)

polyfreqs_pps(as.matrix(p_table), t_reads, r_reads, ploidy, error)
```

#### *A biological side note*

Polyploids are notoriously difficult to work with because they have some crazy stuff going on genetically in terms of how their chromosomes are inherited. The model in **polyfreqs** assumes that all loci undergo polysomic inheritance, meaning that all alleles at a each locus are freely exchangeable among individuals in a population and thus are equally likely to be passed on to the next generation. Another way to think about this is that the model basically assumes that genotypes are drawn from a single allele pool per locus. If this isn't the case, then it would nice to know that. Doing posterior predictive simulation based on the output from a **polyfreqs** analysis is a formal way of testing the adequacy of a model of polysomic inheritance on a per locus basis.

For a brief overview on the model used by **polyfreqs** check out the [Theoretical background](https://github.com/pblischak/polyfreqs/wiki/Theoretical-background) section of the wiki.

[prev](https://github.com/pblischak/polyfreqs/wiki/Getting-started) | [home](https://github.com/pblischak/polyfreqs/wiki)