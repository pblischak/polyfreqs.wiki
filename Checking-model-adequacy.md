Assessing model adequacy is an important part of any analysis and is easy to do for a **polyfreqs** run. The probability distributions used are the Beta and the Binomial, so generating new samples is straightforward. If you don't already have the output from the **polyfreqs** run read in from the previous step, make sure that you start by reading it in as a table. Next, we'll run the `polyfreqs_pps()` function using our total reads (`dat$tot_read_mat`) and reference reads (`dat$ref_read_mat`) data.

```r
# Read in the table using the code below if you haven't already done so.
# p_table <- read.table("polyfreqs_100k-mcmc.out", header=T, row.names=1)

pps <- polyfreqs_pps(as.matrix(p_table[251:1000,]), dat$tot_read_mat, dat$ref_read_mat, ploidy, error)
names(pps)

plot(density(pps$ratio_diff[,1]), main="PP ratio distribution")
abline(v=0)
```

#### *A biological side note*

Polyploids are notoriously difficult to work with because they have some crazy stuff going on genetically in terms of how their chromosomes are inherited. The model in **polyfreqs** assumes that all loci undergo polysomic inheritance, meaning that all alleles at a each locus are freely exchangeable among individuals in a population and thus are equally likely to be passed on to the next generation. Another way to think about this is that the model basically assumes that genotypes are drawn from a single allele pool per locus. If this isn't the case, then it would nice to know that. Doing posterior predictive simulation based on the output from a **polyfreqs** analysis is a formal way of testing the adequacy of a model of polysomic inheritance on a per locus basis.

For a brief overview on the model used by **polyfreqs** check out the [Theoretical background](https://github.com/pblischak/polyfreqs/wiki/Theoretical-background) section of the wiki.

[prev](https://github.com/pblischak/polyfreqs/wiki/Getting-started) | [home](https://github.com/pblischak/polyfreqs/wiki)