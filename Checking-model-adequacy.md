Assessing model adequacy is an important part of any analysis and is easy to do for a **polyfreqs** run. The probability distributions used are the beta and the binomial, so generating new samples is straightforward in R. We'll start by reading in the MCMC output as a table.

```r
p_table <- read.table("polyfreqs_100k-mcmc.out", header=T, row.names=1)
```
[prev](https://github.com/pblischak/polyfreqs/wiki/Getting-started) | [next](https://github.com/pblischak/polyfreqs/wiki)