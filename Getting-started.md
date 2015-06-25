### 1. Data simulation

We will start by analyzing a data set of simulated read counts for 30 tetraploid individuals at 100 loci. We simulate the total number of reads as a Poisson random variable with mean lambda = 15 reads per locus per individual. The genotypes are drawn from a Binomial distribution based on the allele frequency for each locus. The number of reference reads is simulated from a Binomial distribution as well, but includes sequencing errors.

```r
# Simulation setup. Feel free to mess around with these values.
n_ind <- 30
n_loci <- 100
lambda <- 15
error <- 0.01
allele_freqs <- runif(n_loci, 0.1, 0.9)
ploidy <- 4

dat <- sim_reads(allele_freqs, n_ind, lambda, ploidy, error)
```
The `sim_reads` function returns the genotype, total reads and reference reads matrices. We can check out their names and look at what the matrices contain before we move forward and run them through **polyfreqs**.

```r
names(dat)
dat$genos[1:2,1:5]
dat$tot_read_mat[1:2,1:5]
dat$ref_read_mat[1:2,1:5]
```


### 2. Running polyfreqs

With our two data matrices in hand, `dat$tot_read_mat` and `dat$ref_read_mat`, we are ready to run **polyfreqs**. We'll first use the default settings and then we will rerun things by specifying different values for some of the parameters.

```r
# Default run. At a minimum the function uses the total reads matrix, 
# the reference reads matrix and the ploidy level. This should only take a couple
# of minutes.

polyfreqs(dat$tot_read_mat, dat$ref_read_mat, ploidy=4)
```

Next we'll run the MCMC analysis a little but longer. Let's do 100,000 generations.

```r
itr<-100000
thn<-100
ofile<-"polyfreqs_100k-mcmc.out"

polyfreqs(dat$tot_read_mat,dat$ref_read_mat,ploidy=4,iter=itr,thin=thn,outfile=ofile)
```

### 3. MCMC diagnostics using the coda package

If you don't have the **coda** package installed then you can install it using `install.packages("coda")`. The code below will read in the output from **polyfreqs**, convert it to the correct object class for using **coda** (class `mcmc`), check that the effective sample sizes (ESS) are greater than 200 (or any other cut-off that you want---just substitute another number) and then prints the names of any loci that have ESS values less than 200. We'll use a burn-in of 25%, so that means we'll only use sample 251 through 1000.

```r
library(coda)
p_table<-read.table("polyfreqs_100k-mcmc.out",header=T,row.names=1)
p_post<-mcmc(p_table[251:1000,],start=thn,end=itr,thin=thn)

# check that effective sample sizes are greater than 200
sum(effectiveSize(p_post) < 200)

# If any are less than 200, we can see which ones they are
colnames(p_post[,effectiveSize(p_post) < 200])
```

By default **coda** will produce a traceplot and a density plot for any individual allele frequency parameter (which is just a column in the `p_post` object) using the regular `plot` command.

```r
plot(p_post[,4])
```

All traceplots can be examined successively as well using the `traceplots` command. The following code will allow you to flip through the traceplots for all 100 allele frequency parameters by pressing **Enter**.

```r
par(ask=T)
traceplots(p_post)

# Remember to reset the `ask` plotting parameter to FALSE.
par(ask=F)
```


[prev](https://github.com/pblischak/polyfreqs/wiki) | [next](https://github.com/pblischak/polyfreqs/wiki/Checking-model-adequacy)