# class15
Crystal Ante

- [Inspect Sequences](#inspect-sequences)
- [Running BLAST](#running-blast)
  - [Comparing BLAST runtimes](#comparing-blast-runtimes)
- [Analyze Results in R](#analyze-results-in-r)

## Inspect Sequences

**Q1. What does the star character accomplish in the `gunzip *.faa.gz`
command?**

The star acts as a wildcard that allows all files ending in `.faa.gz` to
be uncompressed at once.

**Q2. How many sequences are in the `mouse.1.protein.faa` file?**

``` bash
grep -c "^>" mouse.1.protein.faa
```

There are 57,000 protein sequences in the file.

**Q3. What happens if you run the head command without the
`> mm-first.fa` part?**

The first 11 lines would be displayed in the terminal instead of being
saved to a new file.

**Q4. What happens if you were to use two `>` symbols?**

Using `>>` would add the output to the existing file instead of
overwriting its contents.

## Running BLAST

**Q5. How would you determine how many sequences are in the
`mm-second.fa` file?**

``` bash
grep -c "^>" mm-second.fa
```

I counted the FASTA headers using the grep command. There were 95
headers, although the last entry contained no sequence data.

### Comparing BLAST runtimes

Using one CPU took 118.594 seconds, while using eight CPUs took 28.504
seconds. Using eight CPUs was approximately 4.16 times faster.

## Analyze Results in R

**Q6. From reading your results into R, how many alignments did we
generate statistics for in total?**

``` r
res <- read.delim("mm-second.x.zebrafish.tsv", header=FALSE)

colnames(res) <- c("qseqid", "sseqid", "pident",
                   "length", "mismatch", "gapopen",
                   "qstart", "qend", "sstart",
                   "send", "evalue", "bitscore")

nrow(res)
```

    [1] 53050

We generated statistics for 53050 alignments in total.

**Q7. Using the ggplot2 package, make a histogram of the bitscore
values. What do you notice? What are the six-number summary
statistics?**

``` r
library(ggplot2)

ggplot(res, aes(x=bitscore)) +
  geom_histogram(bins=30, fill="steelblue", color="white") +
  labs(x="Bit Score", y="Count")
```

![](class15_files/figure-commonmark/unnamed-chunk-2-1.png)

``` r
summary(res$bitscore)
```

       Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
       25.8   179.0   223.0   221.0   265.0   897.0 

Most bit scores are concentrated around 200–300, with fewer alignments
having very high bit scores. The distribution has a long right tail,
with a maximum bit score of 897.

**Q8. Is there a straightforward relationship between percent identity
and bitscore?**

``` r
ggplot(res, aes(x=pident, y=bitscore)) +
  geom_point(alpha=0.2) +
  labs(x="Percent Identity", y="Bit Score")
```

![](class15_files/figure-commonmark/unnamed-chunk-3-1.png)

Percent identity alone does not determine the bit score because
alignment length also influences the score.

**Q9. Generate a plot with an associated trend line.**

``` r
ggplot(res, aes(x=pident * length, y=bitscore)) +
  geom_point(alpha=0.2) +
  geom_smooth(method="lm", se=FALSE, color="red") +
  labs(x="Percent Identity * Alignment Length",
       y="Bit Score")
```

    `geom_smooth()` using formula = 'y ~ x'

![](class15_files/figure-commonmark/unnamed-chunk-4-1.png)

Alignment length includes gaps, while subtracting the query start from
the query end measures the span of the query and does not account for
all alignment gaps or inclusive endpoints.

**Q10. Generate a similar plot with -log(evalue) on the y-axis. Why do
we typically work with -log values?**

``` r
ggplot(subset(res, evalue > 0),
       aes(x=pident * length, y=-log(evalue))) +
  geom_point(alpha=0.2) +
  geom_smooth(method="lm", se=FALSE, color="red") +
  labs(x="Percent Identity * Alignment Length",
       y="-log(E-value)")
```

    `geom_smooth()` using formula = 'y ~ x'

![](class15_files/figure-commonmark/unnamed-chunk-5-1.png)

We use negative log values because E-values can be extremely small. This
transformation makes them easier to visualize and compare, with larger
transformed values representing more significant alignments.
