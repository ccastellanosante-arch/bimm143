# class16_extra
Crystal Ante

- [Working with SRA Data](#working-with-sra-data)
- [Working with RNA-Seq Data](#working-with-rna-seq-data)
- [Transcript Quantification](#transcript-quantification)
- [Downstream Analysis in R](#downstream-analysis-in-r)
  - [Transcript counts](#transcript-counts)
  - [Filtering transcripts](#filtering-transcripts)
  - [Principal Component Analysis](#principal-component-analysis)
  - [PC1 vs PC2](#pc1-vs-pc2)
  - [PC1 vs PC3](#pc1-vs-pc3)
  - [PC2 vs PC3](#pc2-vs-pc3)
- [Conclusion](#conclusion)

## Working with SRA Data

**Q1. What shell command can you use to view the top few lines of your
FASTQ file?**

``` bash
head SRR600956.fastq
```

The head command displays the first few lines of the FASTQ file.

**Q2. What length are these sequence reads?**

``` bash
head -n 2 SRR600956.fastq | tail -n 1 | awk '{print length($0)}'
```

The sequence reads are 38 nucleotides long.

**Q3. Can you use the grep command to determine how many total reads are
in this file?**

``` bash
grep -c "^@SRR600956\." SRR600956.fastq
```

There are 25,849,655 reads in the file.

**Q4. Does your number of reads from grep match the name of the last
read in the file? If not, why not?**

``` bash
tail -n 4 SRR600956.fastq
```

Yes, the last read is labeled SRR600956.25849655, which matches the
total number of reads counted using grep.

## Working with RNA-Seq Data

**Q5. How would you check that these files with extension .fastq
actually look like what we expect for a FASTQ file?**

``` bash
head SRR2156848_1.fastq
```

Each record contains a sequence identifier, nucleotide sequence,
separator, and quality scores. The displayed reads are 75 nucleotides
long.

**Q6. How could you check the number of sequences in each file?**

``` bash
grep -c "^@SRR2156848\." SRR2156848_1.fastq
grep -c "^@SRR2156848\." SRR2156848_2.fastq
```

Both files contain 2,959,900 reads.

**Q7. Check your answer with the bottom of the file using the tail
command and also check the matching mate pair FASTQ file. Do these
numbers match?**

``` bash
tail -n 4 SRR2156848_1.fastq
tail -n 4 SRR2156848_2.fastq
```

Yes, the counts match the last read identifier in both files because
paired-end sequencing produces two corresponding reads for each
sequenced fragment.

**Q8. Download the other three datasets needed for the analysis using
prefetch and fasterq-dump.**

``` bash
prefetch SRR2156849
fasterq-dump SRR2156849

prefetch SRR2156850
fasterq-dump SRR2156850

prefetch SRR2156851
fasterq-dump SRR2156851
```

All three datasets were successfully downloaded and converted into FASTQ
format.

**Q9. Check that you have pairs of FASTQ files for all four datasets and
that they have the same number of counts in each pair.**

``` bash
ls -lh *.fastq
grep -c "^@SRR21568" SRR21568*.fastq
```

| Dataset    |    Read 1 |    Read 2 |
|------------|----------:|----------:|
| SRR2156848 | 2,959,900 | 2,959,900 |
| SRR2156849 | 2,985,576 | 2,985,576 |
| SRR2156850 | 2,669,778 | 2,669,778 |
| SRR2156851 | 2,369,745 | 2,369,745 |

All four datasets contain two FASTQ files with matching read counts.

## Transcript Quantification

**Q10. Can you run Kallisto to print out its citation information?**

``` bash
kallisto cite
```

Bray, N. L., Pimentel, H., Melsted, P. & Pachter, L. Near-optimal
probabilistic RNA-seq quantification. Nature Biotechnology 34, 525–527
(2016). doi:10.1038/nbt.3519.

**Q11. Run the quantification calculation for the remaining samples.**

I created a shell script to process the remaining three samples.

``` bash
#!/bin/bash

# Transcript quantification with Kallisto

for id in SRR2156849 SRR2156850 SRR2156851; do
  echo "Processing sample: $id"
  kallisto quant -i hg19.ensembl -o ${id}_quant ${id}_1.fastq ${id}_2.fastq
done

echo "All samples complete!"
```

``` bash
chmod +x run_kallisto.sh
./run_kallisto.sh
```

| Dataset    | Read pairs processed | Pseudoaligned |
|------------|---------------------:|--------------:|
| SRR2156848 |            2,959,900 |     2,563,611 |
| SRR2156849 |            2,985,576 |     2,600,800 |
| SRR2156850 |            2,669,778 |     2,372,309 |
| SRR2156851 |            2,369,745 |     2,111,474 |

All four samples were successfully processed using Kallisto.

**Q12. Have a look at the TSV format versions of these files to
understand their structure. What do you notice about these files’
contents?**

``` bash
head SRR2156848_quant/abundance.tsv
head SRR2156849_quant/abundance.tsv
```

Both files contain the same transcript IDs and transcript lengths, but
their effective lengths, estimated counts, and TPM values differ between
samples. Many transcripts also have zero estimated counts, meaning they
were not detected in that sample.

## Downstream Analysis in R

``` r
library(tximport)
library(ggplot2)

folders <- dir(pattern = "^SRR21568.*_quant$")
samples <- sub("_quant", "", folders)

files <- file.path(folders, "abundance.h5")
names(files) <- samples

txi.kallisto <- tximport(files, 
                         type = "kallisto",
                         txOut = TRUE)
```

    1 2 3 4 

``` r
head(txi.kallisto$counts)
```

                    SRR2156848 SRR2156849 SRR2156850 SRR2156851
    ENST00000539570          0          0    0.00000          0
    ENST00000576455          0          0    2.62037          0
    ENST00000510508          0          0    0.00000          0
    ENST00000474471          0          1    1.00000          0
    ENST00000381700          0          0    0.00000          0
    ENST00000445946          0          0    0.00000          0

### Transcript counts

``` r
colSums(txi.kallisto$counts)
```

    SRR2156848 SRR2156849 SRR2156850 SRR2156851 
       2563611    2600800    2372309    2111474 

``` r
sum(rowSums(txi.kallisto$counts) > 0)
```

    [1] 94561

### Filtering transcripts

``` r
to.keep <- rowSums(txi.kallisto$counts) > 0
kset.nonzero <- txi.kallisto$counts[to.keep, ]

keep2 <- apply(kset.nonzero, 1, sd) > 0
x <- kset.nonzero[keep2, ]
```

### Principal Component Analysis

``` r
pca <- prcomp(t(x), scale = TRUE)

summary(pca)
```

    Importance of components:
                                PC1      PC2      PC3   PC4
    Standard deviation     183.6379 177.3605 171.3020 1e+00
    Proportion of Variance   0.3568   0.3328   0.3104 1e-05
    Cumulative Proportion    0.3568   0.6895   1.0000 1e+00

``` r
pca.df <- as.data.frame(pca$x)

pca.df$sample <- rownames(pca.df)

pca.df$condition <- ifelse(
  pca.df$sample %in% c("SRR2156848", "SRR2156849"),
  "Control", "Treatment")
```

**Q13. Use ggplot to make a similar figure of PC1 vs PC2 and separate
figures of PC1 vs PC3 and PC2 vs PC3.**

### PC1 vs PC2

``` r
library(ggrepel)

ggplot(pca.df, aes(PC1, PC2, color = condition)) +
  geom_point(size = 3) +
  geom_text_repel(aes(label = sample),
                  size = 3, show.legend = FALSE,
                  seed = 123) +
  scale_color_manual(values = c("blue", "red")) +
  scale_x_continuous(expand = expansion(mult = 0.2)) +
  scale_y_continuous(expand = expansion(mult = 0.2)) +
  theme_bw() +
  labs(title = "PC1 vs PC2")
```

![](class16_extra_files/figure-commonmark/unnamed-chunk-6-1.png)

### PC1 vs PC3

``` r
ggplot(pca.df, aes(PC1, PC3, color = condition)) +
  geom_point(size = 3) +
  geom_text_repel(aes(label = sample),
                  size = 3, show.legend = FALSE,
                  seed = 123) +
  scale_color_manual(values = c("blue", "red")) +
  scale_x_continuous(expand = expansion(mult = 0.2)) +
  scale_y_continuous(expand = expansion(mult = 0.2)) +
  theme_bw() +
  labs(title = "PC1 vs PC3")
```

![](class16_extra_files/figure-commonmark/unnamed-chunk-7-1.png)

### PC2 vs PC3

``` r
ggplot(pca.df, aes(PC2, PC3, color = condition)) +
  geom_point(size = 3) +
  geom_text_repel(aes(label = sample),
                  size = 3, show.legend = FALSE,
                  seed = 123) +
  scale_color_manual(values = c("blue", "red")) +
  scale_x_continuous(expand = expansion(mult = 0.2)) +
  scale_y_continuous(expand = expansion(mult = 0.2)) +
  theme_bw() +
  labs(title = "PC2 vs PC3")
```

![](class16_extra_files/figure-commonmark/unnamed-chunk-8-1.png)

## Conclusion

The PCA plots show that PC1 separates the control and treatment samples.
PC2 separates the two control samples, while PC3 separates the two
treatment samples. This suggests differences in transcript expression
between the control and treatment groups.
