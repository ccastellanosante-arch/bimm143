# class17
Crystal Ante

- [Population Scale Analysis](#population-scale-analysis)

## Population Scale Analysis

**Q13. Read this file into R and determine the sample size for each
genotype and their corresponding median expression levels.**

``` r
url <- "https://bioboot.github.io/bggn213_W19/class-material/rs8067378_ENSG00000172057.6.txt"

data <- read.table(url, header = TRUE)

head(data)
```

       sample geno      exp
    1 HG00367  A/G 28.96038
    2 NA20768  A/G 20.24449
    3 HG00361  A/A 31.32628
    4 HG00135  A/A 34.11169
    5 NA18870  G/G 18.25141
    6 NA11993  A/A 32.89721

``` r
# Sample size for each genotype
table(data$geno)
```

    A/A A/G G/G 
    108 233 121 

``` r
# Median expression for each genotype
tapply(data$exp, data$geno, median)
```

         A/A      A/G      G/G 
    31.24847 25.06486 20.07363 

The A/A genotype had 108 samples with a median expression of 31.25, the
A/G genotype had 233 samples with a median expression of 25.06, and the
G/G genotype had 121 samples with a median expression of 20.07.

**Q14. Generate a boxplot with a box per genotype. What can you infer
from the relative expression values between A/A and G/G? Does the SNP
affect the expression of ORMDL3?**

``` r
boxplot(exp ~ geno, data = data,
        col = c("lightblue", "lightgreen", "lightpink"),
        xlab = "Genotype",
        ylab = "Expression Level",
        main = "ORMDL3 Expression by Genotype")
```

![](class17_files/figure-commonmark/unnamed-chunk-3-1.png)

The boxplot shows that the A/A genotype has the highest expression of
ORMDL3, while the G/G genotype has the lowest expression. The A/G
genotype falls in between. This suggests that the SNP is associated with
ORMDL3 expression, with more G alleles corresponding to lower expression
levels.
