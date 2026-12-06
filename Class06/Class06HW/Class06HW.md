# Class06HW
Crystal Ante

- [Introduction](#introduction)
  - [Creating a Reusable Function](#creating-a-reusable-function)
  - [Function Explanation](#function-explanation)
  - [Comparing the Protein
    Structures](#comparing-the-protein-structures)
  - [Testing the Function](#testing-the-function)

``` r
library(bio3d)
```

# Introduction

In this assignment, I am looking at three protein structures to compare
their B-factors. B-factors give information about how much atoms move or
vary in their positions. I will use the bio3d package in R to load the
protein structures, select chain A, and plot their B-factors.

> **Q1.** What type of object is returned from `read.pdb()`?

The `read.pdb()` function returns a list containing information about
the protein structure.

``` r
# Read the three protein structures
s1 <- read.pdb("4AKE")  # Kinase with drug
```

      Note: Accessing on-line PDB file

``` r
s2 <- read.pdb("1AKE")  # Kinase without drug
```

      Note: Accessing on-line PDB file
       PDB has ALT records, taking A only, rm.alt=TRUE

``` r
s3 <- read.pdb("1E4Y")  # Kinase with drug
```

      Note: Accessing on-line PDB file

> **Q2.** What does the `trim.pdb()` function do?

The `trim.pdb()` function selects specific parts of a protein structure.
Here, it selects chain A and alpha-carbon (`CA`) atoms.

``` r
# Keep chain A and alpha-carbon atoms
s1.chainA <- trim.pdb(s1, chain = "A", elety = "CA")
s2.chainA <- trim.pdb(s2, chain = "A", elety = "CA")
s3.chainA <- trim.pdb(s3, chain = "A", elety = "CA")
```

``` r
# Extract B-factors from each protein structure
s1.b <- s1.chainA$atom$b
s2.b <- s2.chainA$atom$b
s3.b <- s3.chainA$atom$b
```

> **Q3.** What input parameter turns off the marginal black and grey
> rectangles, and what do they represent?

Setting `sse = NULL` in `plotb3()` turns off the secondary-structure
rectangles. They represent the protein’s secondary structure, such as
alpha helices and beta sheets.

``` r
# Plot B-factors for each protein
plotb3(s1.b, sse = s1.chainA, typ = "l", ylab = "B-factor")
```

![](Class06HW_files/figure-commonmark/unnamed-chunk-5-1.png)

``` r
plotb3(s2.b, sse = s2.chainA, typ = "l", ylab = "B-factor")
```

![](Class06HW_files/figure-commonmark/unnamed-chunk-5-2.png)

``` r
plotb3(s3.b, sse = s3.chainA, typ = "l", ylab = "B-factor")
```

![](Class06HW_files/figure-commonmark/unnamed-chunk-5-3.png)

> **Q4.** What would be a better plot to compare across the different
> proteins?

A dendrogram can help compare the similarity of the proteins’ B-factor
trends.

> **Q5.** Which proteins are more similar to each other in their
> B-factor trends? How could you quantify this?

The proteins 1AKE and 1E4Y have more similar B-factor trends because
they cluster together first in the dendrogram. I used `dist()` to
calculate the differences and `hclust()` to group the proteins based on
their similarities.

``` r
hc <- hclust(dist(rbind(s1.b, s2.b, s3.b)))
plot(hc, sub = "", xlab = "")
```

![](Class06HW_files/figure-commonmark/unnamed-chunk-6-1.png)

## Creating a Reusable Function

> I am turning the repeated steps into a function so I can analyze
> different protein structures without having to write the same code
> multiple times.

``` r
# Input: a PDB ID. Selects chain A alpha-carbon atoms and plots their B-factors.
# Output: a B-factor plot for the specified protein.
plot_protein_bfactor <- function(pdb_id) {

  # Read the protein structure
  protein <- read.pdb(pdb_id)

  # Select chain A and alpha-carbon atoms
  protein_chainA <- trim.pdb(protein, chain = "A", elety = "CA")

  # Extract B-factors
  b_factors <- protein_chainA$atom$b

  # Plot the B-factors
  plotb3(b_factors, sse = protein_chainA, typ = "l",
         ylab = "B-factor", main = pdb_id)
}
```

## Function Explanation

> The `plot_protein_bfactor()` function takes a PDB ID as input, selects
> chain A and its alpha-carbon atoms, and plots their B-factors. It can
> be used with different protein structures, such as “4AKE”, “1AKE”, and
> “1E4Y”, without repeating the code.

## Comparing the Protein Structures

> Comparing the B-factor plots shows how the three protein structures
> differ in atomic flexibility.

## Testing the Function

I tested the function using three protein structures to make sure it
works with different PDB IDs.

``` r
# Test with the kinase with drug
plot_protein_bfactor("4AKE")
```

      Note: Accessing on-line PDB file

![](Class06HW_files/figure-commonmark/unnamed-chunk-8-1.png)

``` r
# Test with the kinase without drug
plot_protein_bfactor("1AKE")
```

      Note: Accessing on-line PDB file

       PDB has ALT records, taking A only, rm.alt=TRUE

![](Class06HW_files/figure-commonmark/unnamed-chunk-8-2.png)

``` r
# Test with the other kinase structure
plot_protein_bfactor("1E4Y")
```

      Note: Accessing on-line PDB file

![](Class06HW_files/figure-commonmark/unnamed-chunk-8-3.png)
