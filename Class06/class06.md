# Class 6:R functions
Crystal Ante

- [Background](#background)
- [A first function](#a-first-function)

## Background

All functions in R have at least 3 things:

- a *name* (we pick that and use it to call the function)
- input *arguments* (one or more coma seperated inputs that go inside
  brackets when we call the function)
- the *body* (the lines of R code that do the work of the function)

## A first function

Here we will create a function `add()` to add numbers together.

> **Q1a.** Your first version of the function should add two input
> numbers together. For example, add(4, 7) should return 11. \[1 pt\]

``` r
add <- function(x,y=0){x+y}
```

Let’s test our new function

``` r
add(4,7)
```

    [1] 11

How about:

``` r
add(10)
```

    [1] 10

``` r
add(10,10)
```

    [1] 20

``` r
add <- function(x,y=0,z=0){x+y+z}
```

> **Q1b.** For you second version, adapt your first function so it can
> take a single input vector or two inputs as before. For example,
> add(4, 7) and add( c(4,7,10) ). \[1 pt\]

``` r
add <- function(x, y=0){
  sum(x+y)
}
```

``` r
add(c(4,7,10))
```

    [1] 21

> **Q1c.** any number of inputs that the user provides. For example,
> add(1, 2, 3, -4) should return 2. Hint: explore the … (dots) argument
> or the base R function sum(). \[2 pts\]

``` r
add <- function(...) {
  sum(...)
}
add(1, 2, 3, -4)
```

    [1] 2

For Homework!

Write a function `generate_dna()` that returns a random DNA sequence of
a length specified by the user.

> **Q2a.**Your first version should return a multi-element vector of
> single character nucleotides. For example `generate_dna(6)` might
> return “A”, “T”, “T”, “G”, “A”, “C”. \[1 pt\]

Useful base R functions that you may (or may not) find useful for this
lab include: `sample()`, `paste()`, `paste0()`, `if()`, `for()`,
`sapply()`, `nchar()`, and `cat()`.

The `sample()` function looks useful. there are two **required
arguments** (i.e. inputs I must give that don’t have default value)

``` r
sample(x=1:10, size=4)
```

    [1]  7  6  9 10

We can use this “A” “C” “G” and “T” as input x to make random nucleotide
sequences:

``` r
sample(x=c ("A", "G", "C", "T"), size=15,replace=TRUE)
```

     [1] "G" "G" "G" "C" "T" "T" "A" "G" "A" "T" "C" "A" "A" "T" "T"

Cool! We have a working snipet of code that does something useful! This
can serve as the “body” of our first `generate_dna` function.

``` r
generate_dna <- function(len){
  sample(x=c("A", "G", "C", "T"),size=len,replace=TRUE)
}
```

``` r
generate_dna(6)
```

    [1] "A" "A" "T" "T" "G" "A"

> **Q2b.** Your second version should optionally be able to return
> either a multi-element vector of single character nucleotides (as
> before) or a single character string (not a vector of single letters
> but a singe vector of multiple letters). For example “AAGGCTG”. \[1
> pt\]

The function `paste()`, `paste0()`, and `if()` might be useful here…

``` r
paste(c("A", "C", "A"), collapse = "")
```

    [1] "ACA"

``` r
flag <- FALSE
if(flag){
  cat("Look at me! We are in here")
} else {
  cat("Noooooooo!")
}
```

    Noooooooo!

Let’s combine these two things into our new improved function:

``` r
generate_dna <- function(len, collapse=FALSE){
 
  # Multi-element nucleotide vector
  s <-  sample(x=c("A", "C", "G", "T"),size=len,replace=TRUE)
 if(collapse) {
 # make a single element vector 
s <-paste(s, collapse = "")
   # cat("You picked TRUE!!!")
 }
  return(s)
}
```

``` r
generate_dna(6,collapse=F)
```

    [1] "G" "T" "T" "G" "A" "T"

``` r
generate_dna(6,collapse=T)
```

    [1] "GTGCAC"

``` r
generate_dna(6)
```

    [1] "T" "C" "A" "A" "T" "A"

> **Q2c.** Finally, create a final version of your function that prints
> out a FASTA format sequence with an id line indicating the sequence
> length.

``` r
len <- 90
paste(">length",len, sep="")
```

    [1] ">length90"

``` r
generate_dna <- function(len, fasta=FALSE){
 
  # Multi-element nucleotide vector
  s <-  sample(x=c("A", "C", "G", "T"),size=len,replace=TRUE)
 if(fasta) {
   id <- paste(">length",len, sep="")
 # make a single element vector 
s <-paste(s, collapse = "")

## Add a FASTA >id line
   id <- paste(">length",len,sep="")
  s <- paste(id,s, sep="\n")
  cat(s)
 }
  return(s)
}
```

``` r
x <- generate_dna(10, fasta=T)
```

    >length10
    CTACCCTGTT

> **Q3** Write a function `generate_protein()` that returns a random
> peptide/protein sequence of a length specified by the user. For
> example `generate_protein(6)` might return “WQRTAG”.

``` r
generate_protein <- function(len, fasta=FALSE) {
  ## From page 1 of lab-sheet
aa <- c("A", "R", "N", "D", "C", "E", "Q", "G", "H", "I", "L", "K", "M", "F", "P", "S","T", "W", "Y", "V")

# Multi-element amino acid vector
  s <-  sample(x=aa,size=len,replace=TRUE)
 if(fasta) {
   id <- paste(">length",len, sep="")
 # make a single element vector 
s <-paste(s, collapse = "")

## Add a FASTA >id line
   id <- paste(">length",len,sep="")
  s <- paste(id,s,"\n",sep="\n")
  cat(s)
 }
  return(s)
}
```

``` r
generate_protein(6)
```

    [1] "P" "P" "C" "Y" "P" "Y"

> **Q4.** Adapt and use your `generate_protein()` function to generate a
> series of random protein sequences ranging from 6 to 13 amino acids in
> length (one sequence per length). Take advantage of the base R
> function `for()` or `sapply()` so that you do not have to call
> `generate_protein()` eight times by hand.

``` r
x <- generate_protein(6,fasta=T)
```

    >length6
    IGENCM

``` r
x <- generate_protein(7,fasta=T)
```

    >length7
    FSYPDWM

``` r
x <- generate_protein(8,fasta=T)
```

    >length8
    EYHPQCQK

``` r
x <- generate_protein(9,fasta=T)
```

    >length9
    EYDIFFNHN

``` r
x <- generate_protein(10,fasta=T)
```

    >length10
    AWENCRNMVA

``` r
x <- generate_protein(11,fasta=T)
```

    >length11
    ECVTWTVNAPG

We can do this with a `for()` loop:

``` r
for(i in 1:10){
  cat(i,"\n")
}
```

    1 
    2 
    3 
    4 
    5 
    6 
    7 
    8 
    9 
    10 

``` r
for(len in 6:13){
  #cat("length=", len, "\n")
  x <- generate_protein(len,fasta=T)
}
```

    >length6
    FEKFCH

    >length7
    RLNQDWH

    >length8
    DYIYMHLM

    >length9
    YCDGMQRVA

    >length10
    RSWKCNHVTM

    >length11
    KDVEMQFNSQT

    >length12
    LFCMFHVHTNIL

    >length13
    QTISKLCNFDSLR

``` r
sapply(3:13, generate_protein,fasta=T)
```

    >length3
    ATH

    >length4
    GPRQ

    >length5
    GLMHK

    >length6
    AMWEVT

    >length7
    EHWEIGN

    >length8
    PGHHFTWI

    >length9
    QWCAPTCTA

    >length10
    AQPTVFSELH

    >length11
    WRMRWADKTLG

    >length12
    NTSQREQTMIPT

    >length13
    YKDIMMPDVYDTD

     [1] ">length3\nATH\n\n"            ">length4\nGPRQ\n\n"          
     [3] ">length5\nGLMHK\n\n"          ">length6\nAMWEVT\n\n"        
     [5] ">length7\nEHWEIGN\n\n"        ">length8\nPGHHFTWI\n\n"      
     [7] ">length9\nQWCAPTCTA\n\n"      ">length10\nAQPTVFSELH\n\n"   
     [9] ">length11\nWRMRWADKTLG\n\n"   ">length12\nNTSQREQTMIPT\n\n" 
    [11] ">length13\nYKDIMMPDVYDTD\n\n"

> **Q5** Take your FASTA-formatted peptides from Q4 and run them as a
> single BLASTp search against the Non-redundant protein sequences (nr)
> database at https://blast.ncbi.nlm.nih.gov/.

| Length (aa) | Best hit % identity | Best hit % coverage | Unique? (Y/N) |
|-------------|---------------------|---------------------|---------------|
| 6           | 100%                | 100%                | N             |
| 7           | 100%                | 100%                | N             |
| 8           | 100%                | 100%                | N             |
| 9           | 87.50%              | 89%                 | Y             |
| 10          | 80%                 | 100%                | Y             |
| 11          | 90%                 | 91%                 | Y             |
| 12          | 83.33%              | 92%                 | Y             |
| 13          | 76.92%              | 100%                | Y             |

> **Q5a** At which sequence length do your randomly generated peptides
> start to look “unique in nature” (i.e. no 100% coverage + 100%
> identity hit)? \[1 pt\]

> **Q5a Answer:** The peptides start to look unique in nature at a
> length of 9 amino acids, because lengths 6–8 had 100% identity and
> 100% query coverage, while length 9 did not.

> **Q5b** Speculate why very short random peptides are almost always
> found in nr, while longer ones typically are not. Your answer should
> refer both to the size of the sequence space (20𝐿 for a peptide of
> length 𝐿) and to the size of the known protein universe. \[1 pt\]

> **Q5b Answer** Shorter peptides are more likely to be found in the nr
> database because there are fewer possible sequences with (20L). As the
> peptide gets longer, the number of possible sequences increases a lot,
> making it less likely to find an exact match. Also, the known protein
> universe only contains some of the possible sequences, so longer
> peptides are more likely to be unique.

> **Q6** In 3–6 sentences total and using your Q5 data and the reasoning
> from Q5b, what do you think this minimum length is and why might it be
> a bad design choice for the immune system to present very short
> peptides? \[3 pt\]

> **Q6 Answer:** Based on my results, I think peptides start to look
> unique at around 9 amino acids, because that was the first length that
> did not have 100% identity and 100% query coverage. Very short
> peptides can match many different proteins because they have fewer
> possible sequences. This could make it harder for the immune system to
> tell which protein the peptide came from. Having longer peptides would
> make it easier to recognize specific proteins.
