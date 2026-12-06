# Class09
Crystal Ante

- [Background](#background)
- [The Mol-star viewer](#the-mol-star-viewer)
- [Introduction to Bio3D in R](#introduction-to-bio3d-in-r)
  - [Reading PDB file data into R](#reading-pdb-file-data-into-r)

## Background

The [PDB database](http://www.rcsb.org/) is the main repository of
biomolecular structure information. Let’s have a look at the composition
of this database.

Visit PDB and click: Analyze \> PDB Statistics \> Experimental Method \>
Summary

We can “scrape” data from this page with the **datapasta** package that
we can install from CRAN `install.packages("datapasta)`

Then “Addins \> Paste as data.frame”:

``` r
pdb <- data.frame(
    stringsAsFactors = FALSE,
         check.names = FALSE,
         `Molecular.Type.▼` = c("Protein/Oligosaccharide","Protein/NA","Protein (only)",
                                "Other","Oligosaccharide (only)",
                                "Nucleic acid (only)","Total"),
             Xray = c(10716, 9341, 184731, 178, 11, 3216, 208193),
                  EM = c(4037, 7520, 25754, 27, 1, 347, 37686),
                 NMR = c(34, 288, 12904, 35, 6, 1599, 14866),
         Integrative = c(8L, 27L, 365L, 4L, 0L, 3L, 407L),
    Multiple.methods = c(11L, 8L, 232L, 0L, 1L, 15L, 267L),
             Neutron = c(1L, 0L, 86L, 0L, 0L, 3L, 90L),
               Other = c(0L, 0L, 32L, 0L, 4L, 1L, 37L),
               Total = c(14807, 17184, 224104, 244, 23, 5184, 261546)
       ) 
pdb
```

             Molecular.Type.▼   Xray    EM   NMR Integrative Multiple.methods
    1 Protein/Oligosaccharide  10716  4037    34           8               11
    2              Protein/NA   9341  7520   288          27                8
    3          Protein (only) 184731 25754 12904         365              232
    4                   Other    178    27    35           4                0
    5  Oligosaccharide (only)     11     1     6           0                1
    6     Nucleic acid (only)   3216   347  1599           3               15
    7                   Total 208193 37686 14866         407              267
      Neutron Other  Total
    1       1     0  14807
    2       0     0  17184
    3      86    32 224104
    4       0     0    244
    5       0     4     23
    6       3     1   5184
    7      90    37 261546

> **Q1.** What percentage of structures in the PDB are solved by X-ray
> and Electron Microscopy?

X-ray crystallography accounts for approximately 79.60% of PDB
structures, while Electron Microscopy accounts for approximately 14.41%.

``` r
# Calculate percentages
xray <- pdb$Xray[7] / pdb$Total[7] * 100
em <- pdb$EM[7] / pdb$Total[7] * 100

# Display results
round(xray, 2)
```

    [1] 79.6

``` r
round(em, 2)
```

    [1] 14.41

> **Q2** What proportion of structures in the PDB are protein?

Approximately 85.68% of structures in the PDB contain only proteins.

``` r
prot.ind <- pdb$Molecular.Type == "Protein (only)"
total.ind <- pdb$Molecular.Type == "Total"

protein <- pdb$Total[prot.ind]
total <- pdb$Total[total.ind]

round(protein / total * 100, 2)
```

    [1] 85.68

> **Q3.** Skipped!

## The Mol-star viewer

This viewer is embedded into many newer bioinformatics databases
including the PDB and UniProt. The viewer is also accessible from it’s
homepage: https://molstar.org

![The HIV-Pr dimer bound to a drug molecule](1HSG.png)

HIV-Protease (or HIV-PR for short) is a critical HIV enzyme required for
virus replication . It is an Aspartal protease, which means it use ASP
amino acid residues to cleave proteins.

![HIV-1 protease showing the two catalytic ASP25 residues and bound drug
molecule](1HSG%20Asp.png)

![Molecular surface display showing the binding
site/inhibitor](1HSG_surface.png)

> **Q4.** Water molecules normally have 3 atoms. Why do we see just one
> atom per water molecule in this structure?

Only the oxygen atom is shown because the hydrogen atoms are too small
to be clearly detected in the X-ray structure.

> **Q5:** There is a critical “conserved” water molecule in the binding
> site. What residue number does this water molecule have?

The conserved water molecule in the binding site is HOH 308.

> **Q6:** Generate and save a figure showing the two distinct chains of
> HIV-protease along with the ligand.

The figure below shows both chains of HIV-protease, the bound inhibitor
indinavir, the catalytic ASP25 residues, and the conserved water
molecule HOH 308.

![HIV-1 protease showing both chains, the inhibitor, ASP25 residues, and
conserved water 308](1HSG_final.png)

> **Discussion Topic:** Can you think of a way in which indinavir, or
> even larger ligands and substrates, could enter the binding site?

The protein likely changes shape and opens its flexible flaps, allowing
individual or other larger molecules to enter the binding site. The
flaps can then close around the molecule.

## Introduction to Bio3D in R

### Reading PDB file data into R

``` r
library(bio3d)

# Read the HIV-1 protease structure
pdb <- read.pdb("1hsg")
```

      Note: Accessing on-line PDB file

``` r
# Display the PDB summary
pdb
```

     Call:  read.pdb(file = "1hsg")

       Total Models#: 1
         Total Atoms#: 1686,  XYZs#: 5058  Chains#: 2  (values: A B)

         Protein Atoms#: 1514  (residues/Calpha atoms#: 198)
         Nucleic acid Atoms#: 0  (residues/phosphate atoms#: 0)

         Non-protein/nucleic Atoms#: 172  (residues: 128)
         Non-protein/nucleic resid values: [ HOH (127), MK1 (1) ]

       Protein sequence:
          PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGIGGFIKVRQYD
          QILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNFPQITLWQRPLVTIKIGGQLKE
          ALLDTGADDTVLEEMSLPGRWKPKMIGGIGGFIKVRQYDQILIEICGHKAIGTVLVGPTP
          VNIIGRNLLTQIGCTLNF

    + attr: atom, xyz, seqres, helix, sheet,
            calpha, remark, call

**Q7: How many amino acid residues are there in this PDB object?**

There are 198 amino acid residues in total.

**Q8: Name one of the two non-protein residues.**

One non-protein residue is HOH (water).

**Q9: How many protein chains are in this structure?**

There are 2 protein chains, A and B.

``` r
# Read the HIV-1 protease structure again
hiv <- read.pdb("1hsg")
```

      Note: Accessing on-line PDB file

    Warning in get.pdb(file, path = tempdir(), verbose = FALSE):
    /var/folders/60/j3y9vn995754p697_3lwzfh00000gn/T//RtmphmdFDO/1hsg.pdb exists.
    Skipping download

``` r
# Examine the structure attributes
attributes(hiv)
```

    $names
    [1] "atom"   "xyz"    "seqres" "helix"  "sheet"  "calpha" "remark" "call"  

    $class
    [1] "pdb" "sse"

``` r
# View the atom data
head(hiv$atom)
```

      type eleno elety  alt resid chain resno insert      x      y     z o     b
    1 ATOM     1     N <NA>   PRO     A     1   <NA> 29.361 39.686 5.862 1 38.10
    2 ATOM     2    CA <NA>   PRO     A     1   <NA> 30.307 38.663 5.319 1 40.62
    3 ATOM     3     C <NA>   PRO     A     1   <NA> 29.760 38.071 4.022 1 42.64
    4 ATOM     4     O <NA>   PRO     A     1   <NA> 28.600 38.302 3.676 1 43.40
    5 ATOM     5    CB <NA>   PRO     A     1   <NA> 30.508 37.541 6.342 1 37.87
    6 ATOM     6    CG <NA>   PRO     A     1   <NA> 29.296 37.591 7.162 1 38.40
      segid elesy charge
    1  <NA>     N   <NA>
    2  <NA>     C   <NA>
    3  <NA>     C   <NA>
    4  <NA>     O   <NA>
    5  <NA>     C   <NA>
    6  <NA>     C   <NA>
