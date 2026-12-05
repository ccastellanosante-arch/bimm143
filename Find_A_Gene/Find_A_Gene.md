# Find_A_Gene
Crystal Ante

- [Multiple Sequence Alignment](#multiple-sequence-alignment)
- [Phylogenetic Tree](#phylogenetic-tree)
- [Sequence Identity Heatmap](#sequence-identity-heatmap)
- [Protein Structure Search](#protein-structure-search)
- [AlphaFold Structure and Residue
  Conservation](#alphafold-structure-and-residue-conservation)
- [Binding Pockets and Druggability](#binding-pockets-and-druggability)
- [References](#references)

## Multiple Sequence Alignment

**Q5. Generate a multiple sequence alignment with your novel protein,
your original query protein, and other members of this protein family
from different species.**

``` r
library(bio3d)

novel <- paste0(
  "MDGGALLFKQPIPFITEMEGTVNGQTFTVKGRGQGDATQGTIEAKFICTS",
  "GKLPVPWPSILTTLSYGAECFAQYGVLKDFFKSCMPEGYVQERTINFEGE",
  "SCFKTRAEVTYENGSLYNRVKLTGEGFKRNGNILGQQYEYYFNPHCIYIM",
  "PDKPNGGISSRFNIVHNTVEGGHQIADHIQHNTPLNGGVAIIPEYHHLTV",
  "HTVISKDESETRDHMVLVETFTAIDCNKLYL"
)

nchar(novel)
```

    [1] 231

``` r
ids <- c(
  "P42212.1",
  "QEQ56195.1",
  "AAR85349.1",
  "XP_066936121.1",
  "AAL33916.1",
  "AAN41637.1",
  "ADI71928.1"
)

url <- paste0(
  "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?",
  "db=protein&rettype=fasta&retmode=text&id=",
  paste(ids, collapse = ",")
)

download.file(url, "GFP_sequences.fasta")

seqs <- read.fasta("GFP_sequences.fasta")

seqs$id
```

    [1] "sp|P42212.1|GFP_AEQVI" "QEQ56195.1"            "AAR85349.1"           
    [4] "XP_066936121.1"        "AAL33916.1"            "AAN41637.1"           
    [7] "ADI71928.1"           

``` r
seqs$id <- c(
  "Aequorea_victoria",
  "Aequorea_australis",
  "Phialidium_sp",
  "Clytia_hemisphaerica",
  "Aequorea_macrodactyla",
  "Aequorea_coerulescens",
  "Clytia_gregaria"
)

# Add my novel protein
write.fasta(seqs, file = "GFP_named.fasta")

cat(
  "\n>Phialella_quadrata_NOVEL\n",
  novel, "\n",
  file = "GFP_named.fasta",
  append = TRUE,
  sep = ""
)

# Read all eight sequences
all_seqs <- read.fasta("GFP_named.fasta")

all_seqs$id
```

    [1] "Aequorea_victoria"        "Aequorea_australis"      
    [3] "Phialidium_sp"            "Clytia_hemisphaerica"    
    [5] "Aequorea_macrodactyla"    "Aequorea_coerulescens"   
    [7] "Clytia_gregaria"          "Phialella_quadrata_NOVEL"

``` r
# Import Clustal Omega alignment
aln <- read.fasta("GFP_aligned.fasta")

# Check alignment dimensions
dim(aln$ali)
```

    [1]   8 244

``` r
# Remove terminal gap overhangs
nongap <- which(colSums(aln$ali == "-") == 0)

aln$ali <- aln$ali[, min(nongap):max(nongap)]

# Save trimmed alignment
write.fasta(aln, file = "GFP_trimmed.fasta")

# Display alignment with readable species names
short_names <- c(
  Aequorea_macrodactyla = "A. macrodactyla",
  Aequorea_victoria = "A. victoria",
  Aequorea_coerulescens = "A. coerulescens",
  Clytia_gregaria = "C. gregaria",
  Clytia_hemisphaerica = "C. hemisphaerica",
  Phialella_quadrata_NOVEL = "P. quadrata NEW",
  Aequorea_australis = "A. australis",
  Phialidium_sp = "Phialidium sp."
)

labels <- short_names[aln$id]

for (start in seq(1, ncol(aln$ali), by = 40)) {
  end <- min(start + 39, ncol(aln$ali))
  cat("\nPositions", start, "-", end, "\n")
  for (i in seq_len(nrow(aln$ali))) {
    cat(sprintf("%-18s %s\n", labels[i],
                paste0(aln$ali[i, start:end],
                       collapse = "")))
  }
}
```

    Positions 1 - 40 
    A. macrodactyla    MSKGEELFTGIVPVLIELDGDVHGHKFSVRGEGEGDADYG
    A. victoria        MSKGEELFTGVVPILVELDGDVNGHKFSVSGEGEGDATYG
    A. coerulescens    MSKGAELFTGVVPILIELNGDVNGHKFSVSGEGEGDATYG
    C. gregaria        LTEGAKLFEKEIPYITELEGDVEGMKFIIKGEGTGDATTG
    C. hemisphaerica   ASAGALLLKQKVPFIMELDAEVNGIRFAVRGKGTGDATTG
    P. quadrata NEW    MDGGALLFKQPIPFITEMEGTVNGQTFTVKGRGQGDATQG
    A. australis       MSYGALLFREKIPYVVEMEGDVEGMKFSVRGKGHGDANTG
    Phialidium sp.     MSSGALLFHGKIPYVVEMEGNVDGHTFSIRGKGYGDASVG

    Positions 41 - 80 
    A. macrodactyla    KLEIKFICTTGKLPVPWPTLVTTLSYGIQCFARYPEHMKM
    A. victoria        KLTLKFICTTGKLPVPWPTLVTTFSYGVQCFSRYPDHMKQ
    A. coerulescens    KLTLKFICTTGKLPVPWPTLVTTFSYGVQCFSRYPDHMKQ
    C. gregaria        TIKAKYICTTGDLPVPWATILSSLSYGVFCFAKYPRHIA-
    C. hemisphaerica   TIEAKFVCTTGELPVPWASILSTMSYGAFCFAKYPDNIK-
    P. quadrata NEW    TIEAKFICTSGKLPVPWPSILTTLSYGAECFAQYGV-LK-
    A. australis       KIEASFICTTGELPVPWSSILTTVTYGAQCFAKYPNDIK-
    Phialidium sp.     KVDAQFICTTGDVPVPWSTLVTTLTYGAQCFAKYGPELK-

    Positions 81 - 120 
    A. macrodactyla    NDFFKSAMPEGYIQERTIFFQDDGKYKTRGEVKFEGDTLV
    A. victoria        HDFFKSAMPEGYVQERTIFFKDDGNYKTRAEVKFEGDTLV
    A. coerulescens    HDFFKSAMPEGYIQERTIFFKDDGNYKSRAEVKFEGDTLV
    C. gregaria        -DFFKSTQPDGYSQDRIISFDNDGQYDVKAKVTYENGTLY
    C. hemisphaerica   -DFFKSALPDGYIQERTISFENDGAYKVRGVITYEHGSIY
    P. quadrata NEW    -DFFKSCMPEGYVQERTINFEGESCFKTRAEVTYENGSLY
    A. australis       -DYPKSAMPEGYVQERTITFENDGVYKTRAEVTYEKGSVY
    Phialidium sp.     -DFYKSCMPEGYVQERTITFEGDGVFKTRAEVTFENGSVY

    Positions 121 - 160 
    A. macrodactyla    NRIELKGMDFKEDGNILGHKLEYNFNSHNVYIMPDKANNG
    A. victoria        NRIELKGIDFKEDGNILGHKLEYNYNSHNVYIMADKQKNG
    A. coerulescens    NRIELTGTDFKEDGNILGNKMEYNYNAHNVYIMTDKAKNG
    C. gregaria        NRVTVKGTGFKSNGNILGMRVLYHSPPHAVYILPDRKNGG
    C. hemisphaerica   NRVTLKGEGFKKDGLILQKQYEFCCPNNAVYVLPDKENNG
    P. quadrata NEW    NRVKLTGEGFKRNGNILGQQYEYYFNPHCIYIMPDKPNGG
    A. australis       NRVTLNGSGFKKGGNILGKKLEFNYNPHCIYVLPDVQNNG
    Phialidium sp.     NRVKLNGQGFKKDGHVLGKNLEFNFTPHCLYIWGDQANHG

    Positions 161 - 200 
    A. macrodactyla    LKVNFKIRHNIEGGG--VQLADHYQTNVPLGDGPVLIPIN
    A. victoria        IKVNFKIRHNIEDGS--VQLADHYQQNTPIGDGPVLLPDN
    A. coerulescens    IKVNFKIRHNIEDGS--VQLADHYQQNTPIGDGPVLLPDN
    C. gregaria        MKIEYNKAFDVMGGG--HQMARHAQFNKPLGAWEEDYPLY
    C. hemisphaerica   LRVVYNKTYKLKDGG--HHLAAHEQKNIPLGGGIVDIPIY
    P. quadrata NEW    ISSRFNIVHNTVEGG--HQIADHIQHNTPLNGGVAIIPEY
    A. australis       IKCYINIVHDVIGGG--QIIAAHQQLNTPLGGGPVDIPHY
    Phialidium sp.     LKSAFKIMHEITGSKEDFIVADHTQMNTPIGGGPVHVPEY

    Positions 201 - 236 
    A. macrodactyla    HYLSTQTAISKDRNE-TRDHMVFLEFFSACGHTHGM
    A. victoria        HYLSTQSALSKDPNE-KRDHMVLLEFVTAAGITHGM
    A. coerulescens    HYLSTQSTLSKDPNE-KRDHMIYFEFVTAAAITHGM
    C. gregaria        HHLTVWTSFGKDPDDDETDHLTIVEVIKAVDLETYR
    C. hemisphaerica   HHLHAGNIFSKDPEE-TRDHLCLVETIRAVDLETYN
    P. quadrata NEW    HHLTVHTVISKDESE-TRDHMVLVETFTAIDCNKLY
    A. australis       HHIQAHTILSKDPKE-TRDHMNVVEVFRAIDCKTAY
    Phialidium sp.     HHITYHVTLSKDVTD-HRDNMSLVETVRAVDCRKTY

I used Clustal Omega to generate a multiple sequence alignment of eight
fluorescent proteins, including my original GFP from Aequorea victoria
and my novel protein from Phialella quadrata. The original alignment
contained 244 positions, which was reduced to 236 after removing
terminal gap overhangs. The alignment shows conserved amino acids across
the proteins, supporting that my novel protein belongs to the GFP
family.

## Phylogenetic Tree

**Q6. Generate a phylogenetic tree from your multiple sequence
alignment.**

``` r
library(bio3d)

# Calculate sequence distances
identity <- seqidentity(aln)
distance <- as.dist(1 - identity)

# Generate phylogenetic tree
tree <- hclust(distance, method = "average")

plot(tree,
     main = "Phylogenetic Tree of GFP Proteins",
     xlab = "",
     ylab = "Sequence Distance",
     sub = "",
     cex = 0.8,
     hang = -1)
```

![](Find_A_Gene_files/figure-commonmark/unnamed-chunk-5-1.png)

My novel protein from Phialella quadrata clustered with the fluorescent
proteins from Aequorea australis and Phialidium sp. This suggests that
they share greater sequence similarity and supports the identification
of my novel protein as a member of the GFP family.

## Sequence Identity Heatmap

**Q7. Generate a sequence identity heatmap for your aligned protein
sequences.**

``` r
library(bio3d)
library(pheatmap)

# Calculate percent sequence identity
identity <- seqidentity(aln)
percent_identity <- identity * 100

# Generate heatmap
pheatmap(percent_identity,
         display_numbers = TRUE,
         number_format = "%.1f",
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         color = colorRampPalette(c("white", "skyblue", "steelblue"))(100),
         fontsize = 11,
         fontsize_row = 10,
         fontsize_col = 10,
         fontsize_number = 10,
         angle_col = 45,
         main = "GFP Percent Sequence Identity")
```

<img src="Find_A_Gene_files/figure-commonmark/unnamed-chunk-6-1.png"
style="width:100.0%" data-fig-align="center" />

My novel protein from Phialella quadrata shares the highest sequence
identity with Aequorea australis (61.3%), followed by Phialidium sp.
(58.3%). It shares 51.3% sequence identity with my original query
protein from Aequorea victoria. These results are consistent with my
phylogenetic tree and further support that my novel protein belongs to
the GFP family.

## Protein Structure Search

**Q8. Search the Protein Data Bank for the three most similar unique
protein structures and provide their annotation details.**

I used NCBI BLASTp with the PDB database to identify structures similar
to my novel GFP protein.

| PDB ID | Source organism        | E-value | Identity | Method              | Resolution |
|--------|------------------------|---------|----------|---------------------|------------|
| 6S67   | Aequorea australis     | 4e-100  | 60.17%   | X-ray diffraction   | 2.47 Å     |
| 4HE4   | Phialidium sp. SL-2003 | 4e-95   | 56.09%   | X-ray diffraction   | 2.05 Å     |
| 8RL9   | Aequorea victoria      | 2e-85   | 52.21%   | Electron microscopy | 3.22 Å     |

The closest structural match to my novel protein was 6S67, with 60.17%
sequence identity and 100% query coverage. These results support that my
novel protein belongs to the GFP family. The third hit, 8RL9, contains
GFP as part of a larger protein complex.

Structure annotations were obtained from RCSB PDB:
https://www.rcsb.org/structure/6S67

https://www.rcsb.org/structure/4HE4

https://www.rcsb.org/structure/8RL9

## AlphaFold Structure and Residue Conservation

**Q9. Generate a structural figure of the novel protein with conserved
residues highlighted.**

``` r
# Read the original A3M file
lines <- readLines("Phialella_GFP_957cb.a3m",
                   warn = FALSE)

# Extract protein sequences
lines <- lines[nzchar(lines) & !startsWith(lines, "#")]
groups <- cumsum(startsWith(lines, ">"))

seqs_clean <- tapply(lines[!startsWith(lines, ">")],
                     groups[!startsWith(lines, ">")],
                     paste0, collapse = "")

# Remove insertion characters
seqs_clean <- gsub("[a-z.]", "", seqs_clean)

# Verify equal sequence lengths
stopifnot(all(nchar(seqs_clean) == 231))

# Create alignment matrix
msa_clean <- do.call(rbind, strsplit(seqs_clean, ""))

# Verify query sequence
stopifnot(paste0(msa_clean[1, ], collapse = "") == novel)

# Calculate residue conservation
conservation <- colMeans(
  sweep(msa_clean, 2, msa_clean[1, ], "==")
)

# Identify highly conserved residues
conserved <- which(conservation >= 0.85)

conserved
```

    [1] 54 67 86 88 93

``` r
length(conserved)
```

    [1] 5

<img src="GFP_Q9.png" style="width:80.0%" data-fig-align="center"
alt="AlphaFold predicted structure of novel GFP colored by pLDDT confidence scores, with conserved residues highlighted in spacefill." />

Using AlphaFold, I predicted the structure of my novel GFP from
Phialella quadrata. Most of the protein is dark blue, indicating very
high prediction confidence. Using an 85% conservation cutoff, I
identified five conserved residues at positions 54, 67, 86, 88, and 93,
which are highlighted in spacefill. The predicted beta-barrel structure
further supports that my novel protein belongs to the GFP family.

## Binding Pockets and Druggability

**Q10(i). Predict and locate potential small molecule binding sites
using CASTpFold. Provide an image of the largest predicted pocket’s
negative volume, along with its area and volume.**

I used CASTpFold to identify potential small molecule binding sites in
my AlphaFold predicted structure of GFP from *Phialella quadrata*. The
largest predicted pocket was Pocket 1, with a solvent-accessible area of
82.750 Å² and a volume of 64.669 Å³.

<img src="GFP_Q10.png" style="width:80.0%" data-fig-align="center"
alt="Largest predicted binding pocket of the novel GFP protein, with the negative volume displayed in red using CASTpFold." />

**Q10(ii). Search ChEMBL for similar protein targets.**

I searched ChEMBL using the amino acid sequence of my novel protein from
*Phialella quadrata*. The search returned eight potential targets, but
none were statistically significant. The top hit was CHEMBL6067268, with
46.2% sequence identity and an E-value of 4.0. Therefore, I did not
identify any reliable matches to known drug targets. Relevant
target-associated assays and ligand efficiency data were not identified
as of November 28, 2026.

<img src="GFP_ChEMBL.png" style="width:100.0%" data-fig-align="center"
alt="ChEMBL sequence search results showing the top matches and eight total records." />

**Q10(iii). Briefly discuss the druggability of your novel protein.**

My novel GFP from *Phialella quadrata* has limited potential as a drug
target. CASTpFold identified a binding pocket with a volume of 64.669
Å³, suggesting possible small molecule interactions. However, my ChEMBL
search identified no statistically significant matches to known drug
targets. None of the five highly conserved residues overlapped with the
13 residues associated with Pocket 1, providing limited evidence of
binding-site conservation at the 85% cutoff. GFP may be more useful for
biological imaging and drug screening than as a direct therapeutic
target (Tsien, 1998).

## References

Tsien, R. Y. (1998). The green fluorescent protein. *Annual Review of
Biochemistry, 67*, 509–544.
https://doi.org/10.1146/annurev.biochem.67.1.509
