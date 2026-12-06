# Class08
Crystal Ante

- [Background](#background)
- [Data Import](#data-import)
- [Exploratory Analysis](#exploratory-analysis)
- [Principal Component Analysis](#principal-component-analysis)
- [3. Principal Component Analysis Performing
  PCA](#3-principal-component-analysis-performing-pca)
- [Interpreting PCA results](#interpreting-pca-results)
- [Variance Explained](#variance-explained)
- [Communicating PCA results](#communicating-pca-results)
- [4. Hierarchical clustering](#4-hierarchical-clustering)
  - [Selecting Number of Clusters](#selecting-number-of-clusters)
  - [Using different methods](#using-different-methods)
- [5. Combining Methods](#5-combining-methods)
  - [Clustering on PCA Results](#clustering-on-pca-results)
- [6. Sensitivity/Specificity](#6-sensitivityspecificity)
  - [Prediction](#prediction)
- [8. Summary](#8-summary)

## Background

The goal of this mini-project is for you to explore a complete analysis
using the unsupervised learning techniques covered in class.

Today we will analyze a biopsy data-set from frine needle aspiration
(FNA) of breast mass.

## Data Import

The data is made avaliable as a CSV file for download. We can read this
with the `read.csv()` function:

``` r
wisc.df <- read.csv("WisconsinCancer.csv", row.names = 1)

head(wisc.df)
```

             diagnosis radius_mean texture_mean perimeter_mean area_mean
    842302           M       17.99        10.38         122.80    1001.0
    842517           M       20.57        17.77         132.90    1326.0
    84300903         M       19.69        21.25         130.00    1203.0
    84348301         M       11.42        20.38          77.58     386.1
    84358402         M       20.29        14.34         135.10    1297.0
    843786           M       12.45        15.70          82.57     477.1
             smoothness_mean compactness_mean concavity_mean concave.points_mean
    842302           0.11840          0.27760         0.3001             0.14710
    842517           0.08474          0.07864         0.0869             0.07017
    84300903         0.10960          0.15990         0.1974             0.12790
    84348301         0.14250          0.28390         0.2414             0.10520
    84358402         0.10030          0.13280         0.1980             0.10430
    843786           0.12780          0.17000         0.1578             0.08089
             symmetry_mean fractal_dimension_mean radius_se texture_se perimeter_se
    842302          0.2419                0.07871    1.0950     0.9053        8.589
    842517          0.1812                0.05667    0.5435     0.7339        3.398
    84300903        0.2069                0.05999    0.7456     0.7869        4.585
    84348301        0.2597                0.09744    0.4956     1.1560        3.445
    84358402        0.1809                0.05883    0.7572     0.7813        5.438
    843786          0.2087                0.07613    0.3345     0.8902        2.217
             area_se smoothness_se compactness_se concavity_se concave.points_se
    842302    153.40      0.006399        0.04904      0.05373           0.01587
    842517     74.08      0.005225        0.01308      0.01860           0.01340
    84300903   94.03      0.006150        0.04006      0.03832           0.02058
    84348301   27.23      0.009110        0.07458      0.05661           0.01867
    84358402   94.44      0.011490        0.02461      0.05688           0.01885
    843786     27.19      0.007510        0.03345      0.03672           0.01137
             symmetry_se fractal_dimension_se radius_worst texture_worst
    842302       0.03003             0.006193        25.38         17.33
    842517       0.01389             0.003532        24.99         23.41
    84300903     0.02250             0.004571        23.57         25.53
    84348301     0.05963             0.009208        14.91         26.50
    84358402     0.01756             0.005115        22.54         16.67
    843786       0.02165             0.005082        15.47         23.75
             perimeter_worst area_worst smoothness_worst compactness_worst
    842302            184.60     2019.0           0.1622            0.6656
    842517            158.80     1956.0           0.1238            0.1866
    84300903          152.50     1709.0           0.1444            0.4245
    84348301           98.87      567.7           0.2098            0.8663
    84358402          152.20     1575.0           0.1374            0.2050
    843786            103.40      741.6           0.1791            0.5249
             concavity_worst concave.points_worst symmetry_worst
    842302            0.7119               0.2654         0.4601
    842517            0.2416               0.1860         0.2750
    84300903          0.4504               0.2430         0.3613
    84348301          0.6869               0.2575         0.6638
    84358402          0.4000               0.1625         0.2364
    843786            0.5355               0.1741         0.3985
             fractal_dimension_worst
    842302                   0.11890
    842517                   0.08902
    84300903                 0.08758
    84348301                 0.17300
    84358402                 0.07678
    843786                   0.12440

Save the expert “diagnosis” for use later when we have our results from
PCA etc.and remove this first column from the data we actually use for
our analysis `wisc.data`.

``` r
diagnosis <- wisc.df$diagnosis
wisc.data <- wisc.df[,-1]
head(wisc.data,3)
```

             radius_mean texture_mean perimeter_mean area_mean smoothness_mean
    842302         17.99        10.38          122.8      1001         0.11840
    842517         20.57        17.77          132.9      1326         0.08474
    84300903       19.69        21.25          130.0      1203         0.10960
             compactness_mean concavity_mean concave.points_mean symmetry_mean
    842302            0.27760         0.3001             0.14710        0.2419
    842517            0.07864         0.0869             0.07017        0.1812
    84300903          0.15990         0.1974             0.12790        0.2069
             fractal_dimension_mean radius_se texture_se perimeter_se area_se
    842302                  0.07871    1.0950     0.9053        8.589  153.40
    842517                  0.05667    0.5435     0.7339        3.398   74.08
    84300903                0.05999    0.7456     0.7869        4.585   94.03
             smoothness_se compactness_se concavity_se concave.points_se
    842302        0.006399        0.04904      0.05373           0.01587
    842517        0.005225        0.01308      0.01860           0.01340
    84300903      0.006150        0.04006      0.03832           0.02058
             symmetry_se fractal_dimension_se radius_worst texture_worst
    842302       0.03003             0.006193        25.38         17.33
    842517       0.01389             0.003532        24.99         23.41
    84300903     0.02250             0.004571        23.57         25.53
             perimeter_worst area_worst smoothness_worst compactness_worst
    842302             184.6       2019           0.1622            0.6656
    842517             158.8       1956           0.1238            0.1866
    84300903           152.5       1709           0.1444            0.4245
             concavity_worst concave.points_worst symmetry_worst
    842302            0.7119               0.2654         0.4601
    842517            0.2416               0.1860         0.2750
    84300903          0.4504               0.2430         0.3613
             fractal_dimension_worst
    842302                   0.11890
    842517                   0.08902
    84300903                 0.08758

## Exploratory Analysis

> **Q1.** How many observations are in this dataset?

``` r
NROW(diagnosis)
```

    [1] 569

There are 569 observations.

> **Q2.** How many of the observations have a malignant diagnosis? There
> are 212 observations with a malignant diagnosis.

``` r
sum(wisc.df$diagnosis == "M")
```

    [1] 212

``` r
table(wisc.df$diagnosis)
```

      B   M 
    357 212 

> **Q3.** How many variables/features in the data are suffixed with
> \_mean?

10

``` r
colnames(wisc.data)
```

     [1] "radius_mean"             "texture_mean"           
     [3] "perimeter_mean"          "area_mean"              
     [5] "smoothness_mean"         "compactness_mean"       
     [7] "concavity_mean"          "concave.points_mean"    
     [9] "symmetry_mean"           "fractal_dimension_mean" 
    [11] "radius_se"               "texture_se"             
    [13] "perimeter_se"            "area_se"                
    [15] "smoothness_se"           "compactness_se"         
    [17] "concavity_se"            "concave.points_se"      
    [19] "symmetry_se"             "fractal_dimension_se"   
    [21] "radius_worst"            "texture_worst"          
    [23] "perimeter_worst"         "area_worst"             
    [25] "smoothness_worst"        "compactness_worst"      
    [27] "concavity_worst"         "concave.points_worst"   
    [29] "symmetry_worst"          "fractal_dimension_worst"

``` r
length(grep("_mean$", colnames(wisc.data)))
```

    [1] 10

## Principal Component Analysis

Before we do any analysis like PCA we most likely want to “scale” our
data so certain columns with large ranges of values donot dominate just
because of their units. We set `scale=TRUE`

``` r
wisc.pr <- prcomp(wisc.data, scale=TRUE)
```

Summary of results - i.e. how well are our PCs doing in terms of
variance they capture?

``` r
summary(wisc.pr)
```

    Importance of components:
                              PC1    PC2     PC3     PC4     PC5     PC6     PC7
    Standard deviation     3.6444 2.3857 1.67867 1.40735 1.28403 1.09880 0.82172
    Proportion of Variance 0.4427 0.1897 0.09393 0.06602 0.05496 0.04025 0.02251
    Cumulative Proportion  0.4427 0.6324 0.72636 0.79239 0.84734 0.88759 0.91010
                               PC8    PC9    PC10   PC11    PC12    PC13    PC14
    Standard deviation     0.69037 0.6457 0.59219 0.5421 0.51104 0.49128 0.39624
    Proportion of Variance 0.01589 0.0139 0.01169 0.0098 0.00871 0.00805 0.00523
    Cumulative Proportion  0.92598 0.9399 0.95157 0.9614 0.97007 0.97812 0.98335
                              PC15    PC16    PC17    PC18    PC19    PC20   PC21
    Standard deviation     0.30681 0.28260 0.24372 0.22939 0.22244 0.17652 0.1731
    Proportion of Variance 0.00314 0.00266 0.00198 0.00175 0.00165 0.00104 0.0010
    Cumulative Proportion  0.98649 0.98915 0.99113 0.99288 0.99453 0.99557 0.9966
                              PC22    PC23   PC24    PC25    PC26    PC27    PC28
    Standard deviation     0.16565 0.15602 0.1344 0.12442 0.09043 0.08307 0.03987
    Proportion of Variance 0.00091 0.00081 0.0006 0.00052 0.00027 0.00023 0.00005
    Cumulative Proportion  0.99749 0.99830 0.9989 0.99942 0.99969 0.99992 0.99997
                              PC29    PC30
    Standard deviation     0.02736 0.01153
    Proportion of Variance 0.00002 0.00000
    Cumulative Proportion  1.00000 1.00000

``` r
library(ggplot2)

ggplot(wisc.pr$x)+
  aes(PC1, PC2, col=as.factor(diagnosis))+
  geom_point()
```

![](Class08_files/figure-commonmark/unnamed-chunk-9-1.png)

> **Q4.** From your results, what proportion of the original variance is
> captured by the first principal component (PC1)?

PC1 explains 44.27% of the total variance in the dataset.

``` r
summary(wisc.pr)$importance[2, 1]
```

    [1] 0.44272

## 3. Principal Component Analysis Performing PCA

> **Q5.** How many principal components (PCs) are required to describe
> at least 70% of the original variance in the data?

The first 3 principal components explain at least 70% of the total
variance.

``` r
which(summary(wisc.pr)$importance[3, ] >= 0.70)[1]
```

    PC3 
      3 

> **Q6.** How many principal components (PCs) are required to describe
> at least 90% of the original variance in the data?

The first 7 principal components explain at least 90% of the total
variance.

``` r
which(summary(wisc.pr)$importance[3, ] >= 0.90)[1]
```

    PC7 
      7 

## Interpreting PCA results

> **Q7.** What stands out to you about this plot? Is it easy or
> difficult to understand? Why?

``` r
biplot(wisc.pr)
```

![](Class08_files/figure-commonmark/unnamed-chunk-13-1.png)

The plot is pretty difficult to understand because there are so many
labels overlapping each other. It makes it hard to see any clear
patterns or differences between the samples.

``` r
ggplot(wisc.pr$x) +

  aes(PC1, PC3, col = diagnosis) +

  geom_point()
```

![](Class08_files/figure-commonmark/unnamed-chunk-14-1.png)

Both plots show some separation between benign and malignant samples,
but there is still some overlap. PC1 seems to help separate the two
groups the most.

## Variance Explained

``` r
pr.var <- wisc.pr$sdev^2

head(pr.var)
```

    [1] 13.281608  5.691355  2.817949  1.980640  1.648731  1.207357

``` r
pve <- pr.var / sum(pr.var)
```

``` r
plot(c(1, pve),

     xlab = "Principal Component",

     ylab = "Proportion of Variance Explained",

     ylim = c(0, 1),

     type = "o")
```

![](Class08_files/figure-commonmark/unnamed-chunk-17-1.png)

``` r
barplot(pve,

        ylab = "Percent of Variance Explained",

        names.arg = paste0("PC", 1:length(pve)),

        las = 2,

        axes = FALSE)

axis(2, at = pve, labels = round(pve, 2) * 100)
```

![](Class08_files/figure-commonmark/unnamed-chunk-18-1.png)

The plots show that PC1 explains the most variance, and each additional
principal component generally explains less. This helps us see which PCs
contribute the most to the data. There are no numbered questions in this
subsection, but your professor does ask you to complete these
calculations and plots.

## Communicating PCA results

> **Q9.** For the first principal component, what is the component of
> the loading vector (i.e. wisc.pr\$rotation\[,1\]) for the feature
> concave.points_mean? This tells us how much this original feature
> contributes to the first PC. Are there any features with larger
> contributions than this one?

``` r
wisc.pr$rotation["concave.points_mean", 1]
```

    [1] -0.2608538

``` r
sort(abs(wisc.pr$rotation[, 1]), decreasing = TRUE)
```

        concave.points_mean          concavity_mean    concave.points_worst 
                 0.26085376              0.25840048              0.25088597 
           compactness_mean         perimeter_worst         concavity_worst 
                 0.23928535              0.23663968              0.22876753 
               radius_worst          perimeter_mean              area_worst 
                 0.22799663              0.22753729              0.22487053 
                  area_mean             radius_mean            perimeter_se 
                 0.22099499              0.21890244              0.21132592 
          compactness_worst               radius_se                 area_se 
                 0.21009588              0.20597878              0.20286964 
          concave.points_se          compactness_se            concavity_se 
                 0.18341740              0.17039345              0.15358979 
            smoothness_mean           symmetry_mean fractal_dimension_worst 
                 0.14258969              0.13816696              0.13178394 
           smoothness_worst          symmetry_worst           texture_worst 
                 0.12795256              0.12290456              0.10446933 
               texture_mean    fractal_dimension_se  fractal_dimension_mean 
                 0.10372458              0.10256832              0.06436335 
                symmetry_se              texture_se           smoothness_se 
                 0.04249842              0.01742803              0.01453145 

The `concave.points_mean` feature has a loading of approximately 0.261
on PC1. Yes, some other features have larger absolute contributions,
including `concave.points_worst` and `perimeter_worst`.

## 4. Hierarchical clustering

In this section, we use hierarchical clustering to group breast cancer
samples based on their similarities and see whether the clusters
separate benign and malignant samples.

``` r
# Scale the data

data.scaled <- scale(wisc.data)

# Calculate distances

data.dist <- dist(data.scaled)

# Perform hierarchical clustering

wisc.hclust <- hclust(data.dist, method = "complete")
# Plot the dendrogram

plot(wisc.hclust)
```

![](Class08_files/figure-commonmark/unnamed-chunk-21-1.png)

> **Q10.** Using the plot() and abline() functions, what is the height
> at which the clustering model has 4 clusters?

``` r
plot(wisc.hclust)

abline(h = 20, col = "red", lty = 2)
```

![](Class08_files/figure-commonmark/unnamed-chunk-22-1.png)

The clustering model has 4 clusters at approximately a height of 20.

### Selecting Number of Clusters

In this section, we compare the clusters to the actual diagnoses to see
how well the model separates benign and malignant samples.

``` r
# Cut the tree into 4 clusters

wisc.hclust.clusters <- cutree(wisc.hclust, k = 4)

# Compare clusters to actual diagnoses

table(wisc.hclust.clusters, diagnosis)
```

                        diagnosis
    wisc.hclust.clusters   B   M
                       1  12 165
                       2   2   5
                       3 343  40
                       4   0   2

The results show that cluster 1 mostly contains malignant samples, while
cluster 3 mostly contains benign samples. This suggests that
hierarchical clustering can separate the two diagnoses, although there
is still some overlap.

> **Q11.** OPTIONAL: Can you find a better cluster vs diagnoses match by
> cutting into a different number of clusters between 2 and 6? How do
> you judge the quality of your result in each case?

``` r
# Compare 2 to 6 clusters

for (k in 2:6) {

  cat("\nNumber of clusters:", k, "\n")

  clusters <- cutree(wisc.hclust, k = k)

  print(table(clusters, diagnosis))

}
```

    Number of clusters: 2 
            diagnosis
    clusters   B   M
           1 357 210
           2   0   2

    Number of clusters: 3 
            diagnosis
    clusters   B   M
           1 355 205
           2   2   5
           3   0   2

    Number of clusters: 4 
            diagnosis
    clusters   B   M
           1  12 165
           2   2   5
           3 343  40
           4   0   2

    Number of clusters: 5 
            diagnosis
    clusters   B   M
           1  12 165
           2   0   5
           3 343  40
           4   2   0
           5   0   2

    Number of clusters: 6 
            diagnosis
    clusters   B   M
           1  12 165
           2   0   5
           3 331  39
           4   2   0
           5  12   1
           6   0   2

I compared the different clusters to see which one separates benign and
malignant samples better. A better match would have less mixing between
the two groups.

### Using different methods

> **Q12.** Which method gives your favorite results for the same
> data.dist dataset? Explain your reasoning.

``` r
# Try different clustering methods

wisc.hclust.single <- hclust(data.dist, method = "single")

wisc.hclust.average <- hclust(data.dist, method = "average")

wisc.hclust.ward <- hclust(data.dist, method = "ward.D2")

# Compare the methods

par(mfrow = c(2, 2))

plot(wisc.hclust, main = "Complete Linkage")

plot(wisc.hclust.single, main = "Single Linkage")

plot(wisc.hclust.average, main = "Average Linkage")

plot(wisc.hclust.ward, main = "Ward.D2 Linkage")
```

![](Class08_files/figure-commonmark/unnamed-chunk-25-1.png)

``` r
par(mfrow = c(1, 1))
```

The different methods create different clusters even though they use the
same data. Some methods group the samples more clearly than others.

## 5. Combining Methods

### Clustering on PCA Results

``` r
# Cluster using the first 7 principal components

wisc.pr.hclust <- hclust(dist(wisc.pr$x[, 1:7]),

                        method = "ward.D2")

# Plot the dendrogram

plot(wisc.pr.hclust)
```

![](Class08_files/figure-commonmark/unnamed-chunk-26-1.png)

``` r
# Divide into 2 clusters

grps <- cutree(wisc.pr.hclust, k = 2)

# Compare clusters with diagnoses

table(grps)
```

    grps
      1   2 
    216 353 

``` r
table(grps, diagnosis)
```

        diagnosis
    grps   B   M
       1  28 188
       2 329  24

``` r
# Plot clusters on PCA results

ggplot(wisc.pr$x) +

  aes(PC1, PC2, col = as.factor(grps)) +

  geom_point()
```

![](Class08_files/figure-commonmark/unnamed-chunk-26-2.png)

> **Q13.** How well does the newly created hclust model with two
> clusters separate out the two “M” and “B” diagnoses?

``` r
wisc.pr.hclust.clusters <- cutree(wisc.pr.hclust, k = 2)

table(wisc.pr.hclust.clusters, diagnosis)
```

                           diagnosis
    wisc.pr.hclust.clusters   B   M
                          1  28 188
                          2 329  24

The model separates the two groups pretty well. Most malignant samples
are in cluster 1, while most benign samples are in cluster 2. There is
still some overlap, though.

> **Q14.** How well do the hierarchical clustering models you created in
> the previous sections (i.e. without first doing PCA) do in terms of
> separating the diagnoses?

``` r
# Clustering without PCA

table(wisc.hclust.clusters, diagnosis)
```

                        diagnosis
    wisc.hclust.clusters   B   M
                       1  12 165
                       2   2   5
                       3 343  40
                       4   0   2

``` r
# Clustering with PCA

table(wisc.pr.hclust.clusters, diagnosis)
```

                           diagnosis
    wisc.pr.hclust.clusters   B   M
                          1  28 188
                          2 329  24

The clustering without PCA separates the diagnoses pretty well, but
there is still some mixing between benign and malignant samples. The
clustering with PCA seems to separate the two groups a little better.

## 6. Sensitivity/Specificity

In this section, we calculate sensitivity and specificity to see how
well our clustering models identify malignant and benign samples.

> **Q15.** OPTIONAL: Which of your analysis procedures resulted in a
> clustering model with the best specificity? How about sensitivity?

``` r
# Original hierarchical clustering (4 clusters)
original <- table(wisc.hclust.clusters, diagnosis)

# PCA hierarchical clustering (2 clusters)
pca <- table(grps, diagnosis)

# View both tables
original
```

                        diagnosis
    wisc.hclust.clusters   B   M
                       1  12 165
                       2   2   5
                       3 343  40
                       4   0   2

``` r
pca
```

        diagnosis
    grps   B   M
       1  28 188
       2 329  24

``` r
# Calculate sensitivity and specificity
# Assign each cluster to its majority diagnosis
calculate_scores <- function(tab) {
  malignant_clusters <- rownames(tab)[tab[, "M"] > tab[, "B"]]
  benign_clusters <- setdiff(rownames(tab), malignant_clusters)

  TP <- sum(tab[malignant_clusters, "M", drop = FALSE])
  FN <- sum(tab[benign_clusters, "M", drop = FALSE])
  TN <- sum(tab[benign_clusters, "B", drop = FALSE])
  FP <- sum(tab[malignant_clusters, "B", drop = FALSE])

  c(
    Sensitivity = TP / (TP + FN),
    Specificity = TN / (TN + FP)
  )
}

# Compare the results
calculate_scores(original)
```

    Sensitivity Specificity 
      0.8113208   0.9607843 

``` r
calculate_scores(pca)
```

    Sensitivity Specificity 
      0.8867925   0.9215686 

The clustering with PCA had better sensitivity at 88.7%, meaning it
identified more malignant samples. However, the original hierarchical
clustering had better specificity at 96.1%, meaning it identified more
benign samples correctly.

### Prediction

In this section, we use our PCA model to compare two new breast cancer
samples to the original data and see which patient might need follow-up.

``` r
new.samples <- read.csv("new_samples.csv", row.names = 1)

dim(new.samples)
```

    [1]  2 29

``` r
head(new.samples)
```

          texture_mean perimeter_mean area_mean smoothness_mean compactness_mean
    8.598        20.98          54.66     221.8          0.1243          0.08963
    14.25        22.15          96.42     645.7          0.1049          0.20080
          concavity_mean concave.points_mean symmetry_mean fractal_dimension_mean
    8.598         0.0300            0.009259        0.1828                0.06757
    14.25         0.2135            0.086530        0.1949                0.07292
          radius_se texture_se perimeter_se area_se smoothness_se compactness_se
    8.598    0.3582      2.067        2.493   18.39      0.011930        0.03162
    14.25    0.7036      1.268        5.373   60.78      0.009407        0.07056
          concavity_se concave.points_se symmetry_se fractal_dimension_se
    8.598      0.03000          0.009259     0.03357             0.003048
    14.25      0.06899          0.018480     0.01700             0.006113
          radius_worst texture_worst perimeter_worst area_worst smoothness_worst
    8.598        9.565         27.04           62.06      273.9           0.1639
    14.25       17.670         29.51          119.10      959.5           0.1640
          compactness_worst concavity_worst concave.points_worst symmetry_worst
    8.598            0.1698         0.09001              0.02778         0.2972
    14.25            0.6247         0.69220              0.17850         0.2844
          fractal_dimension_worst
    8.598                 0.07712
    14.25                 0.11320

``` r
# Load the new samples
new.samples <- read.csv("new_samples.csv")

# Match the columns to the original dataset
new.samples <- new.samples[, colnames(wisc.data), drop = FALSE]

# Predict using our PCA model
npc <- predict(wisc.pr, newdata = new.samples)

# View the PCA results
npc
```

               PC1       PC2        PC3        PC4       PC5        PC6        PC7
    [1,]  2.576616 -3.135913  1.3990492 -0.7631950  2.781648 -0.8150185 -0.3959098
    [2,] -4.754928 -3.009033 -0.1660946 -0.6052952 -1.140698 -1.2189945  0.8193031
                PC8       PC9       PC10      PC11      PC12      PC13     PC14
    [1,] -0.2307350 0.1029569 -0.9272861 0.3411457  0.375921 0.1610764 1.187882
    [2,] -0.3307423 0.5281896 -0.4855301 0.7173233 -1.185917 0.5893856 0.303029
              PC15       PC16        PC17        PC18        PC19       PC20
    [1,] 0.3216974 -0.1743616 -0.07875393 -0.11207028 -0.08802955 -0.2495216
    [2,] 0.1299153  0.1448061 -0.40509706  0.06565549  0.25591230 -0.4289500
               PC21       PC22       PC23       PC24        PC25         PC26
    [1,]  0.1228233 0.09358453 0.08347651  0.1223396  0.02124121  0.078884581
    [2,] -0.1224776 0.01732146 0.06316631 -0.2338618 -0.20755948 -0.009833238
                 PC27        PC28         PC29         PC30
    [1,]  0.220199544 -0.02946023 -0.015620933  0.005269029
    [2,] -0.001134152  0.09638361  0.002795349 -0.019015820

``` r
# Plot the original PCA clusters
plot(wisc.pr$x[, 1:2],
     col = grps,
     xlab = "PC1",
     ylab = "PC2",
     main = "PCA Prediction")

# Add the new patients
points(npc[, 1], npc[, 2],
       col = "blue", pch = 16, cex = 3)

# Label patients 1 and 2
text(npc[, 1], npc[, 2],
     labels = c(1, 2), col = "white")
```

![](Class08_files/figure-commonmark/unnamed-chunk-31-1.png)

> **Q16** Which of these new patients should we prioritize for follow up
> based on your results?

I would prioritize patient 2 for follow-up because their sample is
closer to the malignant group, while patient 1 is closer to the benign
group.

## 8. Summary

In this lab, we used PCA and hierarchical clustering to analyze breast
cancer cell data. We compared different clustering methods and looked at
how well they separated benign and malignant samples. We also calculated
sensitivity and specificity and used PCA to analyze two new patient
samples.
