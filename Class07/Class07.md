# Class07
Crystal Ante

- [K-means Clustering](#k-means-clustering)
- [Hierarchical Clustering](#hierarchical-clustering)
- [1. PCA of UK Food Data](#1-pca-of-uk-food-data)
  - [Q2. Fixing the Row Names](#q2-fixing-the-row-names)
  - [Q3. Bar Plot](#q3-bar-plot)
  - [Q4. Stacked Bar Plot with
    ggplot2](#q4-stacked-bar-plot-with-ggplot2)
  - [Q5. Pairs Plot](#q5-pairs-plot)
  - [Q6. Heatmap](#q6-heatmap)
  - [Q7. PCA Plot](#q7-pca-plot)
  - [Q8. Customizing the PCA Plot](#q8-customizing-the-pca-plot)
  - [Scree Plot](#scree-plot)
  - [Q9. PC2 Loading Scores](#q9-pc2-loading-scores)

# K-means Clustering

``` r
set.seed(123)

temp <- c(rnorm(30, mean = -3),
          rnorm(30, mean = 3))

x_demo <- cbind(x = temp, y = rev(temp))

plot(x_demo)
```

![](Class07_files/figure-commonmark/unnamed-chunk-1-1.png)

> How many points are in each cluster, and where are the cluster
> centers?

There are 30 points in each cluster. The first cluster is centered
around (-3.05, 3.18), while the second is centered around (3.18, -3.05).
The results also show which cluster each point belongs to.

``` r
k <- kmeans(x_demo, centers = 2, nstart = 20)

k$size
```

    [1] 30 30

``` r
k$centers
```

              x         y
    1 -3.047104  3.178338
    2  3.178338 -3.047104

``` r
k$cluster
```

     [1] 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 2 2 2 2 2 2 2 2
    [39] 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2

``` r
plot(x_demo, col = k$cluster)
points(k$centers, col = "blue", pch = 15, cex = 2)
```

![](Class07_files/figure-commonmark/unnamed-chunk-3-1.png)

# Hierarchical Clustering

> How can we use hierarchical clustering to group our data?

Hierarchical clustering groups points based on their distances from each
other. We can use `hclust()` to create a dendrogram that shows how the
points are grouped.

``` r
hc <- hclust(dist(x_demo))

plot(hc)
```

![](Class07_files/figure-commonmark/unnamed-chunk-4-1.png)

``` r
groups <- cutree(hc, k = 2)

groups
```

     [1] 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 2 2 2 2 2 2 2 2
    [39] 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2

``` r
plot(x_demo, col = groups)
```

![](Class07_files/figure-commonmark/unnamed-chunk-5-1.png)

We can use `cutree()` to divide the dendrogram into two clusters. The
results show which points belong to each group, and the plot helps us
see how the points are separated.

# 1. PCA of UK Food Data

> **Q1.** How many rows and columns are in your data frame?

The data frame has 17 rows and 5 columns. I used the `dim()` function to
find this, but I could also use `nrow()` and `ncol()`.

``` r
url <- "https://tinyurl.com/UK-foods"
x <- read.csv(url)

dim(x)
```

    [1] 17  5

## Q2. Fixing the Row Names

> **Q2.** Which approach to solving the row-names problem do you prefer
> and why? Is one approach more robust under certain circumstances?

I prefer using `row.names=1` because it sets the row names when
importing the data, so I don’t have to fix them afterward. However, the
first approach might be better if I need to check the data first.

``` r
rownames(x) <- x[,1]
x <- x[,-1]

head(x)
```

                   England Wales Scotland N.Ireland
    Cheese             105   103      103        66
    Carcass_meat       245   227      242       267
    Other_meat         685   803      750       586
    Fish               147   160      122        93
    Fats_and_oils      193   235      184       209
    Sugars             156   175      147       139

``` r
dim(x)
```

    [1] 17  4

## Q3. Bar Plot

> **Q3.** Changing what optional argument in the barplot() function
> results in a stacked bar plot?

Changing `beside=TRUE` to `beside=FALSE` makes the bars stacked instead
of side by side.

``` r
barplot(as.matrix(x), beside=FALSE, col=rainbow(nrow(x)))
```

![](Class07_files/figure-commonmark/unnamed-chunk-8-1.png)

## Q4. Stacked Bar Plot with ggplot2

> **Q4.** Changing what optional argument in the ggplot() code results
> in a stacked bar plot?

Changing `position = "dodge"` to `position = "stack"` makes the bars
stacked instead of side by side.

``` r
library(tidyr)
library(ggplot2)

x_long <- x |>
  tibble::rownames_to_column("Food") |>
  pivot_longer(cols = -Food,
               names_to = "Country",
               values_to = "Consumption")

ggplot(x_long) +
  aes(x = Country, y = Consumption, fill = Food) +
  geom_col(position = "stack") +
  theme_bw()
```

![](Class07_files/figure-commonmark/unnamed-chunk-9-1.png)

## Q5. Pairs Plot

> **Q5.** Can you make sense of the code and resulting figure? What does
> it mean if a point lies on the diagonal?

The `pairs()` function compares food consumption between different
countries. If a point lies on the diagonal, it means both countries have
the same consumption amount for that food.

``` r
pairs(x, col=rainbow(nrow(x)), pch=16)
```

![](Class07_files/figure-commonmark/unnamed-chunk-10-1.png)

## Q6. Heatmap

> **Q6.** Based on the pairs and heatmap figures, which countries
> cluster together, and what does this suggest about their food
> consumption patterns? Can you easily tell the main differences between
> Northern Ireland and the other countries?

England, Wales, and Scotland cluster together, which suggests they have
similar food consumption patterns. Northern Ireland is more different,
but it’s hard to tell exactly which foods are causing these differences
just from the plots.

``` r
library(pheatmap)

pheatmap(as.matrix(x))
```

![](Class07_files/figure-commonmark/unnamed-chunk-11-1.png)

## Q7. PCA Plot

> **Q7.** Complete the code to generate a plot of PC1 vs. PC2 with
> country labels.

``` r
# Perform PCA
pca <- prcomp(t(x))
summary(pca)
```

    Importance of components:
                                PC1      PC2      PC3       PC4
    Standard deviation     324.1502 212.7478 73.87622 2.921e-14
    Proportion of Variance   0.6744   0.2905  0.03503 0.000e+00
    Cumulative Proportion    0.6744   0.9650  1.00000 1.000e+00

``` r
# Create a data frame for plotting
df <- as.data.frame(pca$x)
df$Country <- rownames(df)

# Plot PC1 vs PC2
ggplot(df) +
  aes(x = PC1, y = PC2, label = Country) +
  geom_point(size = 3) +
  geom_text(vjust = -0.5) +
  xlim(-270, 500) +
  xlab("PC1") +
  ylab("PC2") +
  theme_bw()
```

![](Class07_files/figure-commonmark/unnamed-chunk-12-1.png)

## Q8. Customizing the PCA Plot

> **Q8.** Customize the plot so that the country names match the colors
> in the UK and Ireland map.

``` r
# Assign colors to each country
country_colors <- c(
  "England" = "orange",
  "Wales" = "purple",
  "Scotland" = "steelblue",
  "N.Ireland" = "forestgreen"
)

# Plot PCA with colored country labels
ggplot(df) +
  aes(x = PC1, y = PC2, label = Country) +
  geom_point(size = 3) +
  geom_text(aes(color = Country), vjust = -0.5) +
  scale_color_manual(values = country_colors) +
  xlim(-270, 500) +
  xlab("PC1") +
  ylab("PC2") +
  theme_bw()
```

![](Class07_files/figure-commonmark/unnamed-chunk-13-1.png)

## Scree Plot

``` r
v <- round(pca$sdev^2 / sum(pca$sdev^2) * 100)
v
```

    [1] 67 29  4  0

``` r
variance_df <- data.frame(
  PC = factor(paste0("PC", 1:length(v)),
              levels = paste0("PC", 1:length(v))),
  Variance = v
)

# Create scree plot
ggplot(variance_df) +
  aes(x = PC, y = Variance) +
  geom_col(fill = "steelblue") +
  xlab("Principal Component") +
  ylab("Percent Variation") +
  theme_bw()
```

![](Class07_files/figure-commonmark/unnamed-chunk-14-1.png)

The scree plot shows that PC1 explains about 67% of the variation and
PC2 explains about 29%. Together, they explain around 96% of the
variation in food consumption.

## Q9. PC2 Loading Scores

> **Q9.** Generate a similar loadings plot for PC2. What two food groups
> feature prominently, and what does PC2 mainly tell us about?

PC2 mainly shows the differences in soft drink and fresh potato
consumption between the countries. Soft drinks have the highest positive
loading, while fresh potatoes have the strongest negative loading.

``` r
ggplot(pca$rotation) +
  aes(x = PC2,
      y = reorder(rownames(pca$rotation), PC2)) +
  geom_col(fill = "steelblue") +
  xlab("PC2 Loading Score") +
  ylab("") +
  theme_bw() +
  theme(axis.text.y = element_text(size = 9))
```

![](Class07_files/figure-commonmark/unnamed-chunk-15-1.png)
