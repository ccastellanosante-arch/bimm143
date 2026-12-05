# Class10
Crystal Ante

- [1. Background](#1-background)
- [2. Importing Candy Data](#2-importing-candy-data)
  - [2.1 What is in the dataset?](#21-what-is-in-the-dataset)
  - [2.3 Exploring the dataset with
    skimr](#23-exploring-the-dataset-with-skimr)
- [3. Exploratory Analysis](#3-exploratory-analysis)
- [4. Overall Candy Rankings](#4-overall-candy-rankings)
  - [4.0.1 Time to add some useful
    color](#401-time-to-add-some-useful-color)
- [5. Taking a Look at pricepercent](#5-taking-a-look-at-pricepercent)
- [6. Exploring the Correlation
  Structure](#6-exploring-the-correlation-structure)
- [7. Principal Component Analysis](#7-principal-component-analysis)
  - [Visualizing PCA with ggplot2](#visualizing-pca-with-ggplot2)
  - [Adding Labels to the PCA Plot](#adding-labels-to-the-pca-plot)
  - [Interactive PCA Plot](#interactive-pca-plot)
  - [PCA Loadings](#pca-loadings)
- [8. Summary](#8-summary)

## 1. Background

This mini-project explores the FiveThirtyEight Halloween Candy dataset
to see which candies are the most popular and what makes them more
appealing. We will look at factors like chocolate, fruit flavors, sugar
content, and price to see how they affect candy popularity.

## 2. Importing Candy Data

``` r
candy_file <- "https://raw.githubusercontent.com/fivethirtyeight/data/master/candy-power-ranking/candy-data.csv"

candy <- read.csv(candy_file, row.names = 1)

head(candy)
```

                 chocolate fruity caramel peanutyalmondy nougat crispedricewafer
    100 Grand            1      0       1              0      0                1
    3 Musketeers         1      0       0              0      1                0
    One dime             0      0       0              0      0                0
    One quarter          0      0       0              0      0                0
    Air Heads            0      1       0              0      0                0
    Almond Joy           1      0       0              1      0                0
                 hard bar pluribus sugarpercent pricepercent winpercent
    100 Grand       0   1        0        0.732        0.860   66.97173
    3 Musketeers    0   1        0        0.604        0.511   67.60294
    One dime        0   0        0        0.011        0.116   32.26109
    One quarter     0   0        0        0.011        0.511   46.11650
    Air Heads       0   0        0        0.906        0.511   52.34146
    Almond Joy      0   1        0        0.465        0.767   50.34755

### 2.1 What is in the dataset?

> **Q1.** How many different candy types are in this dataset?

``` r
nrow(candy)
```

    [1] 85

> **Q2.** How many fruity candy types are in the dataset?

``` r
sum(candy$fruity)
```

    [1] 38

> **Q3.** What is your favorite candy (other than Twix) in the dataset
> and what is its winpercent value?

My favorite candy is Nestle Butterfinger, which has a winpercent of
70.74%.

``` r
candy["Nestle Butterfinger", ]$winpercent
```

    [1] 70.73564

> **Q4.** What is the winpercent value for “Kit Kat”?

Kit Kat has a winpercent of 76.77%.

``` r
candy["Kit Kat", ]$winpercent
```

    [1] 76.7686

> **Q5.** What is the winpercent value for “Tootsie Roll Snack Bars”?

Tootsie Roll Snack Bars has a winpercent of 49.65%.

``` r
candy["Tootsie Roll Snack Bars", ]$winpercent
```

    [1] 49.6535

### 2.3 Exploring the dataset with skimr

``` r
# Install only if needed
if (!requireNamespace("skimr", quietly = TRUE)) {
  install.packages("skimr")
}

library(skimr)
skim(candy)
```

|                                                  |       |
|:-------------------------------------------------|:------|
| Name                                             | candy |
| Number of rows                                   | 85    |
| Number of columns                                | 12    |
| \_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_   |       |
| Column type frequency:                           |       |
| numeric                                          | 12    |
| \_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_ |       |
| Group variables                                  | None  |

Data summary

**Variable type: numeric**

| skim_variable | n_missing | complete_rate | mean | sd | p0 | p25 | p50 | p75 | p100 | hist |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---|
| chocolate | 0 | 1 | 0.44 | 0.50 | 0.00 | 0.00 | 0.00 | 1.00 | 1.00 | ▇▁▁▁▆ |
| fruity | 0 | 1 | 0.45 | 0.50 | 0.00 | 0.00 | 0.00 | 1.00 | 1.00 | ▇▁▁▁▆ |
| caramel | 0 | 1 | 0.16 | 0.37 | 0.00 | 0.00 | 0.00 | 0.00 | 1.00 | ▇▁▁▁▂ |
| peanutyalmondy | 0 | 1 | 0.16 | 0.37 | 0.00 | 0.00 | 0.00 | 0.00 | 1.00 | ▇▁▁▁▂ |
| nougat | 0 | 1 | 0.08 | 0.28 | 0.00 | 0.00 | 0.00 | 0.00 | 1.00 | ▇▁▁▁▁ |
| crispedricewafer | 0 | 1 | 0.08 | 0.28 | 0.00 | 0.00 | 0.00 | 0.00 | 1.00 | ▇▁▁▁▁ |
| hard | 0 | 1 | 0.18 | 0.38 | 0.00 | 0.00 | 0.00 | 0.00 | 1.00 | ▇▁▁▁▂ |
| bar | 0 | 1 | 0.25 | 0.43 | 0.00 | 0.00 | 0.00 | 0.00 | 1.00 | ▇▁▁▁▂ |
| pluribus | 0 | 1 | 0.52 | 0.50 | 0.00 | 0.00 | 1.00 | 1.00 | 1.00 | ▇▁▁▁▇ |
| sugarpercent | 0 | 1 | 0.48 | 0.28 | 0.01 | 0.22 | 0.47 | 0.73 | 0.99 | ▇▇▇▇▆ |
| pricepercent | 0 | 1 | 0.47 | 0.29 | 0.01 | 0.26 | 0.47 | 0.65 | 0.98 | ▇▇▇▇▆ |
| winpercent | 0 | 1 | 50.32 | 14.71 | 22.45 | 39.14 | 47.83 | 59.86 | 84.18 | ▃▇▆▅▂ |

> **Q6.** Is there any variable/column that looks to be on a different
> scale to the majority of the other columns in the dataset?

Yes, winpercent is on a different scale because it ranges from 0 to 100,
while most other variables are between 0 and 1.

> **Q7.** What do you think a zero and one represent for the
> candy\$chocolate column?

A 0 means the candy does not contain chocolate, while a 1 means it does.

## 3. Exploratory Analysis

> **Q8.** Plot a histogram of winpercent values using both base R and
> ggplot2.

``` r
library(ggplot2)

# Base R histogram
hist(candy$winpercent)
```

![](Class10_files/figure-commonmark/unnamed-chunk-8-1.png)

``` r
# ggplot2 histogram
ggplot(candy) +
  aes(x = winpercent) +
  geom_histogram()
```

    `stat_bin()` using `bins = 30`. Pick better value `binwidth`.

![](Class10_files/figure-commonmark/unnamed-chunk-8-2.png)

> **Q9.** Is the distribution of winpercent values symmetrical?

No, the distribution is not perfectly symmetrical, but it is fairly
balanced.

> **Q10.** Is the center of the distribution above or below 50%?

The center of the distribution is slightly below 50%.

> **Q11.** On average is chocolate candy higher or lower ranked than
> fruit candy?

Chocolate candy is ranked higher on average, with a winpercent of 60.92%
compared to 44.12% for fruity candy.

``` r
# Average winpercent for chocolate and fruity candies
mean(candy$winpercent[candy$chocolate == 1])
```

    [1] 60.92153

``` r
mean(candy$winpercent[candy$fruity == 1])
```

    [1] 44.11974

> **Q12.** Is this difference statistically significant?

Yes, the difference is statistically significant because the p-value
(2.871e-08) is less than 0.05.

``` r
# Compare chocolate and fruity candy popularity
t.test(candy$winpercent[candy$chocolate == 1],
       candy$winpercent[candy$fruity == 1])
```

        Welch Two Sample t-test

    data:  candy$winpercent[candy$chocolate == 1] and candy$winpercent[candy$fruity == 1]
    t = 6.2582, df = 68.882, p-value = 2.871e-08
    alternative hypothesis: true difference in means is not equal to 0
    95 percent confidence interval:
     11.44563 22.15795
    sample estimates:
    mean of x mean of y 
     60.92153  44.11974 

## 4. Overall Candy Rankings

> **Q13.** What are the five least liked candy types in this set?

The five least liked candies are Nik L Nip, Boston Baked Beans,
Chiclets, Super Bubble, and Jawbusters.

``` r
# Five least popular candies
head(candy[order(candy$winpercent), ], 5)
```

                       chocolate fruity caramel peanutyalmondy nougat
    Nik L Nip                  0      1       0              0      0
    Boston Baked Beans         0      0       0              1      0
    Chiclets                   0      1       0              0      0
    Super Bubble               0      1       0              0      0
    Jawbusters                 0      1       0              0      0
                       crispedricewafer hard bar pluribus sugarpercent pricepercent
    Nik L Nip                         0    0   0        1        0.197        0.976
    Boston Baked Beans                0    0   0        1        0.313        0.511
    Chiclets                          0    0   0        1        0.046        0.325
    Super Bubble                      0    0   0        0        0.162        0.116
    Jawbusters                        0    1   0        1        0.093        0.511
                       winpercent
    Nik L Nip            22.44534
    Boston Baked Beans   23.41782
    Chiclets             24.52499
    Super Bubble         27.30386
    Jawbusters           28.12744

> **Q14.** What are the top 5 all time favorite candy types out of this
> set?

The top five favorite candies are Reese’s Peanut Butter Cup, Reese’s
Miniatures, Twix, Kit Kat, and Snickers.

``` r
# Five most popular candies
head(candy[order(candy$winpercent, decreasing = TRUE), ], 5)
```

                              chocolate fruity caramel peanutyalmondy nougat
    Reese's Peanut Butter cup         1      0       0              1      0
    Reese's Miniatures                1      0       0              1      0
    Twix                              1      0       1              0      0
    Kit Kat                           1      0       0              0      0
    Snickers                          1      0       1              1      1
                              crispedricewafer hard bar pluribus sugarpercent
    Reese's Peanut Butter cup                0    0   0        0        0.720
    Reese's Miniatures                       0    0   0        0        0.034
    Twix                                     1    0   1        0        0.546
    Kit Kat                                  1    0   1        0        0.313
    Snickers                                 0    0   1        0        0.546
                              pricepercent winpercent
    Reese's Peanut Butter cup        0.651   84.18029
    Reese's Miniatures               0.279   81.86626
    Twix                             0.906   81.64291
    Kit Kat                          0.511   76.76860
    Snickers                         0.651   76.67378

> **Q15.** Make a first barplot of candy ranking based on winpercent
> values.

``` r
ggplot(candy) +
  aes(x = winpercent, y = rownames(candy)) +
  geom_col() +
  ylab("") +
  theme(axis.text.y = element_text(size = 5))
```

![](Class10_files/figure-commonmark/unnamed-chunk-13-1.png)

> **Q16.** This is quite ugly, use the reorder() function to get the
> bars sorted by winpercent?

``` r
ggplot(candy) +
  aes(x = winpercent,
      y = reorder(rownames(candy), winpercent)) +
  geom_col() +
  ylab("") +
  theme(axis.text.y = element_text(size = 5))
```

![](Class10_files/figure-commonmark/unnamed-chunk-14-1.png)

### 4.0.1 Time to add some useful color

``` r
# Create colors based on candy type
my_cols <- rep("black", nrow(candy))
my_cols[as.logical(candy$chocolate)] <- "chocolate"
my_cols[as.logical(candy$bar)] <- "brown"
my_cols[as.logical(candy$fruity)] <- "red"

# Plot candy rankings with colors
ggplot(candy) +
  aes(x = winpercent,
      y = reorder(rownames(candy), winpercent)) +
  geom_col(fill = my_cols) +
  ylab("") +
  theme(axis.text.y = element_text(size = 5))
```

![](Class10_files/figure-commonmark/unnamed-chunk-15-1.png)

> **Q17.** What is the worst ranked chocolate candy?

Sixlets is the worst-ranked chocolate candy.

``` r
chocolate_candy <- candy[candy$chocolate == 1, ]
head(chocolate_candy[order(chocolate_candy$winpercent), ], 1)
```

            chocolate fruity caramel peanutyalmondy nougat crispedricewafer hard
    Sixlets         1      0       0              0      0                0    0
            bar pluribus sugarpercent pricepercent winpercent
    Sixlets   0        1         0.22        0.081     34.722

> **Q18.** What is the best ranked fruity candy?

Starburst is the best-ranked fruity candy.

``` r
fruity_candy <- candy[candy$fruity == 1, ]
head(fruity_candy[order(fruity_candy$winpercent, decreasing = TRUE), ], 1)
```

              chocolate fruity caramel peanutyalmondy nougat crispedricewafer hard
    Starburst         0      1       0              0      0                0    0
              bar pluribus sugarpercent pricepercent winpercent
    Starburst   0        1        0.151         0.22   67.03763

## 5. Taking a Look at pricepercent

``` r
library(ggrepel)

# Plot candy popularity vs price
ggplot(candy) +
  aes(x = winpercent, y = pricepercent,
      label = rownames(candy)) +
  geom_point(col = my_cols) +
  geom_text_repel(col = my_cols, size = 3.3,
                  max.overlaps = 5)
```

![](Class10_files/figure-commonmark/unnamed-chunk-18-1.png)

> **Q19.** Which candy type is the highest ranked in terms of winpercent
> for the least money - i.e. offers the most bang for your buck?

Reese’s Miniatures offers a good value because it has a high winpercent
and a relatively low pricepercent.

> **Q20.** What are the top 5 most expensive candy types in the dataset
> and of these which is the least popular?

The five most expensive candies are Nik L Nip, Nestle Smarties, Ring
Pop, Hershey’s Krackel, and Hershey’s Milk Chocolate. Of these, Nik L
Nip is the least popular, with a winpercent of 22.45%.

``` r
# Five most expensive candies
expensive <- head(candy[order(candy$pricepercent,
                              decreasing = TRUE), ], 5)

expensive[, c("pricepercent", "winpercent")]
```

                             pricepercent winpercent
    Nik L Nip                       0.976   22.44534
    Nestle Smarties                 0.976   37.88719
    Ring pop                        0.965   35.29076
    Hershey's Krackel               0.918   62.28448
    Hershey's Milk Chocolate        0.918   56.49050

## 6. Exploring the Correlation Structure

``` r
library(corrplot)
```

    corrplot 0.95 loaded

``` r
# Calculate correlations between candy variables
cij <- cor(candy)

# Plot correlation matrix
corrplot(cij)
```

![](Class10_files/figure-commonmark/unnamed-chunk-20-1.png)

> **Q22.** Examining this plot what two variables are anti-correlated
> (i.e. have minus values)?

Chocolate and fruity are strongly negatively correlated, meaning candies
with chocolate are less likely to be fruity.

> **Q23.** Use your corrplot result to make a prediction: which
> variables do you expect will have the largest contributions
> (i.e. loadings) to PC1 (i.e., drive the most separation between
> candies along the first principal component)?

I expect chocolate, fruity, and bar to have the largest contributions to
PC1 because they show some of the strongest correlations in the plot.

## 7. Principal Component Analysis

``` r
# Run PCA with scaling
pca <- prcomp(candy, scale = TRUE)

# View PCA summary
summary(pca)
```

    Importance of components:
                              PC1    PC2    PC3     PC4    PC5     PC6     PC7
    Standard deviation     2.0788 1.1378 1.1092 1.07533 0.9518 0.81923 0.81530
    Proportion of Variance 0.3601 0.1079 0.1025 0.09636 0.0755 0.05593 0.05539
    Cumulative Proportion  0.3601 0.4680 0.5705 0.66688 0.7424 0.79830 0.85369
                               PC8     PC9    PC10    PC11    PC12
    Standard deviation     0.74530 0.67824 0.62349 0.43974 0.39760
    Proportion of Variance 0.04629 0.03833 0.03239 0.01611 0.01317
    Cumulative Proportion  0.89998 0.93832 0.97071 0.98683 1.00000

``` r
# Plot PC1 vs PC2
plot(pca$x[, 1:2])
```

![](Class10_files/figure-commonmark/unnamed-chunk-21-1.png)

``` r
# Add colors to the PCA plot
plot(pca$x[, 1:2], col = my_cols, pch = 16)
```

![](Class10_files/figure-commonmark/unnamed-chunk-21-2.png)

### Visualizing PCA with ggplot2

``` r
# Combine PCA results with candy data
my_data <- cbind(candy, pca$x[, 1:3])

# Create PCA plot
p <- ggplot(my_data) +
  aes(x = PC1, y = PC2,
      size = winpercent / 100,
      text = rownames(my_data),
      label = rownames(my_data)) +
  geom_point(col = my_cols)

p
```

![](Class10_files/figure-commonmark/unnamed-chunk-22-1.png)

### Adding Labels to the PCA Plot

``` r
library(ggrepel)

p + geom_text_repel(size = 3.3, col = my_cols,
                    max.overlaps = 7) +
  theme(legend.position = "none") +
  labs(
    title = "Halloween Candy PCA Space",
    subtitle = "Colored by type: chocolate bar (dark brown), chocolate other (light brown), fruity (red), other (black)",
    caption = "Data from 538"
  )
```

![](Class10_files/figure-commonmark/unnamed-chunk-23-1.png)

### Interactive PCA Plot

``` r
library(plotly)
ggplotly(p)
```

### PCA Loadings

> **Q24.** Complete the code to generate the loadings plot above. What
> original variables are picked up strongly by PC1 in the positive
> direction? Do these make sense to you? Where did you see this
> relationship highlighted previously?

``` r
ggplot(pca$rotation) +
  aes(x = PC1, y = reorder(rownames(pca$rotation), PC1)) +
  geom_col() +
  ylab("")
```

![](Class10_files/figure-commonmark/unnamed-chunk-25-1.png)

Fruity, pluribus, and hard have the strongest positive contributions to
PC1. This makes sense because fruity candies are often hard or come in
multiple pieces. We also saw this relationship in the correlation plot
from Section 6.

## 8. Summary

> **Q25.** What are the main findings from your analysis of the candy
> dataset?

Overall, chocolate candies tend to be more popular than fruity candies.
Reese’s Peanut Butter Cup was the highest-ranked candy, while Nik L Nip
was the lowest. The PCA also showed that characteristics like chocolate,
fruity, and bar help separate the different types of candy.
