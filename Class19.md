# Class19
Crystal Ante

- [1. Investigating pertussis cases by
  year](#1-investigating-pertussis-cases-by-year)
- [3. Exploring CMI-PB data](#3-exploring-cmi-pb-data)
- [Joining multiple tables](#joining-multiple-tables)
- [4. Examine IgG Ab titer levels](#4-examine-igg-ab-titer-levels)
- [5. Obtaining CMI-PB RNASeq data](#5-obtaining-cmi-pb-rnaseq-data)

## 1. Investigating pertussis cases by year

``` r
library(tidyverse)
```

    ── Attaching core tidyverse packages ──────────────────────── tidyverse 2.0.0 ──
    ✔ dplyr     1.2.1     ✔ readr     2.2.0
    ✔ forcats   1.0.1     ✔ stringr   1.6.0
    ✔ ggplot2   4.0.3     ✔ tibble    3.3.1
    ✔ lubridate 1.9.5     ✔ tidyr     1.3.2
    ✔ purrr     1.2.2     
    ── Conflicts ────────────────────────────────────────── tidyverse_conflicts() ──
    ✖ dplyr::filter() masks stats::filter()
    ✖ dplyr::lag()    masks stats::lag()
    ℹ Use the conflicted package (<http://conflicted.r-lib.org/>) to force all conflicts to become errors

``` r
library(jsonlite)
```

    Attaching package: 'jsonlite'

    The following object is masked from 'package:purrr':

        flatten

``` r
library(lubridate)
```

**Q1. Plot the number of pertussis cases over time and add a line for
the introduction of the first pertussis vaccine in 1946.**

``` r
cdc <- read.csv("https://bioboot.github.io/bimm143_F26/class-material/pertussis.csv")

cdc$Cases <- parse_number(cdc$Cases)

ggplot(cdc) +
  aes(x = Year, y = Cases) +
  geom_line() +
  geom_point(size = 1) +
  geom_vline(xintercept = 1946,
             color = "blue",
             linetype = "dashed") +
  labs(title = "Pertussis Cases by Year (1922-2025)",
       x = "Year",
       y = "Number of cases")
```

![](Class19_files/figure-commonmark/unnamed-chunk-2-1.png)

**Q2. Add lines for the 1946 introduction of the wP vaccine, the switch
to the aP vaccine, and the introduction of booster shots in 2005. What
do you notice about case numbers around these events?**

``` r
ggplot(cdc) +
  aes(x = Year, y = Cases) +
  geom_line() +
  geom_point(size = 1) +
  geom_vline(xintercept = 1946, color = "blue", linetype = "dashed") +
  geom_vline(xintercept = 1992, color = "red", linetype = "dashed") +
  geom_vline(xintercept = 1996, color = "purple", linetype = "dashed") +
  geom_vline(xintercept = 2005, color = "green", linetype = "dashed") +
  labs(title = "Pertussis Cases and Vaccine Introduction",
       subtitle = "1946 (wP), 1992 and 1996 (aP), 2005 (Tdap)",
       x = "Year",
       y = "Number of cases")
```

![](Class19_files/figure-commonmark/unnamed-chunk-3-1.png)

Pertussis cases decreased significantly after the introduction of the wP
vaccine in 1946. Following the switch to the aP vaccine, cases gradually
began to increase again. Even after booster shots were introduced in
2005, cases continued to fluctuate with several large outbreaks.

**Q3. Describe in your own words what happened after the introduction of
the aP vaccine. Do you have a possible explanation for the observed
trend?**

After the introduction of the aP vaccine, pertussis cases began to
increase again. A possible explanation is that the protection provided
by the aP vaccine may not last as long as the wP vaccine. The aP vaccine
also contains fewer antigens, which may result in a less broad immune
response.

## 3. Exploring CMI-PB data

``` r
subject <- read_json("https://www.cmi-pb.org/api/subject",
                     simplifyVector = TRUE)

head(subject, 3)
```

      subject_id infancy_vac biological_sex              ethnicity  race
    1          1          wP         Female Not Hispanic or Latino White
    2          2          wP         Female Not Hispanic or Latino White
    3          3          wP         Female                Unknown White
      year_of_birth date_of_boost      dataset
    1    1986-01-01    2016-09-12 2020_dataset
    2    1968-01-01    2019-01-28 2020_dataset
    3    1983-01-01    2016-10-10 2020_dataset

**Q4. How many aP and wP infancy vaccinated subjects are in the
dataset?**

``` r
table(subject$infancy_vac)
```

    aP wP 
    87 85 

**Q5. How many Male and Female subjects/patients are in the dataset?**

``` r
table(subject$biological_sex)
```

    Female   Male 
       112     60 

**Q6. What is the breakdown of race and biological sex (e.g. number of
Asian females, White males etc.)?**

``` r
table(subject$race, subject$biological_sex)
```

                                               
                                                Female Male
      American Indian/Alaska Native                  0    1
      Asian                                         32   12
      Black or African American                      2    3
      More Than One Race                            15    4
      Native Hawaiian or Other Pacific Islander      1    1
      Unknown or Not Reported                       14    7
      White                                         48   32

**Q7. Determine the average age of wP and aP individuals. Are they
significantly different?**

``` r
subject$age <- today() - ymd(subject$year_of_birth)

subject |>
  group_by(infancy_vac) |>
  summarize(mean_age = mean(time_length(age, "years"), na.rm = TRUE))
```

    # A tibble: 2 × 2
      infancy_vac mean_age
      <chr>          <dbl>
    1 aP              28.8
    2 wP              37.6

``` r
t.test(time_length(age, "years") ~ infancy_vac, data = subject)
```

        Welch Two Sample t-test

    data:  time_length(age, "years") by infancy_vac
    t = -12.918, df = 104.03, p-value < 2.2e-16
    alternative hypothesis: true difference in means between group aP and group wP is not equal to 0
    95 percent confidence interval:
     -10.094058  -7.407351
    sample estimates:
    mean in group aP mean in group wP 
            28.82211         37.57281 

The average age of aP vaccinated individuals is 28.82 years, while the
average age of wP vaccinated individuals is 37.57 years. The p-value is
less than 0.05, indicating a significant difference between the two
groups.

**Q8. Determine the age of all individuals at the time of boost.**

``` r
subject$age_at_boost <- time_length(
  ymd(subject$date_of_boost) - ymd(subject$year_of_birth),
  "years"
)

head(subject$age_at_boost)
```

    [1] 30.69678 51.07461 33.77413 28.65982 25.65914 28.77481

**Q9. With the help of a faceted boxplot or histogram, do you think
these two groups are significantly different?**

``` r
ggplot(subject) +
  aes(x = time_length(age, "years"),
      fill = infancy_vac) +
  geom_histogram(binwidth = 2, show.legend = FALSE) +
  facet_wrap(vars(infancy_vac), nrow = 2) +
  labs(x = "Age in years",
       y = "Count",
       title = "Age Distribution by Vaccine Type")
```

![](Class19_files/figure-commonmark/unnamed-chunk-11-1.png)

The wP vaccinated individuals tend to be older and have a wider age
range compared to the aP vaccinated individuals. This makes sense since
the wP vaccine was introduced before the aP vaccine.

## Joining multiple tables

``` r
specimen <- read_json("https://www.cmi-pb.org/api/specimen",
                      simplifyVector = TRUE)

titer <- read_json("https://www.cmi-pb.org/api/plasma_ab_titer",
                   simplifyVector = TRUE)

dim(titer)
```

    [1] 52576     8

``` r
head(titer, 3)
```

      specimen_id isotype is_antigen_specific antigen        MFI MFI_normalised
    1           1     IgE               FALSE   Total 1110.21154       2.493425
    2           1     IgE               FALSE   Total 2708.91616       2.493425
    3           1     IgG                TRUE      PT   68.56614       3.736992
       unit lower_limit_of_detection
    1 UG/ML                 2.096133
    2 IU/ML                29.170000
    3 IU/ML                 0.530000

**Q10. Join the specimen and subject tables to make a new merged data
frame containing all specimen records along with their associated
subject details.**

``` r
meta <- left_join(specimen, subject, by = "subject_id")
dim(meta)
```

    [1] 1503   15

``` r
head(meta)
```

      specimen_id subject_id actual_day_relative_to_boost
    1           1          1                           -3
    2           2          1                            1
    3           3          1                            3
    4           4          1                            7
    5           5          1                           11
    6           6          1                           32
      planned_day_relative_to_boost specimen_type visit infancy_vac biological_sex
    1                             0         Blood     1          wP         Female
    2                             1         Blood     2          wP         Female
    3                             3         Blood     3          wP         Female
    4                             7         Blood     4          wP         Female
    5                            14         Blood     5          wP         Female
    6                            30         Blood     6          wP         Female
                   ethnicity  race year_of_birth date_of_boost      dataset
    1 Not Hispanic or Latino White    1986-01-01    2016-09-12 2020_dataset
    2 Not Hispanic or Latino White    1986-01-01    2016-09-12 2020_dataset
    3 Not Hispanic or Latino White    1986-01-01    2016-09-12 2020_dataset
    4 Not Hispanic or Latino White    1986-01-01    2016-09-12 2020_dataset
    5 Not Hispanic or Latino White    1986-01-01    2016-09-12 2020_dataset
    6 Not Hispanic or Latino White    1986-01-01    2016-09-12 2020_dataset
             age age_at_boost
    1 14948 days     30.69678
    2 14948 days     30.69678
    3 14948 days     30.69678
    4 14948 days     30.69678
    5 14948 days     30.69678
    6 14948 days     30.69678

**Q11. Join meta with titer data to further analyze the data in terms of
time of visit, aP/wP, and male/female.**

``` r
abdata <- left_join(titer, meta, by = "specimen_id")
dim(abdata)
```

    [1] 52576    22

**Q12. How many entries in abdata do we have for each isotype?**

``` r
table(abdata$isotype)
```

      IgE   IgG  IgG1  IgG2  IgG3  IgG4 
     6698  5389 10117 10124 10124 10124 

**Additional Q12 (Gradescope). What are the different dataset values in
abdata and what do you notice about the number of rows for the most
recent dataset?**

``` r
table(abdata$dataset)
```

    2020_dataset 2021_dataset 2022_dataset 2023_dataset 
           31520         8085         7301         5670 

## 4. Examine IgG Ab titer levels

``` r
igg <- abdata |> filter(isotype == "IgG")
head(igg)
```

      specimen_id isotype is_antigen_specific antigen        MFI MFI_normalised
    1           1     IgG                TRUE      PT   68.56614       3.736992
    2           1     IgG                TRUE     PRN  332.12718       2.602350
    3           1     IgG                TRUE     FHA 1887.12263      34.050956
    4          19     IgG                TRUE      PT   20.11607       1.096366
    5          19     IgG                TRUE     PRN  976.67419       7.652635
    6          19     IgG                TRUE     FHA   60.76626       1.096457
       unit lower_limit_of_detection subject_id actual_day_relative_to_boost
    1 IU/ML                 0.530000          1                           -3
    2 IU/ML                 6.205949          1                           -3
    3 IU/ML                 4.679535          1                           -3
    4 IU/ML                 0.530000          3                           -3
    5 IU/ML                 6.205949          3                           -3
    6 IU/ML                 4.679535          3                           -3
      planned_day_relative_to_boost specimen_type visit infancy_vac biological_sex
    1                             0         Blood     1          wP         Female
    2                             0         Blood     1          wP         Female
    3                             0         Blood     1          wP         Female
    4                             0         Blood     1          wP         Female
    5                             0         Blood     1          wP         Female
    6                             0         Blood     1          wP         Female
                   ethnicity  race year_of_birth date_of_boost      dataset
    1 Not Hispanic or Latino White    1986-01-01    2016-09-12 2020_dataset
    2 Not Hispanic or Latino White    1986-01-01    2016-09-12 2020_dataset
    3 Not Hispanic or Latino White    1986-01-01    2016-09-12 2020_dataset
    4                Unknown White    1983-01-01    2016-10-10 2020_dataset
    5                Unknown White    1983-01-01    2016-10-10 2020_dataset
    6                Unknown White    1983-01-01    2016-10-10 2020_dataset
             age age_at_boost
    1 14948 days     30.69678
    2 14948 days     30.69678
    3 14948 days     30.69678
    4 16044 days     33.77413
    5 16044 days     33.77413
    6 16044 days     33.77413

The dataset contains data from 2020, 2021, 2022, and 2023. The most
recent dataset, 2023, contains the fewest rows compared to the other
years.

**Q13. Make a summary boxplot of Ab titer levels (MFI) for all
antigens.**

``` r
ggplot(igg) +
  aes(MFI_normalised, antigen) +
  geom_boxplot()
```

![](Class19_files/figure-commonmark/unnamed-chunk-18-1.png)

**Q14. What antigens show differences in the level of IgG antibody
titers recognizing them over time? Why these and not others?**

``` r
ggplot(igg) +
  aes(MFI_normalised, antigen) +
  geom_boxplot() +
  xlim(0, 75) +
  facet_wrap(vars(visit), nrow = 2)
```

    Warning: Removed 5 rows containing non-finite outside the scale range
    (`stat_boxplot()`).

![](Class19_files/figure-commonmark/unnamed-chunk-19-1.png)

Antigens such as PT, PRN, FHA, and FIM2/3 show changes in antibody
levels over time. This is likely because they are pertussis antigens
that the immune system recognizes after receiving the booster shot.

**What antigens show differences in IgG1 antibody titers over time?**

``` r
igg1 <- abdata |> filter(isotype == "IgG1")

ggplot(igg1) +
  aes(MFI_normalised, antigen) +
  geom_boxplot() +
  coord_cartesian(xlim = c(0, 75)) +
  facet_wrap(vars(visit), nrow = 2)
```

![](Class19_files/figure-commonmark/unnamed-chunk-20-1.png)

Antigens such as PT, PRN, FHA, and FIM2/3 show changes in IgG1 antibody
levels after the booster. This is likely because these antigens are
targeted by the vaccine, while unrelated antigens do not show the same
response.

**Q15. Filter to pull out only two specific antigens for analysis and
create a boxplot for each.**

``` r
igg |>
  filter(antigen %in% c("FIM2/3", "OVA")) |>
  filter(visit %in% c(1:8)) |>
  ggplot() +
  aes(x = MFI_normalised,
      y = antigen,
      col = infancy_vac) +
  geom_boxplot(show.legend = TRUE) +
  facet_wrap(vars(visit), nrow = 2) +
  theme_bw()
```

![](Class19_files/figure-commonmark/unnamed-chunk-21-1.png)

**Q16. What do you notice about these two antigens’ time courses? What
other antigens follow this trend of FIM2/3 and why?**

FIM2/3 antibody levels increase after the booster and then decrease over
time, while OVA levels remain relatively low. Other pertussis antigens,
such as PT, PRN, and FHA, follow a similar trend because they are also
targeted by the vaccine.

**Q17. Do you see any clear difference in aP vs. wP responses?**

The wP group appears to have a stronger antibody response to FIM2/3
during some visits compared to the aP group. However, there is some
overlap between the two groups.

## 5. Obtaining CMI-PB RNASeq data

``` r
url <- "https://www.cmi-pb.org/api/v2/rnaseq?versioned_ensembl_gene_id=eq.ENSG00000211896.7"

rna <- read_json(url, simplifyVector = TRUE)

ssrna <- inner_join(rna, meta, by = "specimen_id")
```

**Q18. Make a plot of the time course of gene expression for the IGHG1
gene.**

``` r
ggplot(ssrna) +
  aes(visit, tpm, group = subject_id) +
  geom_point() +
  geom_line(alpha = 0.2)
```

![](Class19_files/figure-commonmark/unnamed-chunk-23-1.png)

**Q19. Change the plot to use planned_day_relative_to_boost and include
only days less than 100. When is gene expression at its maximum level?**

``` r
ssrna |>
  filter(planned_day_relative_to_boost < 100) |>
  ggplot() +
  aes(planned_day_relative_to_boost, tpm,
      group = subject_id) +
  geom_point() +
  geom_line(alpha = 0.2) +
  labs(x = "Days relative to boost",
       y = "TPM",
       title = "IGHG1 Gene Expression Over Time")
```

![](Class19_files/figure-commonmark/unnamed-chunk-24-1.png)

IGHG1 gene expression generally peaks around day 7 after the booster,
although another individual peak is observed around day 28. Expression
levels generally decrease over time.

**Q20. Does this pattern in time match the trend of antibody titer data?
If not, why not? What peaks first, gene expression or antibody levels?**

Gene expression peaks earlier, around day 7, while antibody levels
generally peak around day 14. This makes sense because gene expression
occurs before antibodies are produced and accumulate.
