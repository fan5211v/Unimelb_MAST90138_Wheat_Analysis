# Unimelb MAST90138 Wheat Analysis

## Acknowledgement

I would like to extend my sincere gratitude to the Unimelb MAST90138 2021S2 teaching team for providing the task description and data that this project builds on.

## Project Introduction

This project asks **how many dimensions it takes to tell three varieties of wheat apart**, using 7 measurements of their kernels. The measurements are highly correlated, so the project studies their **covariance structure**, tests for differences between the varieties, reduces the dimension with **principal component analysis (PCA)** and **factor analysis**, and compares **discriminant analysis** with **k-means clustering**. It is implemented in R.

## Data

The data is the [UCI Seeds dataset](https://archive.ics.uci.edu/dataset/236/seeds), which has 210 wheat kernels: 70 of each of the varieties Kama (`1`), Rosa (`2`) and Canadian (`3`). It has no missing values.

| Column        | Description |
|---------------|-------------|
| `area`        | Area of the kernel, $A$ |
| `perimeter`   | Perimeter of the kernel, $P$ |
| `compactness` | $4 \pi A / P^2$ |
| `length`      | Length of the kernel |
| `width`       | Width of the kernel |
| `asymmetry`   | Asymmetry coefficient |
| `groove`      | Length of the kernel groove |
| `variety`     | Variety of the wheat (label) |

**Data source:** M. Charytanowicz, J. Niewczas, P. Kulczycki, P. Kowalski and S. Lukasik, *Seeds*, UCI Machine Learning Repository, [doi:10.24432/C5H30K](https://doi.org/10.24432/C5H30K), licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Column names and the CSV format were added for this project.

## Project Tasks

### Task 1: Data Loading and Exploration

- **Task 1.1:** Load the CSV file.
- **Task 1.2:** Summarise the measurements of each variety.
- **Task 1.3:** Draw the scatter plot matrix.
- **Task 1.4:** Examine the correlations and redundant variables. The correlation between area and perimeter is 0.99, and compactness is almost completely determined by the two.

![Scatter plot matrix](figures/scatter_matrix.png)

### Task 2: Covariance Structure

Decompose the sample covariance matrix as $S = \Gamma \Lambda \Gamma^T$ and check the reconstruction. The variances differ greatly, from 8.47 for area to 0.0006 for compactness.

### Task 3: Differences between the Varieties

- **Task 3.1:** Check multivariate normality within each variety with squared Mahalanobis distances.
- **Task 3.2:** Test for equal mean vectors with MANOVA.
- **Task 3.3:** Compare each pair of varieties with a two-sample Hotelling's $T^2$ test, computed with matrix operations.

Rosa and Canadian follow the chi-squared distribution reasonably well, while normality is doubtful for Kama.

![Q-Q plots of the squared Mahalanobis distances](figures/qq_plots.png)

### Task 4: Principal Component Analysis

- **Task 4.1:** Compute the variance explained and draw the scree plot.
- **Task 4.2:** Interpret the loadings of the first two components.
- **Task 4.3:** Plot the scores of the kernels.
- **Task 4.4:** Draw the correlation circle.

The first component mainly measures the size of a kernel, and the second its asymmetry.

### Task 5: Effect of Standardisation

Repeat the PCA with standardised variables and compare the two versions.

![Covariance PCA and correlation PCA](figures/pca_comparison.png)

### Task 6: Factor Analysis

Fit maximum likelihood factor models with 1 to 3 factors, the most that 7 variables allow without over-parametrisation, and test their fit.

### Task 7: Classification and Clustering

- **Task 7.1:** Evaluate linear and quadratic discriminant analysis (LDA and QDA) on all variables by leave-one-out cross validation (LOOCV).
- **Task 7.2:** Evaluate LDA on 1 to 7 principal components, fitting the PCA again in every fold.
- **Task 7.3:** Cluster the kernels with k-means and compare the clusters with the varieties.

![Variance explained and accuracy](figures/pca_accuracy.png)

## Results

MANOVA rejects equal mean vectors (Wilks' lambda of 0.035), and every pair of varieties differs significantly:

| Pair             | Hotelling's $T^2$ |   F   |
|------------------|:-----------------:|:-----:|
| Kama vs Rosa     |       780.7       | 106.7 |
| Kama vs Canadian |       523.3       |  71.5 |
| Rosa vs Canadian |      1684.0       | 230.1 |

Cumulative variance explained, and LOOCV accuracy of LDA on principal components:

| Components | Variance (Covariance) | Accuracy (Covariance) | Variance (Correlation) | Accuracy (Correlation) |
|:----------:|:---------------------:|:---------------------:|:----------------------:|:----------------------:|
|     1      |        0.8294         |         0.867         |         0.7187         |         0.867          |
|     2      |        0.9930         |         0.890         |         0.8898         |         0.914          |
|     3      |        0.9987         |         0.938         |         0.9867         |         0.924          |
|     4      |        0.9997         |         0.962         |         0.9964         |         0.952          |
|     5      |        0.9999         |         0.967         |         0.9991         |         0.957          |
|     6      |        1.0000         |         0.962         |         0.9999         |         0.957          |
|     7      |        1.0000         |         0.967         |         1.0000         |         0.967          |

Methods using all 7 variables:

| Method                           | Measure                     | Value |
|----------------------------------|-----------------------------|:-----:|
| LDA                              | LOOCV accuracy              | 0.967 |
| QDA                              | LOOCV accuracy              | 0.948 |
| K-means (original variables)     | Agreement with the variety  | 0.895 |
| K-means (standardised variables) | Agreement with the variety  | 0.919 |

- Two dimensions already show the three varieties, with an LDA accuracy of 0.890 (covariance PCA) and 0.914 (correlation PCA).
- **High explained variance does not mean good classification.** Two covariance components explain 99.3% of the variance, but the third and fourth, with only 0.67%, raise the accuracy from 0.890 to 0.962.
- Standardisation changes the meaning of the second component, which then contrasts compactness with asymmetry and groove length.
- All three factor models are rejected, and several specific variances sit at their lower bound. Their loadings can describe size, compactness and asymmetry, but they are not adequate statistical models.
- Kama, whose size is between the other two varieties, is involved in all the errors of both LDA and k-means.

## Files Structure

- **`wheat_analysis.Rmd`**: Implementation, evaluation and analysis.
- **`data/`**
  - **`wheat.csv`**: The measurements and variety of each kernel.
- **`figures/`**: The figures shown in this README.

## Pipeline


1. Clone the repository.

```bash
git clone https://github.com/fan5211v/Unimelb_MAST90138_Wheat_Analysis.git
cd Unimelb_MAST90138_Wheat_Analysis
```

2. Install the required R packages.

```bash
Rscript -e 'install.packages(c("MASS", "rmarkdown"), repos = "https://cloud.r-project.org")'
```

3. Knit the R Markdown file in RStudio or using the command line.

```bash
Rscript -e 'rmarkdown::render("wheat_analysis.Rmd")'
```
