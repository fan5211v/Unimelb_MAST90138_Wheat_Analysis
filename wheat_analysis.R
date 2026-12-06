# ======================================================================
# Wheat Analysis: How Many Dimensions Does It Take to Tell Wheat Varieties Apart?

# ======================================================================

# ======================================================================
# Task 0: Import Libraries
# ======================================================================

library(MASS)

SEED    = 42
N_START = 50  # Number of random starts of k-means

VARIETIES  = c("Kama", "Rosa", "Canadian")  # Variety 1, 2 and 3
COLS_CLASS = c("darkorange", "firebrick", "steelblue")

# ======================================================================
# Task 1: Data Loading and Exploration
# ======================================================================

# ---- Task 1.1: Load the Data -------------------------------------------

load_data = function(path) {
  df = read.csv(path)
  # The first 7 columns are the measurements and the last column is the variety
  X = as.matrix(df[, 1:7])
  y = factor(df$variety, levels = 1:3, labels = VARIETIES)
  return(list(X = X, y = y))
}

data_wheat = load_data("data/wheat.csv")
X = data_wheat$X
y = data_wheat$y
n = nrow(X)
p = ncol(X)

print(dim(X))
print(table(y))
print(paste("Number of missing values:", sum(is.na(X))))

# ---- Task 1.2: Summary of Each Variety ---------------------------------

means = aggregate(as.data.frame(X), list(variety = y), mean)

print(means, digits = 4, row.names = FALSE)

# ---- Task 1.3: Scatter Plot Matrix -------------------------------------

pairs(X, col = COLS_CLASS[y], pch = 16, cex = 0.5, oma = c(3, 3, 6, 3))
par(xpd = NA)
legend("top", legend = VARIETIES, col = COLS_CLASS, pch = 16, horiz = TRUE, bty = "n", inset = -0.1)

# ---- Task 1.4: Correlations and Redundant Variables --------------------

# Compactness is defined as $4 \pi A / P^2$, where $A$ is the area and $P$ is the perimeter.

R = cor(X)
compact_calc = 4 * pi * X[, "area"] / X[, "perimeter"]^2

print(round(R, 2))
writeLines("")
print(paste("Largest difference between compactness and its formula:", round(max(abs(X[, "compactness"] - compact_calc)), 4)))

# - **Rosa** kernels are the largest on average, and **Canadian** kernels the smallest and the most asymmetric. **Kama** kernels are in between in size and the least asymmetric.
# - Area, perimeter, length, width and groove length are strongly correlated, and mostly measure the size of a kernel. The correlation between area and perimeter is 0.99.
# - Compactness is almost completely determined by area and perimeter. The small differences from the formula are likely due to rounding.
# - The asymmetry coefficient has only weak correlations with the other variables.
# So although there are 7 variables, they carry much less than 7 dimensions of separate information.

# ======================================================================
# Task 2: Covariance Structure
# ======================================================================

# The unbiased sample covariance matrix $S$ is decomposed as $S = \Gamma \Lambda \Gamma^T$, where $\Gamma$ is an orthogonal matrix of eigenvectors and $\Lambda$ is a diagonal matrix of eigenvalues.

S = cov(X)
eig = eigen(S)
Gamma  = eig$vectors
Lambda = diag(eig$values)

# Reconstruct S from the decomposition
S_check = Gamma %*% Lambda %*% t(Gamma)

print(round(S, 4))

print("Eigenvalues:")
print(signif(eig$values, 4))
writeLines("")
print("Eigenvectors:")
print(round(Gamma, 3))
writeLines("")
print(paste("Largest reconstruction error:", signif(max(abs(S - S_check)), 3)))
print(paste("Largest difference between Gamma^T Gamma and the identity:", signif(max(abs(crossprod(Gamma) - diag(p))), 3)))

# The variables have very different variances, from 8.47 for area to 0.0006 for compactness. The first eigenvector is dominated by area and perimeter, and the second by the asymmetry coefficient, mainly because these variables have the largest variances. The last eigenvalue is close to 0 and its eigenvector is almost entirely compactness. The sign of each eigenvector is arbitrary.

# ======================================================================
# Task 3: Differences between the Varieties
# ======================================================================

# ---- Task 3.1: Multivariate Normality ----------------------------------

# If the measurements of a variety follow a multivariate normal distribution, the squared Mahalanobis distances roughly follow a chi-squared distribution with 7 degrees of freedom.

calc_dist_mhl = function(Z) {
  mahalanobis(Z, colMeans(Z), cov(Z))
}

dists = lapply(VARIETIES, function(v) calc_dist_mhl(X[y == v, ]))
names(dists) = VARIETIES

par(mfrow = c(1, 3), mar = c(4, 4, 2, 1))
for (v in VARIETIES) {
  d = sort(dists[[v]])
  plot(qchisq(ppoints(length(d)), p), d, pch = 16, col = COLS_CLASS[match(v, VARIETIES)],
       xlab = "Theoretical Quantile", ylab = "Sample Quantile", main = v)
  abline(0, 1)
}

# The mean and covariance are estimated from the data, so these p-values are only approximate
for (v in VARIETIES) {
  print(paste(v, "p-value of the Kolmogorov-Smirnov test:", signif(ks.test(dists[[v]], "pchisq", p)$p.value, 3)))
}

# The distances of Rosa and Canadian follow the reference line reasonably well. Kama departs from it more, and its p-value of 0.015 casts doubt on multivariate normality. The tests below assume normality, and with 70 instances per variety they are reasonably robust to moderate departures.

# ---- Task 3.2: MANOVA --------------------------------------------------

# MANOVA tests whether the three varieties have the same mean vector.

model_manova = manova(X ~ y)

print(summary(model_manova, test = "Wilks"))

# ---- Task 3.3: Pairwise Hotelling's T-squared Tests --------------------

# Each pair of varieties is compared with a two-sample Hotelling's $T^2$ test, computed with matrix operations:
# $$T^2 = \frac{n_1 n_2}{n_1 + n_2} (\bar{x}_1 - \bar{x}_2)^T S_p^{-1} (\bar{x}_1 - \bar{x}_2), \quad F = \frac{n_1 + n_2 - p - 1}{(n_1 + n_2 - 2) p} T^2 \sim F_{p, \, n_1 + n_2 - p - 1}$$
# where $S_p$ is the pooled covariance matrix.

calc_test_t2 = function(X1, X2) {
  n1 = nrow(X1)
  n2 = nrow(X2)
  d  = colMeans(X1) - colMeans(X2)
  Sp = ((n1 - 1) * cov(X1) + (n2 - 1) * cov(X2)) / (n1 + n2 - 2)
  T2 = n1 * n2 / (n1 + n2) * as.numeric(t(d) %*% solve(Sp) %*% d)
  F_stat = T2 * (n1 + n2 - p - 1) / ((n1 + n2 - 2) * p)
  p_value = pf(F_stat, p, n1 + n2 - p - 1, lower.tail = FALSE)
  return(c(T2 = T2, F = F_stat, p_value = p_value))
}

pairs_var = combn(VARIETIES, 2)
res_t2 = t(apply(pairs_var, 2, function(v) calc_test_t2(X[y == v[1], ], X[y == v[2], ])))
rownames(res_t2) = apply(pairs_var, 2, paste, collapse = " vs ")

print(signif(res_t2, 4))

# MANOVA rejects equal mean vectors (Wilks' lambda of 0.035), and all three pairs of varieties differ significantly, even after allowing for three comparisons. Rosa and Canadian are the furthest apart, and Kama and Canadian the closest. The pairwise tests assume that the two varieties share a covariance matrix.
# A significant difference between means does not show that each kernel can be classified correctly, which is examined in Task 7.

# ======================================================================
# Task 4: Principal Component Analysis
# ======================================================================

# ---- Task 4.1: Variance Explained --------------------------------------

model_pca = prcomp(X)
lambda = model_pca$sdev^2
gamma  = model_pca$rotation

frac_var = lambda / sum(lambda)
psi      = cumsum(frac_var)  # Cumulative proportion of variance

print(data.frame(Component = paste0("PC", 1:p), Proportion = round(frac_var, 4), Cumulative = round(psi, 4)), row.names = FALSE)

plot(1:p, lambda, type = "b", pch = 16, xlab = "Component", ylab = "Eigenvalue", main = "Scree Plot")

# ---- Task 4.2: Loadings ------------------------------------------------

print(round(gamma[, 1:2], 3))

# ---- Task 4.3: Scores of the First Two Components ----------------------

plot_scores = function(Z, title) {
  plot(Z[, 1], Z[, 2], col = COLS_CLASS[y], pch = 16, xlab = "PC1", ylab = "PC2", main = title)
  legend("topright", legend = VARIETIES, col = COLS_CLASS, pch = 16, cex = 0.8, bty = "n")
}

plot_scores(model_pca$x, "Covariance PCA")

# ---- Task 4.4: Correlation Circle --------------------------------------

# The correlation between variable $X_j$ and component $Y_k$ is estimated by $r_{X_j Y_k} = \gamma_{jk} \sqrt{\lambda_k} / s_j$, where $s_j$ is the standard deviation of $X_j$.

calc_corr_pc = function(model, sds) {
  corrs = sweep(model$rotation[, 1:2], 2, model$sdev[1:2], "*") / sds
  return(corrs)
}

plot_circle = function(corrs, title) {
  theta = seq(0, 2 * pi, length = 200)
  plot(cos(theta), sin(theta), type = "l", asp = 1, xlim = c(-1.2, 1.2), ylim = c(-1.2, 1.2),
       xlab = "PC1", ylab = "PC2", main = title)
  abline(h = 0, v = 0, lty = 3, col = "grey")
  cols = hcl.colors(p, "Dark 3")
  arrows(0, 0, corrs[, 1], corrs[, 2], length = 0.08, col = cols, lwd = 1.5)
  legend("topright", legend = rownames(corrs), col = cols, lty = 1, lwd = 1.5, cex = 0.65, bty = "n")
}

corrs_cov = calc_corr_pc(model_pca, apply(X, 2, sd))

print(round(cbind(corrs_cov, Sum_of_Squares = rowSums(corrs_cov^2)), 3))

plot_circle(corrs_cov, "Covariance PCA")

# - The first two components explain 99.3% of the variance, and the scree plot suggests keeping two.
# - **PC1** mainly measures size. It is dominated by area and perimeter, and area, perimeter, width, length and groove length all have correlations with it between -0.86 and -1.00. Larger kernels have lower scores.
# - **PC2** is almost entirely the asymmetry coefficient (loading 0.99, correlation 0.96). More asymmetric kernels have higher scores.
# - **Compactness** is poorly represented, with only 39% of its variance explained by the two components.
# - In the score plot, PC1 separates Rosa (left) from Canadian (right), with Kama in between and overlapping both. PC2 helps to separate Kama from Canadian, as Canadian kernels tend to be more asymmetric.

# ======================================================================
# Task 5: Effect of Standardisation
# ======================================================================

# The PCA is repeated with every variable scaled to unit variance, which is the PCA of the correlation matrix.

model_pca_std = prcomp(X, scale. = TRUE)
lambda_std = model_pca_std$sdev^2
psi_std    = cumsum(lambda_std) / sum(lambda_std)
corrs_std  = calc_corr_pc(model_pca_std, 1)  # The scaled variables have unit standard deviation

print(data.frame(Component = paste0("PC", 1:p), Cumulative_Covariance = round(psi, 4), Cumulative_Correlation = round(psi_std, 4)), row.names = FALSE)

print(round(model_pca_std$rotation[, 1:2], 3))

par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))
plot_scores(model_pca$x, "Scores: Covariance PCA")
plot_scores(model_pca_std$x, "Scores: Correlation PCA")
plot_circle(corrs_cov, "Correlations: Covariance PCA")
plot_circle(corrs_std, "Correlations: Correlation PCA")

# After standardisation every variable has the same variance, so area no longer dominates only because of its scale.
# - The first two components explain 89.0% of the variance instead of 99.3%.
# - **PC1** is still a size component, but now gives similar weights to area, perimeter, width, length and groove length.
# - **PC2** is no longer almost only asymmetry. It contrasts compactness with the asymmetry coefficient and groove length.
# - Compactness, which has a tiny variance, now plays a visible role.
# Neither version is correct in general. Standardisation is reasonable here because the variables are measured in different units and have very different variances.

# ======================================================================
# Task 6: Factor Analysis
# ======================================================================

# A model with $q$ factors for $p$ variables is not over-parametrised if $(p - q)^2 \ge p + q$. For $p = 7$ this allows at most 3 factors. The models are fitted by maximum likelihood with a varimax rotation, and tested with the likelihood ratio statistic with Bartlett's correction.

q_max = max(which((p - 1:p)^2 >= p + 1:p))
models_fa = lapply(1:q_max, function(q) factanal(X, factors = q))

print(paste("Largest number of factors:", q_max))
writeLines("")
print(data.frame(
  Factors   = 1:q_max,
  Statistic = round(sapply(models_fa, function(m) m$STATISTIC), 1),
  df        = sapply(models_fa, function(m) m$dof),
  p_value   = signif(sapply(models_fa, function(m) m$PVAL), 3)
), row.names = FALSE)

uniqs = sapply(models_fa, function(m) m$uniquenesses)
colnames(uniqs) = paste(1:q_max, "Factors")
print("Specific variances:")
print(round(uniqs, 3))

print(models_fa[[q_max]]$loadings, cutoff = 0.3)

# - All three models are rejected by the likelihood ratio test, so none of them reproduces the correlation matrix within sampling error.
# - Several specific variances sit at the lower bound of 0.005 used by `factanal`. Such boundary solutions (Heywood cases) suggest that the model is not appropriate, even though the fitting function returns a result.
# - With 3 factors, the loadings can still be read as **size**, **compactness** and **asymmetry**. This is useful as a description, but not as a statistical model of the data.
# A likely reason is that some variables are almost exact functions of others, such as compactness of area and perimeter.

# ======================================================================
# Task 7: Classification and Clustering
# ======================================================================

# ---- Task 7.1: LDA and QDA on All Variables ----------------------------

# Linear and quadratic discriminant analysis (LDA and QDA) are evaluated by leave-one-out cross validation (LOOCV).

pred_lda = lda(X, y, CV = TRUE)$class
pred_qda = qda(X, y, CV = TRUE)$class

acc_lda = mean(pred_lda == y)
acc_qda = mean(pred_qda == y)

print(paste("LOOCV accuracy of LDA:", round(acc_lda, 3)))
print(paste("LOOCV accuracy of QDA:", round(acc_qda, 3)))
writeLines("")
print(table(True = y, LDA = pred_lda))

# ---- Task 7.2: LDA on Principal Components -----------------------------

# The PCA is fitted again in every fold, without the held-out instance.

calc_acc_pca_lda = function(k, scaled) {
  hits = sapply(1:n, function(i) {
    model = prcomp(X[-i, ], scale. = scaled)
    Z_fit = model$x[, 1:k, drop = FALSE]
    Z_new = predict(model, X[i, , drop = FALSE])[, 1:k, drop = FALSE]
    predict(lda(Z_fit, y[-i]), Z_new)$class == y[i]
  })
  return(mean(hits))
}

accs_cov = sapply(1:p, calc_acc_pca_lda, scaled = FALSE)
accs_std = sapply(1:p, calc_acc_pca_lda, scaled = TRUE)

print(data.frame(Components = 1:p, Variance_Covariance = round(psi, 4), Accuracy_Covariance = round(accs_cov, 3),
                 Variance_Correlation = round(psi_std, 4), Accuracy_Correlation = round(accs_std, 3)), row.names = FALSE)

par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
matplot(1:p, cbind(psi, psi_std), type = "b", pch = 16, lty = 1, col = c("black", "orange"),
        xlab = "Number of Components", ylab = "Proportion", main = "Cumulative Variance Explained")
legend("bottomright", legend = c("Covariance PCA", "Correlation PCA"), col = c("black", "orange"), lty = 1, pch = 16, cex = 0.8, bty = "n")
matplot(1:p, cbind(accs_cov, accs_std), type = "b", pch = 16, lty = 1, col = c("black", "orange"),
        xlab = "Number of Components", ylab = "Accuracy", main = "LOOCV Accuracy of PCA + LDA")
abline(h = acc_lda, lty = 2)
legend("bottomright", legend = c("Covariance PCA", "Correlation PCA", "LDA on all variables"), col = c("black", "orange", "black"), lty = c(1, 1, 2), pch = c(16, 16, NA), cex = 0.8, bty = "n")

# **High explained variance does not mean good classification**
# - With two components, covariance PCA explains 99.3% of the variance but gives an accuracy of 0.890, compared with 0.967 for LDA on all variables. Correlation PCA explains less variance (89.0%) but is more accurate with two components (0.914).
# - Covariance PCA reaches 0.962 with 4 components and 0.967 with 5. The third and fourth components explain only 0.67% of the variance together, but raise the accuracy from 0.890 to 0.962.
# PCA looks for directions of large variance without using the variety, so directions with little variance can still help to separate the varieties.
# LDA is also slightly more accurate than QDA (0.967 against 0.948). QDA estimates a separate covariance matrix for each variety from only 70 instances.

# ---- Task 7.3: K-Means Clustering --------------------------------------

# K-means with 3 clusters does not use the variety. Each cluster is afterwards matched to the variety that is most common in it.

calc_clus_kmeans = function(Z) {
  set.seed(SEED)
  model = kmeans(Z, centers = 3, nstart = N_START)
  tab = table(Cluster = model$cluster, Variety = y)
  acc = sum(apply(tab, 1, max)) / n
  return(list(cluster = model$cluster, tab = tab, acc = acc))
}

clus_raw = calc_clus_kmeans(X)
clus_std = calc_clus_kmeans(scale(X))

print("Original variables:")
print(clus_raw$tab)
print(paste("Agreement with the varieties:", round(clus_raw$acc, 3)))
writeLines("")
print("Standardised variables:")
print(clus_std$tab)
print(paste("Agreement with the varieties:", round(clus_std$acc, 3)))

# K-means agrees with the varieties for 89.5% of the kernels on the original variables, and for 91.9% on the standardised variables, without using the labels. As with the errors of LDA, all of the disagreement involves Kama, the variety in the middle. This figure is not a test of prediction, so it is not directly comparable with the LOOCV accuracies.
# **Answer to the question**
# Two dimensions already show the three varieties and give about 89% to 91% accuracy with LDA. About four or five covariance PCA components are needed to match the accuracy of all seven variables.
