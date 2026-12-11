# =====================================================================
#  Analyse bivariée : mortalité infantile x mortalité avant 5 ans (Cyril)
#  Variables : Infant_deaths     (décès avant 1 an pour 1000 naissances)
#              Under_five_deaths (décès avant 5 ans pour 1000 naissances)
#  Données   : année 2014, 179 pays
# =====================================================================

data <- read.table("data/data.csv", header = TRUE, sep = ",")

# On garde seulement 2014 (au cas où data.csv contient encore toutes les années)
data <- subset(data, Year == 2014)
data$Economy_status <- factor(data$Economy_status, levels = c("Developed", "Developing"))

x <- data$Infant_deaths
y <- data$Under_five_deaths

cat("Nombre de pays :", nrow(data), "\n\n")

# ---------------------------------------------------------------------
# 1. Analyse univariée rapide de chaque variable
# ---------------------------------------------------------------------
cat("=== Résumé Infant_deaths ===\n");     print(summary(x)); cat("Écart-type :", sd(x), "\n\n")
cat("=== Résumé Under_five_deaths ===\n"); print(summary(y)); cat("Écart-type :", sd(y), "\n\n")

png("figures/05_mortalite/premiere_version/1_histogrammes.png", width = 1000, height = 450)
par(mfrow = c(1, 2))
hist(x, breaks = 20, col = "skyblue",  main = "Mortalité infantile (2014)",
     xlab = "Décès < 1 an pour 1000 naissances", ylab = "Nombre de pays")
hist(y, breaks = 20, col = "salmon", main = "Mortalité avant 5 ans (2014)",
     xlab = "Décès < 5 ans pour 1000 naissances", ylab = "Nombre de pays")
invisible(dev.off())

# ---------------------------------------------------------------------
# 2. Nuage de points + droite de régression
# ---------------------------------------------------------------------
couleurs <- ifelse(data$Economy_status == "Developed", "blue", "red")

png("figures/05_mortalite/premiere_version/2_nuage_de_points.png", width = 800, height = 600)
plot(x, y, pch = 19, col = couleurs,
     main = "Mortalité avant 5 ans en fonction de la mortalité infantile (2014)",
     xlab = "Mortalité infantile (pour 1000)", ylab = "Mortalité avant 5 ans (pour 1000)")
modele <- lm(y ~ x)
abline(modele, lwd = 2)
abline(0, 1, lty = 2, col = "grey40")   # droite y = x (référence)
legend("topleft", legend = c("Developed", "Developing", "Régression", "y = x"),
       col = c("blue", "red", "black", "grey40"), pch = c(19, 19, NA, NA),
       lty = c(NA, NA, 1, 2), lwd = c(NA, NA, 2, 1))
invisible(dev.off())

# ---------------------------------------------------------------------
# 3. Corrélation
# ---------------------------------------------------------------------
cat("=== Covariance ===\n"); print(cov(x, y))
cat("\n=== Corrélation de Pearson (liaison linéaire) ===\n")
print(cor.test(x, y, method = "pearson"))
cat("=== Corrélation de Spearman (liaison monotone, robuste aux extrêmes) ===\n")
print(cor.test(x, y, method = "spearman", exact = FALSE))

# ---------------------------------------------------------------------
# 4. Régression linéaire : Under_five = a * Infant + b
# ---------------------------------------------------------------------
cat("=== Régression linéaire ===\n")
print(summary(modele))
cat("Équation : Under_five_deaths =", round(coef(modele)[2], 3), "* Infant_deaths +",
    round(coef(modele)[1], 3), "\n")
cat("R² =", round(summary(modele)$r.squared, 4), "\n\n")

png("figures/05_mortalite/premiere_version/3_residus.png", width = 800, height = 600)
plot(x, residuals(modele), pch = 19, col = couleurs,
     main = "Résidus de la régression", xlab = "Mortalité infantile", ylab = "Résidu")
abline(h = 0, lty = 2)
invisible(dev.off())

# ---------------------------------------------------------------------
# 5. Part des décès avant 5 ans qui ont lieu avant 1 an
# ---------------------------------------------------------------------
data$Part_infantile <- x / y
cat("=== Part des décès < 5 ans survenant avant 1 an ===\n")
print(summary(data$Part_infantile))

# ---------------------------------------------------------------------
# 6. Comparaison pays développés / en développement
# ---------------------------------------------------------------------
cat("\n=== Moyennes par statut économique ===\n")
print(aggregate(cbind(Infant_deaths, Under_five_deaths, Part_infantile) ~ Economy_status,
                data = data, FUN = mean))

cat("\n=== Corrélation par groupe ===\n")
for (g in levels(data$Economy_status)) {
  d <- subset(data, Economy_status == g)
  cat(g, ": r =", round(cor(d$Infant_deaths, d$Under_five_deaths), 4),
      " (n =", nrow(d), ")\n")
}

png("figures/05_mortalite/premiere_version/4_boxplots_statut.png", width = 1000, height = 450)
par(mfrow = c(1, 2))
boxplot(Infant_deaths ~ Economy_status, data = data, col = c("skyblue", "salmon"),
        main = "Mortalité infantile par statut", ylab = "Pour 1000 naissances", xlab = "")
boxplot(Under_five_deaths ~ Economy_status, data = data, col = c("skyblue", "salmon"),
        main = "Mortalité avant 5 ans par statut", ylab = "Pour 1000 naissances", xlab = "")
invisible(dev.off())

# Test de différence entre les deux groupes (Wilcoxon car distributions asymétriques)
cat("\n=== Test de Wilcoxon : Developed vs Developing ===\n")
print(wilcox.test(Under_five_deaths ~ Economy_status, data = data, exact = FALSE))

# ---------------------------------------------------------------------
# 7. Pays extrêmes
# ---------------------------------------------------------------------
cat("=== 5 pays avec la plus forte mortalité avant 5 ans ===\n")
print(head(data[order(-data$Under_five_deaths), c("Country", "Infant_deaths", "Under_five_deaths")], 5),
      row.names = FALSE)
cat("\n=== 5 pays avec la plus faible mortalité avant 5 ans ===\n")
print(head(data[order(data$Under_five_deaths), c("Country", "Infant_deaths", "Under_five_deaths")], 5),
      row.names = FALSE)
