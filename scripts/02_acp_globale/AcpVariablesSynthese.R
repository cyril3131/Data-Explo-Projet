d0 = read.table("data/data.csv", header = T, sep = ',')   # 1 ligne = 1 pays-année
View(d0)

library(FactoMineR)                      # install.packages("FactoMineR") la 1re fois

# ---------- MOYENNE PAR PAYS SUR LES ANNEES (1 ligne = 1 pays) ----------
# 5 variables : PIB, alcool, scolarité, malnutrition (maigreur), mortalité infantile
# Pour la malnutrition : Thinness_five_nine_years (5-9 ans). Pour les 10-19 ans,
# remplacer par "Thinness_ten_nineteen_years".
vars <- c("GDP_per_capita", "Alcohol_consumption", "Schooling",
          "Thinness_five_nine_years", "Infant_deaths")
vars                                     # contrôle : 5 variables

d <- aggregate(d0[, vars], by = list(Country = d0$Country), FUN = mean)
dim(d)                                   # contrôle : 179 lignes

# Statut de développement par pays (ne change pas au fil des années)
statut_pays <- tapply(as.character(d0$Economy_status), d0$Country, function(x) x[1])
statut <- factor(statut_pays[d$Country])
table(statut)                            # contrôle : 37 Developed / 142 Developing

rownames(d) <- d$Country
d <- d[, vars]

# ---------- ACP GLOBALE (5 VARIABLES, SANS BMI) ----------
res <- PCA(d, scale.unit = TRUE, ncp = 5, graph = FALSE)

res$eig                                  # valeur propre, % de variance, % cumulé
barplot(res$eig[, 2], names.arg = 1:nrow(res$eig), ylab = "% d'inertie")

res$var$cor        # corrélation de chaque variable avec les axes
res$var$cos2       # qualité de représentation
res$var$contrib    # contribution à la construction des axes (%)
dimdesc(res, axes = 1:2)

# ---------- K-MEANS : 2 CLASSES ----------
xs <- scale(as.matrix(d))                # centre et réduit toutes les variables
set.seed(1)
km <- kmeans(xs, centers = 2, nstart = 25)
km$size
round(km$betweenss / km$totss, 3)        # part d'inertie expliquée par les 2 classes

table(km$cluster, statut)                                  # classes contre Developed / Developing
round(prop.table(table(km$cluster, statut), 1) * 100)     # % de chaque statut dans chaque classe
aggregate(d, by = list(classe = km$cluster), FUN = mean)   # moyennes des variables par classe

# ---------- GRAPHIQUE 1 : CERCLE DES CORRELATIONS (VECTEURS SEULS) ----------
cv    <- res$var$cor[, 1:2]
theta <- seq(0, 2 * pi, length.out = 200)

dev.new()
plot(NULL, xlim = c(-1.2, 1.2), ylim = c(-1.2, 1.2), asp = 1,
     xlab = paste0("Axe 1 (", round(res$eig[1, 2], 1), " %)"),
     ylab = paste0("Axe 2 (", round(res$eig[2, 2], 1), " %)"),
     main = "Cercle des corrélations")
abline(h = 0, v = 0, lty = 3, col = "grey60")
lines(cos(theta), sin(theta), col = "grey50", lty = 2)
arrows(0, 0, cv[, 1], cv[, 2], length = 0.1, lwd = 2)
text(cv[, 1] * 1.1, cv[, 2] * 1.1, labels = rownames(cv), font = 2, cex = 0.7)

# ---------- GRAPHIQUE 2 : PLAN DE L'ACP + INDIVIDUS MOYENS ----------
coord <- res$ind$coord[, 1:2]            # coordonnées des pays sur les axes 1 et 2

# Individu moyen des pays Developed et des pays Developing
moy <- rbind(Developed  = colMeans(coord[statut == "Developed",  ]),
             Developing = colMeans(coord[statut == "Developing", ]))
moy                                      # contrôle : 2 lignes, 2 colonnes

dev.new()
plot(coord, col = c("blue", "red")[km$cluster], pch = ifelse(statut == "Developed", 17, 19),
     xlab = paste0("Axe 1 (", round(res$eig[1, 2], 1), " %)"),
     ylab = paste0("Axe 2 (", round(res$eig[2, 2], 1), " %)"),
     main = "ACP (5 variables) : classes k-means (couleur) et statut (forme)")
abline(h = 0, v = 0, lty = 3, col = "grey60")
text(coord[, 1], coord[, 2], labels = rownames(coord), cex = 0.5, pos = 3, col = "grey40")

points(moy[, 1], moy[, 2], pch = 23, bg = "yellow", col = "black", cex = 2.5, lwd = 2)
text(moy[, 1], moy[, 2], labels = rownames(moy), pos = 3, font = 2)

legend("topright", legend = c("Developed", "Developing"), pch = c(17, 19))
legend("bottomright", legend = paste("Classe", 1:2), col = c("blue", "red"), pch = 19)
