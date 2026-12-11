# =====================================================================
# ACP simple : PIB/hab. + scolarité + espérance de vie
# Variable illustrative : statut économique (Developed / Developing)
# Année : 2014 (même choix que dans changementVariable.R)
# =====================================================================

# install.packages(c("FactoMineR", "factoextra"))   # à faire une seule fois
library(FactoMineR)
library(factoextra)

# ---- 1. Données --------------------------------------------------------
data <- read.csv("data/data.csv")
d <- subset(data, Year == 2014)          # data.csv contient 2000-2015 -> on garde 2014
rownames(d) <- d$Country                 # les pays deviennent les noms de lignes

d$Economy_status <- factor(d$Economy_status)
cat("Pays :", nrow(d), "| NA :", sum(is.na(d[, c("GDP_per_capita", "Schooling", "Life_expectancy")])), "\n")
print(table(d$Economy_status))

# ---- 2. Statistiques descriptives -------------------------------------
vars <- c("GDP_per_capita", "Schooling", "Life_expectancy")
print(summary(d[, vars]))
print(aggregate(d[, vars], by = list(Statut = d$Economy_status), FUN = mean))
print(aggregate(d[, vars], by = list(Statut = d$Economy_status), FUN = median))

# asymétrie du PIB (justifie la variante log)
asym <- function(x) mean((x - mean(x))^3) / sd(x)^3
print(sapply(d[, vars], asym))

# corrélations
print(round(cor(d[, vars]), 3))                        # Pearson
print(round(cor(d[, vars], method = "spearman"), 3))   # Spearman

# ---- 3. ACP simple -----------------------------------------------------
X <- d[, c(vars, "Economy_status")]
res <- PCA(X, quali.sup = 4, scale.unit = TRUE, graph = FALSE)

print(round(res$eig, 3))              # valeurs propres, % variance, cumul
print(round(res$var$coord, 3))        # corrélations variables-axes
print(round(res$var$contrib, 1))      # contributions (%)
print(round(res$var$cos2, 3))         # qualité de représentation
print(res$quali.sup$coord)            # barycentres des groupes
print(res$quali.sup$v.test)           # valeurs-test des modalités
print(dimdesc(res, axes = 1:2))       # variables significativement liées aux axes

# ---- 4. Graphiques -----------------------------------------------------
fviz_eig(res, addlabels = TRUE, ylim = c(0, 100))

fviz_pca_var(res, col.var = "cos2", repel = TRUE)

fviz_pca_ind(res,
             habillage = "Economy_status",   # couleur selon le statut
             addEllipses = TRUE, ellipse.type = "confidence",
             label = "none")

# même plan, avec quelques pays nommés (les plus extrêmes sur l'axe 1)
ext <- names(sort(res$ind$coord[, 1]))[c(1:3, (nrow(d) - 2):nrow(d))]
fviz_pca_ind(res, habillage = "Economy_status",
             select.ind = list(name = ext), repel = TRUE)

# ---- 5. Variante : PIB en log (le PIB est très asymétrique) ----------
d$log_GDP <- log(d$GDP_per_capita)
X2 <- d[, c("log_GDP", "Schooling", "Life_expectancy", "Economy_status")]
res2 <- PCA(X2, quali.sup = 4, scale.unit = TRUE, graph = FALSE)

print(round(res2$eig, 3))
print(round(res2$var$coord, 3))
print(res2$quali.sup$v.test)
fviz_pca_biplot(res2, habillage = "Economy_status", label = "var", repel = TRUE)

# ---- 6. Test simple : l'axe 1 sépare-t-il les deux groupes ? --------
score1 <- res$ind$coord[, 1]
print(t.test(score1 ~ d$Economy_status))        # Welch
print(wilcox.test(score1 ~ d$Economy_status))   # version non paramétrique
eta2 <- summary(lm(score1 ~ d$Economy_status))$r.squared
cat("Rapport de corrélation (eta²) axe 1 / statut :", round(eta2, 3), "\n")

# ---- 7. Individu moyen de chaque statut, projeté dans l'ACP ----------
# On calcule le profil moyen (PIB, scolarité, espérance de vie) de chaque statut,
# puis on le projette comme individu SUPPLÉMENTAIRE : il ne participe pas aux axes.
moy <- aggregate(d[, vars], by = list(Economy_status = d$Economy_status), FUN = mean)
rownames(moy) <- paste0("Moyen_", moy$Economy_status)
moy$Economy_status <- factor(moy$Economy_status, levels = levels(d$Economy_status))
moy <- moy[, c(vars, "Economy_status")]
print(moy)                                     # profils moyens, unités d'origine

Xplus <- rbind(X, moy)
res3 <- PCA(Xplus, quali.sup = 4, ind.sup = (nrow(X) + 1):nrow(Xplus),
            scale.unit = TRUE, graph = FALSE)

print(round(res3$ind.sup$coord, 3))            # coordonnées des individus moyens
print(round(res3$ind.sup$cos2, 3))             # qualité de représentation (cos²)
print(round(res3$quali.sup$coord, 3))          # = barycentres : mêmes valeurs

# distance entre les deux individus moyens dans le plan 1-2
cm <- res3$ind.sup$coord[, 1:2]
print(dist(cm))

# graphique : pays en couleur + individus moyens en noir
p <- fviz_pca_ind(res3, habillage = "Economy_status", label = "none", alpha.ind = 0.4)
fviz_add(p, cm, geom = c("point", "text"), color = "black", pointsize = 4)

# classement par « individu moyen le plus proche » (plan 1-2)
sc <- res3$ind$coord[, 1:2]
d1 <- rowSums(sweep(sc, 2, cm[1, ])^2)          # distance au moyen Developed
d2 <- rowSums(sweep(sc, 2, cm[2, ])^2)          # distance au moyen Developing
pred <- ifelse(d1 < d2, "Developed", "Developing")
print(table(Reel = d$Economy_status, Predit = pred))
cat("Part de pays bien classés :", round(mean(pred == d$Economy_status), 3), "\n")

# ---- 8. Deux clusters k-means dans le plan de l'ACP ------------------
# Graphique 1 (cercle des variables) : fviz_pca_var(res, col.var = "black", repel = TRUE)
# Graphique 2 (nuage + k-means + individus moyens) : ci-dessous.
# install.packages(c("cluster", "mclust", "ggplot2"))   # une seule fois
library(cluster)
library(mclust)
library(ggplot2)

set.seed(123)
coord <- res$ind$coord[, 1:2]                    # coordonnées des pays sur Dim 1-2
km <- kmeans(coord, centers = 2, nstart = 50)

# on nomme A le cluster dont le centre est le plus à droite sur Dim 1
ordre <- order(km$centers[, 1], decreasing = TRUE)
nom <- c("A", "B")[match(seq_len(2), ordre)]
cl <- factor(nom[km$cluster], levels = c("A", "B"))

print(table(cl))                                           # tailles
print(table(Statut = d$Economy_status, Cluster = cl))      # clusters vs statut
print(aggregate(d[, vars], by = list(Cluster = cl), FUN = mean))   # profils moyens
cat("Inertie inter / totale :", round(km$betweenss / km$totss, 3), "\n")
cat("Indice de Rand ajusté (clusters vs statut) :",
    round(adjustedRandIndex(cl, d$Economy_status), 3), "\n")

# k = 2 est-il un bon choix ? silhouette moyenne pour k = 2 à 5
for (k in 2:5) {
  kk <- kmeans(coord, centers = k, nstart = 50)
  s <- mean(silhouette(kk$cluster, dist(coord))[, 3])
  cat("k =", k, ": silhouette moyenne =", round(s, 3), "\n")
}

# graphique : couleur = cluster, forme = statut, ◆ = centres, * = individus moyens
df <- data.frame(Dim1 = coord[, 1], Dim2 = coord[, 2], Cluster = cl, Statut = d$Economy_status)
centres <- aggregate(cbind(Dim1, Dim2) ~ Cluster, data = df, FUN = mean)
moyens  <- aggregate(cbind(Dim1, Dim2) ~ Statut,  data = df, FUN = mean)   # = barycentres

ggplot(df, aes(Dim1, Dim2)) +
  geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
  geom_point(aes(colour = Cluster, shape = Statut), size = 2.5, alpha = 0.8) +
  geom_point(data = centres, aes(colour = Cluster), shape = 18, size = 7) +
  geom_point(data = moyens, shape = 8, size = 6, stroke = 1.6) +
  geom_text(data = moyens, aes(label = paste("Individu moyen", Statut)), vjust = -1.4, fontface = "bold") +
  labs(x = paste0("Dim 1 (", round(res$eig[1, 2], 1), " %)"),
       y = paste0("Dim 2 (", round(res$eig[2, 2], 1), " %)"),
       title = "ACP des pays : 2 clusters k-means et individus moyens des statuts") +
  theme_minimal()
