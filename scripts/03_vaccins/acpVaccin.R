d0 = read.table("data/data.csv", header=T,sep=',') #ouverture du fichier (1 ligne = 1 pays-année)
View(d0) #affichage du tableau en entier

#vaccin avec les morts (antoine)
#vaccins :
# - Hepatitis_B
#- Measles
#- Polio
#- Diphtheria

library(FactoMineR)                      # install.packages("FactoMineR") la 1re fois

# ---------- MOYENNE PAR PAYS SUR LES ANNEES (1 ligne = 1 pays) ----------
vars <- c("Hepatitis_B", "Measles", "Polio", "Diphtheria", "Adult_mortality")
d <- aggregate(d0[, vars], by = list(Country = d0$Country), FUN = mean)   # moyenne de chaque variable par pays
dim(d)                                   # contrôle : 179 lignes

# Statut de développement par pays (il ne change pas au fil des années)
statut_pays <- tapply(as.character(d0$Economy_status), d0$Country, function(x) x[1])
statut <- factor(statut_pays[d$Country]) # dans le même ordre que les lignes de d
table(statut)                            # contrôle : 37 Developed / 142 Developing

rownames(d) <- d$Country        # remplace Country par le nom de ta colonne
d <- d[, vars]
View(d)                                  # tableau des moyennes par pays

res <- PCA(d, scale.unit = TRUE, ncp = 5, graph = FALSE)
plot(res, choix = "var")

res$eig                                        # valeur propre, % de variance, % cumulé
barplot(res$eig[, 2], names.arg = 1:5, ylab = "% d'inertie")

res$var$cor        # coordonnée = corrélation de la variable avec l'axe
res$var$cos2       # qualité de représentation = cor² (somme sur les axes = 1)
res$var$contrib    # contribution à la construction de l'axe, en % (somme par axe = 100)
plot(res, choix = "var")     # cercle des corrélations

res$ind$coord      # coordonnées des pays sur les axes
res$ind$cos2       # qualité de représentation de chaque pays
res$ind$contrib    # contribution de chaque pays aux axes
plot(res, choix = "ind")                        # tous les pays avec leur nom
plot(res, choix = "ind", select = "cos2 0.7")   # seulement les pays bien représentés
plot(res, choix = "ind", select = "contrib 15") # les 15 pays qui contribuent le plus

dimdesc(res, axes = 1:2)       # variables les plus liées à chaque axe
head(res$ind$coord[order(res$ind$coord[, 1]), 1:2], 5)   # 5 pays les plus à gauche sur l'axe 1


plot(res, choix = "ind", label = "none")           # points seuls, sans noms

# ---------- CLUSTERING SUR LES 4 VACCINS ----------
vacc <- d[, c("Hepatitis_B", "Measles", "Polio", "Diphtheria")]
xs   <- scale(as.matrix(vacc))            # centre et réduit
k    <- 2                                 # 2 classes pour comparer à Developed/Developing (essaie aussi 3)

# CAH
distance <- dist(xs, "euclidean")
h <- hclust(distance, "ward.D2")
plot(tail(h$height, 15), type = "b")      # 15 dernières hauteurs : chercher le saut
plot(h, hang = -1, cex = 0.5)             # dendrogramme avec les noms de pays
rect.hclust(h, k = k)
cl_cah <- cutree(h, k = k)

# k-means : choix de k puis classes
set.seed(1)
ie <- sapply(1:8, function(j) {
  m <- kmeans(xs, centers = j, nstart = 25)
  m$betweenss / m$totss
})
round(ie, 3)
plot(1:8, ie, type = "b", xlab = "k", ylab = "Inertie expliquée")
km <- kmeans(xs, centers = k, nstart = 25)
km$size

# Comparaison avec le statut de développement
table(cl_cah, statut)
table(km$cluster, statut)
round(prop.table(table(km$cluster, statut), 1) * 100)   # % de Developed/Developing par classe
table(cl_cah, km$cluster)                                # CAH contre k-means

# Moyennes des vaccins par classe (pour nommer les classes)
aggregate(vacc, by = list(classe = km$cluster), FUN = mean)

# Classes sur le plan de l'ACP (couleur = classe, forme = statut)
plot(res$ind$coord[, 1:2], col = km$cluster,
     pch = ifelse(statut == "Developed", 17, 19), xlab = "Axe 1", ylab = "Axe 2")
coord <- res$ind$coord[, 1:2]                      # coordonnées des pays sur les axes 1 et 2

# Individu moyen des pays Developed et des pays Developing
moy <- rbind(Developed  = colMeans(coord[statut == "Developed",  ]),
             Developing = colMeans(coord[statut == "Developing", ]))
moy                                                # contrôle : 2 lignes, 2 colonnes

points(moy[, 1], moy[, 2], pch = 23, bg = "yellow", col = "black", cex = 2.5, lwd = 2)
text(moy[, 1], moy[, 2], labels = rownames(moy), pos = 3, font = 2)
legend("topright", legend = c("Developed", "Developing"), pch = c(17, 19))

# ---------- CERCLE DES CORRELATIONS : SEULEMENT LES VECTEURS DES VARIABLES ----------
cv <- res$var$cor[, 1:2]                  # corrélations variables-axes = coordonnées des flèches

plot(NULL, xlim = c(-1.2, 1.2), ylim = c(-1.2, 1.2), asp = 1,
     xlab = "Axe 1", ylab = "Axe 2")
abline(h = 0, v = 0, lty = 3, col = "grey60")      # repère (axes)

theta <- seq(0, 2 * pi, length.out = 200)
lines(cos(theta), sin(theta), col = "grey50", lty = 2)    # cercle de rayon 1

arrows(0, 0, cv[, 1], cv[, 2], length = 0.1, col = "black", lwd = 2)
text(cv[, 1] * 1.1, cv[, 2] * 1.1, labels = rownames(cv), font = 2, cex = 0.9)

# =====================================================================
# ---------- COMPARAISON : ACP SUR LES MOYENNES vs ACP SUR 2014 ----------
# =====================================================================
d14 <- d0[d0$Year == 2014, ]                       # une seule année : 1 ligne par pays (179 lignes)
rownames(d14) <- d14$Country
statut14 <- factor(d14$Economy_status)
d14 <- d14[, vars]

res14 <- PCA(d14, scale.unit = TRUE, ncp = 5, graph = FALSE)

# Le signe d'un axe est arbitraire : on aligne l'ACP 2014 sur l'ACP des moyennes
# pour que les deux graphiques soient comparables (sinon un axe peut sembler "retourné")
for (a in 1:2) {
  if (sum(res$var$cor[, a] * res14$var$cor[, a]) < 0) {
    res14$var$cor[, a]   <- -res14$var$cor[, a]
    res14$ind$coord[, a] <- -res14$ind$coord[, a]
  }
}

# Valeurs numériques côte à côte
round(cbind(moyennes = res$eig[, 2], an2014 = res14$eig[, 2]), 1)       # % d'inertie par axe
round(cbind(moyennes = res$var$cor[, 1:2], an2014 = res14$var$cor[, 1:2]), 2)   # corrélations avec les axes 1 et 2

# Fonction qui dessine un cercle des corrélations (vecteurs seuls)
cercle <- function(r, titre) {
  cv <- r$var$cor[, 1:2]
  plot(NULL, xlim = c(-1.2, 1.2), ylim = c(-1.2, 1.2), asp = 1,
       xlab = "Axe 1", ylab = "Axe 2", main = titre)
  abline(h = 0, v = 0, lty = 3, col = "grey60")
  lines(cos(theta), sin(theta), col = "grey50", lty = 2)
  arrows(0, 0, cv[, 1], cv[, 2], length = 0.1, lwd = 2)
  text(cv[, 1] * 1.1, cv[, 2] * 1.1, labels = rownames(cv), font = 2, cex = 0.8)
}

# Fonction qui dessine le plan des pays (couleur = statut)
plan <- function(r, st, titre) {
  co <- r$ind$coord[, 1:2]
  plot(co, col = ifelse(st == "Developed", "blue", "red"),
       pch = ifelse(st == "Developed", 17, 19),
       xlab = "Axe 1", ylab = "Axe 2", main = titre)
  abline(h = 0, v = 0, lty = 3, col = "grey60")
  text(co[, 1], co[, 2], labels = rownames(co), cex = 0.5, pos = 3, col = "grey40")
  legend("topright", legend = c("Developed", "Developing"),
         col = c("blue", "red"), pch = c(17, 19), cex = 0.8)
}

# Cercles côte à côte
dev.new(width = 12, height = 6)
par(mfrow = c(1, 2))
cercle(res,   "Moyennes 2000-2015 par pays")
cercle(res14, "Année 2014")

# Plans des pays côte à côte
dev.new(width = 12, height = 6)
par(mfrow = c(1, 2))
plan(res,   statut,   "Pays : moyennes 2000-2015")
plan(res14, statut14, "Pays : année 2014")

par(mfrow = c(1, 1))                               # retour à un graphique par fenêtre
