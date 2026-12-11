# =====================================================================
#  Qu'est-ce qu'un pays développé ? Croisement de deux analyses :
#   - ACP PIB / scolarité / espérance de vie (acp_pib_scolarite_esperance.R)
#   - analyse bivariée de la mortalité avant 5 ans (analyse_bivariee_mortalite.R)
#  Année : 2014 (même choix que l'ACP de Paul et changementVariable.R)
#  Packages : FactoMineR, factoextra, rpart, cluster
#  Marche lancé depuis la racine du projet OU depuis scripts/05_mortalite/
# =====================================================================

# install.packages(c("FactoMineR", "factoextra"))   # une seule fois
library(FactoMineR)
library(factoextra)
library(rpart)
library(cluster)

racine <- if (file.exists("data/data0.csv")) "." else "../.."
dossier_fig <- file.path(racine, "figures", "05_mortalite", "developpement")
dir.create(dossier_fig, showWarnings = FALSE, recursive = TRUE)
fig <- function(nom) file.path(dossier_fig, nom)

d <- subset(read.csv(file.path(racine, "data", "data0.csv")), Year == 2014)
rownames(d) <- d$Country
d$Statut  <- factor(ifelse(d$Economy_status_Developed == 1, "Developed", "Developing"))
d$log_GDP <- log(d$GDP_per_capita)
d$log_U5  <- log(d$Under_five_deaths)
couleur   <- ifelse(d$Statut == "Developed", "steelblue", "salmon")

# =====================================================================
# 1. Qui est "Developed" dans le dataset ?
# =====================================================================
cat("=== Statut x région ===\n")
print(table(d$Region, d$Statut))
cat("\nPays classés Developed :\n"); print(sort(d$Country[d$Statut == "Developed"]))

# =====================================================================
# 2. Quelle variable sépare le mieux les deux statuts ? (AUC)
#    AUC = probabilité qu'un pays développé tiré au hasard soit "mieux placé"
#    qu'un pays en développement tiré au hasard. 0,5 = aucun lien, 1 = séparation parfaite.
# =====================================================================
auc <- function(v) {
  x <- v[d$Statut == "Developed"]; y <- v[d$Statut == "Developing"]
  a <- mean(outer(x, y, ">")) + 0.5 * mean(outer(x, y, "=="))
  max(a, 1 - a)
}
vars_auc <- c("Under_five_deaths", "Infant_deaths", "Schooling", "Life_expectancy",
              "GDP_per_capita", "Alcohol_consumption", "Thinness_five_nine_years",
              "Adult_mortality", "Incidents_HIV", "Diphtheria", "Measles", "Polio",
              "BMI", "Hepatitis_B", "Population_mln")
tab_auc <- sort(sapply(vars_auc, function(v) auc(d[[v]])), decreasing = TRUE)
cat("\n=== AUC de chaque variable pour séparer Developed / Developing ===\n")
print(round(tab_auc, 3))

png(fig("1_auc_variables.png"), width = 900, height = 650, res = 110)
par(mar = c(5, 15, 3, 1))
barplot(rev(tab_auc), horiz = TRUE, las = 1, xlim = c(0.5, 1), xpd = FALSE,
        col = ifelse(rev(names(tab_auc)) %in% c("Under_five_deaths", "Infant_deaths"), "darkred", "grey60"),
        xlab = "AUC (0,5 = ne sépare pas, 1 = sépare parfaitement)",
        main = "Quelle variable sépare le mieux les deux statuts ? (2014)")
abline(v = 0.5)
dev.off()

# =====================================================================
# 3. L'ACP de Paul (log PIB, scolarité, espérance de vie) + mortalité < 5 ans
# =====================================================================
# 3a. U5 en variable supplémentaire : où tombe-t-elle dans l'ACP de Paul ?
acp_paul <- PCA(d[, c("log_GDP", "Schooling", "Life_expectancy", "log_U5")],
                quanti.sup = 4, graph = FALSE)
cat("\n=== ACP de Paul (log PIB) : variance des axes ===\n"); print(round(acp_paul$eig, 3))
cat("Corrélation de log(U5) avec les axes (variable supplémentaire) :\n")
print(round(acp_paul$quanti.sup$coord, 3))

# 3b. ACP enrichie : U5 devient active, les causes de la mortalité en supplémentaire
actives <- c("log_GDP", "Schooling", "Life_expectancy", "log_U5")
supp    <- c("Adult_mortality", "Incidents_HIV", "Thinness_five_nine_years",
             "Diphtheria", "Measles", "BMI", "Alcohol_consumption")
X <- d[, c(actives, supp, "Statut")]
acp <- PCA(X, quanti.sup = 5:11, quali.sup = 12, graph = FALSE)
cat("\n=== ACP enrichie : variance des axes ===\n"); print(round(acp$eig, 3))
cat("Corrélations variables actives / axes :\n");        print(round(acp$var$coord[, 1:2], 3))
cat("Corrélations variables supplémentaires / axes :\n"); print(round(acp$quanti.sup$coord[, 1:2], 3))

score <- acp$ind$coord[, 1]        # axe 1 = "indice de développement"
cat("\neta² axe 1 ~ statut :", round(summary(lm(score ~ d$Statut))$r.squared, 3),
    "| axe 1 ~ région :", round(summary(lm(score ~ d$Region))$r.squared, 3), "\n")
cat("AUC de l'axe 1 :", round(auc(score), 3), "\n")

png(fig("2_cercle_correlations.png"), width = 800, height = 800, res = 110)
print(fviz_pca_var(acp, col.var = "black", col.quanti.sup = "darkred", repel = TRUE,
                   title = "ACP enrichie : variables actives (noir) et supplémentaires (rouge)"))
dev.off()

# =====================================================================
# 4. Le développement est un continuum : classement des pays sur l'axe 1
# =====================================================================
o <- order(-score)
classement <- data.frame(Pays = d$Country[o], Statut = d$Statut[o],
                         Region = d$Region[o], Score_axe1 = round(score[o], 2))
cat("\n=== 45 premiers pays sur l'axe 1 ===\n"); print(head(classement, 45), row.names = FALSE)
seuil_dev <- min(score[d$Statut == "Developed"])
cat("Pays 'Developing' mieux placés que le moins bien placé des 'Developed' :",
    sum(score[d$Statut == "Developing"] > seuil_dev), "\n")
cat("Rang de la France :", which(classement$Pays == "France"), "\n")

png(fig("3_continuum_axe1.png"), width = 1100, height = 550, res = 110)
par(mar = c(3, 4, 3, 1))
barplot(score[o], col = couleur[o], border = NA, space = 0.15, names.arg = "",
        ylim = c(min(score) - 0.2, max(score) + 1.6),
        ylab = "Score sur l'axe 1 (indice de développement)",
        main = "Les 179 pays classés sur l'axe 1 de l'ACP (2014)")
abline(h = 0)
a_nommer <- c("Singapore", "Qatar", "Cuba", "Chile", "Bulgaria", "Romania", "France")
for (p in a_nommer) {
  i <- which(d$Country[o] == p); x <- i * 1.15 - 0.5
  text(x, score[o][i] + 0.25, p, srt = 90, adj = 0, cex = 0.7)
}
legend("topright", c("Developed", "Developing"), fill = c("steelblue", "salmon"), border = NA)
dev.off()

# =====================================================================
# 5. Une règle simple ? Arbre de décision sur toutes les variables
# =====================================================================
arbre <- rpart(Statut ~ GDP_per_capita + Schooling + Life_expectancy + Under_five_deaths +
                 Adult_mortality + Incidents_HIV + Alcohol_consumption + BMI +
                 Thinness_five_nine_years + Measles + Diphtheria,
               data = d, method = "class")
cat("\n=== Arbre de décision ===\n"); print(arbre)
pred_arbre <- predict(arbre, type = "class")
print(table(Reel = d$Statut, Predit = pred_arbre))
cat("Bien classés :", round(100 * mean(pred_arbre == d$Statut), 1), "%\n")
cat("Erreurs :\n"); print(d$Country[pred_arbre != d$Statut])

# seuils trouvés par l'arbre (lus dans l'arbre, pour le graphique)
s_U5  <- arbre$splits["Under_five_deaths", "index"][1]
s_GDP <- arbre$splits["GDP_per_capita", "index"][1]

png(fig("4_regle_U5_PIB.png"), width = 900, height = 700, res = 110)
plot(d$GDP_per_capita, d$Under_five_deaths, log = "xy", pch = 19, col = couleur,
     xlab = "PIB par habitant (USD, échelle log)", ylab = "Mortalité < 5 ans (pour 1000, échelle log)",
     main = "La règle de l'arbre : U5 < 7,3 ‰ et PIB > 12 000 $ (2014)")
abline(h = s_U5, v = s_GDP, lty = 2)
rect(s_GDP, 0.1, 1e6, s_U5, col = rgb(0.27, 0.51, 0.71, 0.12), border = NA)
erreurs <- d$Country[pred_arbre != d$Statut]
autres  <- c("Singapore", "Qatar", "Cuba", "Chile")
lab <- d$Country %in% c(erreurs, autres)
text(d$GDP_per_capita[lab], d$Under_five_deaths[lab], d$Country[lab], pos = 4, cex = 0.65)
legend("topright", c("Developed", "Developing", "zone 'développé' de l'arbre"),
       col = c("steelblue", "salmon", NA), pch = c(19, 19, NA),
       fill = c(NA, NA, rgb(0.27, 0.51, 0.71, 0.12)), border = NA)
dev.off()

# =====================================================================
# 6. Groupes naturels : k-means sur le plan 1-2 de l'ACP enrichie
# =====================================================================
coord <- acp$ind$coord[, 1:2]
for (k in 2:5) {
  set.seed(123); kk <- kmeans(coord, centers = k, nstart = 50)
  cat("k =", k, ": silhouette moyenne =", round(mean(silhouette(kk$cluster, dist(coord))[, 3]), 3), "\n")
}
set.seed(123); km <- kmeans(coord, centers = 3, nstart = 50)
# on nomme les groupes du plus développé au moins développé (axe 1)
rang <- rank(-km$centers[, 1])
noms <- c("1-Haut", "2-Intermédiaire", "3-Bas")[rang]
groupe <- factor(noms[km$cluster], levels = c("1-Haut", "2-Intermédiaire", "3-Bas"))
cat("\n=== 3 groupes k-means ===\n")
print(table(Groupe = groupe, Statut = d$Statut))
print(aggregate(d[, c("GDP_per_capita", "Schooling", "Life_expectancy", "Under_five_deaths")],
                by = list(Groupe = groupe), FUN = median))
print(table(d$Region, groupe))
cat("Developing dans le groupe Haut :\n"); print(sort(d$Country[groupe == "1-Haut" & d$Statut == "Developing"]))
cat("Developed hors du groupe Haut :\n");  print(d$Country[groupe != "1-Haut" & d$Statut == "Developed"])

png(fig("5_kmeans_3_groupes.png"), width = 900, height = 700, res = 110)
pch_g <- c(17, 15, 19)[as.integer(groupe)]
plot(coord, pch = pch_g, col = couleur,
     xlab = paste0("Axe 1 (", round(acp$eig[1, 2], 1), " %) : développement"),
     ylab = paste0("Axe 2 (", round(acp$eig[2, 2], 1), " %)"),
     main = "3 groupes k-means (forme) et statut officiel (couleur), 2014")
abline(h = 0, v = 0, col = "grey80")
ex <- d$Country %in% c(as.character(d$Country[groupe == "1-Haut" & d$Statut == "Developing"]),
                       as.character(d$Country[groupe != "1-Haut" & d$Statut == "Developed"]))
text(coord[ex, 1], coord[ex, 2], d$Country[ex], pos = 3, cex = 0.6)
legend("bottomleft", c("Haut", "Intermédiaire", "Bas", "Developed", "Developing"),
       pch = c(17, 15, 19, 19, 19), col = c("grey30", "grey30", "grey30", "steelblue", "salmon"), cex = 0.8)
dev.off()

cat("\nFigures enregistrées dans", dossier_fig, "\n")
