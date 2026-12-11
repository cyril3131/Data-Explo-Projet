# =====================================================================
#  Projet Data Exploration - ING1 IN - Groupe de projet n°2
#  Rapport fusionné : « Qu'est-ce qui distingue un pays développé
#  d'un pays en développement, et ce clivage suffit-il à expliquer
#  les écarts d'espérance de vie ? »
#  Jeu : Life Expectancy (WHO) Fixed, 179 pays x 2000-2015 (data.csv)
#  Méthodes du cours uniquement : Tukey, variance (diviseur n), eta²,
#  chi² comparé au seuil, r de Pearson, droite de régression, ACP
#  (FactoMineR), kmeans et CAH (Ward).
#  Lancer depuis la racine du projet (ouvrir Data-Explo-Projet.Rproj)
#  Sorties : figures et tableaux dans figures/06_rapport_final/
# =====================================================================
library(FactoMineR)
set.seed(123)
dossier_fig <- file.path("figures", "06_rapport_final")
dir.create(dossier_fig, showWarnings = FALSE, recursive = TRUE)
png_open <- function(nom, w = 1600, h = 1100) png(file.path(dossier_fig, nom), width = w, height = h, res = 200)

# --- Fonctions du cours ----------------------------------------------
var_c <- function(x) mean((x - mean(x))^2)
sd_c  <- function(x) sqrt(var_c(x))
cor_c <- function(x, y) mean((x - mean(x)) * (y - mean(y))) / (sd_c(x) * sd_c(y))
eta2  <- function(y, g) { nk <- tapply(y, g, length); mk <- tapply(y, g, mean)
                          sum(nk * (mk - mean(y))^2) / length(y) / var_c(y) }
tukey <- function(x) { q <- unname(quantile(x, c(.25, .75))); c(m = q[1] - 1.5 * (q[2] - q[1]), M = q[2] + 1.5 * (q[2] - q[1])) }
pct_atyp <- function(x) 100 * mean(x < tukey(x)["m"] | x > tukey(x)["M"])
COL_S <- c(Developed = "#2E7D32", Developing = "#E67E22")

# =====================================================================
#  II. DONNÉES
# =====================================================================
d <- read.csv(file.path("data", "data.csv"), stringsAsFactors = TRUE)
d$log_GDP <- log10(d$GDP_per_capita)
cat("===== II. Contrôles =====\n")
cat("Dimensions :", dim(d), " NA :", sum(is.na(d)), " doublons :", sum(duplicated(d[, c("Country", "Year")])), "\n")
cat("Measles = 64 :", sum(d$Measles == 64), "lignes ; pays à Measles constante 16 ans :",
    sum(tapply(d$Measles, d$Country, function(x) length(unique(x)) == 1)), "\n")
cat("Pays à VIH constant 16 ans :", sum(tapply(d$Incidents_HIV, d$Country, function(x) length(unique(x)) == 1)), "\n")
d <- d[order(d$Country, d$Year), ]
same <- sapply(2001:2015, function(a) 100 * mean(d$Schooling[d$Year == a] == d$Schooling[d$Year == a - 1]))
cat("Schooling identique à l'année précédente (%) : 2001-2014 entre", round(min(same[-15]), 1), "et",
    round(max(same[-15]), 1), "; 2015 :", round(same[15], 1), "\n")
print(d[d$Country == "Eritrea" & d$Year >= 2014, c("Country", "Year", "Population_mln", "GDP_per_capita")])

# Tableau « une ligne par pays » : moyenne 2000-2015 de chaque variable
quanti <- c("Life_expectancy", "Infant_deaths", "Under_five_deaths", "Adult_mortality",
            "Alcohol_consumption", "Hepatitis_B", "Measles", "BMI", "Polio", "Diphtheria",
            "Incidents_HIV", "GDP_per_capita", "Population_mln",
            "Thinness_ten_nineteen_years", "Thinness_five_nine_years", "Schooling")
p <- aggregate(d[quanti], by = list(Country = d$Country), FUN = mean)
p <- merge(p, unique(d[, c("Country", "Region", "Economy_status")]), by = "Country")
p$log_GDP <- log10(p$GDP_per_capita)
rownames(p) <- as.character(p$Country)
zone <- function(r) factor(ifelse(r == "Africa", "Afrique",
              ifelse(r %in% c("North America", "Central America and Caribbean", "South America"), "Amériques",
              ifelse(r %in% c("European Union", "Rest of Europe"), "Europe", "Asie, Moyen-Orient, Océanie"))))
p$Zone <- zone(p$Region)
cat("Tableau par pays :", nrow(p), "pays\n")

# =====================================================================
#  III.A UNIVARIÉ (n = 2864 pays-années)
# =====================================================================
cat("\n===== III.A Univarié =====\n")
res <- t(sapply(d[quanti], function(x) c(min = min(x), Q1 = unname(quantile(x, .25)), med = median(x),
          moy = mean(x), Q3 = unname(quantile(x, .75)), max = max(x), sd = sd_c(x),
          CV = 100 * sd_c(x) / mean(x), atyp = pct_atyp(x))))
print(round(res, 2)); write.csv(round(res, 2), file.path(dossier_fig, "univarie.csv"))
LE <- d$Life_expectancy
cat("LE moy", round(mean(LE), 2), "med", median(LE), "sd", round(sd_c(LE), 2), "Tukey", round(tukey(LE), 2), "\n")
ma <- tapply(LE, d$Year, mean); sa <- tapply(LE, d$Year, sd_c)
cat("LE 2000 :", round(ma[1], 2), "(sd", round(sa[1], 2), ") 2015 :", round(ma[16], 2), "(sd", round(sa[16], 2), ")\n")
cat("U5 moyenne 2000 :", round(mean(d$Under_five_deaths[d$Year == 2000]), 1), " 2015 :", round(mean(d$Under_five_deaths[d$Year == 2015]), 1), "\n")
cat("Pays extrêmes (moyenne 2000-2015) LE :", head(rownames(p)[order(p$Life_expectancy)], 3), "|", tail(rownames(p)[order(p$Life_expectancy)], 3), "\n")
cat("U5 max (moyennes) :\n"); print(round(head(sort(p$Under_five_deaths, decreasing = TRUE) , 5), 1))
print(head(rownames(p)[order(-p$Under_five_deaths)], 5))
cat("PIB moy", round(mean(d$GDP_per_capita)), "med", median(d$GDP_per_capita), "\n")
nb <- floor(1 + 10 * log10(nrow(d)) / 3)

png_open("f1_LE.png", 1800, 850)
par(mfrow = c(1, 2))
hist(LE, breaks = nb, col = "#4C72B0", border = "white", main = "Espérance de vie (2000-2015)",
     xlab = "Années", ylab = "Nombre de pays-années")
abline(v = mean(LE), col = "red", lwd = 2, lty = 2); abline(v = median(LE), col = "darkgreen", lwd = 2)
legend("topleft", c("moyenne", "médiane"), col = c("red", "darkgreen"), lty = c(2, 1), lwd = 2, bty = "n", cex = .8)
plot(2000:2015, ma, type = "b", pch = 19, col = "#4C72B0", ylim = c(60, 76), xlab = "Année",
     ylab = "Années", main = "Moyenne mondiale par année")
arrows(2000:2015, ma - sa / 2, 2000:2015, ma + sa / 2, angle = 90, code = 3, length = .03, col = "grey50")
dev.off()

png_open("f2_PIB.png", 1800, 800)
par(mfrow = c(1, 2))
hist(d$GDP_per_capita, breaks = nb, col = "#DD8452", border = "white", main = "PIB par habitant (brut)",
     xlab = "US $", ylab = "Nombre de pays-années")
hist(d$log_GDP, breaks = nb, col = "#55A868", border = "white", main = "PIB par habitant (log10)",
     xlab = "log10(US $)", ylab = "Nombre de pays-années")
dev.off()

# =====================================================================
#  III.B.1 QUALI x QUALI : région x statut (1 ligne = 1 pays)
# =====================================================================
cat("\n===== III.B.1 Région x statut =====\n")
print(addmargins(table(p$Region, p$Economy_status)))
tc <- table(p$Zone, p$Economy_status); print(addmargins(tc))
t_ij <- outer(rowSums(tc), colSums(tc)) / sum(tc)
chi2 <- sum((tc - t_ij)^2 / t_ij); ddl <- (nrow(tc) - 1) * (ncol(tc) - 1)
cat("t_ij min :", round(min(t_ij), 1), " chi2 =", round(chi2, 1), " ddl =", ddl, " seuil =", round(qchisq(.95, ddl), 2), "\n")
print(round(100 * prop.table(tc, 1), 1))
png_open("f3_zone_statut.png", 1600, 900)
par(mar = c(4, 4, 3, 9), xpd = TRUE)
barplot(t(100 * prop.table(tc, 1)), col = COL_S, ylab = "% des pays de la zone",
        main = "Statut économique selon la zone (profils lignes)", cex.names = .7)
legend("right", inset = -0.28, names(COL_S), fill = COL_S, bty = "n", cex = .8)
dev.off()

# =====================================================================
#  III.B.2 QUALI x QUANTI (n = 2864)
# =====================================================================
cat("\n===== III.B.2 Quali x quanti =====\n")
decomp <- function(y, g) { nk <- tapply(y, g, length); mk <- tapply(y, g, mean); vk <- tapply(y, g, var_c)
  c(inter = sum(nk * (mk - mean(y))^2) / length(y), intra = sum(nk * vk) / length(y), tot = var_c(y), eta2 = eta2(y, g)) }
for (v in c("Life_expectancy", "Under_five_deaths", "Infant_deaths", "Alcohol_consumption", "log_GDP", "Schooling")) {
  cat(v, " statut :", round(decomp(d[[v]], d$Economy_status), 3), " | région :", round(decomp(d[[v]], d$Region), 3), "\n") }
cat("Moyennes par statut :\n")
print(round(sapply(c("Life_expectancy", "Under_five_deaths", "Infant_deaths", "Alcohol_consumption", "GDP_per_capita", "Schooling"),
                   function(v) tapply(d[[v]], d$Economy_status, mean)), 1))
cat("Médianes U5 par statut :", round(tapply(d$Under_five_deaths, d$Economy_status, median), 1), "\n")
rt <- data.frame(n_pays = as.vector(table(p$Region)),
                 LE_moy = round(tapply(d$Life_expectancy, d$Region, mean), 1),
                 U5_med = round(tapply(d$Under_five_deaths, d$Region, median), 1),
                 Alcool_moy = round(tapply(d$Alcohol_consumption, d$Region, mean), 2),
                 pct_Dev = round(100 * tapply(p$Economy_status == "Developed", p$Region, mean)))
rt <- rt[order(-rt$LE_moy), ]; print(rt); write.csv(rt, file.path(dossier_fig, "regions.csv"))
et <- sapply(c(quanti[-1], "log_GDP"), function(v) c(statut = eta2(d[[v]], d$Economy_status), region = eta2(d[[v]], d$Region)))
print(round(t(et)[order(-et[1, ]), ], 3))
# chevauchement des statuts (moyennes par pays)
mD <- min(p$Life_expectancy[p$Economy_status == "Developed"])
cat("LE (moy. par pays) min Developed :", round(mD, 1), rownames(p)[p$Economy_status == "Developed"][which.min(p$Life_expectancy[p$Economy_status == "Developed"])],
    " ; Developing au-dessus :", sum(p$Economy_status == "Developing" & p$Life_expectancy > mD), "\n")

png_open("f4_LE_statut_region.png", 2000, 950)
layout(matrix(1:2, 1), widths = c(1, 2.3)); par(mar = c(4, 4, 3, 1))
boxplot(LE ~ d$Economy_status, col = COL_S, xlab = "", ylab = "Espérance de vie (années)", cex.axis = .8,
        main = sprintf("Par statut (eta² = %.2f)", eta2(LE, d$Economy_status)))
o <- names(sort(tapply(LE, d$Region, median))); par(mar = c(4, 13, 3, 1))
boxplot(LE ~ factor(d$Region, levels = o), horizontal = TRUE, las = 1, col = "#4C72B0", ylab = "",
        xlab = "Espérance de vie (années)", cex.axis = .75, main = sprintf("Par région (eta² = %.2f)", eta2(LE, d$Region)))
abline(v = mean(LE), lty = 2, col = "red")
dev.off()

png_open("f5_U5_alcool_region.png", 2000, 950)
par(mfrow = c(1, 2), mar = c(4, 12, 3, 1))
o <- names(sort(tapply(d$Under_five_deaths, d$Region, median)))
boxplot(d$Under_five_deaths ~ factor(d$Region, levels = o), horizontal = TRUE, las = 1, col = "#C44E52", ylab = "",
        xlab = "Pour 1 000 naissances", cex.axis = .7,
        main = sprintf("Décès avant 5 ans (eta² = %.2f)", eta2(d$Under_five_deaths, d$Region)), cex.main = .9)
o <- names(sort(tapply(d$Alcohol_consumption, d$Region, median)))
boxplot(d$Alcohol_consumption ~ factor(d$Region, levels = o), horizontal = TRUE, las = 1, col = "#8172B2", ylab = "",
        xlab = "Litres par adulte et par an", cex.axis = .7,
        main = sprintf("Alcool (eta² = %.2f)", eta2(d$Alcohol_consumption, d$Region)), cex.main = .9)
dev.off()

# =====================================================================
#  III.B.3 QUANTI x QUANTI (n = 2864)
# =====================================================================
cat("\n===== III.B.3 Quanti x quanti =====\n")
vr <- setdiff(c(quanti, "log_GDP"), c("Life_expectancy", "GDP_per_capita"))
rLE <- sapply(vr, function(v) cor_c(d[[v]], LE))
rU5 <- sapply(setdiff(vr, c("Under_five_deaths", "Infant_deaths")), function(v) cor_c(d[[v]], d$Under_five_deaths))
print(round(sort(rLE), 3)); print(round(sort(rU5), 3))
cat("r PIB brut/LE", round(cor_c(d$GDP_per_capita, LE), 3), " r(Infant,U5)", round(cor_c(d$Infant_deaths, d$Under_five_deaths), 3),
    " r(Polio,Diph)", round(cor_c(d$Polio, d$Diphtheria), 3), " r(Thin)", round(cor_c(d$Thinness_ten_nineteen_years, d$Thinness_five_nine_years), 3), "\n")
cat("r(log PIB, Schooling) =", round(cor_c(d$log_GDP, d$Schooling), 3), "\n")
m1 <- lm(Under_five_deaths ~ Infant_deaths, d); m2 <- lm(Life_expectancy ~ log_GDP, d); m3 <- lm(Life_expectancy ~ Schooling, d)
for (m in list(m1, m2, m3)) cat(deparse(formula(m)), ": a =", round(coef(m)[2], 3), " b =", round(coef(m)[1], 3), " R2 =", round(summary(m)$r.squared, 3), "\n")
cat("Part moyenne des décès < 5 ans survenus avant 1 an :", round(100 * mean(d$Infant_deaths / d$Under_five_deaths), 1), "% ; par statut :",
    round(100 * tapply(d$Infant_deaths / d$Under_five_deaths, d$Economy_status, mean), 1), "; Afrique :",
    round(100 * mean((d$Infant_deaths / d$Under_five_deaths)[d$Region == "Africa"]), 1), "\n")
rs <- rstandard(m2); cat("rstandard hors [-2;2] :", round(100 * mean(abs(rs) > 2), 1), "% ; pays concernés :\n")
print(sort(table(droplevels(d$Country[rs < -2])), decreasing = TRUE)[1:6])
cat("VIH moyen résidus < -2 :", round(mean(d$Incidents_HIV[rs < -2]), 2), "vs", round(mean(d$Incidents_HIV), 2), "\n")
# Alcool : lien global et à l'intérieur de chaque statut
for (y in c("Life_expectancy", "Under_five_deaths")) {
  cat("r(alcool,", y, ") global", round(cor_c(d$Alcohol_consumption, d[[y]]), 3), "; par statut",
      round(sapply(levels(d$Economy_status), function(s) { k <- d$Economy_status == s; cor_c(d$Alcohol_consumption[k], d[[y]][k]) }), 3), "\n") }
cat("r(alcool, log PIB)", round(cor_c(d$Alcohol_consumption, d$log_GDP), 3), "\n")
# r par statut pour les autres variables avec U5 (le lien tient-il dans chaque groupe ?)
cat("r(x, U5) chez les Developing :\n")
k <- d$Economy_status == "Developing"
print(round(sapply(c("log_GDP", "Schooling", "Incidents_HIV", "Thinness_five_nine_years", "Diphtheria", "Measles", "BMI", "Alcohol_consumption"),
                   function(v) cor_c(d[[v]][k], d$Under_five_deaths[k])), 3))

png_open("f6_nuages.png", 2000, 950)
par(mfrow = c(1, 2)); cs <- adjustcolor(COL_S[as.character(d$Economy_status)], .45)
plot(d$log_GDP, LE, pch = 16, cex = .4, col = cs, xlab = "log10(PIB par habitant, US $)", ylab = "Espérance de vie (années)",
     main = sprintf("PIB par habitant (r = %.2f)", cor_c(d$log_GDP, LE))); abline(m2, lwd = 2)
legend("bottomright", names(COL_S), col = COL_S, pch = 16, bty = "n", cex = .8)
plot(d$Schooling, LE, pch = 16, cex = .4, col = cs, xlab = "Années d'études moyennes", ylab = "Espérance de vie (années)",
     main = sprintf("Scolarité (r = %.2f)", cor_c(d$Schooling, LE))); abline(m3, lwd = 2)
dev.off()

png_open("f7_alcool.png", 1600, 1050)
plot(d$Alcohol_consumption, LE, pch = 16, cex = .4, col = cs, xlab = "Litres d'alcool pur par adulte et par an",
     ylab = "Espérance de vie (années)", main = sprintf("Alcool et espérance de vie : r global = %.2f", cor_c(d$Alcohol_consumption, LE)))
ra <- c()
for (s in names(COL_S)) { k <- d$Economy_status == s; abline(lm(LE[k] ~ d$Alcohol_consumption[k]), col = COL_S[s], lwd = 2)
  ra[s] <- cor_c(d$Alcohol_consumption[k], LE[k]) }
abline(lm(LE ~ d$Alcohol_consumption), lwd = 2, lty = 2)
legend("bottomright", c(sprintf("Developed (r = %.2f)", ra[1]), sprintf("Developing (r = %.2f)", ra[2]), "Tous les pays"),
       col = c(COL_S, "black"), lty = c(1, 1, 2), lwd = 2, bty = "n", cex = .8)
dev.off()

# =====================================================================
#  IV.A ACP GÉNÉRALE (179 pays, moyennes 2000-2015)
# =====================================================================
cat("\n===== IV.A ACP générale =====\n")
actG <- c("Infant_deaths", "Under_five_deaths", "Adult_mortality", "Alcohol_consumption", "Hepatitis_B", "Measles",
          "BMI", "Polio", "Diphtheria", "Incidents_HIV", "log_GDP", "Population_mln",
          "Thinness_ten_nineteen_years", "Thinness_five_nine_years", "Schooling")
tG <- data.frame(p[actG], Life_expectancy = p$Life_expectancy, Region = p$Region, Status = p$Economy_status)
tG$Population_mln <- log10(tG$Population_mln); names(tG)[names(tG) == "Population_mln"] <- "log_Pop"
acpG <- PCA(tG, scale.unit = TRUE, ncp = 5, quanti.sup = 16, quali.sup = 17:18, graph = FALSE)
print(round(acpG$eig[1:6, ], 2)); print(round(cbind(acpG$var$coord[, 1:3], ctr1 = acpG$var$contrib[, 1], ctr2 = acpG$var$contrib[, 2], ctr3 = acpG$var$contrib[, 3]), 2))
cat("LE sup :", round(acpG$quanti.sup$coord[1, 1:3], 2), "\n"); print(round(acpG$quali.sup$coord[, 1:2], 2))
cat("Extrêmes axe 1 :", names(sort(acpG$ind$coord[, 1]))[1:3], "|", names(sort(acpG$ind$coord[, 1], decreasing = TRUE))[1:3], "\n")
cat("Extrêmes axe 2 :", names(sort(acpG$ind$coord[, 2], decreasing = TRUE))[1:5], "\n")
cat("eta2 axe1 ~ statut", round(eta2(acpG$ind$coord[, 1], p$Economy_status), 3), " ~ région", round(eta2(acpG$ind$coord[, 1], p$Region), 3), "\n")
png_open("f8_acpG_cercle.png", 1500, 1500)
print(plot(acpG, choix = "var", title = "ACP générale (moyennes 2000-2015) : cercle des corrélations")); dev.off()

# =====================================================================
#  IV.B ACP DE SYNTHÈSE (6 variables non redondantes) + classification
# =====================================================================
cat("\n===== IV.B ACP de synthèse =====\n")
actS <- c("log_GDP", "Schooling", "Under_five_deaths", "Thinness_five_nine_years", "Incidents_HIV", "Alcohol_consumption")
tS <- data.frame(p[actS], Life_expectancy = p$Life_expectancy, Region = p$Region, Status = p$Economy_status)
acpS <- PCA(tS, scale.unit = TRUE, ncp = 4, quanti.sup = 7, quali.sup = 8:9, graph = FALSE)
print(round(acpS$eig, 2)); print(round(cbind(acpS$var$coord[, 1:3], ctr1 = acpS$var$contrib[, 1], ctr2 = acpS$var$contrib[, 2]), 2))
cat("LE sup :", round(acpS$quanti.sup$coord[1, 1:3], 2), "\n"); print(round(acpS$quali.sup$coord[, 1:2], 2))
c1 <- acpS$ind$coord[, 1]
cat("r(axe1, LE)", round(cor_c(c1, p$Life_expectancy), 3), " eta2 axe1~statut", round(eta2(c1, p$Economy_status), 3), " ~région", round(eta2(c1, p$Region), 3), "\n")
cat("Contrib ind max axe 2 :"); print(round(head(sort(acpS$ind$contrib[, 2], decreasing = TRUE), 4), 1))
sD <- min(c1[p$Economy_status == "Developed"])
cat("Score min Developed :", round(sD, 2), names(c1)[p$Economy_status == "Developed"][which.min(c1[p$Economy_status == "Developed"])],
    " ; Developing au-dessus :", sum(p$Economy_status == "Developing" & c1 > sD), "\n")
print(sort(round(c1[p$Economy_status == "Developing" & c1 > sD], 2), decreasing = TRUE))
# Classement par l'individu moyen le plus proche (barycentres des statuts dans le plan 1-2)
bary <- acpS$quali.sup$coord[c("Developed", "Developing"), 1:2]
dist2 <- sapply(1:2, function(j) rowSums((acpS$ind$coord[, 1:2] - matrix(bary[j, ], nrow(p), 2, byrow = TRUE))^2))
pred <- c("Developed", "Developing")[apply(dist2, 1, which.min)]
print(table(reel = p$Economy_status, predit = pred)); cat("Bien classés :", round(100 * mean(pred == p$Economy_status), 1), "%\n")

# kmeans et CAH sur les données centrées-réduites des 6 variables
Z <- scale(p[actS])
pk <- sapply(1:8, function(k) { km <- kmeans(Z, k, nstart = 25); 100 * km$betweenss / km$totss })
cat("% inertie expliquée k=1..8 :", round(pk, 1), "\n")
h <- hclust(dist(Z), "ward.D2"); cat("Hauteurs des derniers regroupements CAH :", round(rev(h$height)[1:6], 1), "\n")
K <- 3; km <- kmeans(Z, K, nstart = 25)
o <- order(tapply(c1, km$cluster, mean), decreasing = TRUE)
grp <- factor(match(km$cluster, o), labels = c("Haut", "Intermédiaire", "Bas"))
cah <- cutree(h, K); cat("Accord kmeans / CAH :\n"); print(table(kmeans = grp, CAH = cah))
print(table(grp, p$Economy_status))
prof <- aggregate(cbind(GDP_per_capita, Schooling, Life_expectancy, Under_five_deaths, Incidents_HIV, Alcohol_consumption) ~ grp, data = cbind(p, grp = grp), FUN = median)
print(prof); print(table(grp)); cat("% Afrique dans Bas :", round(100 * mean(p$Region[grp == "Bas"] == "Africa"), 1), "\n")
cat("Developing dans Haut :", sort(rownames(p)[grp == "Haut" & p$Economy_status == "Developing"]), "\n")
cat("Developed hors Haut :", sort(rownames(p)[grp != "Haut" & p$Economy_status == "Developed"]), "\n")
cat("eta2 LE ~ classes :", round(eta2(p$Life_expectancy, grp), 3), " ~ statut :", round(eta2(p$Life_expectancy, p$Economy_status), 3),
    " ~ région :", round(eta2(p$Life_expectancy, p$Region), 3), "\n")
write.csv(data.frame(Country = rownames(p), Status = p$Economy_status, Region = p$Region, score_axe1 = round(c1, 3), classe = grp), file.path(dossier_fig, "classes.csv"), row.names = FALSE)

png_open("f9_acpS_cercle.png", 1500, 1500)
print(plot(acpS, choix = "var", title = "ACP de synthèse : cercle des corrélations")); dev.off()
png_open("f10_acpS_individus.png", 2000, 1450)
pch_g <- c(Haut = 16, "Intermédiaire" = 17, Bas = 15)
plot(acpS$ind$coord[, 1:2], pch = pch_g[as.character(grp)], col = COL_S[as.character(p$Economy_status)],
     xlab = sprintf("Axe 1 (%.1f %%)", acpS$eig[1, 2]), ylab = sprintf("Axe 2 (%.1f %%)", acpS$eig[2, 2]),
     main = "ACP de synthèse : 179 pays (couleur = statut, forme = classe k-means)")
abline(h = 0, v = 0, lty = 3, col = "grey50")
lab <- c("Japan", "Switzerland", "France", "United States", "Qatar", "Singapore", "China", "India", "Brazil", "Chile",
         "South Africa", "Lesotho", "Eswatini", "Chad", "Somalia", "Haiti", "Romania", "Bulgaria", "Belarus", "Nigeria", "Russian Federation")
k <- rownames(p) %in% lab
text(acpS$ind$coord[k, 1], acpS$ind$coord[k, 2], rownames(p)[k], pos = 3, cex = .6)
points(bary, pch = 4, cex = 2.5, lwd = 3, col = COL_S)
legend("topleft", c(names(COL_S), names(pch_g), "individu moyen"), col = c(COL_S, "grey30", "grey30", "grey30", "grey30"),
       pch = c(16, 16, pch_g, 4), bty = "n", cex = .75)
dev.off()
png_open("f11_axe1_LE.png", 1700, 1050)
reg_col <- setNames(c("#C44E52", "#8172B2", "#CCB974", "#4C72B0", "#937860", "#55A868", "#64B5CD", "#1F3A93", "#DA8BC3"), levels(p$Region))
plot(c1, p$Life_expectancy, pch = 16, col = reg_col[as.character(p$Region)], xlab = "Score sur l'axe 1 (indice de développement)",
     ylab = "Espérance de vie moyenne 2000-2015 (années)", main = sprintf("L'axe 1 résume l'espérance de vie (r = %.2f)", cor_c(c1, p$Life_expectancy)))
abline(v = sD, lty = 2, col = "grey40"); text(sD, max(p$Life_expectancy), "Developed le moins bien placé", pos = 2, cex = .6)
legend("topleft", names(reg_col), col = reg_col, pch = 16, bty = "n", cex = .6)
dev.off()

# =====================================================================
#  ANNEXE : ACP ciblées des études individuelles (moyennes par pays)
# =====================================================================
cat("\n===== Annexe : ACP ciblées =====\n")
a1 <- PCA(data.frame(log_GDP = p$log_GDP, Schooling = p$Schooling, Life_expectancy = p$Life_expectancy, Status = p$Economy_status),
          quali.sup = 4, graph = FALSE)
print(round(a1$eig, 2)); print(round(a1$var$coord[, 1:2], 2)); print(round(a1$quali.sup$coord[, 1:2], 2))
cat("eta2 axe1 ~ statut", round(eta2(a1$ind$coord[, 1], p$Economy_status), 3), "\n")
a2 <- PCA(data.frame(p[c("Hepatitis_B", "Measles", "Polio", "Diphtheria", "Adult_mortality")], Status = p$Economy_status), quali.sup = 6, graph = FALSE)
print(round(a2$eig, 2)); print(round(a2$var$coord[, 1:2], 2)); print(round(a2$quali.sup$coord[, 1:2], 2))
cat("eta2 axe1 vaccins ~ statut", round(eta2(a2$ind$coord[, 1], p$Economy_status), 3), "\n")
kv <- kmeans(scale(p[c("Hepatitis_B", "Measles", "Polio", "Diphtheria")]), 2, nstart = 25)
print(table(kv$cluster, p$Economy_status)); print(round(aggregate(p[c("Hepatitis_B", "Measles", "Polio", "Diphtheria")], list(kv$cluster), mean), 1))
cat("\nFin.\n")
