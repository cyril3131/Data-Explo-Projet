# =====================================================================
#  Analyse bivariée : mortalité infantile & mortalité avant 5 ans (Cyril)
#  croisées avec : statut économique, région du monde, et les variables
#  qui peuvent expliquer les causes (PIB, école, vaccins, VIH, nutrition...)
#
#  Données : data0.csv (WHO, 179 pays, 2000 à 2015)
#  Démarche : 1) on compare 2000 et 2015
#             2) les liens sont quasi identiques -> analyse complète sur 2015
#                (année la plus récente) avec toutes les variables
#  R de base uniquement, aucun package à installer.
# =====================================================================

# Marche lancé depuis la racine du projet OU depuis analyse_mortalite_Cyril/ :
# les données sont lues à la racine, les figures vont toujours dans
# analyse_mortalite_Cyril/figures_bivariee/
racine <- if (file.exists("data0.csv")) "." else ".."
dossier_fig <- file.path(racine, "analyse_mortalite_Cyril", "figures_bivariee")
dir.create(dossier_fig, showWarnings = FALSE, recursive = TRUE)
fig <- function(nom) file.path(dossier_fig, nom)
data0 <- read.csv(file.path(racine, "data0.csv"))

# Statut économique en facteur (comme dans changementVariable.R)
data0$Economy_status <- factor(data0$Economy_status_Developed, levels = c(1, 0),
                               labels = c("Developed", "Developing"))

# Variables candidates pour expliquer les causes
causes <- c("GDP_per_capita", "Schooling", "Hepatitis_B", "Measles", "Polio",
            "Diphtheria", "Incidents_HIV", "BMI", "Thinness_five_nine_years",
            "Thinness_ten_nineteen_years", "Alcohol_consumption", "Population_mln")
# Variables de "résultat" (pas des causes, mais utiles pour situer)
resultats <- c("Adult_mortality", "Life_expectancy")
toutes <- c(causes, resultats)

# =====================================================================
# 1. COMPARAISON 2000 / 2015 : les données racontent-elles la même chose ?
# =====================================================================
d2000 <- subset(data0, Year == 2000)
d2015 <- subset(data0, Year == 2015)

resume_annee <- function(d) c(
  n                 = nrow(d),
  Infant_moyenne    = mean(d$Infant_deaths),
  Infant_mediane    = median(d$Infant_deaths),
  U5_moyenne        = mean(d$Under_five_deaths),
  U5_mediane        = median(d$Under_five_deaths),
  r_Pearson_Inf_U5  = cor(d$Infant_deaths, d$Under_five_deaths),
  Part_avant_1an    = mean(d$Infant_deaths / d$Under_five_deaths))
cat("=== Niveaux 2000 vs 2015 ===\n")
print(round(cbind(`2000` = resume_annee(d2000), `2015` = resume_annee(d2015)), 3))

# Corrélations de Spearman de chaque variable avec la mortalité < 5 ans
rho <- function(d, v, cible) cor(d[[v]], d[[cible]], method = "spearman")
comp <- data.frame(
  variable     = toutes,
  rho_U5_2000  = sapply(toutes, rho, d = d2000, cible = "Under_five_deaths"),
  rho_U5_2015  = sapply(toutes, rho, d = d2015, cible = "Under_five_deaths"))
comp$ecart <- comp$rho_U5_2015 - comp$rho_U5_2000
cat("\n=== Corrélations (Spearman) avec Under_five_deaths : 2000 vs 2015 ===\n")
print(comp, digits = 2, row.names = FALSE)
cat("Corrélation entre les deux colonnes de rho :",
    round(cor(comp$rho_U5_2000, comp$rho_U5_2015), 3), "\n")

# Les pays gardent-ils le même rang ?
cat("Rang des pays 2000 vs 2015 (Spearman sur U5) :",
    round(cor(d2000$Under_five_deaths[order(d2000$Country)],
              d2015$Under_five_deaths[order(d2015$Country)], method = "spearman"), 3), "\n")

# Figure : évolution 2000 -> 2015 par statut
png(fig("0_evolution_2000_2015.png"), width = 1000, height = 500, res = 110)
par(mfrow = c(1, 2))
ev <- aggregate(cbind(Infant_deaths, Under_five_deaths) ~ Year + Economy_status,
                data = data0, FUN = median)
for (v in c("Infant_deaths", "Under_five_deaths")) {
  plot(NA, xlim = c(2000, 2015), ylim = c(0, max(ev[[v]]) * 1.1),
       xlab = "Année", ylab = "Médiane pour 1000 naissances",
       main = ifelse(v == "Infant_deaths", "Mortalité infantile", "Mortalité < 5 ans"))
  for (g in levels(ev$Economy_status)) {
    e <- ev[ev$Economy_status == g, ]
    lines(e$Year, e[[v]], lwd = 2, col = ifelse(g == "Developed", "blue", "red"))
  }
  legend("topright", c("Developed", "Developing"), col = c("blue", "red"), lwd = 2)
}
dev.off()

png(fig("0b_correlations_2000_vs_2015.png"), width = 700, height = 650, res = 110)
plot(comp$rho_U5_2000, comp$rho_U5_2015, pch = 19, xlim = c(-1, 1), ylim = c(-1, 1),
     xlab = "rho avec U5 en 2000", ylab = "rho avec U5 en 2015",
     main = "Mêmes liens en 2000 et en 2015 ?")
abline(0, 1, lty = 2); abline(h = 0, v = 0, col = "grey80")
text(comp$rho_U5_2000, comp$rho_U5_2015, comp$variable, cex = 0.6, pos = 4)
dev.off()

# =====================================================================
# 2. ANALYSE SUR 2015 (les liens étant stables, on prend l'année la plus récente)
# =====================================================================
data <- d2015
x <- data$Infant_deaths
y <- data$Under_five_deaths
cat("\n\n############ ANALYSE 2015 :", nrow(data), "pays ############\n")

# ---- 2.1 Le couple Infant_deaths x Under_five_deaths ----
cat("\n=== Résumés ===\n"); print(summary(x)); print(summary(y))
print(cor.test(x, y, method = "pearson"))
print(cor.test(x, y, method = "spearman", exact = FALSE))
modele <- lm(y ~ x)
print(summary(modele))
data$Part_infantile <- x / y

png(fig("1_nuage_infant_U5_2015.png"), width = 800, height = 650, res = 110)
plot(x, y, pch = 19, col = ifelse(data$Economy_status == "Developed", "blue", "red"),
     xlab = "Mortalité infantile (< 1 an, pour 1000)", ylab = "Mortalité < 5 ans (pour 1000)",
     main = "Mortalité < 5 ans vs mortalité infantile (2015)")
abline(modele, lwd = 2); abline(0, 1, lty = 2, col = "grey40")
legend("topleft", c("Developed", "Developing", "Régression", "y = x"),
       col = c("blue", "red", "black", "grey40"), pch = c(19, 19, NA, NA),
       lty = c(NA, NA, 1, 2), lwd = c(NA, NA, 2, 1))
dev.off()

# ---- 2.2 Croisement avec le statut économique (quali x quanti) ----
cat("\n=== Par statut économique ===\n")
print(table(data$Economy_status))
print(aggregate(cbind(Infant_deaths, Under_five_deaths, Part_infantile) ~ Economy_status,
                data = data, FUN = function(v) round(c(moy = mean(v), med = median(v)), 2)))
print(wilcox.test(Infant_deaths ~ Economy_status, data = data, exact = FALSE))
print(wilcox.test(Under_five_deaths ~ Economy_status, data = data, exact = FALSE))
# Rapport de corrélation eta² : part de la variance expliquée par le statut
eta2 <- function(v, g) summary(lm(v ~ g))$r.squared
cat("eta² statut -> Infant :", round(eta2(x, data$Economy_status), 3),
    " | -> U5 :", round(eta2(y, data$Economy_status), 3), "\n")

png(fig("2_boxplots_statut_2015.png"), width = 1000, height = 500, res = 110)
par(mfrow = c(1, 2))
boxplot(Infant_deaths ~ Economy_status, data = data, col = c("skyblue", "salmon"),
        main = "Mortalité infantile (2015)", ylab = "Pour 1000 naissances", xlab = "")
boxplot(Under_five_deaths ~ Economy_status, data = data, col = c("skyblue", "salmon"),
        main = "Mortalité < 5 ans (2015)", ylab = "Pour 1000 naissances", xlab = "")
dev.off()

# ---- 2.3 Croisement avec la région du monde (quali x quanti) ----
cat("\n=== Par région ===\n")
par_region <- aggregate(cbind(Infant_deaths, Under_five_deaths, Part_infantile) ~ Region,
                        data = data, FUN = median)
par_region$n <- as.vector(table(data$Region)[par_region$Region])
print(par_region[order(-par_region$Under_five_deaths), ], digits = 3, row.names = FALSE)
print(kruskal.test(Infant_deaths ~ Region, data = data))
print(kruskal.test(Under_five_deaths ~ Region, data = data))
cat("eta² région -> Infant :", round(eta2(x, data$Region), 3),
    " | -> U5 :", round(eta2(y, data$Region), 3), "\n")

ordre <- names(sort(tapply(data$Under_five_deaths, data$Region, median)))
data$Region_f <- factor(data$Region, levels = ordre)
png(fig("3_boxplots_region_2015.png"), width = 1100, height = 650, res = 110)
par(mar = c(5, 14, 3, 1))
boxplot(Under_five_deaths ~ Region_f, data = data, horizontal = TRUE, las = 1,
        col = "salmon", xlab = "Mortalité < 5 ans (pour 1000)", ylab = "",
        main = "Mortalité < 5 ans par région (2015)")
dev.off()

# ---- 2.4 Croisement avec les variables explicatives (quanti x quanti) ----
tab <- data.frame(
  variable   = toutes,
  rho_Infant = sapply(toutes, rho, d = data, cible = "Infant_deaths"),
  rho_U5     = sapply(toutes, rho, d = data, cible = "Under_five_deaths"),
  r_U5       = sapply(toutes, function(v) cor(data[[v]], data$Under_five_deaths)),
  p_U5       = sapply(toutes, function(v) cor.test(data[[v]], data$Under_five_deaths,
                                                    method = "spearman", exact = FALSE)$p.value))
tab <- tab[order(-abs(tab$rho_U5)), ]
cat("\n=== Corrélations avec la mortalité (2015) ===\n")
print(tab, digits = 2, row.names = FALSE)

png(fig("4_correlations_causes_2015.png"), width = 900, height = 650, res = 110)
par(mar = c(5, 15, 3, 1))
t2 <- tab[order(tab$rho_U5), ]
barplot(t2$rho_U5, names.arg = t2$variable, horiz = TRUE, las = 1, xlim = c(-1, 1),
        col = ifelse(t2$rho_U5 > 0, "salmon", "skyblue"),
        xlab = "Corrélation de Spearman avec la mortalité < 5 ans", main = "Qui va avec la mortalité ? (2015)")
abline(v = 0)
dev.off()

# Nuages de points des principales variables explicatives
png(fig("5_nuages_causes_2015.png"), width = 1200, height = 800, res = 110)
par(mfrow = c(2, 3))
vars_nuage <- c("GDP_per_capita", "Schooling", "Diphtheria", "Incidents_HIV",
                "Thinness_five_nine_years", "Alcohol_consumption")
for (v in vars_nuage) {
  logx <- if (v %in% c("GDP_per_capita", "Incidents_HIV")) "x" else ""
  plot(data[[v]], y, pch = 19, log = logx, cex = 0.8,
       col = ifelse(data$Economy_status == "Developed", "blue", "red"),
       xlab = paste0(v, ifelse(logx == "x", " (échelle log)", "")),
       ylab = "Mortalité < 5 ans", main = paste0(v, "  (rho = ", round(rho(data, v, "Under_five_deaths"), 2), ")"))
  lines(lowess(data[[v]], y), lwd = 2)
}
dev.off()

# ---- 2.5 Vérification : l'alcool, une fausse piste ? (corrélation partielle) ----
# On retire l'effet du PIB : corrélation entre les résidus de chaque variable sur log(PIB)
part <- function(v) {
  r1 <- residuals(lm(rank(data[[v]]) ~ rank(data$GDP_per_capita)))
  r2 <- residuals(lm(rank(data$Under_five_deaths) ~ rank(data$GDP_per_capita)))
  cor(r1, r2)
}
cat("\n=== Corrélation avec U5 une fois l'effet du PIB retiré ===\n")
print(round(sapply(setdiff(causes, "GDP_per_capita"), part), 2))

# ---- 2.6 Petit modèle multiple pour voir ce qui reste quand tout est ensemble ----
mod_multi <- lm(log(Under_five_deaths) ~ log(GDP_per_capita) + Schooling + Diphtheria +
                  log(Incidents_HIV) + Thinness_five_nine_years + BMI + Alcohol_consumption,
                data = data)
cat("\n=== Régression multiple sur log(U5) ===\n")
print(summary(mod_multi))

# ---- 2.7 La part des décès < 5 ans qui ont lieu avant 1 an ----
cat("\n=== Part infantile vs PIB ===\n")
print(cor.test(data$Part_infantile, data$GDP_per_capita, method = "spearman", exact = FALSE))
png(fig("6_part_infantile_PIB_2015.png"), width = 800, height = 600, res = 110)
plot(data$GDP_per_capita, data$Part_infantile, log = "x", pch = 19,
     col = ifelse(data$Economy_status == "Developed", "blue", "red"),
     xlab = "PIB par habitant (USD, échelle log)", ylab = "Infant_deaths / Under_five_deaths",
     main = "Part des décès < 5 ans survenant avant 1 an (2015)")
lines(lowess(data$GDP_per_capita, data$Part_infantile), lwd = 2)
dev.off()

cat("\nFigures enregistrées dans", dossier_fig, "\n")
