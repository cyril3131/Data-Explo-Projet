# =====================================================================
#  La France est-elle un pays développé d'après la mortalité < 5 ans ?
# =====================================================================
# Marche lancé depuis la racine du projet OU depuis analyse_mortalite_Cyril/ :
# les données sont lues à la racine, les figures vont toujours dans
# analyse_mortalite_Cyril/figures_bivariee/
racine <- if (file.exists("data0.csv")) "." else ".."
dossier_fig <- file.path(racine, "analyse_mortalite_Cyril", "figures_bivariee")
dir.create(dossier_fig, showWarnings = FALSE, recursive = TRUE)
fig <- function(nom) file.path(dossier_fig, nom)
data0 <- read.csv(file.path(racine, "data0.csv"))
data0$Economy_status <- factor(data0$Economy_status_Developed, levels = c(1, 0),
                               labels = c("Developed", "Developing"))
data <- subset(data0, Year == 2015)
fr <- subset(data, Country == "France")

# 1. Valeur et rang de la France
cat("U5 France 2015 :", fr$Under_five_deaths, "pour 1000\n")
cat("Rang (1 = plus faible) :", rank(data$Under_five_deaths, ties.method = "min")[data$Country == "France"],
    "sur", nrow(data), "\n")
cat("Part des pays qui font mieux :",
    round(100 * mean(data$Under_five_deaths < fr$Under_five_deaths), 1), "%\n")
cat("Statut officiel dans le dataset :", as.character(fr$Economy_status), "\n\n")

# 2. Comparaison aux groupes
print(aggregate(Under_five_deaths ~ Economy_status, data = data,
                FUN = function(v) round(c(min = min(v), med = median(v), max = max(v)), 1)))
eu <- subset(data, Region == "European Union")
cat("Médiane UE :", median(eu$Under_five_deaths), "| rang France dans l'UE :",
    rank(eu$Under_five_deaths, ties.method = "min")[eu$Country == "France"], "/", nrow(eu), "\n")

# 3. Seuil qui sépare le mieux développés / en développement avec U5 seul
seuils <- sort(unique(data$Under_five_deaths))
acc <- sapply(seuils, function(s) mean((data$Under_five_deaths <= s) == (data$Economy_status == "Developed")))
s_opt <- seuils[which.max(acc)]
cat("\nSeuil optimal : U5 <=", s_opt, "-> 'développé' | bien classés :", round(100 * max(acc), 1), "%\n")
pred <- ifelse(data$Under_five_deaths <= s_opt, "Developed", "Developing")
print(table(Predit = pred, Reel = data$Economy_status))
cat("Pays 'Developing' sous le seuil :\n")
print(data$Country[pred == "Developed" & data$Economy_status == "Developing"])

# Régression logistique : proba d'être développé selon U5
logit <- glm(Economy_status == "Developed" ~ log(Under_five_deaths), data = data, family = binomial)
cat("\nProba d'être 'Developed' pour la France :",
    round(predict(logit, newdata = fr, type = "response"), 3), "\n")

# 4. La France sur les variables explicatives
vars <- c("Under_five_deaths", "Infant_deaths", "GDP_per_capita", "Schooling", "Diphtheria", "Measles",
          "Polio", "Hepatitis_B", "Incidents_HIV", "Thinness_five_nine_years", "BMI",
          "Alcohol_consumption", "Life_expectancy")
med_dev <- sapply(vars, function(v) median(data[data$Economy_status == "Developed", v]))
med_ing <- sapply(vars, function(v) median(data[data$Economy_status == "Developing", v]))
pct <- sapply(vars, function(v) round(100 * mean(data[[v]] <= fr[[v]])))
tab <- data.frame(France = unlist(fr[vars]), Med_Developed = med_dev, Med_Developing = med_ing,
                  Percentile_monde = pct)
cat("\n=== France vs médianes des groupes (2015) ===\n"); print(tab)

# 5. Evolution 2000 -> 2015
evo <- subset(data0, Country == "France")[, c("Year", "Under_five_deaths")]
print(evo[order(evo$Year), ])
cat("Médiane Developed 2000 :", median(subset(data0, Year == 2000 & Economy_status == "Developed")$Under_five_deaths), "\n")

# 6. Figure : la France dans la distribution
png(fig("7_france_position_2015.png"), width = 1000, height = 550, res = 110)
par(mar = c(5, 4, 3, 1))
o <- order(data$Under_five_deaths)
cols <- ifelse(data$Economy_status[o] == "Developed", "steelblue", "salmon")
cols[data$Country[o] == "France"] <- "black"
barplot(data$Under_five_deaths[o], col = cols, border = NA, space = 0.15,
        ylab = "Décès < 5 ans pour 1000 naissances",
        main = "Les 179 pays classés par mortalité < 5 ans (2015)")
pos <- which(data$Country[o] == "France") * 1.15 - 0.5
arrows(pos, 40, pos, fr$Under_five_deaths + 2, length = 0.08, lwd = 2)
text(pos, 44, paste0("France : ", fr$Under_five_deaths, " ‰"), font = 2)
abline(h = s_opt, lty = 2)
text(150, s_opt + 4, paste0("seuil développé / en dév. : ", s_opt, " ‰"), cex = 0.8)
legend("topleft", c("Developed", "Developing", "France"), fill = c("steelblue", "salmon", "black"), border = NA)
dev.off()
