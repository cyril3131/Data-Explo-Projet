d <- read.table("data.csv", header = TRUE, sep = ",")

# Variables quantitatives uniquement (on enlève Country et Region, qui sont du texte)
num <- d[, sapply(d, is.numeric)]

# Corrélation de Year avec chaque autre variable quantitative
cor_year <- cor(num$Year, num[, names(num) != "Year"])
cor_year <- sort(round(cor_year[1, ], 3))      # trié de la plus négative à la plus positive
cor_year

# Même résultat sous forme de tableau
data.frame(variable = names(cor_year), correlation = as.numeric(cor_year))

# Graphique en barres
barplot(cor_year, horiz = TRUE, las = 1, cex.names = 0.7,
        xlab = "Corrélation avec Year", xlim = c(-0.3, 0.3))
abline(v = 0)

# Pour tester si une corrélation est significative (exemple avec Hepatitis_B)
cor.test(d$Year, d$Hepatitis_B)
