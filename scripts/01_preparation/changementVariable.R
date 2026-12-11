data =read.table("data/data0.csv", header=T,sep=',') #ouverture du fichier
View(data) #affichage du tableau en entier

#creation d la nouvelle variabl et assignation
data$Economy_status <- factor(data$Economy_status_Developed, levels = c(1, 0), labels = c("Developed", "Developing"))

print(table(data$Economy_status))                                    # effectifs
print(table(data$Economy_status, data$Economy_status_Developing))    # doit etre diagonal
print(class(data$Economy_status))                                    # "factor"

#suppression des anciennes valeurs
data$Economy_status_Developed  <- NULL
data$Economy_status_Developing <- NULL

#on prends que les donnees de 2014 (annee commune a tous les pays)
data <- subset(data, Year == 2014)

#ecriture dans un nouveau csv
write.csv(data, "data/data.csv", row.names = FALSE)

View(read.table("data/data.csv", header=T,sep=','))
View(read.table("data/data0.csv", header=T,sep=','))