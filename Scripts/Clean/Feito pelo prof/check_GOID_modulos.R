library(ontologyIndex)
library(readxl)
library(dplyr)
library(stringr)
library(tidyr)
library(readr)
library(igraph)
library(org.Hs.eg.db)

url_go <- "http://purl.obolibrary.org/obo/go/go-basic.obo"
ontology <- get_ontology(url_go, extract_tags = "minimal")

Proteinas_modulos <- read_csv("Proteinas_modulos")

gonames=ontology$name
unimodulos=unique(Proteinas_modulos$`Functional Module name`)

gomodulos=data.frame(modulo=unimodulos,match=0,grep=0,greptext="",goid="")

for (i in 1:nrow(gomodulos)){
 gomodulos$match[i]=match(unimodulos[i],gonames)
 gg=grep(unimodulos[i],gonames)
 if (length(gg)>0){
   gomodulos$grep[i]=gg 
    gomodulos$greptext[i]=gonames[gg]
 }
 if (!is.na(gomodulos$match[i])){
   gomodulos$goid[i]=ontology$id[gomodulos$match[i]]
 }
}

write.csv(gomodulos,"gomodulos.csv",row.names = F)
