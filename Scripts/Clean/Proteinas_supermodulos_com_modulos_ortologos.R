
library(readxl)
library(dplyr)
library(stringr)
library(tidyr)
library(readr)
library(ontologyIndex)


url_go <- "http://purl.obolibrary.org/obo/go/go-basic.obo"
ontology <- get_ontology(url_go, extract_tags = "minimal")

Proteinas_supermodulos <- read_csv("Prot_supermod_fly_human_no_connection")

gonames=ontology$name
unimodulos=unique(Proteinas_supermodulos$`Supermodule`)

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

write.csv(gomodulos,"gosupermodulos.csv",row.names = F)


##################
#CSV dos supermodulo com os modulos e respetivos genes presentes. Nem todos os modulos vao estar presentes no csv final
#pq alguns deles não pertenciam a nenhum dos supermodulos

Lista_ortologos <- read_csv("Ortologos_com_genesymbol")

Lista_supermodulos<- read_excel("Data/Raw/12864_2023_9562_MOESM7_ESM.xlsx",
              sheet = "Functional module annotation",
              range = "A4:T236")

supermodule <- select(Lista_supermodulos,"FBgn Ids","Supermodule", "Functional Module name")
supermodule_cut <- filter(supermodule,supermodule$"Supermodule" != "NO")
supermodule_cut$`FBgn Ids` <- str_split(supermodule_cut$`FBgn Ids`, "/")
supermodule_expanded <- unnest_longer(supermodule_cut, "FBgn Ids")
supermodule_expanded <- unique(supermodule_expanded)

write.csv(supermodule_expanded,"Proteinas_supermodulos_com_modulos",row.names = F)

ortologos <- left_join(supermodule_expanded, select(Lista_ortologos, FlyBase, hsap_symbol = `hsap symbol`),
                       by = c("FBgn Ids" = "FlyBase"), relationship = "many-to-many")

write.csv(ortologos,"Proteinas_supermodulos_com_modulos_ORtologos",row.names = F)

#Corri a linha "any(!is.element(supermodule_expanded$`Functional Module name`, gomodulos_updated$modulo))" para ver se 
#qualquer um dos modulos que estão nos supermodulos eram daqueles que tivemos de retirar pq não tinham GOID. A linha deu "FALSE"
#o que quer dizer que nenhum dos modulos que estão nos supermodulos são daqueles que foram substituídos

