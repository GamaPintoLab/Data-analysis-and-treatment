library(readxl)
library(dplyr)
library(stringr)
library(tidyr)
library(readr)
library(igraph)

#Extração de um data frame que tenha apenas os genes do gene symbol 
#associados a neurónios e a intensidade das screened proteinas

cell_types <- read_tsv("dvp_cell_type.tsv")
cell_types_simple <- select(cell_types,`Cell type`,`Gene name`,`Intensity`) 
cell_type_neurons <- mutate(filter(cell_types_simple, `Cell type` == "neurons", 
                        !is.na(`Intensity`)), Intensity_log10 = log10(Intensity))


#Extração de um subgrafo a partir dessa tabela que tenha os genes presentes em neurónios
Total_human <- read_rds("merged_human_igraph.rds")

vetor_neurons <- cell_type_neurons$`Gene name`
lista_pre_id <- match(vetor_neurons, V(Total_human)$name)
lista_id <- lista_pre_id[!is.na(lista_pre_id)]
graph_neurons <- induced_subgraph(Total_human,vids = lista_id)
saveRDS(graph_neurons, "merged_human_neurons_igraph.rds")