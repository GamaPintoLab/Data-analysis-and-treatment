library(readxl)
library(dplyr)
library(stringr)
library(tidyr)
library(readr)
library(igraph)

Total_fly <- read_rds("merged_dmelanogaster_fbgn_igraph.rds")
Fly_neurons <- read_excel("Data/Raw/FlyAtlas2_gene_data_2025.xlsx",
                          sheet = "FPKMs 2025",
                          range = "A1:J17055")

vetor_pre_neurons <- Fly_neurons$`FBgn`[Fly_neurons$`Head M` >= 1 | Fly_neurons$`Head F` >= 1]
vetor_neurons <- vetor_pre_neurons[!is.na(vetor_pre_neurons)]
lista_id <- intersect(vetor_neurons, V(Total_fly)$name)
graph_neurons <- induced_subgraph(Total_fly,vids = lista_id)


saveRDS(graph_neurons, "merged_fly_fbgn_neurons_igraph.rds")