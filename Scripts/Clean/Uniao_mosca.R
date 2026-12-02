library(igraph)

apid_fly <- readRDS("apid_dmelanogaster_fbgn_igraph.rds")
biogrid_fly <- readRDS("biogrid_dmelanogaster_physical_ppi_fbgn_igraph.rds")
stringdb_fly <- readRDS("stringdb_dmelanogaster_physical_conf400_fbgn_igraph.rds")

#Criar um igraph resultante da junção dos 3 igraph previamente lidos
union_fly <- igraph::union(apid_fly,biogrid_fly,stringdb_fly)

#Depois da união, nodos iguais ficaram logo juntos e por isso é só preciso 
#retirar as edges com  função simplify
final_fly <- igraph::simplify(
  union_fly, 
  remove.multiple=TRUE, 
  remove.loops=TRUE,
  edge.attr.comb = list(combined_score="max", weight="first","first")
)

saveRDS(final_fly, file = "merged_dmelanogaster_fbgn_igraph.rds")