library(igraph)

apid_human <- readRDS("apid_human_igraph.rds")
biogrid_human <- readRDS("biogrid_human_physical_ppi_igraph.rds")
stringdb_human <- readRDS("stringdb_human_physical_conf400_igraph.rds")
HuRi <- readRDS("hi_union_human_igraph.rds")

#Criar um igraph resultante da junção dos 4 igraph previamente lidos
union_human <- igraph::union(apid_human,biogrid_human,stringdb_human,HuRi, byname=T)

final_human <- igraph::simplify(
  union_human, 
  remove.multiple=TRUE, 
  remove.loops=TRUE,
  edge.attr.comb = list(combined_score="max", weight="first","first")
)

saveRDS(final_human, file = "merged_human_igraph.rds")