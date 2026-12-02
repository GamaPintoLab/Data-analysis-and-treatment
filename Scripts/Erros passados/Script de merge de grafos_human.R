library(igraph)

apid_human <- readRDS("apid_human_igraph.rds")
biogrid_human <- readRDS("biogrid_human_physical_ppi_igraph.rds")
stringdb_human <- readRDS("stringdb_human_physical_conf400_igraph.rds")
HuRi <- readRDS("hi_union_human_igraph.rds")

#Criar um igraph resultante da junção dos 4 igraph previamente lidos
union_human <- igraph::union(apid_human,biogrid_human,stringdb_human,HuRi, byname=T)

#Com a função union, quando junto dois ou mais grafos em que os nodos têm o 
#mesmo nome, vão ser criados nodos com os nomes "nome_1", "nome_2" e por aí
#adiante. Este passo serve para retirar os "_X" da frente dos nomes das proteínas
#A categoria "names" vai ficar com certos elementos com o mesmo nome mas com ID's diferentes
V(union_human)$name <- gsub("_\\d+$", "", V(union_human)$name)

#Ao transformar os nomes presentes na categoraia "name" de string para fator,
#nomes iguais, nomes iguais vão ficar com o mesmo valor. De seguida passamos
#para numero para poder ser usado como mapa na função contract.vertices
human_map <- as.numeric(as.factor(V(union_human)$name))

#A função vai contrair os vértices que têm os mesmos nomes segundo o mapa que
#nós lhe fornecemos. Como os nomes iguais vão ter o mesmo valor, eles vão ser
#comprimidos para o mesmo vértice.
contracted_human <- contract.vertices(
  union_human,
  mapping = human_map,
  vertex.attr.comb = list(name="first", "ignore"))

final_human <- igraph::simplify(
  contracted_human, 
  remove.multiple=TRUE, 
  remove.loops=TRUE,
  edge.attr.comb = list(combined_score="max", weight="first","first")
)

saveRDS(final_human, file = "merged_human_igraph.rds")