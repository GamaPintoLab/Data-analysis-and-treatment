library(ontologyIndex)
library(readxl)
library(dplyr)
library(stringr)
library(tidyr)
library(readr)
library(igraph)
library(org.Hs.eg.db)

grafo_neuronios <- read_rds("merged_human_neurons_igraph.rds")
proteinas_modulos <- read_csv("Proteinas_modulos")
lista_ortologos <- read_csv("Ortologos_com_genesymbol")
correspondencias <- read_csv("gomodulos_updated")

supermod_corresp <- read_csv("Proteinas_supermodulos_com_modulos_ORtologos")                                                  
lista_supermod <- read_csv("gosupermodulos.csv")
#Esta função serve para ao submeter um determinado nome de um supermodulo, vai-se buscar 
#os modulos que lhe pertencem e é devolvido um 
#vetor com todos os nomes de proteinas no formato de gene symbol que estão tanto no 
#grafo de neuronios humanos como na lista de genes associados ao GOID dos modulos na
#gene ontology. Para além disso, após de fazer essa união, adiciona-se os ortologos
# humanos das proteinas selecionadas à lista final.O produto final é um vetor com 
#todas proteinas.

supermod_subgrafo <- function(supermodulo){
  
  mod_in_supermod <- unique(supermod_corresp$`Functional Module name`[supermod_corresp$`Supermodule` == supermodulo])
  #goid_mods <- correspondencias$`goid`[is.element(mod_in_supermod,correspondencias$`modulo`)]

  modulo_subgrafo <- lapply(mod_in_supermod, function(modulo){
    
    #Esta parte vai buscar todos os ortologos previamente conhecidos dos genes que pertecem
    #ao modulo submetido
    seleção_genes <- proteinas_modulos$`FBgn Ids`[proteinas_modulos$`Functional Module name`== modulo]
    seleção_ortologos <- lista_ortologos$`hsap symbol`[lista_ortologos$`FlyBase`%in% seleção_genes]
    
    #Esta parte vai buscar os genes que estão associados ao novo GO_ID
    id_modulo <- as.character(correspondencias$`goid`[correspondencias$`modulo` == modulo])
    nomes_GOALL <- suppressMessages(AnnotationDbi::select(
      org.Hs.eg.db,
      keys = id_modulo,
      keytype = "GOALL",
      columns = c("SYMBOL"))
    )
    
    #Estas três linhas 1)filtram os dados que vêm da base de dados para que só tenha os nomes
    # dos genes sem que hajam repetições, 2)junta os vetores que contêm os ortologos e os genes
    # que vêm da base de dados e retira repetições 3)vê quais dos genes presentes no vetor junção_genes 
    # que também estão no grafo
    
    genes_potenciais <- unique(na.omit(nomes_GOALL$SYMBOL))
    junção_genes <- union(genes_potenciais, seleção_ortologos)
    lista_final <- junção_genes[is.element(junção_genes, V(grafo_neuronios)$name)]
    
    return(lista_final)
  })
  genes_subgrafo <- unique(unlist(modulo_subgrafo))
  
  return(data.frame(
    supermodulo = supermodulo,
    gene        = genes_subgrafo,
    stringsAsFactors = FALSE
  ))
}

proteinas_supermodulos_human <- lapply(lista_supermod$`modulo`, supermod_subgrafo)
tabela_modulos <- bind_rows(proteinas_supermodulos_human)

write_csv(tabela_modulos, "Proteinas_supermodulos_human.csv")


#############
resultados_list <- lapply(lista_supermod$`modulo`, function(supermod) {
  
  #Obter os genes correspondentes a este módulo com a função modulo_subgrafo
  genes <- supermod_subgrafo(
    supermodulo      = supermod)
  
  subgrafo <- induced_subgraph(grafo_neuronios, vids = genes)
  
  data.frame(
    supermodulo       = supermod,
    is_connected = is_connected(subgrafo),
    islands      = count_components(subgrafo),
    main_component_size = max(igraph::components(subgrafo)$csize),
    size_of_graph = vcount(subgrafo),
    percentage_of_main_on_total = (max(igraph::components(subgrafo)$csize)/vcount(subgrafo))*100,
    stringsAsFactors = FALSE
  )
})

#A função do.call é parecida ao laaply, mas em vez de devolver um vetor, consegue
#devolver um dataframe final que contem o resultado que cada modulo tem ao ser 
#submetido à função resultados_list

tabela_modulos <- do.call(rbind, resultados_list)

write_csv(tabela_modulos, "Supermodulo_human_properties.csv")