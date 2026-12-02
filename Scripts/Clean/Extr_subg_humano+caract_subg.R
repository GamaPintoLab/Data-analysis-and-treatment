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

#Esta função serve para ao submeter um determinado nome de um modulo, é devolvido um 
#vetor com todos os nomes de proteinas no formato de gene symbol que estão tanto no 
#grafo de neuronios humanos como na lista de genes associados ao GOID do modulo na
#gene ontology. Para além disso, após de fazer essa união, adiciona-se os ortologos
# humanos das proteinas selecionadas à lista final.O produto final é um vetor com 
#todas proteinas.

modulo_subgrafo <- function(modulo, tab_corresp, list_orto, prot_mod, grafo){
  
  #Esta parte vai buscar todos os ortologos previamente conhecidos dos genes que pertecem
  #ao modulo submetido
  seleção_genes <- prot_mod$`FBgn Ids`[prot_mod$`Functional Module name`== modulo]
  seleção_ortologos <- list_orto$`hsap symbol`[list_orto$`FlyBase`%in% seleção_genes]
  
  #Esta parte vai buscar os genes que estão associados ao novo GO_ID
  id_modulo <- as.character(tab_corresp$`goid`[tab_corresp$`modulo` == modulo])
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
  lista_final <- junção_genes[is.element(junção_genes, V(grafo)$name)]
  
  return(lista_final)
}


##############

#Esta função pega num modulos individualmente, passa pela função "modulo_subgrafo",
#induz a criação do subgrafo com os genes obtidos e cria um data frame para o 
#modulo em que se sabe se é conectado e se sim, quantas ilhas há.
resultados_list <- lapply(correspondencias$modulo, function(mod) {
  
  #Obter os genes correspondentes a este módulo com a função modulo_subgrafo
  genes <- modulo_subgrafo(
    modulo      = mod, 
    tab_corresp = correspondencias, 
    list_orto   = lista_ortologos, 
    prot_mod    = proteinas_modulos, 
    grafo       = grafo_neuronios
  )

  subgrafo <- induced_subgraph(grafo_neuronios, vids = genes)
  
  data.frame(
    modulo       = mod,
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

#write_csv(tabela_modulos, "Subg_human_properties (1)")

############# Tentar retirar os nomes dos nodos no subgrafo #############

components_islands <- function(modulo){
  
  genes <- modulo_subgrafo(
    modulo      = modulo, 
    tab_corresp = correspondencias, 
    list_orto   = lista_ortologos, 
    prot_mod    = proteinas_modulos, 
    grafo       = grafo_neuronios
  )
  
  subgrafo <- induced_subgraph(grafo_neuronios, vids = genes)
  
  comp <- igraph::components(subgrafo)
  nós_por_ilha <- split(V(subgrafo)$name, comp$membership)
  
  tabela_ilhas <- do.call(rbind, nós_por_ilha)
  
  write_csv(tabela_ilhas)
  return(tabela_ilhas)
}


