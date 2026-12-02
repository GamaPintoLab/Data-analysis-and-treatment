library(ontologyIndex)
library(readxl)
library(dplyr)
library(stringr)
library(tidyr)
library(readr)
library(igraph)
library(org.Hs.eg.db)

grafo_neuronios <- read_rds("merged_human_neurons_igraph.rds")
lista_subgrafos <- read_csv("Subg_human_properties (1)")
proteinas_modulos <- read_csv("Proteinas_modulos")
lista_ortologos <- read_csv("Ortologos_com_genesymbol")
correspondencias <- read_csv("gomodulos_updated")


#Esta função pega no modulo e vê se está conectado. Se pelo menos 90% do modulo não estiver 
#conectado, vai-se ver se no grafo_neuronios inicial há vizinhos adjacentes entre o componente principal
# e os outros componentes secundários. Se sim, ele são adicionados ao subgrafo_neuronios inicial,
#aumentando assim o seu tamanho
modulo_subgrafo_conectado_human <- lapply(correspondencias$`modulo`, function(modulo){
  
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
  # que também estão no grafo_neuronios
  
  genes_potenciais <- unique(na.omit(nomes_GOALL$SYMBOL))
  junção_genes <- union(genes_potenciais, seleção_ortologos)
  lista_final <- junção_genes[is.element(junção_genes, V(grafo_neuronios)$name)]
  
  subgrafo_neuronios <- induced_subgraph(grafo_neuronios, vids = lista_final)
  
  if (lista_subgrafos$`percentage_of_main_on_total`[lista_subgrafos$`modulo`== modulo] < 90.0000){
    
    comp <- igraph::components(subgrafo_neuronios)
    
    ilhas_ordenadas <- order(comp$csize, decreasing = TRUE)
    
    genes_por_ilha <- lapply(ilhas_ordenadas, function(id) {
      V(subgrafo_neuronios)$name[comp$membership == id]
    })
    
    vizinhos_compP_ids <- unique(unlist(adjacent_vertices(grafo_neuronios, v = genes_por_ilha[[1]])))
    vizinhos_compP <- V(grafo_neuronios)[vizinhos_compP_ids]$name
    
    vizinhos_diretos <- lapply(genes_por_ilha[-1], function(id_componentes){
      
      vizinhos_comps_ids <- unique(unlist(adjacent_vertices(grafo_neuronios, v = id_componentes)))
      vizinhos_comps <- V(grafo_neuronios)[vizinhos_comps_ids]$name
      
      nos_ponte_diretos <- intersect(
        vizinhos_compP, 
        vizinhos_comps)
      
      return(nos_ponte_diretos)
    })
    
    vetor_vizinhos <- unlist(vizinhos_diretos)
    
    
    #if (length(vetor_vizinhos) == 0) {
    #message(paste("Aviso [Módulo:", modulo, "]: Não foram encontrados vizinhos diretos."))
    #} else {
    #message(paste("Sucesso [Módulo:", modulo, "]: Foram encontrados", length(vetor_vizinhos), "nós ponte diretos."))
    #}
    
    todos_os_genes <- union(V(subgrafo_neuronios)$name,vetor_vizinhos)
    
    data.frame(
      Module = modulo,
      hsap_symbol = todos_os_genes
    )
    
    #Esta linha ficou aqui para saber qual foi a linha de codigo usada para testar a função
    #if (length(todos_os_genes)>1) {message(paste(todos_os_genes,str(todos_os_genes)))}
    
    #subgrafo_neuronios_conectado <- induced_subgraph(grafo_neuronios, vids = todos_os_genes)
    
    #list(subgrafo_neuronios_conectado, todos_os_genes)
    
  } else {
    #list(subgrafo_neuronios, lista_id)
    data.frame(
      Module = modulo,
      hsap_symbol = lista_final
    )
    }
})

tabela_modulos <- do.call(rbind, modulo_subgrafo_conectado_human)

write_csv(tabela_modulos, "proteina_modulos_human")
