library(readxl)
library(dplyr)
library(stringr)
library(tidyr)
library(readr)
library(igraph)

rede_neuronios <- read_rds("merged_fly_fbgn_neurons_igraph.rds")
lista_subgrafo <- read_csv("Subg_fly_properties")
Proteinas_modulos <- read_csv("Proteinas_modulos")
Proteinas_supermodulos <- read_csv("Proteinas_supermodulos")
lista_modulos <- read_csv("gomodulos_fly")


#Esta função pega no modulo e vê se está conectado. Se pelo menos 90% do modulo não estiver 
#conectado, vai-se ver se no grafo inicial há vizinhos adjacentes entre o componente principal
# e os outros componentes secundários. Se sim, ele são adicionados ao subrede_neuronios inicial,
#aumentando assim o seu tamanho
modulo_subgrafo_conectado_fly <- lapply(lista_modulos$`modulo`, function(modulo) {
  
  vetor_modulo <- Proteinas_modulos$"FBgn Ids"[Proteinas_modulos$"Functional Module name"
                                     == modulo]
  lista_id <- intersect(vetor_modulo, V(rede_neuronios)$name)
  
  subrede_neuronios <- induced_subgraph(rede_neuronios,vids = lista_id)
  
  if (lista_subgrafo$`percentage_of_main_on_total`[lista_subgrafo$`modulo`== modulo] < 90.0000){
    
    comp <- igraph::components(subrede_neuronios)
    
    ilhas_ordenadas <- order(comp$csize, decreasing = TRUE)
    
    genes_por_ilha <- lapply(ilhas_ordenadas, function(id) {
      V(subrede_neuronios)$name[comp$membership == id]
    })
    
    vizinhos_compP_ids <- unique(unlist(adjacent_vertices(rede_neuronios, v = genes_por_ilha[[1]])))
    vizinhos_compP <- V(rede_neuronios)[vizinhos_compP_ids]$name
    
    #if (length(vizinhos_compP)>1) {message(paste(vizinhos_compP,str(vizinhos_compP)))}
    
    vizinhos_diretos <- lapply(genes_por_ilha[-1], function(id_componentes){
      
      vizinhos_comps_ids <- unique(unlist(adjacent_vertices(rede_neuronios, v = id_componentes)))
      vizinhos_comps <- V(rede_neuronios)[vizinhos_comps_ids]$name
      
      nos_ponte_diretos <- intersect(
        vizinhos_compP, 
        vizinhos_comps)
    
      
      return(nos_ponte_diretos)
      })
      
    vetor_vizinhos <- unlist(vizinhos_diretos)
    
    #if (length(vetor_vizinhos) == 0) {
    #message(paste("Aviso [Módulo:", modulo, "]: Não foram encontrados vizinhos diretos."))
    #} else {
    #  message(paste("Sucesso [Módulo:", modulo, "]: Foram encontrados", length(vetor_vizinhos), "nós ponte diretos."))
    #}
    
    todos_os_genes <- unique(c(V(subrede_neuronios)$name,vetor_vizinhos))
    
    data.frame(
      Module = modulo,
      FBgn_Ids = todos_os_genes
    )
    
    #subrede_neuronios_conectado <- induced_subgraph(rede_neuronios, vids = todos_os_genes)
    
    #list(subrede_neuronios_conectado, todos_os_genes)
    
  } else { 
    data.frame(
      Module = modulo,
      FBgn_Ids = lista_id
    )}
    #list(subrede_neuronios, lista_id)
})

tabela_modulos <- do.call(rbind, modulo_subgrafo_conectado_fly)

write_csv(tabela_modulos, "proteina_modulos_fly")
