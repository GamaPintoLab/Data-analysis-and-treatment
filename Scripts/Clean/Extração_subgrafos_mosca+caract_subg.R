library(readxl)
library(dplyr)
library(stringr)
library(tidyr)
library(readr)
library(igraph)

Total_fly <- read_rds("merged_fly_fbgn_neurons_igraph.rds")
Proteinas_modulos <- read_csv("Proteinas_modulos")
Proteinas_supermodulos <- read_csv("Proteinas_supermodulos")
lista_modulos <- read_csv("gomodulos_fly")


#Fazer uma função com tudo. Hopefully essa função vai receber o nome no módulo
#e devolver o subgrafo

modulo_subgrafo_fly <- function(modulo, tab_mod, grafo) {
                      vetor_modulo <- tab_mod$"FBgn Ids"[tab_mod$"Functional Module name"
                                                                   == modulo]
                      lista_id <- intersect(vetor_modulo, V(grafo)$name)
                      
                      #induced_subgraph(grafo,vids = lista_id)
                      
                      return(lista_id)
}

supermodulo_subgrafo_fly <- function(supermodulo, tab_supermod, tab_neurons, grafo) {
                            vetor_supermodulo <- tab_supermod$"FBgn Ids"[tab_supermod$"Supermodule"
                                                                         == supermodulo]
                            lista_id <- !is.na(match(vetor_supermodulo, V(grafo)$name))
                            
                            #induced_subgraph(grafo,vids = lista_id)
                            
                            return(lista_id)
}



#Esta função pega num modulos individualmente, passa pela função "modulo_subgrafo",
#induz a criação do subgrafo com os genes obtidos e cria um data frame para o 
#modulo em que se sabe se é conectado e se sim, quantas ilhas há.
resultados_list <- lapply(lista_modulos$modulo, function(mod) {
  
  #Obter os genes correspondentes a este módulo com a função modulo_subgrafo
  genes <- modulo_subgrafo_fly(
    modulo      = mod, 
    tab_mod     = Proteinas_modulos,
    grafo       = Total_fly
  )
  
  subgrafo <- induced_subgraph(Total_fly, vids = genes)
  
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

write_csv(tabela_modulos, "Subg_fly_properties")

