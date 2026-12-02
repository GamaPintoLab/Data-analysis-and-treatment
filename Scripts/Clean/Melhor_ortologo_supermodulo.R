
#Needs to be changed still

library(readxl)
library(dplyr)
library(stringr)
library(tidyr)
library(readr)
library(igraph)

lista_ortologos <- read_csv("Ortologos_com_genesymbol")
rede_neuronios_human <- read_rds("merged_human_neurons_igraph.rds")
rede_neuronios_fly <- read_rds("merged_fly_fbgn_neurons_igraph.rds")
proteinas_supermodulos_fly <- read_csv("Proteinas_supermodulos") # vai ser substituido pelo ficheiro "Proteinas_supermodulos"
proteinas_supermodulos_human <- read_csv("Proteinas_supermodulos_com_modulos_ORtologos") # vai ser substituido pelo ficheiro "Proteinas_supermodulos_com_modulos_ORtologos"
correspondencias <- read_csv("gosupermodulos.csv") 


#Ortologos em humanos -> genes de humano que são ortologos de gene de mosca
#Ortologos em mosca -> genes de mosca que são ortologos de gene de humano

genes_human <- na.omit(lista_ortologos$`hsap symbol`)

#Nesta variavel está guardado um vetor que diz quais são os genes humanos ortologos dos genes 
#de mosca que também estão presentes na rede de neuronios humanos. O mesmo foi feito para mosca
genes_ortologos_em_rede_human <- intersect(genes_human,V(rede_neuronios_human)$name)
  
vetor_supermodulos <- correspondencias$`modulo`

Melhor_ortologo<- lapply(vetor_supermodulos, function(supermodulo){
  
  vetor_genes_supermodulo <- proteinas_supermodulos_fly$`FBgn Ids`[proteinas_supermodulos_fly$`Supermodule` == supermodulo]

  #if (length(vetor_genes_supermodulo)>1) {message(paste(vetor_genes_supermodulo,str(vetor_genes_supermodulo)))}
  
  #lista em que todos os ortologos do primeiro gene de um determinado modulo 
  #vão estar no primeiro elemento, os do segundo no segundo e por aí adiante
  PPI <- lapply(vetor_genes_supermodulo, function(gene){
    
    #Vetor com todos os ortologos do gene de mosca em questão
    vetor_ortologos_gene <- unique(as.character(na.omit(lista_ortologos$`hsap symbol`[lista_ortologos$`FlyBase` == gene])))  
    
    #Este vetor tem todos os genes ortologos em humanos do gene em questão que também estão
    #na rede neuronal humana
    vetor_ortologos_gene_teste <- intersect(vetor_ortologos_gene,genes_ortologos_em_rede_human)
    
    if (length(vetor_ortologos_gene_teste) > 0) {
      
      Ortologos <- lapply(vetor_ortologos_gene_teste, function (ortologo){
      
      #Vetor com os Ids de todos os vizinhos diretos dos ortologos em humanos encontrados
      vizinhos_diretos_human_id <- unique(unlist(igraph::adjacent_vertices(rede_neuronios_human, 
                                                                   v = ortologo)))
      
      #Vetor com os nomes de todos os vizinhos diretos dos ortologos em humanos encontrados
      vizinhos_diretos_human_rede <- V(rede_neuronios_human)[vizinhos_diretos_human_id]$name
      #Vetor com a interseção de todos os vizinhos diretos dos ortologos em humanos encontrados com o vetor de genes que desde inicio fazem parte do supermodulo,´
      #assim temos a certeza que os vizinhos diretos que ficarem são ao mesmo tempo vizinhos diretos e que fazem parte do supermodulo, porque um vizinho direto podia
      #não fazer parte do supermodulo.
      vizinhos_diretos_human <- intersect(vizinhos_diretos_human_rede, proteinas_supermodulos_human$`hsap_symbol`[proteinas_supermodulos_human$`Supermodule` == supermodulo])
      
      #Ortologos em mosca dos genes vizinhos humanos. O "is.element" serve para ter um argumento 
      #com valor lógico para retirar os genes de mosca. Em princípio todos os genes em 
      #vizinhos_diretos_human já fazem parte da lista de ortologos devido ao vetor vetor_ortologos_gene_teste
      ortologos_vizinhos_mosca <- lista_ortologos$`FlyBase`[is.element(lista_ortologos$`hsap symbol`, vizinhos_diretos_human)]
      
      
      if (is.element(gene, V(rede_neuronios_fly)$name)) {
      #Vetor com os Ids de todos os vizinhos diretos do gene de mosca que está a ser objeto da função
      vizinhos_diretos_mosca_id <- unique(unlist(igraph::adjacent_vertices(rede_neuronios_fly, 
                                                                  v = gene)))
      #Vetor com os nomes de todos os vizinhos diretos do gene de mosca que está a ser objeto da função
      vizinhos_diretos_mosca_rede <- V(rede_neuronios_fly)[vizinhos_diretos_mosca_id]$name
      vizinhos_diretos_mosca <- intersect(vizinhos_diretos_mosca_rede, vetor_genes_supermodulo)
      } else {vizinhos_diretos_mosca <- character(0)}
      
      #Vetor com os genes de mosca que são ao mesmo tempo vizinhos diretos do gene em questão
      #e ortologos em mosca dos vizinhos diretos em humanos
      interacao_vizinhos_mosca <- intersect(ortologos_vizinhos_mosca,vizinhos_diretos_mosca)
      
      #Este vetor vai obter os ortologos em humano dos genes de mosca que são tanto vizinhos 
      #diretos do gene em mosca e ortologos em mosca dos vizinhos diretos de humano.A função is.element
      # serve aqui, como anteriormente, para obter um valor lógico. Adicionalmente, o argumento 
      #"lista_ortologos$`hsap symbol(...)`" tem como objetivo obter os ortologos em humano 
      #apenas para auxiliar a posterior extração. 
      final_ortologos <- intersect(lista_ortologos$`hsap symbol`[is.element(interacao_vizinhos_mosca,lista_ortologos$`FlyBase`)],vizinhos_diretos_human)
      
      #Número de interações conservadas entre vizinhos para cada gene estudado, de vizinhos
      #em humano e vizinhos em mosca
      interações_length <- length(final_ortologos)
      vizinhos_human_length <- length(vizinhos_diretos_human)
      vizinhos_fly_length <- length(vizinhos_diretos_mosca)
      
      pct_human <- if (vizinhos_human_length > 0) interações_length / vizinhos_human_length else 0
      pct_fly   <- if (vizinhos_fly_length > 0) interações_length / vizinhos_fly_length else 0
      
      
      data.frame(
        Supermodule = supermodulo,
        Flybase = gene,
        Hsap_gene = ortologo,
        Viz_human = vizinhos_human_length,
        Viz_fly = vizinhos_fly_length,
        Ortologos_diretos = interações_length,
        percent_ortologos_diretos_viz_human = pct_human,
        percent_ortologos_diretos_viz_fly = pct_fly,
        stringsAsFactors = FALSE
      )
      }) 
      
      # Junta a lista de dataframes dos ortólogos do gene de mosca em questão
      bind_rows(Ortologos)
      
      } else {
      data.frame(
      Supermodule = supermodulo,
      Flybase = gene,
      Hsap_gene = NA,
      Viz_human = 0,
      Viz_fly = 0,
      Ortologos_diretos = 0,
      percent_ortologos_diretos_viz_human = 0,
      percent_ortologos_diretos_viz_fly = 0,
      stringsAsFactors = FALSE
      )}
  })
  
  bind_rows(PPI)
  
})

#tabela_modulos <- do.call(rbind, unlist(Melhor_ortologo, recursive = F))
tabela_modulos <- bind_rows(Melhor_ortologo)
 
write_csv(tabela_modulos, "Melhores Ortologos_supermodulo")



###########Sem lapply de vetor_ortologos###
Melhor_ortologo<- lapply(vetor_modulos, function(modulo){
  
  vetor_genes_supermodulo <- proteinas_modulos$`FBgn_Ids`[proteinas_modulos$`Module` == modulo]
  
  #if (length(vetor_genes_supermodulo)>1) {message(paste(vetor_genes_supermodulo,str(vetor_genes_supermodulo)))}
  
  #lista em que todos os ortologos do primeiro gene de um determinado modulo 
  #vão estar no primeiro elemento, os do segundo no segundo e por aí adiante
  PPI <- lapply(vetor_genes_supermodulo, function(gene){
    
    #Vetor com todos os ortologos do gene de mosca em questão
    vetor_ortologos_gene <- unique(as.character(na.omit(lista_ortologos$`hsap symbol`[lista_ortologos$`FlyBase` == gene])))  
    
    #Este vetor tem todos os genes ortologos em humanos do gene em questão que também estão
    #na rede neuronal humana
    vetor_ortologos_gene_teste <- intersect(vetor_ortologos_gene,genes_ortologos_e_rede_human)
    
    if (length(vetor_ortologos_gene_teste) > 0) { Se
        
        #Vetor com os Ids de todos os vizinhos diretos dos ortologos em humanos encontrados
        vizinhos_diretos_human_id <- unique(unlist(igraph::adjacent_vertices(rede_neuronios_human, 
                                                                             v = vetor_ortologos_gene_teste)))
        
        #Vetor com os nomes de todos os vizinhos diretos dos ortologos em humanos encontrados
        vizinhos_diretos_human <- V(rede_neuronios_human)[vizinhos_diretos_human_id]$name
        
        #Ortologos em mosca dos genes vizinhos humanos. O "is.element" serve para ter um argumento 
        #com valor lógico para retirar os genes de mosca. Em princípio todos os genes em 
        #vizinhos_diretos_human já fazem parte da lista de ortologos devido ao vetor vetor_ortologos_gene_teste
        ortologos_vizinhos_mosca <- lista_ortologos$`FlyBase`[is.element(lista_ortologos$`hsap symbol`, vizinhos_diretos_human)]
        
        #Vetor com os Ids de todos os vizinhos diretos do gene de mosca que está a ser objeto da função
        vizinhos_diretos_mosca_id <- unique(unlist(igraph::adjacent_vertices(rede_neuronios_fly, 
                                                                             v = gene)))
        #Vetor com os nomes de todos os vizinhos diretos do gene de mosca que está a ser objeto da função
        vizinhos_diretos_mosca <- V(rede_neuronios_fly)[vizinhos_diretos_mosca_id]$name
        
        #Vetor com os genes de mosca que são ao mesmo tempo vizinhos diretos do gene em questão
        #e ortologos em mosca dos vizinhos diretos em humanos
        interacao_vizinhos_mosca <- intersect(ortologos_vizinhos_mosca,vizinhos_diretos_mosca)
        
        #Este vetor vai obter os ortologos em humano dos genes de mosca que são tanto vizinhos 
        #diretos do gene em mosca e ortologos em mosca dos vizinhos diretos de humano.A função is.element
        # serve aqui, como anteriormente, para obter um valor lógico. Adicionalmente, o argumento 
        #"lista_ortologos$`hsap symbol(...)`" tem como objetivo obter os ortologos em humano 
        #apenas para auxiliar a posterior extração. 
        final_ortologos <- intersect(lista_ortologos$`hsap symbol`[is.element(interacao_vizinhos_mosca,lista_ortologos$`FlyBase`)],vizinhos_diretos_human)
        
        #Número de interações conservadas entre vizinhos para cada gene estudado, de vizinhos
        #em humano e vizinhos em mosca
        interações_length <- length(final_ortologos)
        vizinhos_human_length <- length(vizinhos_diretos_human)
        vizinhos_fly_length <- length(vizinhos_diretos_mosca)
        
        if (length(final_ortologos) == 0) {
          final_ortologos <- NA
        }
        
        data.frame(
          Module = modulo,
          Flybase = gene,
          Hsap_gene = vetor_ortologos_gene,
          Viz_human = vizinhos_diretos_human,
          Viz_fly = vizinhos_diretos_mosca,
          Ortologos_diretos = interações_length,
          percent_ortologos_diretos_viz_human = interações_length/vizinhos_human_length,
          percent_ortologos_diretos_viz_fly = interações_length/vizinhos_fly_length
        )
    } else {
      data.frame(
        Module = modulo,
        Flybase = gene,
        Hsap_gene = NA,
        Interações = 0,
        percent_ortologos_diretos_viz_human = 0,
        percent_ortologos_diretos_viz_fly = 0
      )}
  })
})

#tabela_modulos <- do.call(rbind, unlist(Melhor_ortologo, recursive = F))
tabela_modulos <- bind_rows(Melhor_ortologo)

write_csv(tabela_modulos, "Melhores Ortologos")

##############

modulo <- "adult behavior"

vetor_genes_supermodulo <- proteinas_modulos$`FBgn_Ids`[proteinas_modulos$`Module` == modulo]

message(paste(vetor_genes_supermodulo,str(vetor_genes_supermodulo)))

#lista em que todos os ortologos do primeiro gene de um determinado modulo 
#vão estar no primeiro elemento, os do segundo no segundo e por aí adiante
PPI <- lapply(vetor_genes_supermodulo, function(gene){
  vetor_ortologos_gene <- unique(as.character(na.omit(lista_ortologos$`hsap symbol`[lista_ortologos$`FlyBase` == gene])))  
  
  if (length(vetor_ortologos_gene)>1) {message(paste(vetor_ortologos_gene,str(vetor_ortologos_gene)))}
  
  if (length(vetor_ortologos_gene) > 0) {
  vizinhos_diretos_human_id <- unique(unlist(igraph::adjacent_vertices(rede_neuronios_human, 
                                                                         v = vetor_ortologos_gene)))
    
    #if (length(vizinhos_diretos_human_id)>1) {message(paste(is.element(vizinhos_diretos_human_id,rede_neuronios_human),str(vizinhos_diretos_human_id)))}
    
    
    vizinhos_diretos_human <- V(rede_neuronios_human)[vizinhos_diretos_human_id]$name
    
    ortologos_vizinhos_mosca <- lista_ortologos$`FlyBase`[is.element(lista_ortologos$`hsap symbol`, vizinhos_diretos_human)]
    
    vizinhos_diretos_mosca_id <- unique(unlist(igraph::adjacent_vertices(rede_neuronios_fly, 
                                                                         v = gene)))
    vizinhos_diretos_mosca <- V(rede_neuronios_fly)[vizinhos_diretos_mosca_id]$name
    
    interacao_vizinhos_mosca <- intersect(ortologos_vizinhos_mosca,vizinhos_diretos_mosca)
    
    if (length(interacao_vizinhos_mosca) == 0) {
      interacao_vizinhos_mosca <- NA
    }
    
    data.frame(
      Module = modulo,
      Flybase = gene,
      Hsap_gene = interacao_vizinhos_mosca
    )
  } else {
    data.frame(
      Module = modulo,
      Flybase = gene,
      Hsap_gene = NA
    )}
})