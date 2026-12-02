library(readr)
library(dplyr)
library(org.Hs.eg.db)
library(ontologyIndex)
library(clusterProfiler)
library(org.Dm.eg.db)

proteinas_modulos <- read_csv("Proteinas_modulos")
lista_ortologos <- read_csv("Ortologos_com_genesymbol")

GO_ID_ortologos <- function(modulo,lista_modulo,lista_ortologo){
  seleção_genes <- lista_modulo$`FBgn Ids`[lista_modulo$`Functional Module name`== modulo]
  seleção_ortologos <- lista_ortologo$`hsap symbol`[lista_ortologo$`FlyBase`%in% seleção_genes]
  
  nomes_GO <- suppressMessages(select(
    org.Hs.eg.db,
    keys = seleção_ortologos,
    keytype = "SYMBOL",
    columns = c("GO"))
  )
  GO_final <- unique(na.omit(nomes_GO$GO))
  
  nome_ficheiro <- paste0("GO_ID_", modulo)
  write.csv(GO_final, file = nome_ficheiro, row.names = F, col.names = F)
 # return(GO_final)
 # return(nomes_GO)
}

#########----------------------------------------------------#################################

Enrichment_human <- function(modulo,lista_modulo,lista_ortologo){
  seleção_genes <- lista_modulo$`FBgn Ids`[lista_modulo$`Functional Module name`== modulo]
  seleção_ortologos <- lista_ortologo$`hsap symbol`[lista_ortologo$`FlyBase`%in% seleção_genes]
  
  enriquecimento <- enrichGO(
    gene          = seleção_ortologos,
    OrgDb         = org.Hs.eg.db,
    keyType       = "SYMBOL",
    ont           = "BP", # "BP" (Biological Process), "CC" ou "MF"
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    maxGSSize = 5000
  )
  
  return(enriquecimento)
}


Enrichment_fly <- function(modulo,lista_modulo){
  seleção_genes <- lista_modulo$`FBgn Ids`[lista_modulo$`Functional Module name`== modulo]
  
  enriquecimento_fly <- enrichGO(
    gene          = seleção_genes,
    OrgDb         = org.Dm.eg.db,
    keyType       = "FLYBASE",
    ont           = "BP", # "BP" (Biological Process), "CC" ou "MF"
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    maxGSSize = 5000
  )
  
  return(enriquecimento_fly)
}


Correspondencia_modulosvelhos_GOIDnovo <- data.frame(
  Modulo_mosca_velho = c("border follicle cell migration","multicellular organism aging","regulation of neurotransmitter levels","regulation of synaptic growth at neuromuscular junction","response to drug","signal transduction by protein phosphorylation","small GTPase mediated signal transduction","synaptic growth at neuromuscular junction"),
  Modulo_mosca_novo = c("cell migration","determination of adult lifespan","regulation of neuromuscular junction development","regulation of synapse structure or activity","response to chemical","signal transduction","small GTPase-mediated signal transduction","synaptic assembly at neuromuscular junction"),
  GO_ID_novo = c("GO:0016477","GO:0008340","GO:1904396","GO:0050803","GO:0042221","GO:0007165","GO:0007264","GO:0051124"))

mod_des <- read_csv("gomodulos.csv")
mod_des$`goid`[mod_des$`modulo` == "border follicle cell migration"] <- "GO:0016477"
mod_des$`goid`[mod_des$`modulo` == "multicellular organism aging"] <- "GO:0008340"
mod_des$`goid`[mod_des$`modulo` == "regulation of neurotransmitter levels"] <- "GO:1904396"
mod_des$`goid`[mod_des$`modulo` == "regulation of synaptic growth at neuromuscular junction"] <- "GO:0050803"
mod_des$`goid`[mod_des$`modulo` == "response to drug"] <- "GO:0042221"
mod_des$`goid`[mod_des$`modulo` == "signal transduction by protein phosphorylation"] <- "GO:0007165"
mod_des$`goid`[mod_des$`modulo` == "small GTPase mediated signal transduction"] <- "GO:0007264"
mod_des$`goid`[mod_des$`modulo` == "synaptic growth at neuromuscular junction"] <- "GO:0051124"
mod_des <- mod_des[mod_des$`modulo` != "ovarian follicle cell migration", ]
readr::write_csv(mod_des, "gomodulos_human")

