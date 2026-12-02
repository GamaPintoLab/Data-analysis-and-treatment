library(readxl)
library(dplyr)
library(stringr)
library(tidyr)
library(readr)

mod_sup_fly <- read_excel("Data/Raw/12864_2023_9562_MOESM7_ESM.xlsx",
                                          sheet = "Functional module annotation",
                                          range = "A4:T236")

orthologs <- read_excel("Data/Raw/12864_2023_9562_MOESM5_ESM.xlsx",
                        sheet = "binary annotation per assay",
                        range = "A6:D8927")


#Secção dos módulos, e expansão dos identificadores no Flybase
module <- select(mod_sup_fly, "Functional Module name","FBgn Ids","Selected module")
module_cut <- filter(module,module$"Selected module" == "YES")
module_cut$`FBgn Ids` <- str_split(module_cut$`FBgn Ids`, "/")
module_expanded <- unnest_longer(module_cut, "FBgn Ids")
write.csv(module_expanded,"Proteinas_modulos",row.names = F)

#Secção dos supermodulos
supermodule <- select(mod_sup_fly,"FBgn Ids","Supermodule")
supermodule_cut <- filter(supermodule,supermodule$"Supermodule" != "NO")
supermodule_cut$`FBgn Ids` <- str_split(supermodule_cut$`FBgn Ids`, "/")
supermodule_expanded <- unnest_longer(supermodule_cut, "FBgn Ids")
supermodule_expanded <- unique(supermodule_expanded)
write.csv(supermodule_expanded,"Proteinas_supermodulos",row.names = F)

#Correspondência entre ortologos. Dataframe final com as 4 colunas presentes na secção Gene ID 
orthologs$`hsap symbol` <- str_split(orthologs$`hsap symbol`, "/")
orthologs_expanded <- unnest_longer(orthologs, "hsap symbol")
write.csv(orthologs_expanded, "Ortologos_com_genesymbol", row.names = F)
