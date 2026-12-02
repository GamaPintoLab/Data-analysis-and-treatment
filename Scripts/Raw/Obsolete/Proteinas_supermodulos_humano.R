library(readxl)
library(dplyr)
library(stringr)
library(tidyr)
library(readr)
library(igraph)

Proteinas_supermodulos <- read_csv("Proteinas_supermodulos")
Ortologos <- read_csv("Ortologos_com_genesymbol")

Proteinas_supermodulo_fly_human <- left_join(
  Proteinas_supermodulos,
  select(Ortologos, FlyBase, hsap_symbol = `hsap symbol`),
  by = c("FBgn Ids" = "FlyBase"), relationship = "many-to-many"
)

write_csv(Proteinas_supermodulo_fly_human, "Prot_supermod_fly_human_no_connection")

