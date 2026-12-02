## ---------------------------------------------------------------------------
## Build an igraph object of the human protein-protein interaction network
## from HuRI (the Human Reference Interactome, Vidal Lab / interactome-atlas),
## using HGNC-verified gene symbols as node identifiers.
## ---------------------------------------------------------------------------
## Note on confidence: unlike BioGRID/STRING, HuRI is a single systematically
## generated, all-by-all yeast two-hybrid (Y2H) screen. Every reported
## interaction has already passed the same experimental/statistical pipeline,
## so there is no per-edge confidence score to threshold on - every edge in
## the file is treated as equally reliable. (If you want a *larger*, less
## stringent set, HuRI's authors also publish "HI-union", the union of all
## historical screens - see the note in Section 1 below.)
## ---------------------------------------------------------------------------

## 0. Packages ----------------------------------------------------------------
required_pkgs <- c("igraph", "readr", "dplyr", "tidyr")
to_install <- setdiff(required_pkgs, rownames(installed.packages()))
if (length(to_install) > 0) install.packages(to_install)

library(igraph)
library(readr)
library(dplyr)
library(tidyr)

## ---------------------------------------------------------------------------
## USER SETTINGS
## ---------------------------------------------------------------------------
## "HuRI"     -> the core Human Reference Interactome (recommended default;
##                the systematically screened, highest-quality binary map)
## "HI-union" -> union of HuRI + all previous space-scale Y2H screens
##                (larger, but a mix of screens/eras)
DATASET <- "HI-union"

## ---------------------------------------------------------------------------
## 1. Download the HuRI interaction file --------------------------------------
## ---------------------------------------------------------------------------
## Files are hosted at interactome-atlas.org. Format: tab-separated, two
## columns of Ensembl gene IDs (ENSG...), one interacting pair per row, no
## header, no scores. Check http://www.interactome-atlas.org/download for
## the current file names/links if this URL ever moves.
dest_dir <- "huri_data"
dir.create(dest_dir, showWarnings = FALSE)

huri_filename <- paste0(DATASET, ".tsv")
huri_url <- paste0("https://interactome-atlas.org/data/", huri_filename)
huri_path <- file.path(dest_dir, huri_filename)

if (!file.exists(huri_path)) {
  download.file(huri_url, destfile = huri_path, mode = "wb")
}

## ---------------------------------------------------------------------------
## 2. Read the interaction table -----------------------------------------------
## ---------------------------------------------------------------------------
huri_raw <- read_tsv(
  huri_path,
  col_names = c("ensembl_a", "ensembl_b"),
  col_types = cols(.default = "c")
)

cat("Total HuRI interaction records (", DATASET, "): ", nrow(huri_raw), "\n", sep = "")

huri_raw <- huri_raw %>%
  filter(!is.na(ensembl_a), !is.na(ensembl_b),
         ensembl_a != "", ensembl_b != "")

## ---------------------------------------------------------------------------
## 3. Map Ensembl gene IDs to HGNC-approved gene symbols -----------------------
## ---------------------------------------------------------------------------
## HuRI identifies proteins by Ensembl gene ID, not gene symbol, so we go
## straight through HGNC's own Ensembl <-> symbol mapping (the same
## reference table used to verify/correct symbols in the BioGRID and
## STRING scripts, so node names are consistent across all three networks).

hgnc_url <- "storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
hgnc_path <- file.path(dest_dir, "hgnc_complete_set.txt")

if (!file.exists(hgnc_path)) download.file(hgnc_url, destfile = hgnc_path, mode = "wb")

hgnc <- read_tsv(
  hgnc_path,
  col_select = c("symbol", "status", "ensembl_gene_id"),
  col_types = cols(.default = "c")
)

hgnc_approved <- hgnc %>%
  filter(status == "Approved", !is.na(ensembl_gene_id), ensembl_gene_id != "")

## A given Ensembl gene ID should map to exactly one approved HGNC symbol;
## drop any Ensembl ID that (rarely) maps to more than one symbol rather
## than guess.
dup_ensembl <- hgnc_approved %>%
  count(ensembl_gene_id) %>%
  filter(n > 1) %>%
  pull(ensembl_gene_id)

ensembl_map <- hgnc_approved %>%
  filter(!ensembl_gene_id %in% dup_ensembl) %>%
  distinct(ensembl_gene_id, symbol)

id_map <- setNames(ensembl_map$symbol, ensembl_map$ensembl_gene_id)

huri_symbols <- huri_raw %>%
  mutate(
    geneA = unname(id_map[ensembl_a]),
    geneB = unname(id_map[ensembl_b])
  )

n_total    <- nrow(huri_symbols)
n_unmapped <- sum(is.na(huri_symbols$geneA) | is.na(huri_symbols$geneB))

cat("HGNC symbol mapping:\n")
cat("  Interactions with both genes mapped:", n_total - n_unmapped, "/", n_total, "\n")
cat("  Interactions dropped (unmapped/ambiguous Ensembl ID):", n_unmapped, "\n")

unmapped_ensembl <- unique(c(
  huri_symbols$ensembl_a[is.na(huri_symbols$geneA)],
  huri_symbols$ensembl_b[is.na(huri_symbols$geneB)]
))
if (length(unmapped_ensembl) > 0) {
  write_lines(unmapped_ensembl, file.path(dest_dir, "unmapped_ensembl_ids.txt"))
  cat("  ->", length(unmapped_ensembl), "unique unmapped Ensembl IDs written to ",
      file.path(dest_dir, "unmapped_ensembl_ids.txt"), "\n")
}

huri_final <- huri_symbols %>%
  filter(!is.na(geneA), !is.na(geneB)) %>%
  transmute(geneA = toupper(geneA), geneB = toupper(geneB))

## ---------------------------------------------------------------------------
## 4. Build the igraph object --------------------------------------------------
## ---------------------------------------------------------------------------
g <- graph_from_data_frame(huri_final, directed = FALSE)

g_simple <- simplify(
  g,
  remove.multiple = TRUE,
  remove.loops = TRUE
)

## ---------------------------------------------------------------------------
## 5. Basic sanity checks / summary --------------------------------------------
## ---------------------------------------------------------------------------
cat("\n--- Human interactome (", DATASET, ") ---\n", sep = "")
cat("Nodes (proteins/genes):", vcount(g_simple), "\n")
cat("Edges (unique interactions):", ecount(g_simple), "\n")
cat("Is connected:", is_connected(g_simple), "\n")
cat("Number of connected components:", components(g_simple)$no, "\n")

if ("TP53" %in% V(g_simple)$name) {
  cat("\nExample - direct interactors of TP53:\n")
  print(neighbors(g_simple, "TP53")$name)
}

## ---------------------------------------------------------------------------
## 6. Save the graph object for later reuse ------------------------------------
## ---------------------------------------------------------------------------
out_name <- sprintf("%s_human_igraph.rds", tolower(gsub("-", "_", DATASET)))
saveRDS(g_simple, file = out_name)
cat("\nSaved graph to:", out_name, "\n")
# To reload later:
# g_simple <- readRDS(out_name)

## g_simple is now ready for downstream analysis, e.g.:
## - centrality:      degree(g_simple), betweenness(g_simple)
## - subnetworks:      induced_subgraph(g_simple, vids = c("TP53","MDM2","EP300"))
## - visualization:    plot(g_simple, vertex.label = NA, vertex.size = 3)
##
## To switch to the larger HI-union set, change DATASET <- "HI-union" at the
## top and re-run (Section 3 onward reuses the cached HGNC table).