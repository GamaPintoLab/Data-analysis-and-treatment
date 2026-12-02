## ---------------------------------------------------------------------------
## Build an igraph object of the human PHYSICAL protein-protein interaction
## network from BioGRID, using official gene symbols as node identifiers.
## ---------------------------------------------------------------------------

## 0. Packages ----------------------------------------------------------------
required_pkgs <- c("igraph", "readr", "dplyr", "tidyr")
to_install <- setdiff(required_pkgs, rownames(installed.packages()))
if (length(to_install) > 0) install.packages(to_install)

library(igraph)
library(readr)
library(dplyr)
library(tidyr)

## 1. Download the latest BioGRID release (all organisms, MITAB/tab3 format) --
## BioGRID publishes a stable "current release" link that always points to
## the newest version, so you don't need to hard-code a version number.
biogrid_url <- "https://downloads.thebiogrid.org/Download/BioGRID/Latest-Release/BIOGRID-ORGANISM-LATEST.tab3.zip"

dest_dir <- "biogrid_data"
dir.create(dest_dir, showWarnings = FALSE)
zip_path <- file.path(dest_dir, "BIOGRID-ORGANISM-LATEST.tab3.zip")

if (!file.exists(zip_path)) {
  download.file(biogrid_url, destfile = zip_path, mode = "wb")
}

## 2. Unzip and locate the Homo sapiens file ----------------------------------
unzip(zip_path, exdir = dest_dir)

hs_file <- list.files(
  dest_dir,
  pattern = "BIOGRID-ORGANISM-Homo_sapiens-.*\\.tab3\\.txt$",
  full.names = TRUE
)

if (length(hs_file) == 0) {
  stop("Could not find the Homo_sapiens tab3 file after unzipping. ",
       "Check the contents of ", dest_dir, ".")
}
hs_file <- hs_file[1]

## 3. Read the interaction table ----------------------------------------------
## BioGRID tab3 files are large (millions of rows across all organisms have
## already been split out, but the human file alone is still sizeable), so
## we only read in the columns we actually need.
cols_needed <- c(
  "Official Symbol Interactor A",
  "Official Symbol Interactor B",
  "Organism ID Interactor A",
  "Organism ID Interactor B",
  "Experimental System Type",
  "Experimental System",
  "Throughput"
)

biogrid_raw <- read_tsv(
  hs_file,
  col_select = all_of(cols_needed),
  col_types = cols(.default = "c"),
  na = c("-", "", "NA")
)

## 4. Filter: physical interactions only, both partners human, drop NAs -------
HUMAN_TAXID <- "9606"

biogrid_filt <- biogrid_raw %>%
  filter(
    `Experimental System Type` == "physical",
    `Organism ID Interactor A` == HUMAN_TAXID,
    `Organism ID Interactor B` == HUMAN_TAXID,
    !is.na(`Official Symbol Interactor A`),
    !is.na(`Official Symbol Interactor B`)
  ) %>%
  transmute(
    geneA = toupper(trimws(`Official Symbol Interactor A`)),
    geneB = toupper(trimws(`Official Symbol Interactor B`)),
    experimental_system = `Experimental System`,
    throughput = Throughput
  ) %>%
  filter(geneA != "" & geneB != "")

cat("Physical interaction records (human-human):", nrow(biogrid_filt), "\n")

## 5. Verify / correct gene symbols against HGNC -------------------------------
## BioGRID symbols are usually clean, but some are stale (previous symbols),
## aliases, or occasionally wrong case. We resolve every symbol to its
## current HGNC-*approved* symbol before building the graph, so that node
## identity is unambiguous (e.g. two different old aliases that both map to
## the same approved gene should collapse to one node).

hgnc_url <- "storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
hgnc_path <- file.path(dest_dir, "hgnc_complete_set.txt")

if (!file.exists(hgnc_path)) {
  download.file(hgnc_url, destfile = hgnc_path, mode = "wb")
}

hgnc <- read_tsv(
  hgnc_path,
  col_select = c("symbol", "status", "prev_symbol", "alias_symbol"),
  col_types = cols(.default = "c")
)

hgnc_approved <- hgnc %>% filter(status == "Approved")

## Build three lookup tables (named character vectors: names = symbol seen
## somewhere, value = current approved symbol):
## (a) approved symbol -> itself
approved_map <- setNames(hgnc_approved$symbol, hgnc_approved$symbol)

## (b) previous symbol -> approved symbol (a gene can have several, "|"-sep)
prev_long <- hgnc_approved %>%
  filter(!is.na(prev_symbol)) %>%
  mutate(prev = strsplit(prev_symbol, "\\|")) %>%
  tidyr::unnest(prev) %>%
  transmute(prev = trimws(prev), symbol)
prev_map <- setNames(prev_long$symbol, prev_long$prev)

## (c) alias symbol -> approved symbol
alias_long <- hgnc_approved %>%
  filter(!is.na(alias_symbol)) %>%
  mutate(alias = strsplit(alias_symbol, "\\|")) %>%
  tidyr::unnest(alias) %>%
  transmute(alias = trimws(alias), symbol)
alias_map <- setNames(alias_long$symbol, alias_long$alias)

## Resolution order: approved > previous > alias. If a symbol maps to more
## than one approved gene via alias/previous (ambiguous), we leave it
## unresolved rather than guess.
ambiguous_prev  <- names(which(table(prev_long$prev)  > 1))
ambiguous_alias <- names(which(table(alias_long$alias) > 1))

resolve_symbol <- function(sym) {
  if (is.na(sym) || sym == "") return(NA_character_)
  s <- toupper(sym)
  if (!is.na(approved_map[s])) return(unname(approved_map[s]))
  if (s %in% ambiguous_prev)   return(NA_character_)
  if (!is.na(prev_map[s]))     return(unname(prev_map[s]))
  if (s %in% ambiguous_alias)  return(NA_character_)
  if (!is.na(alias_map[s]))    return(unname(alias_map[s]))
  NA_character_
}

## Vectorized resolution over the unique symbols actually present, then
## joined back in (much faster than calling resolve_symbol() row by row on
## the full edge table).
unique_symbols <- unique(c(biogrid_filt$geneA, biogrid_filt$geneB))
resolved <- vapply(unique_symbols, resolve_symbol, character(1))
symbol_lookup <- tibble(raw = unique_symbols, resolved = resolved)

biogrid_resolved <- biogrid_filt %>%
  left_join(symbol_lookup, by = c("geneA" = "raw")) %>%
  rename(geneA_resolved = resolved) %>%
  left_join(symbol_lookup, by = c("geneB" = "raw")) %>%
  rename(geneB_resolved = resolved)

n_total     <- nrow(biogrid_resolved)
n_unmapped  <- sum(is.na(biogrid_resolved$geneA_resolved) |
                     is.na(biogrid_resolved$geneB_resolved))
n_corrected <- sum(
  !is.na(biogrid_resolved$geneA_resolved) & biogrid_resolved$geneA_resolved != biogrid_resolved$geneA |
    !is.na(biogrid_resolved$geneB_resolved) & biogrid_resolved$geneB_resolved != biogrid_resolved$geneB
)

cat("HGNC symbol resolution:\n")
cat("  Interactions with both symbols resolved:", n_total - n_unmapped, "/", n_total, "\n")
cat("  Interactions dropped (unmapped/ambiguous symbol):", n_unmapped, "\n")
cat("  Interactions where at least one symbol was corrected/updated:", n_corrected, "\n")

## Optionally inspect what got dropped, to sanity-check before discarding:
unmapped_symbols <- symbol_lookup %>% filter(is.na(resolved)) %>% pull(raw)
if (length(unmapped_symbols) > 0) {
  write_lines(unmapped_symbols, file.path(dest_dir, "unmapped_symbols.txt"))
  cat("  ->", length(unmapped_symbols), "unique unmapped symbols written to ",
      file.path(dest_dir, "unmapped_symbols.txt"), "\n")
}

biogrid_filt <- biogrid_resolved %>%
  filter(!is.na(geneA_resolved), !is.na(geneB_resolved)) %>%
  transmute(
    geneA = geneA_resolved,
    geneB = geneB_resolved,
    experimental_system,
    throughput
  )

## 6. Build the igraph object --------------------------------------------------
## Edge list: HGNC-approved gene symbol A -- gene symbol B, keeping
## supporting evidence as edge attributes. The graph is undirected since
## physical PPIs are symmetric.
edges_df <- biogrid_filt %>%
  select(geneA, geneB, experimental_system, throughput)

g <- graph_from_data_frame(edges_df, directed = FALSE)

## Optional but usually desirable clean-up:
## - remove self-loops (a gene "interacting with itself" is rarely meaningful
##   for network analysis)
## - collapse multi-edges (multiple experiments supporting the same pair)
##   into a single edge, while keeping a count of supporting records
E(g)$weight <- 1
g_simple <- simplify(
  g,
  remove.multiple = TRUE,
  remove.loops = TRUE,
  edge.attr.comb = list(
    weight = "sum",              # number of collapsed supporting records
    experimental_system = "first",
    throughput = "first"
    #pubmed_id = function(x) paste(unique(x), collapse = ";"),
    #"ignore"
  )
)

## 7. Basic sanity checks / summary --------------------------------------------
cat("\n--- Human physical PPI network (BioGRID) ---\n")
cat("Nodes (proteins/genes):", vcount(g_simple), "\n")
cat("Edges (unique interactions):", ecount(g_simple), "\n")
cat("Is connected:", is_connected(g_simple), "\n")
cat("Number of connected components:", components(g_simple)$no, "\n")

## Example: look up a specific gene's neighbors
if ("TP53" %in% V(g_simple)$name) {
  cat("\nExample - direct interactors of TP53:\n")
  print(neighbors(g_simple, "TP53")$name)
}

## 8. Save the graph object for later reuse ------------------------------------
saveRDS(g_simple, file = "biogrid_human_physical_ppi_igraph.rds")
# To reload later:
# g_simple <- readRDS("biogrid_human_physical_ppi_igraph.rds")

## g_simple is now ready for downstream analysis, e.g.:
## - centrality:      degree(g_simple), betweenness(g_simple)
## - subnetworks:      induced_subgraph(g_simple, vids = c("TP53","MDM2","EP300"))
## - visualization:    plot(g_simple, vertex.label = NA, vertex.size = 3)