## ---------------------------------------------------------------------------
## Build an igraph object of the human protein-protein interaction network
## from STRING-DB, at a user-selected confidence threshold, using
## HGNC-verified gene symbols as node identifiers.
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
## STRING combined_score ranges 0-999. Common conventions:
##   >= 150  low confidence
##   >= 400  medium confidence
##   >= 700  high confidence   <- good default for most analyses
##   >= 900  highest confidence
CONFIDENCE_THRESHOLD <- 400

## STRING distinguishes "physical" interactions (direct binding, a subset)
## from the full "functional association" network (includes co-expression,
## text-mining, pathway co-membership, etc). Choose one:
##   "physical" -> protein.physical.links (binding/physical only)
##   "full"     -> protein.links (all evidence channels combined)
NETWORK_TYPE <- "physical"   # "physical" or "full"

STRING_VERSION <- "12.0"
HUMAN_TAXID    <- "9606"

## ---------------------------------------------------------------------------
## 1. Download STRING files for human -----------------------------------------
## ---------------------------------------------------------------------------
dest_dir <- "string_data"
dir.create(dest_dir, showWarnings = FALSE)

links_filename <- if (NETWORK_TYPE == "physical") {
  sprintf("%s.protein.physical.links.v%s.txt.gz", HUMAN_TAXID, STRING_VERSION)
} else {
  sprintf("%s.protein.links.v%s.txt.gz", HUMAN_TAXID, STRING_VERSION)
}
links_url <- if (NETWORK_TYPE == "physical") {
  sprintf("https://stringdb-downloads.org/download/protein.physical.links.v%s/%s",
          STRING_VERSION, links_filename)
} else {
  sprintf("https://stringdb-downloads.org/download/protein.links.v%s/%s",
          STRING_VERSION, links_filename)
}

info_filename <- sprintf("%s.protein.info.v%s.txt.gz", HUMAN_TAXID, STRING_VERSION)
info_url <- sprintf("https://stringdb-downloads.org/download/protein.info.v%s/%s",
                    STRING_VERSION, info_filename)

links_path <- file.path(dest_dir, links_filename)
info_path  <- file.path(dest_dir, info_filename)

if (!file.exists(links_path)) download.file(links_url, destfile = links_path, mode = "wb")
if (!file.exists(info_path))  download.file(info_url,  destfile = info_path,  mode = "wb")

## ---------------------------------------------------------------------------
## 2. Read the interaction (links) and ID-mapping (info) files ----------------
## ---------------------------------------------------------------------------
string_links <- read_delim(
  links_path,
  delim = " ",
  col_types = cols(
    protein1 = col_character(),
    protein2 = col_character(),
    combined_score = col_integer()
  )
)

string_info <- read_tsv(
  info_path,
  col_types = cols(.default = "c")
) %>%
  select(protein_external_id = `#string_protein_id`, preferred_name)

cat("Total STRING interaction records (", NETWORK_TYPE, " network): ",
    nrow(string_links), "\n", sep = "")

## ---------------------------------------------------------------------------
## 3. Apply the confidence threshold ------------------------------------------
## ---------------------------------------------------------------------------
string_filt <- string_links %>%
  filter(combined_score >= CONFIDENCE_THRESHOLD)

cat("Interactions retained at combined_score >=", CONFIDENCE_THRESHOLD,
    ":", nrow(string_filt), "\n")

## ---------------------------------------------------------------------------
## 4. Map STRING protein IDs (ENSP...) to gene symbols -------------------------
## ---------------------------------------------------------------------------
id_map <- setNames(string_info$preferred_name, string_info$protein_external_id)

string_symbols <- string_filt %>%
  mutate(
    geneA = toupper(unname(id_map[protein1])),
    geneB = toupper(unname(id_map[protein2]))
  ) %>%
  filter(!is.na(geneA), !is.na(geneB), geneA != "", geneB != "") %>%
  select(geneA, geneB, combined_score)

cat("Interactions with both proteins mapped to a gene symbol:",
    nrow(string_symbols), "\n")

## ---------------------------------------------------------------------------
## 5. Verify / correct gene symbols against HGNC -------------------------------
## ---------------------------------------------------------------------------
## STRING's preferred_name is usually a valid current symbol already, but
## resolving against HGNC catches stale/alias names and guarantees
## consistency with any other network (e.g. BioGRID) built using this same
## approach, so nodes line up 1:1 across data sources.

hgnc_url <- "storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
hgnc_path <- file.path(dest_dir, "hgnc_complete_set.txt")

if (!file.exists(hgnc_path)) download.file(hgnc_url, destfile = hgnc_path, mode = "wb")

hgnc <- read_tsv(
  hgnc_path,
  col_select = c("symbol", "status", "prev_symbol", "alias_symbol"),
  col_types = cols(.default = "c")
)
hgnc_approved <- hgnc %>% filter(status == "Approved")

approved_map <- setNames(hgnc_approved$symbol, hgnc_approved$symbol)

prev_long <- hgnc_approved %>%
  filter(!is.na(prev_symbol)) %>%
  mutate(prev = strsplit(prev_symbol, "\\|")) %>%
  tidyr::unnest(prev) %>%
  transmute(prev = trimws(prev), symbol)
prev_map <- setNames(prev_long$symbol, prev_long$prev)

alias_long <- hgnc_approved %>%
  filter(!is.na(alias_symbol)) %>%
  mutate(alias = strsplit(alias_symbol, "\\|")) %>%
  tidyr::unnest(alias) %>%
  transmute(alias = trimws(alias), symbol)
alias_map <- setNames(alias_long$symbol, alias_long$alias)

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

unique_symbols <- unique(c(string_symbols$geneA, string_symbols$geneB))
resolved <- vapply(unique_symbols, resolve_symbol, character(1))
symbol_lookup <- tibble(raw = unique_symbols, resolved = resolved)

string_resolved <- string_symbols %>%
  left_join(symbol_lookup, by = c("geneA" = "raw")) %>%
  rename(geneA_resolved = resolved) %>%
  left_join(symbol_lookup, by = c("geneB" = "raw")) %>%
  rename(geneB_resolved = resolved)

n_total    <- nrow(string_resolved)
n_unmapped <- sum(is.na(string_resolved$geneA_resolved) |
                    is.na(string_resolved$geneB_resolved))

cat("HGNC symbol resolution:\n")
cat("  Interactions with both symbols resolved:", n_total - n_unmapped, "/", n_total, "\n")
cat("  Interactions dropped (unmapped/ambiguous symbol):", n_unmapped, "\n")

unmapped_symbols <- symbol_lookup %>% filter(is.na(resolved)) %>% pull(raw)
if (length(unmapped_symbols) > 0) {
  write_lines(unmapped_symbols, file.path(dest_dir, "unmapped_symbols.txt"))
  cat("  ->", length(unmapped_symbols), "unique unmapped symbols written to ",
      file.path(dest_dir, "unmapped_symbols.txt"), "\n")
}

string_final <- string_resolved %>%
  filter(!is.na(geneA_resolved), !is.na(geneB_resolved)) %>%
  transmute(
    geneA = geneA_resolved,
    geneB = geneB_resolved,
    combined_score
  )

## ---------------------------------------------------------------------------
## 6. Build the igraph object --------------------------------------------------
## ---------------------------------------------------------------------------
## STRING link files list each pair once per direction (A-B and B-A) with
## the same score; simplify() below collapses these into a single
## undirected edge.
g <- graph_from_data_frame(string_final, directed = FALSE)
E(g)$weight <- E(g)$combined_score / 1000   # normalized 0-1 confidence

g_simple <- simplify(
  g,
  remove.multiple = TRUE,
  remove.loops = TRUE,
  edge.attr.comb = list(
    weight = "max",
    combined_score = "max",
    "ignore"
  )
)

## ---------------------------------------------------------------------------
## 7. Basic sanity checks / summary --------------------------------------------
## ---------------------------------------------------------------------------
cat("\n--- Human STRING-DB PPI network (", NETWORK_TYPE,
    ", confidence >= ", CONFIDENCE_THRESHOLD, ") ---\n", sep = "")
cat("Nodes (proteins/genes):", vcount(g_simple), "\n")
cat("Edges (unique interactions):", ecount(g_simple), "\n")
cat("Is connected:", is_connected(g_simple), "\n")
cat("Number of connected components:", components(g_simple)$no, "\n")

if ("TP53" %in% V(g_simple)$name) {
  cat("\nExample - direct interactors of TP53:\n")
  print(neighbors(g_simple, "TP53")$name)
}

## ---------------------------------------------------------------------------
## 8. Save the graph object for later reuse ------------------------------------
## ---------------------------------------------------------------------------
out_name <- sprintf("stringdb_human_%s_conf%d_igraph.rds", NETWORK_TYPE, CONFIDENCE_THRESHOLD)
saveRDS(g_simple, file = out_name)
cat("\nSaved graph to:", out_name, "\n")
# To reload later:
# g_simple <- readRDS(out_name)

## g_simple is now ready for downstream analysis, e.g.:
## - centrality:      degree(g_simple), betweenness(g_simple)
## - filter by weight: subgraph.edges(g_simple, E(g_simple)[weight >= 0.9])
## - visualization:    plot(g_simple, vertex.label = NA, vertex.size = 3)
##
## To try a different confidence threshold or network type, just change
## CONFIDENCE_THRESHOLD / NETWORK_TYPE at the top and re-run from Section 3
## onward (Sections 1-2 are cached on disk and won't re-download).