## ---------------------------------------------------------------------------
## Build an igraph object of the Drosophila melanogaster protein-protein
## interaction network from STRING-DB, at a user-selected confidence
## threshold, using FlyBase gene IDs (FBgn IDs) as node identifiers.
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
FLY_TAXID      <- "7227"

## ---------------------------------------------------------------------------
## 1. Download STRING files for D. melanogaster -------------------------------
## ---------------------------------------------------------------------------
dest_dir <- "string_data"
dir.create(dest_dir, showWarnings = FALSE)

links_filename <- if (NETWORK_TYPE == "physical") {
  sprintf("%s.protein.physical.links.v%s.txt.gz", FLY_TAXID, STRING_VERSION)
} else {
  sprintf("%s.protein.links.v%s.txt.gz", FLY_TAXID, STRING_VERSION)
}
links_url <- if (NETWORK_TYPE == "physical") {
  sprintf("https://stringdb-downloads.org/download/protein.physical.links.v%s/%s",
          STRING_VERSION, links_filename)
} else {
  sprintf("https://stringdb-downloads.org/download/protein.links.v%s/%s",
          STRING_VERSION, links_filename)
}

info_filename <- sprintf("%s.protein.info.v%s.txt.gz", FLY_TAXID, STRING_VERSION)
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
## 4. Map STRING protein IDs (FBpp...) to gene symbols -------------------------
## ---------------------------------------------------------------------------
## STRING's preferred_name for fly proteins is typically the FlyBase gene
## symbol already (not uppercased/normalized), so we keep case as-is and
## verify it against FlyBase in Section 5.
id_map <- setNames(string_info$preferred_name, string_info$protein_external_id)

string_symbols <- string_filt %>%
  mutate(
    geneA = unname(id_map[protein1]),
    geneB = unname(id_map[protein2])
  ) %>%
  filter(!is.na(geneA), !is.na(geneB), geneA != "", geneB != "") %>%
  select(geneA, geneB, combined_score)

cat("Interactions with both proteins mapped to a gene symbol:",
    nrow(string_symbols), "\n")

## ---------------------------------------------------------------------------
## 5. Resolve gene symbols to FlyBase gene IDs (FBgn) ---------------------------
## ---------------------------------------------------------------------------
## FlyBase is the nomenclature authority for Drosophila. Its "Synonyms" file
## reports, for every FlyBase gene, the CURRENT symbol and past/alternate
## symbols it has been known by, alongside its primary FBgn ID. We use it
## here not just to verify/correct symbols but to resolve every STRING
## symbol straight through to its current FBgn ID - FBgn IDs, unlike
## symbols, are stable, unique, and never reused or renamed, which makes
## them a more robust node identifier for network analysis. FlyBase symbols
## are case-sensitive (e.g. "Ras85D" vs "ras85D"), so matching on the way
## in is done on exact case first, with a case-insensitive fallback only if
## that fails.

flybase_url  <- "https://s3ftp.flybase.org/releases/current/precomputed_files/synonyms/fb_synonym_fb_2026_02.tsv.gz"
flybase_path <- file.path(dest_dir, "fb_synonym_fb_2026_02.tsv.gz")

if (!file.exists(flybase_path)) {
  download.file(flybase_url, destfile = flybase_path, mode = "wb")
}

## The file's header line is prefixed with "#"; strip that before parsing.
fb_header_line <- readLines(flybase_path, n = 6)
fb_header <- strsplit(sub("##", "", fb_header_line), "\t")[[6]]

flybase_syn <- read_tsv(
  flybase_path,
  skip = 6,
  col_names = fb_header,
  col_types = cols(.default = "c"),
  na = c("", "NA")
)

## Restrict to D. melanogaster genes (FBgn IDs, organism abbreviation "Dmel");
## the file also covers other drosophilids and non-gene object types.
flybase_genes <- flybase_syn %>%
  filter(
    startsWith(primary_FBid, "FBgn"),
    organism_abbreviation == "Dmel",
    !is.na(current_symbol)
  )

## (a) current symbol -> FBgn ID (rather than -> itself, as when just
## verifying symbols)
approved_map    <- setNames(flybase_genes$primary_FBid, flybase_genes$current_symbol)
approved_map_ci <- setNames(flybase_genes$primary_FBid, tolower(flybase_genes$current_symbol))
approved_map_ci <- approved_map_ci[!duplicated(names(approved_map_ci))]

## (b) past/alternate symbol -> FBgn ID ("symbol_synonym(s)" is
## pipe-separated)
syn_col <- fb_header[grepl("symbol_synonym", fb_header, ignore.case = TRUE)][1]

syn_long <- flybase_genes %>%
  filter(!is.na(.data[[syn_col]])) %>%
  mutate(syn = strsplit(.data[[syn_col]], "\\|")) %>%
  tidyr::unnest(syn) %>%
  transmute(syn = trimws(syn), primary_FBid) %>%
  filter(syn != "")

ambiguous_syn <- names(which(table(syn_long$syn) > 1))
syn_map    <- setNames(syn_long$primary_FBid, syn_long$syn)
syn_long_ci <- syn_long %>% mutate(syn_lc = tolower(syn))
ambiguous_syn_ci <- names(which(table(syn_long_ci$syn_lc) > 1))
syn_map_ci <- setNames(syn_long_ci$primary_FBid, syn_long_ci$syn_lc)
syn_map_ci <- syn_map_ci[!duplicated(names(syn_map_ci))]

resolve_to_fbgn <- function(sym) {
  if (is.na(sym) || sym == "") return(NA_character_)
  s <- trimws(sym)
  
  ## exact case match: approved, then synonym
  if (!is.na(approved_map[s])) return(unname(approved_map[s]))
  if (s %in% ambiguous_syn)    return(NA_character_)
  if (!is.na(syn_map[s]))      return(unname(syn_map[s]))
  
  ## case-insensitive fallback
  s_lc <- tolower(s)
  if (!is.na(approved_map_ci[s_lc])) return(unname(approved_map_ci[s_lc]))
  if (s_lc %in% ambiguous_syn_ci)    return(NA_character_)
  if (!is.na(syn_map_ci[s_lc]))      return(unname(syn_map_ci[s_lc]))
  
  NA_character_
}

unique_symbols <- unique(c(string_symbols$geneA, string_symbols$geneB))
resolved <- vapply(unique_symbols, resolve_to_fbgn, character(1))
symbol_lookup <- tibble(raw = unique_symbols, fbgn = resolved)

string_resolved <- string_symbols %>%
  left_join(symbol_lookup, by = c("geneA" = "raw")) %>%
  rename(fbgnA = fbgn) %>%
  left_join(symbol_lookup, by = c("geneB" = "raw")) %>%
  rename(fbgnB = fbgn)

n_total    <- nrow(string_resolved)
n_unmapped <- sum(is.na(string_resolved$fbgnA) |
                    is.na(string_resolved$fbgnB))

cat("FlyBase ID resolution:\n")
cat("  Interactions with both genes resolved to an FBgn ID:", n_total - n_unmapped, "/", n_total, "\n")
cat("  Interactions dropped (unmapped/ambiguous symbol):", n_unmapped, "\n")

unmapped_symbols <- symbol_lookup %>% filter(is.na(fbgn)) %>% pull(raw)
if (length(unmapped_symbols) > 0) {
  write_lines(unmapped_symbols, file.path(dest_dir, "unmapped_symbols.txt"))
  cat("  ->", length(unmapped_symbols), "unique unmapped symbols written to ",
      file.path(dest_dir, "unmapped_symbols.txt"), "\n")
}

string_final <- string_resolved %>%
  filter(!is.na(fbgnA), !is.na(fbgnB)) %>%
  transmute(
    fbgnA,
    fbgnB,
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
cat("\n--- D. melanogaster STRING-DB PPI network (", NETWORK_TYPE,
    ", confidence >= ", CONFIDENCE_THRESHOLD, ") ---\n", sep = "")
cat("Nodes (proteins/genes, identified by FBgn ID):", vcount(g_simple), "\n")
cat("Edges (unique interactions):", ecount(g_simple), "\n")
cat("Is connected:", is_connected(g_simple), "\n")
cat("Number of connected components:", components(g_simple)$no, "\n")

## Example: look up a well-known gene (Ras85D) by resolving its symbol to
## an FBgn ID via the same lookup table used above, since nodes are now
## identified by FBgn ID rather than symbol.
example_fbgn <- flybase_genes %>%
  filter(current_symbol == "Ras85D") %>%
  pull(primary_FBid) %>%
  first()

if (!is.na(example_fbgn) && example_fbgn %in% V(g_simple)$name) {
  cat("\nExample - direct interactors of Ras85D (", example_fbgn, "):\n", sep = "")
  print(neighbors(g_simple, example_fbgn)$name)
}

## ---------------------------------------------------------------------------
## 8. Save the graph object for later reuse ------------------------------------
## ---------------------------------------------------------------------------
out_name <- sprintf("stringdb_dmelanogaster_%s_conf%d_fbgn_igraph.rds", NETWORK_TYPE, CONFIDENCE_THRESHOLD)
saveRDS(g_simple, file = out_name)
cat("\nSaved graph to:", out_name, "\n")
# To reload later:
# g_simple <- readRDS(out_name)

## g_simple is now ready for downstream analysis, e.g.:
## - centrality:      degree(g_simple), betweenness(g_simple)
## - filter by weight: subgraph.edges(g_simple, E(g_simple)[weight >= 0.9])
## - visualization:    plot(g_simple, vertex.label = NA, vertex.size = 3)
##
## Nodes are now FlyBase gene IDs (FBgn) rather than symbols. This makes
## the graph robust to future symbol renaming, but if you want readable
## labels for a plot, or want to select nodes by symbol, join
## V(g_simple)$name against flybase_genes[, c("primary_FBid", "current_symbol")],
## e.g.:
##   my_fbgns <- flybase_genes %>%
##     filter(current_symbol %in% c("Ras85D","Sos","Draf")) %>%
##     pull(primary_FBid)
##   induced_subgraph(g_simple, vids = my_fbgns)
##
## To try a different confidence threshold or network type, just change
## CONFIDENCE_THRESHOLD / NETWORK_TYPE at the top and re-run from Section 3
## onward (Sections 1-2 are cached on disk and won't re-download).