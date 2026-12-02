## ---------------------------------------------------------------------------
## Build an igraph object of the Drosophila melanogaster protein-protein
## interaction network from APID (Agile Protein Interactomes DataServer),
## using FlyBase gene IDs (FBgn IDs) as node identifiers.
## ---------------------------------------------------------------------------
## IMPORTANT - manual download step required:
## APID (http://apid.dep.usal.es) does not expose a stable static
## bulk-download URL like BioGRID/STRING - it's an interactive web app that
## generates the export after you choose the organism and quality level in
## the browser, and its robots.txt blocks automated fetching.
## Before running this script:
##   1. Go to http://apid.dep.usal.es
##   2. Search "Drosophila melanogaster" (taxid 7227)
##   3. Pick a quality level and download the interactome as tab-delimited
##      text:
##        Level 1 = all reported binary/direct interactions
##        Level 2 = interactions supported by >=2 experiments
##        Level 3 = interactions reported in >=2 publications
##      (Level 1 gives you the most complete raw set; use the
##      MIN_EVIDENCE_THRESHOLD below for finer-grained filtering within it.)
##   4. Set APID_FILE_PATH below to the downloaded file's path.
## ---------------------------------------------------------------------------

## 0. Packages ----------------------------------------------------------------
required_pkgs <- c("igraph", "readr", "dplyr", "tidyr", "stringr")
to_install <- setdiff(required_pkgs, rownames(installed.packages()))
if (length(to_install) > 0) install.packages(to_install)

library(igraph)
library(readr)
library(dplyr)
library(tidyr)
library(stringr)

## ---------------------------------------------------------------------------
## USER SETTINGS
## ---------------------------------------------------------------------------
APID_FILE_PATH <- "C:/Users/bionet/OneDrive - FCT NOVA/Ambiente de Trabalho/Tese/RStudio/Data/Raw/apid_data/7227_noISI_Q3.txt"   # <- path to your manual download

## Optional additional confidence filter: minimum number of independent
## experimental evidences supporting an interaction. Set to NULL to skip
## this filter (e.g. if you already downloaded a Level 2/3 file and don't
## need finer filtering). Only applied if a matching evidence-count column
## is found in the file (see Section 3).
MIN_EVIDENCE_THRESHOLD <- 1

dest_dir <- "apid_data"
dir.create(dest_dir, showWarnings = FALSE)

## ---------------------------------------------------------------------------
## 1. Read the APID export -----------------------------------------------------
## ---------------------------------------------------------------------------
if (!file.exists(APID_FILE_PATH)) {
  stop(
    "Couldn't find '", APID_FILE_PATH, "'. Download the Drosophila ",
    "melanogaster interactome from http://apid.dep.usal.es first (see ",
    "instructions at the top of this script), then update APID_FILE_PATH."
  )
}

apid_raw <- read_tsv(APID_FILE_PATH, col_types = cols(.default = "c"))
cat("Total APID interaction records read:", nrow(apid_raw), "\n")
cat("Columns found:", paste(colnames(apid_raw), collapse = ", "), "\n")

## ---------------------------------------------------------------------------
## 2. Flexibly locate the relevant columns -------------------------------------
## ---------------------------------------------------------------------------
## APID export column names have varied slightly across server versions, so
## we match by keyword rather than assuming one exact header. Adjust the
## patterns below if `colnames(apid_raw)` printed above doesn't match.
find_col <- function(df, patterns) {
  hit <- colnames(df)[str_detect(colnames(df), regex(patterns, ignore_case = TRUE))]
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}

col_geneA <- find_col(apid_raw, "gene.?name.?a|genesymbol.?a|symbol.?a")
col_geneB <- find_col(apid_raw, "gene.?name.?b|genesymbol.?b|symbol.?b")
col_uniA  <- find_col(apid_raw, "uniprot.?id.?a|uniprotac.?a")
col_uniB  <- find_col(apid_raw, "uniprot.?id.?b|uniprotac.?b")
col_evid  <- find_col(apid_raw, "expevidence|no.*experiment|number.*evidence|evidence.*count")

cat("\nDetected columns:\n")
cat("  Gene symbol A:", col_geneA, "\n")
cat("  Gene symbol B:", col_geneB, "\n")
cat("  UniProt A:", col_uniA, "\n")
cat("  UniProt B:", col_uniB, "\n")
cat("  Evidence count:", col_evid, "\n")

if (is.na(col_geneA) || is.na(col_geneB)) {
  if (is.na(col_uniA) || is.na(col_uniB)) {
    stop(
      "Could not find gene-symbol or UniProt-ID columns in the file. ",
      "Please inspect colnames(apid_raw) and adjust find_col() patterns above."
    )
  }
  cat("\nNo gene symbol columns detected - will map from UniProt IDs via FlyBase instead.\n")
}

## ---------------------------------------------------------------------------
## 3. Optional evidence-count (confidence) filter ------------------------------
## ---------------------------------------------------------------------------
apid_filt <- apid_raw

if (!is.null(MIN_EVIDENCE_THRESHOLD) && !is.na(col_evid)) {
  apid_filt <- apid_filt %>%
    mutate(.evid_n = suppressWarnings(as.numeric(.data[[col_evid]]))) %>%
    filter(!is.na(.evid_n), .evid_n >= MIN_EVIDENCE_THRESHOLD) %>%
    select(-.evid_n)
  cat("\nInteractions retained at evidence count >=", MIN_EVIDENCE_THRESHOLD,
      ":", nrow(apid_filt), "\n")
} else if (!is.null(MIN_EVIDENCE_THRESHOLD)) {
  cat("\nNo evidence-count column detected - MIN_EVIDENCE_THRESHOLD was not applied.",
      "Rely on the Level 1/2/3 choice made at download time instead.\n")
}

## ---------------------------------------------------------------------------
## 4. Get raw gene symbols (directly, or via UniProt) --------------------------
## ---------------------------------------------------------------------------
## FlyBase's "FBgn <-> UniProt" precomputed file maps UniProt accessions to
## FlyBase gene symbols, used here only as a fallback if the APID export
## lacks gene-symbol columns.
uniprot_map_url  <- "https://s3ftp.flybase.org/releases/current/precomputed_files/genes/fbgn_NAseq_Uniprot_current.tsv.gz"
uniprot_map_path <- file.path(dest_dir, "fbgn_NAseq_Uniprot_current.tsv.gz")

if (!is.na(col_geneA) && !is.na(col_geneB)) {
  raw_pairs <- apid_filt %>%
    transmute(geneA_raw = trimws(.data[[col_geneA]]),
              geneB_raw = trimws(.data[[col_geneB]]))
} else {
  if (!file.exists(uniprot_map_path)) {
    download.file(uniprot_map_url, destfile = uniprot_map_path, mode = "wb")
  }
  uni_header_line <- readLines(uniprot_map_path, n = 1)
  uni_header <- strsplit(sub("^#\\s*", "", uni_header_line), "\t")[[1]]
  
  fb_uniprot <- read_tsv(
    uniprot_map_path,
    skip = 1,
    col_names = uni_header,
    col_types = cols(.default = "c"),
    na = c("", "NA")
  )
  
  ## Column holding the UniProt accession (name varies slightly by release)
  uni_col <- uni_header[str_detect(uni_header, regex("uniprot", ignore_case = TRUE))][1]
  gene_col <- uni_header[str_detect(uni_header, regex("^gene_symbol|GeneSymbol", ignore_case = TRUE))][1]
  
  fb_uniprot_map <- fb_uniprot %>%
    filter(!is.na(.data[[uni_col]]), !is.na(.data[[gene_col]])) %>%
    distinct(.data[[uni_col]], .data[[gene_col]])
  
  dup_uid <- fb_uniprot_map %>% count(.data[[uni_col]]) %>% filter(n > 1) %>% pull(.data[[uni_col]])
  uni_map <- setNames(
    fb_uniprot_map[[gene_col]][!fb_uniprot_map[[uni_col]] %in% dup_uid],
    fb_uniprot_map[[uni_col]][!fb_uniprot_map[[uni_col]] %in% dup_uid]
  )
  
  raw_pairs <- apid_filt %>%
    transmute(
      geneA_raw = unname(uni_map[.data[[col_uniA]]]),
      geneB_raw = unname(uni_map[.data[[col_uniB]]])
    )
}

## ---------------------------------------------------------------------------
## 5. Resolve gene symbols to FlyBase gene IDs (FBgn) ---------------------------
## ---------------------------------------------------------------------------
## FlyBase is the nomenclature authority for Drosophila. Its "Synonyms" file
## reports, for every FlyBase gene, the CURRENT symbol and past/alternate
## symbols it has been known by, alongside its primary FBgn ID. We use it
## here not just to verify/correct symbols but to resolve every symbol
## straight through to its current FBgn ID - FBgn IDs, unlike symbols, are
## stable, unique, and never reused or renamed, which makes them a more
## robust node identifier for network analysis. FlyBase symbols are
## case-sensitive (e.g. "Ras85D" vs "ras85D"), so matching on the way in is
## done on exact case first, with a case-insensitive fallback only if that
## fails.

flybase_url  <- "https://s3ftp.flybase.org/releases/current/precomputed_files/synonyms/fb_synonym_fb_2026_02.tsv.gz"
flybase_path <- file.path(dest_dir, "fb_synonym_fb_2026_02.tsv.gz")

if (!file.exists(flybase_path)) {
  download.file(flybase_url, destfile = flybase_path, mode = "wb")
}

fb_header_line <- readLines(flybase_path, n = 6)
fb_header <- strsplit(sub("##", "", fb_header_line), "\t")[[6]]

flybase_syn <- read_tsv(
  flybase_path,
  skip = 6,
  col_names = fb_header,
  col_types = cols(.default = "c"),
  na = c("", "NA")
)

flybase_genes <- flybase_syn %>%
  filter(
    startsWith(primary_FBid, "FBgn"),
    organism_abbreviation == "Dmel",
    !is.na(current_symbol)
  )

## Current symbol -> FBgn ID (rather than -> itself, as when just verifying
## symbols)
approved_map    <- setNames(flybase_genes$primary_FBid, flybase_genes$current_symbol)
approved_map_ci <- setNames(flybase_genes$primary_FBid, tolower(flybase_genes$current_symbol))
approved_map_ci <- approved_map_ci[!duplicated(names(approved_map_ci))]

syn_col <- fb_header[grepl("symbol_synonym", fb_header, ignore.case = TRUE)][1]

syn_long <- flybase_genes %>%
  filter(!is.na(.data[[syn_col]])) %>%
  mutate(syn = strsplit(.data[[syn_col]], "\\|")) %>%
  tidyr::unnest(syn) %>%
  transmute(syn = trimws(syn), primary_FBid) %>%
  filter(syn != "")

## Past/alternate symbol -> FBgn ID
ambiguous_syn <- names(which(table(syn_long$syn) > 1))
syn_map    <- setNames(syn_long$primary_FBid, syn_long$syn)
syn_long_ci <- syn_long %>% mutate(syn_lc = tolower(syn))
ambiguous_syn_ci <- names(which(table(syn_long_ci$syn_lc) > 1))
syn_map_ci <- setNames(syn_long_ci$primary_FBid, syn_long_ci$syn_lc)
syn_map_ci <- syn_map_ci[!duplicated(names(syn_map_ci))]

resolve_to_fbgn <- function(sym) {
  if (is.na(sym) || sym == "") return(NA_character_)
  s <- trimws(sym)
  
  if (!is.na(approved_map[s])) return(unname(approved_map[s]))
  if (s %in% ambiguous_syn)    return(NA_character_)
  if (!is.na(syn_map[s]))      return(unname(syn_map[s]))
  
  s_lc <- tolower(s)
  if (!is.na(approved_map_ci[s_lc])) return(unname(approved_map_ci[s_lc]))
  if (s_lc %in% ambiguous_syn_ci)    return(NA_character_)
  if (!is.na(syn_map_ci[s_lc]))      return(unname(syn_map_ci[s_lc]))
  
  NA_character_
}

unique_symbols <- unique(c(raw_pairs$geneA_raw, raw_pairs$geneB_raw))
resolved <- vapply(unique_symbols, resolve_to_fbgn, character(1))
symbol_lookup <- tibble(raw = unique_symbols, fbgn = resolved)

apid_resolved <- raw_pairs %>%
  left_join(symbol_lookup, by = c("geneA_raw" = "raw")) %>%
  rename(fbgnA = fbgn) %>%
  left_join(symbol_lookup, by = c("geneB_raw" = "raw")) %>%
  rename(fbgnB = fbgn)

n_total    <- nrow(apid_resolved)
n_unmapped <- sum(is.na(apid_resolved$fbgnA) | is.na(apid_resolved$fbgnB))

cat("\nFlyBase ID resolution:\n")
cat("  Interactions with both genes resolved to an FBgn ID:", n_total - n_unmapped, "/", n_total, "\n")
cat("  Interactions dropped (unmapped/ambiguous symbol):", n_unmapped, "\n")

unmapped_symbols <- symbol_lookup %>% filter(is.na(fbgn)) %>% pull(raw)
if (length(unmapped_symbols) > 0) {
  write_lines(unmapped_symbols, file.path(dest_dir, "unmapped_symbols.txt"))
  cat("  ->", length(unmapped_symbols), "unique unmapped identifiers written to ",
      file.path(dest_dir, "unmapped_symbols.txt"), "\n")
}

apid_final <- apid_resolved %>%
  filter(!is.na(fbgnA), !is.na(fbgnB)) %>%
  distinct(fbgnA, fbgnB)

## ---------------------------------------------------------------------------
## 6. Build the igraph object --------------------------------------------------
## ---------------------------------------------------------------------------
g <- graph_from_data_frame(apid_final, directed = FALSE)
g_simple <- simplify(g, remove.multiple = TRUE, remove.loops = TRUE)

## ---------------------------------------------------------------------------
## 7. Basic sanity checks / summary --------------------------------------------
## ---------------------------------------------------------------------------
cat("\n--- D. melanogaster interactome (APID) ---\n")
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
saveRDS(g_simple, file = "apid_dmelanogaster_fbgn_igraph.rds")
cat("\nSaved graph to: apid_dmelanogaster_fbgn_igraph.rds\n")
# To reload later:
# g_simple <- readRDS("apid_dmelanogaster_fbgn_igraph.rds")

## g_simple is now ready for downstream analysis, e.g.:
## - centrality:      degree(g_simple), betweenness(g_simple)
## - subnetworks:      look up FBgn IDs for the symbols you want first, e.g.
##                      my_fbgns <- flybase_genes %>%
##                        filter(current_symbol %in% c("Ras85D","Sos","Draf")) %>%
##                        pull(primary_FBid)
##                      induced_subgraph(g_simple, vids = my_fbgns)
## - visualization:    plot(g_simple, vertex.label = NA, vertex.size = 3)
##
## Nodes are now FlyBase gene IDs (FBgn) rather than symbols. This makes
## the graph robust to future symbol renaming, but if you want readable
## labels for a plot, join V(g_simple)$name against
## flybase_genes[, c("primary_FBid", "current_symbol")] to get symbols back.