## ---------------------------------------------------------------------------
## Build an igraph object of the human protein-protein interaction network
## from APID (Agile Protein Interactomes DataServer), using HGNC-verified
## gene symbols as node identifiers.
## ---------------------------------------------------------------------------
## IMPORTANT - manual download step required:
## APID (http://apid.dep.usal.es) does not expose a stable static
## bulk-download URL like BioGRID/STRING/HuRI - it's an interactive web
## app that generates the export after you choose the organism and quality
## level in the browser, and its robots.txt blocks automated fetching.
## Before running this script:
##   1. Go to http://apid.dep.usal.es
##   2. Search "Homo sapiens" (taxid 9606)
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
APID_FILE_PATH <- "C:/Users/bionet/OneDrive - FCT NOVA/Ambiente de Trabalho/Tese/RStudio/Data/Raw/apid_data/9606_noISI_Q3.txt"   # <- path to your manual download
#Este path é o path do meu pc pessoal, o path no de trabalho seria igual mas substituir "bionet" por "Mel"

## Optional additional confidence filter: minimum number of independent
## experimental evidences supporting an interaction. Set to NULL to skip
## this filter (e.g. if you already downloaded a Level 2/3 file and don't
## need finer filtering). Only applied if a matching evidence-count column
## is found in the file (see Section 3).
MIN_EVIDENCE_THRESHOLD <- 2

dest_dir <- "apid_data"
dir.create(dest_dir, showWarnings = FALSE)

## ---------------------------------------------------------------------------
## 1. Read the APID export -----------------------------------------------------
## ---------------------------------------------------------------------------
if (!file.exists(APID_FILE_PATH)) {
  stop(
    "Couldn't find '", APID_FILE_PATH, "'. Download the Homo sapiens ",
    "interactome from http://apid.dep.usal.es first (see instructions at ",
    "the top of this script), then update APID_FILE_PATH."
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
  cat("\nNo gene symbol columns detected - will map from UniProt IDs via HGNC instead.\n")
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
hgnc_url <- "storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
hgnc_path <- file.path(dest_dir, "hgnc_complete_set.txt")


if (!file.exists(hgnc_path)) download.file(hgnc_url, destfile = hgnc_path, mode = "wb")

hgnc <- read_tsv(
  hgnc_path,
  col_select = c("symbol", "status", "prev_symbol", "alias_symbol", "uniprot_ids"),
  col_types = cols(.default = "c")
)
hgnc_approved <- hgnc %>% filter(status == "Approved")

if (!is.na(col_geneA) && !is.na(col_geneB)) {
  raw_pairs <- apid_filt %>%
    transmute(geneA_raw = toupper(trimws(.data[[col_geneA]])),
              geneB_raw = toupper(trimws(.data[[col_geneB]])))
} else {
  ## Map UniProt accession -> approved symbol via HGNC's uniprot_ids field
  ## (semicolon/pipe separated list of one or more accessions per gene).
  uni_long <- hgnc_approved %>%
    filter(!is.na(uniprot_ids), uniprot_ids != "") %>%
    mutate(uid = strsplit(uniprot_ids, "\\|")) %>%
    tidyr::unnest(uid) %>%
    transmute(uid = trimws(uid), symbol)
  dup_uid <- uni_long %>% count(uid) %>% filter(n > 1) %>% pull(uid)
  uni_map <- setNames(
    uni_long$symbol[!uni_long$uid %in% dup_uid],
    uni_long$uid[!uni_long$uid %in% dup_uid]
  )
  
  raw_pairs <- apid_filt %>%
    transmute(
      geneA_raw = toupper(unname(uni_map[.data[[col_uniA]]])),
      geneB_raw = toupper(unname(uni_map[.data[[col_uniB]]]))
    )
}

## ---------------------------------------------------------------------------
## 5. Verify / correct gene symbols against HGNC -------------------------------
## ---------------------------------------------------------------------------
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

unique_symbols <- unique(c(raw_pairs$geneA_raw, raw_pairs$geneB_raw))
resolved <- vapply(unique_symbols, resolve_symbol, character(1))
symbol_lookup <- tibble(raw = unique_symbols, resolved = resolved)

apid_resolved <- raw_pairs %>%
  left_join(symbol_lookup, by = c("geneA_raw" = "raw")) %>%
  rename(geneA = resolved) %>%
  left_join(symbol_lookup, by = c("geneB_raw" = "raw")) %>%
  rename(geneB = resolved)

n_total    <- nrow(apid_resolved)
n_unmapped <- sum(is.na(apid_resolved$geneA) | is.na(apid_resolved$geneB))

cat("\nHGNC symbol resolution:\n")
cat("  Interactions with both symbols resolved:", n_total - n_unmapped, "/", n_total, "\n")
cat("  Interactions dropped (unmapped/ambiguous symbol):", n_unmapped, "\n")

unmapped_symbols <- symbol_lookup %>% filter(is.na(resolved)) %>% pull(raw)
if (length(unmapped_symbols) > 0) {
  write_lines(unmapped_symbols, file.path(dest_dir, "unmapped_symbols.txt"))
  cat("  ->", length(unmapped_symbols), "unique unmapped identifiers written to ",
      file.path(dest_dir, "unmapped_symbols.txt"), "\n")
}

apid_final <- apid_resolved %>%
  filter(!is.na(geneA), !is.na(geneB)) %>%
  distinct(geneA, geneB)

## ---------------------------------------------------------------------------
## 6. Build the igraph object --------------------------------------------------
## ---------------------------------------------------------------------------
g <- graph_from_data_frame(apid_final, directed = FALSE)
g_simple <- simplify(g, remove.multiple = TRUE, remove.loops = TRUE)

## ---------------------------------------------------------------------------
## 7. Basic sanity checks / summary --------------------------------------------
## ---------------------------------------------------------------------------
cat("\n--- Human interactome (APID) ---\n")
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
saveRDS(g_simple, file = "apid_human_igraph.rds")
cat("\nSaved graph to: apid_human_igraph.rds\n")
# To reload later:
# g_simple <- readRDS("apid_human_igraph.rds")

## g_simple is now ready for downstream analysis, e.g.:
## - centrality:      degree(g_simple), betweenness(g_simple)
## - subnetworks:      induced_subgraph(g_simple, vids = c("TP53","MDM2","EP300"))
## - visualization:    plot(g_simple, vertex.label = NA, vertex.size = 3)
##
## Since this and the BioGRID/STRING/HuRI scripts all resolve through the
## same HGNC table, node names are directly comparable/mergeable across
## all four networks.