## ---------------------------------------------------------------------------
## Build an igraph object of the Drosophila melanogaster PHYSICAL
## protein-protein interaction network from BioGRID, using FlyBase gene IDs
## (FBgn IDs) as node identifiers.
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

## 2. Unzip and locate the Drosophila melanogaster file -----------------------
unzip(zip_path, exdir = dest_dir)

dm_file <- list.files(
  dest_dir,
  pattern = "BIOGRID-ORGANISM-Drosophila_melanogaster-.*\\.tab3\\.txt$",
  full.names = TRUE
)

if (length(dm_file) == 0) {
  stop("Could not find the Drosophila_melanogaster tab3 file after unzipping. ",
       "Check the contents of ", dest_dir, ".")
}
dm_file <- dm_file[1]

## 3. Read the interaction table ----------------------------------------------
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
  dm_file,
  col_select = all_of(cols_needed),
  col_types = cols(.default = "c"),
  na = c("-", "", "NA")
)

## 4. Filter: physical interactions only, both partners fly, drop NAs --------
FLY_TAXID <- "7227"

biogrid_filt <- biogrid_raw %>%
  filter(
    `Experimental System Type` == "physical",
    `Organism ID Interactor A` == FLY_TAXID,
    `Organism ID Interactor B` == FLY_TAXID,
    !is.na(`Official Symbol Interactor A`),
    !is.na(`Official Symbol Interactor B`)
  ) %>%
  transmute(
    geneA = `Official Symbol Interactor A`,   # FlyBase symbols are case-sensitive
    geneB = `Official Symbol Interactor B`,   # (e.g. "Ras85D"), so we do NOT uppercase
    experimental_system = `Experimental System`,
    throughput = Throughput
  ) %>%
  filter(trimws(geneA) != "" & trimws(geneB) != "")

cat("Physical interaction records (fly-fly):", nrow(biogrid_filt), "\n")

## 5. Resolve gene symbols to FlyBase gene IDs (FBgn) ---------------------------
## FlyBase is the nomenclature authority for Drosophila (the equivalent role
## HGNC plays for human). Its "Synonyms" file reports, for every FlyBase
## gene, the CURRENT symbol and past/alternate symbols it has been known
## by, alongside its primary FBgn ID. We use it here not just to
## verify/correct symbols but to resolve every BioGRID symbol straight
## through to its current FBgn ID - FBgn IDs, unlike symbols, are stable,
## unique, and never reused or renamed, which makes them a more robust node
## identifier for network analysis. FlyBase symbols are case-sensitive
## (e.g. "Ras85D" vs "ras85D" are not interchangeable), so matching on the
## way in is done on exact case first, with a case-insensitive fallback
## only if that fails.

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
## pipe-separated; column name may render as "symbol_synonym(s)")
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

unique_symbols <- unique(c(biogrid_filt$geneA, biogrid_filt$geneB))
resolved <- vapply(unique_symbols, resolve_to_fbgn, character(1))
symbol_lookup <- tibble(raw = unique_symbols, fbgn = resolved)

biogrid_resolved <- biogrid_filt %>%
  left_join(symbol_lookup, by = c("geneA" = "raw")) %>%
  rename(fbgnA = fbgn) %>%
  left_join(symbol_lookup, by = c("geneB" = "raw")) %>%
  rename(fbgnB = fbgn)

n_total     <- nrow(biogrid_resolved)
n_unmapped  <- sum(is.na(biogrid_resolved$fbgnA) |
                     is.na(biogrid_resolved$fbgnB))

cat("FlyBase ID resolution:\n")
cat("  Interactions with both genes resolved to an FBgn ID:", n_total - n_unmapped, "/", n_total, "\n")
cat("  Interactions dropped (unmapped/ambiguous symbol):", n_unmapped, "\n")

unmapped_symbols <- symbol_lookup %>% filter(is.na(fbgn)) %>% pull(raw)
if (length(unmapped_symbols) > 0) {
  write_lines(unmapped_symbols, file.path(dest_dir, "unmapped_symbols.txt"))
  cat("  ->", length(unmapped_symbols), "unique unmapped symbols written to ",
      file.path(dest_dir, "unmapped_symbols.txt"), "\n")
}

biogrid_filt <- biogrid_resolved %>%
  filter(!is.na(fbgnA), !is.na(fbgnB)) %>%
  transmute(
    fbgnA,
    fbgnB,
    experimental_system,
    throughput
  )

## 6. Build the igraph object --------------------------------------------------
## Edge list: FBgn ID A -- FBgn ID B, keeping supporting evidence as edge
## attributes. The graph is undirected since physical PPIs are symmetric.
edges_df <- biogrid_filt %>%
  select(fbgnA, fbgnB, experimental_system, throughput)

g <- graph_from_data_frame(edges_df, directed = FALSE)

## Optional but usually desirable clean-up:
## - remove self-loops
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
    throughput = "first",
    pubmed_id = function(x) paste(unique(x), collapse = ";"),
    "ignore"
  )
)

## 7. Basic sanity checks / summary --------------------------------------------
cat("\n--- Drosophila melanogaster physical PPI network (BioGRID) ---\n")
cat("Nodes (proteins/genes, identified by FBgn ID):", vcount(g_simple), "\n")
cat("Edges (unique interactions):", ecount(g_simple), "\n")
cat("Is connected:", is_connected(g_simple), "\n")
cat("Number of connected components:", components(g_simple)$no, "\n")

## Example: look up a well-known gene (Ras85D = fly RAS ortholog) by
## resolving its symbol to an FBgn ID via the same lookup table used above,
## since nodes are now identified by FBgn ID rather than symbol.
example_fbgn <- flybase_genes %>%
  filter(current_symbol == "Ras85D") %>%
  pull(primary_FBid) %>%
  first()

if (!is.na(example_fbgn) && example_fbgn %in% V(g_simple)$name) {
  cat("\nExample - direct interactors of Ras85D (", example_fbgn, "):\n", sep = "")
  print(neighbors(g_simple, example_fbgn)$name)
}

## 8. Save the graph object for later reuse ------------------------------------
saveRDS(g_simple, file = "biogrid_dmelanogaster_physical_ppi_fbgn_igraph.rds")
# To reload later:
# g_simple <- readRDS("biogrid_dmelanogaster_physical_ppi_fbgn_igraph.rds")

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