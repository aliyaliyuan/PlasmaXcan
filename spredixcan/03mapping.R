suppressPackageStartupMessages({
  library(data.table)
  library(DBI)
  library(RSQLite)
  library(stringr)
  library(qvalue)
  library(argparse)
})

# Maps gene coordinates, classifies cis same/different and trans
# (Wittich et al. 2024), and calculates FDR (q-values) PER CELL TYPE.
#
# Changes from 03mapping_v1_pooledFDR.R (the original):
#   1. q-values are computed separately for each cell type, so a cell type's
#      results don't change when other cell types are added later. Cell types
#      are processed one at a time, which also keeps memory use down.
#   2. cis-same is decided by Ensembl ID: the tested gene IS one of the genes
#      that code for the protein (not by matching gene symbol to the assay name,
#      which failed for multi-gene assays such as IL12A_IL12B).
#   3. Proteins with several coding genes (15 OIDs in the Olink map) are no
#      longer duplicated by the join: a pair is cis if the gene is within 1 Mb of
#      ANY of the protein's coding genes; the coordinates reported are those of
#      the matching / nearest protein gene.
#   4. The biomaRt gene-coordinate table is cached in mapping/mapped_genes_GRCh38.txt
#      and reused on later runs (use --refresh_biomart to re-query, or
#      --mapped_genes to supply a table made elsewhere).
#   5. Gene coordinates are GRCh38 (was GRCh37). The protein coordinates in the
#      UKB-PPP Olink map (gene_start/gene_end) are GRCh38 (e.g. NPPB chr1:11,857,464),
#      so querying GRCh37 compared positions from two builds (CRHR1 is ~2 Mb off).
#      UKB-PPP *GWAS* positions are GRCh37, but those aren't used here.
#
# Usage:
#   Rscript 03mapping.R --cell_type Keratin LSEC Periportal_Hepatocyte
#   Rscript 03mapping.R --cell_type all          # every <cell>_cell folder in output/
#
# Outputs (in mapping/):
#   annotated/sc_predixcan_results_annotated_<cell>.txt.gz   every gene-protein test
#   fdr/sc_predixcan_results_fdr_<cell>.txt                  q < 0.05 for that cell type
#   sc_predixcan_results_fdr.txt                             all fdr/ files stacked
#
# Builds: UKB-PPP GWAS summary stats are GRCh37; the Olink protein map coordinates
# are GRCh38, so gene coordinates here are GRCh38 too (--build 37 to override).

parser <- ArgumentParser()
parser$add_argument("--cell_type", nargs = "+", required = TRUE,
                    help = "one or more cell types, or 'all'")
parser$add_argument("--mapped_genes", default = NULL,
                    help = "precomputed gene-coordinate table (default: mapping/mapped_genes_GRCh<build>.txt, made if missing)")
parser$add_argument("--build", type = "integer", default = 38, choices = c(37L, 38L),
                    help = "genome build for gene coordinates; must match the Olink map (GRCh38)")
parser$add_argument("--refresh_biomart", action = "store_true", default = FALSE,
                    help = "re-query biomaRt even if mapping/mapped_genes.txt exists")
parser$add_argument("--fdr", type = "double", default = 0.05)
parser$add_argument("--cis_window", type = "double", default = 1e6)
args <- parser$parse_args()

repo        <- path.expand(Sys.getenv("REPO", "~/ATLAS/spredixcan"))
model_dir   <- path.expand(Sys.getenv("MODEL_DIR", "~/ATLAS/l-ctpred"))
out_base    <- path.expand(Sys.getenv("OUT_BASE", file.path(repo, "output")))
mapping_dir <- file.path(repo, "mapping")
olink_map   <- "/home/claudia/ukbio/olink_protein_map_3k_v1.tsv"  # from UKB-PPP synapse
for (d in c("gene_lists", "annotated", "fdr")) dir.create(file.path(mapping_dir, d), showWarnings = FALSE, recursive = TRUE)

msg <- function(...) cat(format(Sys.time(), "[%F %T] "), ..., "\n", sep = "")

cells <- args$cell_type
if (identical(cells, "all")) cells <- sub("_cell$", "", basename(Sys.glob(file.path(out_base, "*_cell"))))
msg("Cell types: ", paste(cells, collapse = ", "))

# ---------------------------------------------------------------- protein map
# one row per (OID, coding gene); 15 OIDs have 2-3 coding genes
prot <- fread(olink_map)[, .(olink_id = OlinkID, uniprot = UniProt, cds_name = Assay,
                             protein_ensembl_id = ensembl_id, protein_chr = as.character(chr),
                             protein_tss = gene_start, protein_stop = gene_end)]
prot <- unique(prot)
fwrite(prot, file.path(mapping_dir, "mapped_proteins.txt"), sep = "\t")
# uniprot/assay are the same on every row of an OID; keep the protein-level label once
prot[, uniprot := uniprot[1], by = olink_id]

# ---------------------------------------------------------------- gene coordinates
mapped_genes_file <- if (!is.null(args$mapped_genes)) path.expand(args$mapped_genes) else
  file.path(mapping_dir, paste0("mapped_genes_GRCh", args$build, ".txt"))

if (args$refresh_biomart || !file.exists(mapped_genes_file)) {
  suppressPackageStartupMessages(library(biomaRt))
  dbs <- Sys.glob(file.path(model_dir, "*", "filtered_db", "predict_db_Model_training_filtered.db"))
  gene_lists <- lapply(dbs, function(db) {
    celltype <- basename(dirname(dirname(db)))
    con <- dbConnect(SQLite(), db, flags = SQLITE_RO)
    on.exit(dbDisconnect(con))
    g <- dbGetQuery(con, "SELECT gene FROM extra;")$gene
    writeLines(g, file.path(mapping_dir, "gene_lists", paste0(celltype, "_genes.txt")))
    g
  })
  genes <- sort(unique(str_remove(unlist(gene_lists), "\\..*")))
  writeLines(genes, file.path(mapping_dir, "all_genes_unique.txt"))
  msg("Unique genes across ", length(dbs), " models: ", length(genes), "; querying biomaRt (GRCh", args$build, ")")

  mart <- if (args$build == 37) useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl", GRCh = 37) else
    useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")
  res <- as.data.table(getBM(
    attributes = c("ensembl_gene_id", "chromosome_name", "transcription_start_site",
                   "transcript_start", "transcript_end", "ensembl_gene_id_version",
                   "ensembl_transcript_id_version", "external_gene_name"),
    filters = c("ensembl_gene_id", "transcript_gencode_basic"),
    values = list(genes, TRUE),
    mart = mart))

  # keep only reference chromosomes; TSS := transcript start (as in the original);
  # keep the longest transcript per gene
  res <- res[grepl("^[0-9XY]+$", chromosome_name)]
  res[, transcription_start_site := transcript_start]
  res[, transcript_length := transcript_end - transcript_start]
  setorder(res, ensembl_gene_id, -transcript_length)
  res <- res[!duplicated(ensembl_gene_id)]
  chromosome_order <- c(as.character(1:22), "X", "Y", "MT")
  res <- res[order(factor(chromosome_name, levels = chromosome_order), transcription_start_site)]
  fwrite(res, mapped_genes_file, sep = "\t")

  missing <- setdiff(genes, res$ensembl_gene_id)
  msg("Genes not found in biomaRt: ", length(missing))
  if (length(missing)) print(head(missing, 20))
} else {
  msg("Using cached gene coordinates: ", mapped_genes_file)
}

mapped_genes <- fread(mapped_genes_file)[, .(ensembl_id = ensembl_gene_id,
                                             gene_chr = as.character(chromosome_name),
                                             gene_tss = transcription_start_site,
                                             gene_stop = transcript_end)]

# ---------------------------------------------------------------- per cell type
keep_cols <- c("gene", "gene_name", "zscore", "effect_size", "pvalue")
out_cols  <- c("olink_id", "uniprot", "ensembl_id", "gene_name", "cds_name", "protein_ensembl_id",
               "gene_chr", "protein_chr", "gene_tss", "protein_tss", "gene_stop", "protein_stop",
               "zscore", "effect_size", "pvalue", "qvalue", "cell_type", "acting", "cis_category")
fdr_cols  <- c("olink_id", "uniprot", "ensembl_id", "gene_name", "cds_name", "zscore", "effect_size",
               "pvalue", "qvalue", "cell_type", "acting", "cis_category")

for (cell in cells) {
  files <- Sys.glob(file.path(out_base, paste0(cell, "_cell"), "*_predixcan_output.csv"))
  msg("== ", cell, ": ", length(files), " output files")
  if (!length(files)) { warning("no output files for ", cell); next }

  dt <- rbindlist(lapply(files, function(f) {
    x <- fread(f, select = keep_cols)
    x[, olink_id := str_extract(basename(f), "OID\\d+(\\.\\d+)?")]
    x
  }))
  dt[, `:=`(ensembl_id = str_remove(gene, "\\..*"), gene = NULL, cell_type = cell, rid = .I)]
  msg("   ", format(nrow(dt), big.mark = ","), " gene-protein tests")

  dt <- mapped_genes[dt, on = "ensembl_id"]

  # join every coding gene of the protein, score each, keep the best per test
  long <- prot[dt, on = "olink_id", allow.cartesian = TRUE]
  long[, `:=`(
    same = !is.na(protein_ensembl_id) & ensembl_id == protein_ensembl_id,
    dist = fifelse(!is.na(gene_chr) & !is.na(protein_chr) & gene_chr == protein_chr,
                   abs(gene_tss - protein_tss), NA_real_)
  )]
  long[, cis := !is.na(dist) & dist <= args$cis_window]
  setorder(long, rid, -same, -cis, dist, na.last = TRUE)
  ann <- long[!duplicated(rid)]
  rm(long, dt); invisible(gc())

  ann[, acting := fifelse(same | cis, "cis",
                  fifelse(is.na(gene_chr) | is.na(protein_chr), NA_character_, "trans"))]
  ann[, cis_category := fifelse(acting == "cis", fifelse(same, "same", "different"), NA_character_)]

  # q-values within this cell type only
  ann[, qvalue := NA_real_]
  ok <- !is.na(ann$pvalue)
  ann[ok, qvalue := qvalue::qvalue(pvalue)$qvalues]
  setorder(ann, rid)
  ann <- ann[, ..out_cols]

  fwrite(ann, file.path(mapping_dir, "annotated", paste0("sc_predixcan_results_annotated_", cell, ".txt.gz")),
         sep = "\t", compress = "gzip")
  sig <- ann[!is.na(qvalue) & qvalue < args$fdr, ..fdr_cols]
  fwrite(sig, file.path(mapping_dir, "fdr", paste0("sc_predixcan_results_fdr_", cell, ".txt")), sep = "\t")

  msg("   FDR < ", args$fdr, ": ", format(nrow(sig), big.mark = ","), " rows")
  print(sig[, .N, by = .(acting, cis_category)][order(acting, cis_category)])
  rm(ann, sig); invisible(gc())
}

# ---------------------------------------------------------------- stack all cell types done so far
fdr_files <- Sys.glob(file.path(mapping_dir, "fdr", "sc_predixcan_results_fdr_*.txt"))
all_sig <- rbindlist(lapply(fdr_files, fread))
fwrite(all_sig, file.path(mapping_dir, "sc_predixcan_results_fdr.txt"), sep = "\t")
msg("Combined FDR file: ", nrow(all_sig), " rows from ", length(fdr_files), " cell type(s). Results in ", mapping_dir)
