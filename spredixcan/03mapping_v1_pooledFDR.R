library(dplyr)
library(data.table)
library(biomaRt)
library(DBI)
library(RSQLite)
library(purrr)
library(readr)
library(stringr)
library(fs)
library(qvalue)

# Maps gene coordinates, classifies cis same/different and trans
# (Wittich et al. 2024), and calculates FDR across all S-PrediXcan results.
# On ROCKS the gene lists were exported with sqlite3 and scp'd to compbio1;
# here everything is on one server, so the model .db files are read directly.
#
# Run: Rscript 03mapping.R      (needs internet for biomaRt; ~minutes)
# Install deps once: Rscript -e 'BiocManager::install(c("biomaRt","qvalue"))'
#
# Keep in mind UKB-PPP is genome build 37 when comparing to other datasets/mapping.

repo         <- path.expand(Sys.getenv("REPO", "~/ATLAS/spredixcan"))
model_dir    <- path.expand(Sys.getenv("MODEL_DIR", "~/ATLAS/l-ctpred"))
out_base     <- path.expand(Sys.getenv("OUT_BASE", file.path(repo, "output")))
mapping_dir  <- file.path(repo, "mapping")
olink_map    <- "/home/claudia/ukbio/olink_protein_map_3k_v1.tsv"  # from UKB-PPP synapse
dir.create(file.path(mapping_dir, "gene_lists"), showWarnings = FALSE, recursive = TRUE)

#protein mapping file from UKB-PPP
mapping_file <- fread(olink_map)
mapping_filtered <- mapping_file %>%
  dplyr::select(OlinkID, UniProt, Assay, ensembl_id, chr, gene_start, gene_end)
write.table(mapping_filtered, file.path(mapping_dir, "mapped_proteins.txt"),
            quote = FALSE, col.names = TRUE, row.names = FALSE, sep = "\t")

#find genes in .db files (one list per cell type)
dbs <- Sys.glob(file.path(model_dir, "*", "filtered_db", "predict_db_Model_training_filtered.db"))
gene_lists <- lapply(dbs, function(db) {
  celltype <- basename(dirname(dirname(db)))
  con <- dbConnect(SQLite(), db, flags = SQLITE_RO)
  on.exit(dbDisconnect(con))
  g <- dbGetQuery(con, "SELECT gene FROM extra;")$gene
  writeLines(g, file.path(mapping_dir, "gene_lists", paste0(celltype, "_genes.txt")))
  g
})

#isolate unique ENSGs (strip version suffix for biomaRt)
genes <- sort(unique(str_remove(unlist(gene_lists), "\\..*")))
writeLines(genes, file.path(mapping_dir, "all_genes_unique.txt"))
cat("Unique genes across", length(dbs), "models:", length(genes), "\n")

#build biomart mapping
mart <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl", GRCh = 37)

#query based on ENSG IDs
results <- getBM(
  attributes = c("ensembl_gene_id", "chromosome_name", "transcription_start_site",
                 "transcript_start", "transcript_end", "ensembl_gene_id_version",
                 "ensembl_transcript_id_version", "external_gene_name"),
  filters = c("ensembl_gene_id", "transcript_gencode_basic"),
  values = list(genes, TRUE),
  mart = mart
)

#keep only results on reference chromosomes
results <- results[grepl("^[0-9XY]+$", results$chromosome_name), ]

#ensure transcription start site equals transcript start
results$transcription_start_site <- ifelse(
  results$transcription_start_site != results$transcript_start,
  results$transcript_start,
  results$transcription_start_site
)

#keep only the largest transcript per gene
results_filtered <- results %>%
  mutate(transcript_length = transcript_end - transcript_start) %>%
  group_by(ensembl_gene_id) %>%
  slice_max(transcript_length, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  dplyr::select(ensembl_gene_id, everything())

#sort based on chromosome and transcription start site
chromosome_order <- c(as.character(1:22), "X", "Y", "MT")
results_filtered$chromosome_name <- factor(results_filtered$chromosome_name, levels = chromosome_order)
results_filtered <- results_filtered[order(results_filtered$chromosome_name, results_filtered$transcription_start_site), ]

#save
write.table(results_filtered, file.path(mapping_dir, "mapped_genes.txt"),
            quote = FALSE, col.names = TRUE, row.names = FALSE, sep = "\t")
not_in_results <- genes[!(genes %in% results_filtered$ensembl_gene_id)]
cat("Genes not found in biomaRt:", length(not_in_results), "\n")
print(head(not_in_results, 20))

#parse through outputs
mapped_genes <- fread(file.path(mapping_dir, "mapped_genes.txt")) %>%
  dplyr::select(ensembl_gene_id, chromosome_name, gene_tss = transcription_start_site, gene_stop = transcript_end)

mapped_proteins <- fread(file.path(mapping_dir, "mapped_proteins.txt")) %>%
  dplyr::rename(olink_id = OlinkID, uniprot = UniProt,
                protein_tss = gene_start, protein_stop = gene_end) %>%
  dplyr::select(olink_id, uniprot, Assay, chr, protein_tss, protein_stop)

#all outputs live in $OUT_BASE/<cell>_cell/ (point at one subfolder to compute FDR per cell type)
csv_files <- dir_ls(out_base, recurse = TRUE, glob = "*_predixcan_output.csv")
cat("Output files:", length(csv_files), "\n")

predixcan_all <- map_dfr(csv_files, function(f) {
  oid <- str_extract(basename(f), "OID\\d+(\\.\\d+)?")
  cell_type <- str_remove(path_file(path_dir(f)), "_cell$")
  read_csv(f, show_col_types = FALSE) %>%
    mutate(olink_id = oid, cell_type = cell_type,
           ensembl_gene_id = str_remove(gene, "\\..*"))
})

final_table <- predixcan_all %>%
  left_join(mapped_genes, by = "ensembl_gene_id") %>%
  left_join(mapped_proteins, by = "olink_id") %>%
  dplyr::select(olink_id, uniprot, ensembl_id = ensembl_gene_id, gene_name, cds_name = Assay,
                gene_chr = chromosome_name, protein_chr = chr, gene_tss, protein_tss, gene_stop, protein_stop,
                zscore, effect_size, pvalue, cell_type)

#annotate with cis/trans-acting, cis-same/different
annotated_table <- final_table %>%
  mutate(
    acting = if_else(as.character(gene_chr) == as.character(protein_chr) &
                       abs(gene_tss - protein_tss) <= 1e6, "cis", "trans"),
    cis_category = case_when(
      acting == "trans" ~ NA_character_,
      gene_name == cds_name ~ "same",
      TRUE ~ "different"
    )
  )

#calculate qvalues (genes with NA p-values are left with NA q-values)
annotated_table$qvalue <- NA_real_
ok <- !is.na(annotated_table$pvalue)
annotated_table$qvalue[ok] <- qvalue(annotated_table$pvalue[ok])$qvalues
annotated_table <- annotated_table %>% relocate(qvalue, .after = pvalue)

write.table(annotated_table, file.path(mapping_dir, "sc_predixcan_results_annotated.txt"),
            quote = FALSE, col.names = TRUE, row.names = FALSE, sep = "\t")

#filter to FDR < 0.05
fdr_sig <- annotated_table %>%
  dplyr::filter(qvalue < 0.05) %>%
  dplyr::select(olink_id, uniprot, ensembl_id, gene_name, cds_name, zscore, effect_size, pvalue, qvalue,
                cell_type, acting, cis_category)

write.table(fdr_sig, file.path(mapping_dir, "sc_predixcan_results_fdr.txt"),
            quote = FALSE, col.names = TRUE, row.names = FALSE, sep = "\t")
cat("FDR < 0.05:", nrow(fdr_sig), "rows. Results in", mapping_dir, "\n")
