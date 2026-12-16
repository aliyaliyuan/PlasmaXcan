library(data.table)
library(dplyr)
library(stringr)
library(argparse)

# Combines all S-PrediXcan output files for one cell type, keeping genes with
# p < 0.05 and genes passing a per-file Bonferroni threshold.

parser <- ArgumentParser()
parser$add_argument("--cell_type", required = TRUE, help = "Single-Cell Type")
parser$add_argument("--out_base", default = Sys.getenv("OUT_BASE", "~/ATLAS/spredixcan/output"),
                    help = "directory containing <cell_type>_cell/ output folders")
parser$add_argument("--filtered_dir", default = Sys.getenv("FILTERED_DIR", "~/ATLAS/spredixcan/filtered_output"),
                    help = "where to write merged results")
args <- parser$parse_args()

cell_type <- args$cell_type
dir.create(path.expand(args$filtered_dir), showWarnings = FALSE, recursive = TRUE)

files <- Sys.glob(file.path(path.expand(args$out_base), paste0(cell_type, "_cell"), "*.csv"))
cat("Number of files found:", length(files), "\n\n")
if (length(files) == 0) stop("no output files found for ", cell_type)

keep_cols <- c("gene", "gene_name", "zscore", "effect_size", "pvalue", "var_g", "pred_perf_r2",
               "pred_perf_pval", "pred_perf_qval", "n_snps_used", "n_snps_in_cov", "n_snps_in_model")
out_cols  <- c("gene", "gene_name", "olink_id", "gwas_pop", "db_pop", "cell_type",
               "zscore", "effect_size", "pvalue", "var_g", "pred_perf_r2",
               "pred_perf_pval", "pred_perf_qval", "n_snps_used", "n_snps_in_cov", "n_snps_in_model")

all_results <- list()
all_results_p05 <- list()
threshold_list <- list()

# assign variables (change as more ancestries/datasets are examined)
gwas_pop <- "EUR"
db_pop <- "EUR"

for (file in files) {
  f <- fread(file)

  model_name <- str_remove(basename(file), "\\.csv$")
  olink_id <- str_extract(basename(file), "OID\\d+(\\.\\d+)?")
  n_genes <- nrow(f)
  bonferroni_threshold <- 0.05 / n_genes

  cat("Processing:", model_name, "\n")
  cat("  GWAS Pop:", gwas_pop, "| DB Pop:", db_pop, "| Cell Type:", cell_type)
  cat("  Genes:", n_genes, "| Threshold:", format(bonferroni_threshold, scientific = TRUE), "\n\n")

  threshold_list[[model_name]] <- data.frame(
    OLINK_ID = olink_id, GWAS_POP = gwas_pop, DB_POP = db_pop, CELL_TYPE = cell_type,
    N_GENES = n_genes, THRESHOLD = bonferroni_threshold
  )

  base <- f %>%
    select(all_of(keep_cols)) %>%
    mutate(olink_id = olink_id, gwas_pop = gwas_pop, db_pop = db_pop, cell_type = cell_type)

  filtered <- base %>% filter(pvalue < bonferroni_threshold)
  filtered_p05 <- base %>% filter(pvalue < 0.05)

  if (nrow(filtered) > 0) all_results[[model_name]] <- filtered
  if (nrow(filtered_p05) > 0) all_results_p05[[model_name]] <- filtered_p05
}

merged_results <- rbindlist(all_results, fill = TRUE)
merged_results_p05 <- rbindlist(all_results_p05, fill = TRUE)
threshold_summary <- rbindlist(threshold_list)

if (nrow(merged_results) > 0) merged_results <- merged_results %>% select(all_of(out_cols))
if (nrow(merged_results_p05) > 0) merged_results_p05 <- merged_results_p05 %>% select(all_of(out_cols))

fd <- path.expand(args$filtered_dir)
output_file <- file.path(fd, paste0("merged_significant_results_bcorr_", cell_type, ".tsv"))
output_file_p05 <- file.path(fd, paste0("merged_significant_results_p05_", cell_type, ".tsv"))
threshold_file <- file.path(fd, paste0("bonferroni_thresholds_", cell_type, ".txt"))

write.table(merged_results, output_file, row.names = FALSE, quote = FALSE, sep = "\t")
write.table(merged_results_p05, output_file_p05, row.names = FALSE, quote = FALSE, sep = "\t")
write.table(threshold_summary, threshold_file, row.names = FALSE, quote = FALSE, sep = "\t")

cat("\n========== SUMMARY ==========\n")
cat("Total files processed:", length(files), "\n")
cat("Bonferroni significant genes:", nrow(merged_results), "\n")
cat("P < 0.05 genes:", nrow(merged_results_p05), "\n")
cat("Written to:", fd, "\n")
