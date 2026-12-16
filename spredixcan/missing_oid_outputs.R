library(data.table)
library(dplyr)
library(stringr)
library(argparse)

# Find OIDs that still need to be (re-)run for a cell type and write them to
# oids_<cell_type>_missing.txt, which can be passed to run_cell.sh with -f.
#
#   --mode list (default): OIDs in --oid_file with no output csv
#   --mode logs          : OIDs that have a log file but no output csv
#                          (the original ROCKS behaviour)

parser <- ArgumentParser()
parser$add_argument("--cell_type", required = TRUE, help = "single-cell model cell type")
parser$add_argument("--mode", default = "list", choices = c("list", "logs"))
parser$add_argument("--repo", default = Sys.getenv("REPO", "~/ATLAS/spredixcan"))
parser$add_argument("--oid_file", default = Sys.getenv("OID_FILE", "~/ATLAS/spredixcan/oids.txt"))
parser$add_argument("--out_base", default = Sys.getenv("OUT_BASE", "~/ATLAS/spredixcan/output"))
parser$add_argument("--log_base", default = Sys.getenv("LOG_BASE", "~/ATLAS/spredixcan/logs"))
args <- parser$parse_args()

oid_regex <- "OID\\d+(\\.\\d+)?"
base_dir_logs <- file.path(path.expand(args$log_base), args$cell_type)
base_dir_outputs <- file.path(path.expand(args$out_base), paste0(args$cell_type, "_cell"))

outputs <- list.files(base_dir_outputs, pattern = paste0(".*_", args$cell_type, "_predixcan_output\\.csv$"))
output_oids <- unique(na.omit(str_extract(outputs, oid_regex)))
cat("Output files found:", length(output_oids), "\n")

if (args$mode == "logs") {
  logs <- list.files(base_dir_logs, pattern = paste0(".*_", args$cell_type, "\\.(out|log)$"))
  wanted <- unique(na.omit(str_extract(logs, oid_regex)))
  cat("Log files found:", length(wanted), "\n")
} else {
  wanted <- unique(trimws(readLines(path.expand(args$oid_file))))
  wanted <- wanted[wanted != ""]
  cat("OIDs in list:", length(wanted), "\n")
}

missing <- setdiff(wanted, output_oids)
cat("Missing count:", length(missing), "\n")
print(head(missing))

out_file <- file.path(path.expand(args$repo), paste0("oids_", args$cell_type, "_missing.txt"))
writeLines(missing, out_file)
cat("Written to:", out_file, "\n")
cat("Re-run with: bash tmux_submit.sh <name> run_cell.sh -f", out_file, args$cell_type, "\n")
