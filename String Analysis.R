# ============================================================
#  STRING Analysis (Standalone)
# ============================================================

# Install if missing
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("STRINGdb", quietly = TRUE)) BiocManager::install("STRINGdb")

library(STRINGdb)

# === Load Differentially_expressed_genes
top_genes_sorted <- read.csv("D:/Diff Exp/Outputs/differentially_expressed_genes.csv", row.names = 1)

# Initialize STRINGdb
string_db <- STRINGdb$new(version = "11.5",
                          species = 9606,
                          score_threshold = 400,
                          input_directory = "")

# Rename 'hgnc_symbol' column to 'gene'
top_genes_for_string <- top_genes_sorted
colnames(top_genes_for_string)[colnames(top_genes_for_string) == "hgnc_symbol"] <- "gene"

# Map genes to STRING using correct column name
string_mapped <- string_db$map(top_genes_for_string,
                               my_data_frame_id_col_names = "gene",
                               removeUnmappedRows = TRUE)

# Save mapped table
write.csv(string_mapped, "D:/Diff Exp/Outputs/STRING_mapped_genes.csv", row.names = FALSE)

# Select top 2-2000 (in place of 500) genes based on |log2FC|
top50_mapped <- head(string_mapped[order(-abs(string_mapped$log2FoldChange)), ], 50)

# Plot the STRING network for top 50 genes
string_db$plot_network(top50_mapped$STRING_id)


# Optional: Get and save interaction data
interactions <- string_db$get_interactions(string_mapped$STRING_id)
write.csv(interactions, "D:/Diff Exp/STRING_interactions.csv", row.names = FALSE)

# Save the network plot as a high-resolution PNG
png("D:/Diff Exp/Outputs/STRING_network_top50.png", width = 1200, height = 1000, res = 150)
string_db$plot_network(top50_mapped$STRING_id)
dev.off()


# Install httr if not already installed
if (!require(httr)) install.packages("httr")

# Load httr
library(httr)

data_url <- "https://modac.cancer.gov/api/download/NCI-DME-MS01-8088592"  # (Example; check actual link)
destfile <- "C:/Users/varsh/OneDrive/Desktop/DRP - CRC/data/CDRP_SCLC_data.zip"


resp <- GET(data_url, write_disk(destfile, overwrite=TRUE))
if (resp$status_code != 200) {
  stop("Download failed with status: ", resp$status_code)
}
message("Downloaded to: ", destfile)

# Unzip
unzip(destfile, exdir = "CDRP_data")

# List files
list.files("CDRP_data", recursive = TRUE)

# Load a CSV/TSV (depending on format)
# Assume there's a file "SCLC_drug_response.csv" in extracted folder
sclc_dr <- read_csv("CDRP_data/SCLC_drug_response.csv")
head(sclc_dr)

# Load libraries
install.packages("utils",force = TRUE)
library(utils)
help(package = "utils")

# --- 1. Define URLs and paths ---
url <- "https://sclccelllines.cancer.gov/sclc/datafiles/Concentration_Response_Data_Dec2019.zip"  
# (replace with the correct working URL if needed)

out_dir <- "C:/Users/varsh/OneDrive/Desktop/DRP - CRC/data"
dir.create(out_dir, showWarnings = FALSE)
zip_path <- file.path(out_dir, "SCLC_ConcResp.zip")

# --- 2. Download the ZIP file ---
download.file(url, destfile = zip_path, mode = "wb")

# --- 3. Unzip the file ---
unzip(zipfile = zip_path, exdir = out_dir)

# List extracted files
extracted_files <- list.files(out_dir, recursive = TRUE)
print("Extracted files:")
print(extracted_files)

# --- 4. Identify and read the data file (TSV / CSV) ---
# Assume there is a .tsv or .txt with “response” in its name
resp_file <- extracted_files[grepl("response", tolower(extracted_files)) & 
                               grepl("\\.tsv$|\\.txt$|\\.csv$", tolower(extracted_files))][1]

if (is.na(resp_file)) {
  stop("Could not find response data file in the extracted contents")
}

resp_path <- file.path(out_dir, resp_file)
print(paste("Reading response data from:", resp_path))

# Read into a data.frame
df <- read.delim(resp_path, sep = "\t", stringsAsFactors = FALSE)

# Show summary
print(dim(df))
print(head(df))

# --- 5. (Optional) Clean / parse the data ---
# Example: parse a column “log IC50” if it has “>” or “=”
df$logIC50_num <- as.numeric(gsub("[^0-9\\.-]", "", df$`log IC50`))

print(head(df$logIC50_num))

# Save cleaned data
clean_path <- file.path(out_dir, "SCLC_DrugResponse_Parsed.tsv")
write.table(df, file = clean_path, sep = "\t", row.names = FALSE, quote = FALSE)
print(paste("Saved cleaned data to:", clean_path))
