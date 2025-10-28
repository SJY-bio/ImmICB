# Bulk RNA-seq Data Processing Pipeline for ICB Therapy Studies
# Standardized processing of expression data and clinical information

# Load required packages
library(biomaRt)
library(dplyr)
library(tidyverse)
library(stringr)
library(clusterProfiler)
library(org.Hs.eg.db)

# Main data processing function
process_geo_dataset <- function(exp_file, clinical_file, dataset_name, 
                                platform_file = NULL, id_type = "symbol") {
  
  # Read expression data
  if (grepl("\\.csv$", exp_file)) {
    exp_data <- read.csv(exp_file, stringsAsFactors = FALSE, check.names = FALSE)
  } else {
    exp_data <- read.table(exp_file, header = TRUE, sep = "\t", 
                           stringsAsFactors = FALSE, comment.char = "!")
  }
  
  # Handle missing values
  exp_data[is.na(exp_data)] <- 0
  
  # Process platform annotations if provided
  if (!is.null(platform_file)) {
    exp_data <- process_platform_annotations(exp_data, platform_file, id_type)
  }
  
  # Read clinical data
  clinical_data <- read.table(clinical_file, header = TRUE, sep = "\t", 
                              stringsAsFactors = FALSE)
  
  # Standardize clinical variables
  clinical_data <- standardize_clinical_data(clinical_data, dataset_name)
  
  return(list(expression = exp_data, clinical = clinical_data))
}

# Platform annotation processing
process_platform_annotations <- function(exp_data, platform_file, id_type) {
  platform_annot <- read.table(platform_file, header = TRUE, sep = "\t", 
                               stringsAsFactors = FALSE, comment.char = "#")
  
  # Map probe IDs to gene symbols
  if (id_type == "symbol") {
    gene_col <- grep("Symbol|Gene", colnames(platform_annot), value = TRUE)[1]
    probe_map <- platform_annot[, c("ID", gene_col)]
    colnames(probe_map) <- c("ID", "GeneSymbol")
  }
  
  # Merge and aggregate
  merged_data <- merge(probe_map, exp_data, by.x = "ID", by.y = colnames(exp_data)[1])
  aggregated_data <- aggregate(merged_data[, -c(1:2)], 
                               by = list(merged_data$GeneSymbol), mean)
  colnames(aggregated_data)[1] <- "gene"
  
  return(aggregated_data)
}

# Clinical data standardization
standardize_clinical_data <- function(clinical_data, dataset_name) {
  
  # Standardize response labels
  clinical_data$response <- tolower(clinical_data$response)
  clinical_data$response <- gsub("non.responder|non_responder|nr", "non_responder", 
                                 clinical_data$response)
  clinical_data$response <- gsub("responder|r", "responder", clinical_data$response)
  
  # Standardize timepoints
  clinical_data$timepoint <- tolower(clinical_data$timepoint)
  clinical_data$timepoint <- gsub("pre.treatment|pretreatment|baseline", "pre", 
                                  clinical_data$timepoint)
  clinical_data$timepoint <- gsub("post.treatment|posttreatment|on.treatment", "post", 
                                  clinical_data$timepoint)
  
  # Add dataset identifier
  clinical_data$dataset <- dataset_name
  
  return(clinical_data)
}

# ID conversion functions
convert_ensembl_to_symbol <- function(ensembl_ids) {
  mart <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
  gene_symbols <- getBM(attributes = c("ensembl_gene_id", "hgnc_symbol"),
                        filters = "ensembl_gene_id", 
                        values = ensembl_ids, 
                        mart = mart)
  return(gene_symbols)
}

convert_entrez_to_symbol <- function(entrez_ids) {
  gene_symbols <- bitr(entrez_ids, fromType = "ENTREZID", 
                       toType = c("SYMBOL"), OrgDb = "org.Hs.eg.db")
  return(gene_symbols)
}

# Example usage for GSE39688
process_gse39688 <- function() {
  # Process expression data
  gse39688_exp <- read.table("GSE39688_series_matrix.txt", header = TRUE, 
                             sep = "\t", stringsAsFactors = FALSE, comment.char = "!")
  gse39688_exp[is.na(gse39688_exp)] <- 0
  
  # Process clinical data
  clinical_lines <- readLines("GSE39688_series_matrix.txt")[30:41]
  clinical_data <- parse_clinical_info(clinical_lines)
  
  return(list(expression = gse39688_exp, clinical = clinical_data))
}

# Parse clinical information from series matrix
parse_clinical_info <- function(clinical_lines) {
  clinical_list <- list()
  
  for (line in clinical_lines) {
    if (grepl(":", line)) {
      parts <- strsplit(line, ":")[[1]]
      if (length(parts) == 2) {
        key <- trimws(parts[1])
        value <- trimws(parts[2])
        clinical_list[[key]] <- value
      }
    }
  }
  
  return(as.data.frame(clinical_list))
}

# Batch process multiple datasets
batch_process_datasets <- function(dataset_list) {
  processed_data <- list()
  
  for (dataset in dataset_list) {
    cat("Processing:", dataset$name, "\n")
    
    tryCatch({
      result <- process_geo_dataset(dataset$exp_file, 
                                    dataset$clinical_file, 
                                    dataset$name,
                                    dataset$platform_file,
                                    dataset$id_type)
      processed_data[[dataset$name]] <- result
    }, error = function(e) {
      cat("Error processing", dataset$name, ":", e$message, "\n")
    })
  }
  
  return(processed_data)
}

# Example dataset configuration
dataset_config <- list(
  list(
    name = "GSE39688",
    exp_file = "GSE39688_series_matrix.txt",
    clinical_file = "GSE39688_clinical.txt",
    platform_file = NULL,
    id_type = "symbol"
  ),
  list(
    name = "GSE78220", 
    exp_file = "GSE78220_exp_FPKM.txt",
    clinical_file = "GSE78220_clinical.txt",
    platform_file = NULL,
    id_type = "symbol"
  )
)

# Quality control functions
perform_expression_qc <- function(exp_matrix) {
  qc_metrics <- list(
    total_genes = nrow(exp_matrix),
    total_samples = ncol(exp_matrix) - 1,
    zero_expression_genes = sum(rowSums(exp_matrix[, -1]) == 0),
    min_expression = min(exp_matrix[, -1]),
    max_expression = max(exp_matrix[, -1]),
    median_expression = median(as.matrix(exp_matrix[, -1]))
  )
  
  return(qc_metrics)
}

# Save processed data
save_processed_data <- function(processed_data, output_dir) {
  for (dataset_name in names(processed_data)) {
    dataset <- processed_data[[dataset_name]]
    
    # Save expression data
    write.table(dataset$expression, 
                file = file.path(output_dir, paste0(dataset_name, "_expression.txt")),
                sep = "\t", row.names = FALSE, quote = FALSE)
    
    # Save clinical data
    write.table(dataset$clinical,
                file = file.path(output_dir, paste0(dataset_name, "_clinical.txt")), 
                sep = "\t", row.names = FALSE, quote = FALSE)
  }
}

# Main execution function
run_bulk_processing_pipeline <- function(dataset_config, output_dir = "processed_data") {
  
  # Create output directory
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  # Process all datasets
  processed_data <- batch_process_datasets(dataset_config)
  
  # Perform quality control
  qc_results <- lapply(processed_data, function(x) perform_expression_qc(x$expression))
  
  # Save processed data
  save_processed_data(processed_data, output_dir)
  
  return(list(processed_data = processed_data, qc_results = qc_results))
}

# Example usage:
# results <- run_bulk_processing_pipeline(dataset_config)

# CIBERSORTx results processing
process_cibersort_results <- function(results_dir) {
  result_files <- list.files(results_dir, pattern = "*.txt", full.names = TRUE)
  
  all_results <- list()
  for (file in result_files) {
    dataset_name <- gsub("_Results\\.txt$", "", basename(file))
    result_data <- read.table(file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
    all_results[[dataset_name]] <- result_data
  }
  
  # Combine all results
  combined_results <- do.call(rbind, all_results)
  return(combined_results)
}

# Clinical data integration
integrate_clinical_data <- function(cibersort_results, clinical_data) {
  # Merge CIBERSORT results with clinical information
  merged_data <- merge(cibersort_results, clinical_data, 
                       by.x = "Mixture", by.y = "sample_id")
  
  return(merged_data)
}