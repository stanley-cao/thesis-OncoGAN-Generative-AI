
# Pseudo-PRS Calculator for OncoGAN VCFs

library(data.table)
library(ggplot2)

#VCF Folders and output

vcf_dir <- "Desktop/Simulations/VCF_Files"
output_dir <- "Desktop/Simulations/PRS_Plots"

if(!dir.exists(output_dir)) dir.create(output_dir)

# Load Breast Cancer PRS SNPs from Computer
prs_snps_raw <- fread("~/Desktop/PGS004688.txt")

prs_snps <- prs_snps_raw[, .(POS = chr_position, Effect = effect_weight)]
prs_snps <- prs_snps[!is.na(Effect)]


# Collect PRS across all VCFs

vcf_files <- list.files(vcf_dir, pattern="*.vcf$", full.names=TRUE)

prs_results <- data.frame(File=character(), Pseudo_PRS=numeric(), stringsAsFactors=FALSE)

for(vcf_file in vcf_files){
  
  vcf_data <- fread(vcf_file, skip="#CHROM")
  
  info_fields <- vcf_data$INFO
  pos <- vcf_data$POS
  
  afs <- sapply(info_fields, function(x) {
    if (grepl("AF=", x)) {
      af_str <- sub(".*AF=([0-9.]+).*", "\\1", x)
      return(as.numeric(af_str))
    } else {
      return(NA)
    }
  })
  
  names(afs) <- pos
  afs <- afs[!is.na(afs)]
  
  matched <- prs_snps[as.character(POS) %in% names(afs)]
  matched$AF <- afs[as.character(matched$POS)]
  
  if(nrow(matched) == 0){
    cat("⚠ No matching PRS SNPs found in:", basename(vcf_file), "\n")
    next
  }
  
  matched$Expected_Dosage <- 2 * matched$AF
  matched$PRS_Contribution <- matched$Expected_Dosage * matched$Effect
  
  pseudo_prs <- sum(matched$PRS_Contribution)
  
  prs_results <- rbind(prs_results, 
                       data.frame(File=basename(vcf_file), Pseudo_PRS=pseudo_prs, stringsAsFactors=FALSE))
  
  cat("✅ Computed pseudo-PRS for:", basename(vcf_file), "→", round(pseudo_prs, 4), "\n")
}


# Plot Pseudo-PRS Comparison

if(nrow(prs_results) > 0){
  
  p <- ggplot(prs_results, aes(x=reorder(File, Pseudo_PRS), y=Pseudo_PRS)) +
    geom_bar(stat="identity", fill="steelblue") +
    theme_minimal() +
    labs(title="Pseudo-PRS across Simulated VCFs",
         x="VCF Sample",
         y="Pseudo-PRS (Expected Risk Score)") +
    theme(axis.text.x=element_text(angle=45, hjust=1))
  
  print(p)
  
  ggsave(file.path(output_dir, "Pseudo_PRS_Barplot.pdf"), p, width=7, height=5)
  ggsave(file.path(output_dir, "Pseudo_PRS_Barplot.png"), p, width=7, height=5, dpi=300)
  
  cat("✅ Saved barplot to:", output_dir, "\n")
  
} else {
  cat("❌ No valid PRS matches found in any VCF.\n")
}