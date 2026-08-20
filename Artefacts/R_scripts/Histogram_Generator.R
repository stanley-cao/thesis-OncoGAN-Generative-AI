
# Thesis MAF Histogram Generator

library(data.table)
library(ggplot2)

plot_MAF_histogram <- function(vcf_file, export=FALSE){
  
  vcf_data <- fread(vcf_file, skip="#CHROM")
  if(nrow(vcf_data) == 0) {
    warning("VCF has no variants.")
    return(NULL)
  }
  
  # Extract AFs
  info_fields <- vcf_data$INFO
  afs <- sapply(info_fields, function(x) {
    if (grepl("AF=", x)) {
      af_str <- sub(".*AF=([0-9.]+).*", "\\1", x)
      return(as.numeric(af_str))
    } else {
      return(NA)
    }
  })
  
  # Filter missing
  afs <- afs[!is.na(afs)]
  
  if(length(afs) < 2){
    warning("Insufficient valid AFs.")
    return(NULL)
  }
  
  # Compute MAF
  maf <- pmin(afs, 1 - afs)
  
  # Plot
  p <- ggplot(data.frame(MAF=maf), aes(x=MAF)) +
    geom_histogram(binwidth=0.02, color="black", fill="skyblue") +
    theme_minimal() +
    labs(title=paste("MAF Distribution:", basename(vcf_file)),
         x="Minor Allele Frequency (MAF)",
         y="Number of Variants") +
    theme(plot.title=element_text(hjust=0.5, face="bold"))
  
  if(export){
    ggsave(file.path("Desktop/Simulations/MAF_Plots",
                     paste0(tools::file_path_sans_ext(basename(vcf_file)), "_MAF_hist.pdf")),
           p, width=5, height=4)
    cat("✅ Saved MAF plot for:", basename(vcf_file), "\n")
  } else {
    print(p)
  }
}

# Create Multiple MAF Plots

dir.create("Desktop/Simulations/MAF_Plots", showWarnings=FALSE)

vcf_files <- list.files("Desktop/Simulations/VCF_Files", pattern="*.vcf$", full.names=TRUE)

for(vcf in vcf_files){
  plot_MAF_histogram(vcf, export=TRUE)
}