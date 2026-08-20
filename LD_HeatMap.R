
# Thesis LD Heatmap Generator 

library(data.table)
library(ggplot2)
library(reshape2)
library(scales)
library(grid)

# Setup VCF Files and output folder

vcf_dir <- "Desktop/Simulations/VCF_Files"      
output_dir <- "Desktop/Simulations/LD_Plots"    
n_pseudo_samples <- 50                          # Pseudo-individuals per VCF
max_variants <- 500                             # Limit for plotting (can be increased)

if(!dir.exists(output_dir)) dir.create(output_dir)

#LD Plot Function 

plot_AF_LD <- function(vcf_file, outname=NULL, n_blocks=5, export=FALSE) {
  
  cat("Processing:", basename(vcf_file), "\n")
  
  # Read the VCF
  vcf_data <- fread(vcf_file, skip="#CHROM")
  if (nrow(vcf_data) == 0) {
    warning(paste("VCF has no variants:", vcf_file))
    return(NULL)
  }
  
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
  
  valid_idx <- !is.na(afs)
  afs <- afs[valid_idx]
  pos <- pos[valid_idx]
  
  if(length(afs) < 2) {
    warning(paste("Skipping", vcf_file, "due to insufficient AFs"))
    return(NULL)
  }
  
  if(length(afs) > max_variants){
    afs <- afs[1:max_variants]
    pos <- pos[1:max_variants]
    cat("⚡ Limiting to first", max_variants, "variants.\n")
  }
  
  n_variants <- length(afs)
  
  # Simulation of Pseudo-Individuals with LD Blocks
  # Creates artificial population and populates their genotypes using the AF values in VCF
  
  set.seed(123)
  block_size <- floor(n_variants / n_blocks)
  af_matrix <- matrix(0, nrow = n_pseudo_samples, ncol = n_variants)
  
  for (i in 1:n_blocks) {
    block_start <- ((i-1) * block_size) + 1
    block_end   <- ifelse(i == n_blocks, n_variants, i * block_size)
    block_variants <- block_start:block_end
    block_signal <- rnorm(n_pseudo_samples, mean=0, sd=0.1)
    for (j in block_variants) {
      af_matrix[, j] <- afs[j] + block_signal + rnorm(n_pseudo_samples, sd=0.02)
    }
  }
  
  af_matrix[af_matrix < 0] <- 0
  af_matrix[af_matrix > 1] <- 1
  
  # Remove invariant
  af_matrix <- af_matrix[, apply(af_matrix, 2, sd, na.rm=TRUE) > 0]
  pos <- pos[apply(af_matrix, 2, sd, na.rm=TRUE) > 0]
  
  # Compute R^2
  af_cor <- cor(af_matrix, use="pairwise.complete.obs")^2
  af_cor[lower.tri(af_cor)] <- NA
  
  melted_af <- melt(af_cor, na.rm=TRUE)
  
  # Plot Visualization
  
  p <- ggplot(melted_af, aes(Var2, Var1, fill=value)) +
    geom_tile(color="grey70") +
    scale_fill_gradient(low="white", high="black", limits=c(0,1), name=expression(R^2)) +
    theme_minimal() +
    coord_fixed() +
    labs(title="LD Heatmap (Simulated LD Blocks)",
         subtitle=paste(basename(vcf_file), "| Physical Length:", round(diff(range(pos))/1000,1), "kb"),
         x=NULL, y=NULL) +
    theme(
      axis.text=element_blank(),
      axis.ticks=element_blank(),
      plot.title=element_text(hjust=0.5, face="bold", size=14),
      plot.subtitle=element_text(hjust=0.5, size=10)
    )
  
  if(export){
    # Export Plots to folder 
    pdf_name <- file.path(output_dir, paste0(tools::file_path_sans_ext(basename(vcf_file)), "_LDplot.pdf"))
    png_name <- file.path(output_dir, paste0(tools::file_path_sans_ext(basename(vcf_file)), "_LDplot.png"))
    
    ggsave(pdf_name, p, width=6, height=6)
    ggsave(png_name, p, width=6, height=6, dpi=300)
    
    cat("✅ Saved:", pdf_name, "\n")
    cat("✅ Saved:", png_name, "\n\n")
  } else {
    print(p)
  }
}

# Calls the plot function on all available VCFs in designated folder

vcf_files <- list.files(vcf_dir, pattern="*.vcf$", full.names=TRUE)
cat("Found", length(vcf_files), "VCFs.\n")

# Shows a preview of the plot in R
plot_AF_LD(vcf_files[1], export=FALSE)   

# Exports all plots 
for (vcf in vcf_files) {
  plot_AF_LD(vcf, export=TRUE)
}

cat("✅ All plots saved in:", output_dir, "\n")