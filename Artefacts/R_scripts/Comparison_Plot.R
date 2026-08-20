# Scatter Plot: OncoGAN vs Real TCGA-BRCA

# Load required packages
packages <- c("TCGAbiolinks", "maftools", "VariantAnnotation", "ggplot2")
new.packages <- packages[!(packages %in% installed.packages()[,"Package"])]
if(length(new.packages)) BiocManager::install(new.packages)
lapply(packages, library, character.only = TRUE)


# Load previously saved MAF data (Real-World Data)
maf <- read.maf(maf = "~/Desktop/TCGA_BRCA_maf.txt")

# Extract allele frequency and position
real_df <- maf@data[, c("Chromosome", "Start_Position", "t_alt_count", "t_ref_count")]
real_df$AF <- real_df$t_alt_count / (real_df$t_alt_count + real_df$t_ref_count)
real_df <- real_df[!is.na(real_df$AF) & real_df$AF > 0 & real_df$AF < 1, ]
real_df$POS <- real_df$Start_Position
real_df$Source <- "Real"


# Load OncoGAN Synthetic VCFs

synthetic_dir <- "~/Desktop/Simulations/Simulations38/VCFs/"
vcf_files <- list.files(synthetic_dir, pattern = "*.vcf$", full.names = TRUE)

extract_info <- function(vcf_file) {
  vcf <- readVcf(vcf_file, "hg38")
  af <- as.numeric(info(vcf)$AF)
  pos <- start(rowRanges(vcf))
  
  # Truncate to shortest available vector
  n <- min(length(af), length(pos))
  if (n == 0) return(NULL)
  
  df <- data.frame(
    AF = af[1:n],
    POS = pos[1:n],
    Source = "Synthetic",
    stringsAsFactors = FALSE
  )
  df <- df[!is.na(df$AF) & df$AF > 0 & df$AF < 1, ]
  return(df)
}

synthetic_df <- do.call(rbind, lapply(vcf_files, extract_info))

# Combine and Plot

combined_df <- rbind(
  real_df[, c("POS", "AF", "Source")],
  synthetic_df[, c("POS", "AF", "Source")]
)

ggplot(combined_df, aes(x = POS, y = AF, color = Source)) +
  geom_point(alpha = 0.5, size = 1) +
  theme_minimal() +
  labs(
    title = "Scatterplot: Allele Frequencies in Synthetic vs Real BRCA Mutations",
    x = "Genomic Position",
    y = "Allele Frequency"
  ) +
  scale_color_manual(values = c("Synthetic" = "blue", "Real" = "red"))

ggsave("~/Desktop/AF_Scatter_Comparison.pdf", width = 8, height = 5)

cat("✔️ Scatter plot saved to Desktop: AF_Scatter_Comparison.pdf\n")