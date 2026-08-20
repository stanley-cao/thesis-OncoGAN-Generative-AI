
# Thesis VCF Relatedness UMAP 

library(data.table)
library(uwot)
library(ggplot2)
library(scales)


#Sets up VCF files and variables
vcf_dir <- "Desktop/Simulations/VCF_Files"     # <-- Path to your VCF files
n_neighbors <- 5                               
min_maf_threshold <- 0.01                      

# Get all VCF Files

vcf_files <- list.files(vcf_dir, pattern="*.vcf$", full.names=TRUE)
if(length(vcf_files) < 2) stop("At least 2 VCF files are needed.")

cat("Found", length(vcf_files), "VCF files.\n")

af_list <- list()
pos_union <- c()

for(vcf in vcf_files){
  vcf_data <- fread(vcf, skip="#CHROM")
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
  
  af_list[[basename(vcf)]] <- afs
  pos_union <- union(pos_union, names(afs))
}

pos_union <- sort(as.numeric(pos_union))

# Build AF Matrix 

af_matrix <- sapply(af_list, function(af_vec){
  af_vec[as.character(pos_union)]
})
af_matrix <- t(af_matrix)  # Rows = VCFs, Columns = Variants

# MAF Filtering 

maf_vector <- apply(af_matrix, 2, function(af){
  af[is.na(af)] <- 0
  return(min(mean(af), 1 - mean(af)))
})

cat("Variants before filtering:", ncol(af_matrix), "\n")
af_matrix <- af_matrix[, maf_vector > min_maf_threshold]
cat("Variants after MAF filtering:", ncol(af_matrix), "\n")

af_matrix[is.na(af_matrix)] <- 0

#Run the UMAP

set.seed(42)
umap_result <- umap(af_matrix,
                    n_neighbors=n_neighbors,
                    min_dist=0.1,
                    metric="euclidean")

umap_df <- as.data.frame(umap_result)
umap_df$Sample <- rownames(af_matrix)

# Plot the UMAP

p <- ggplot(umap_df, aes(x=V1, y=V2, label=Sample)) +
  geom_point(size=3, color="steelblue") +
  geom_text(size=3, vjust=-0.7) +
  theme_minimal() +
  labs(title="VCF Sample Relatedness (UMAP)",
       subtitle=paste("n_neighbors =", n_neighbors, ", min MAF =", min_maf_threshold),
       x="UMAP-1", y="UMAP-2") +
  theme(plot.title=element_text(hjust=0.5, face="bold"))

print(p)

# Export the plot
ggsave("Desktop/Simulations/UMAP_Plot.png", p, width=6, height=5)