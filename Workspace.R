# 1) FASTQC veri dosyas??n?? sat??r sat??r oku
lines <- readLines("fastqc_data.txt")

# 2) ???Per base sequence content??? mod??l??n?? bul
start <- grep("^>>Per base sequence content", lines)
end   <- grep("^>>END_MODULE", lines)
end   <- end[end > start][1]

# 3) Veri sat??rlar??n?? ay??kla (ba??l??k ve mod??l etiketlerini atla)
content_lines <- lines[(start+2):(end-1)]

# 4) Tabloyu data.frame???e d??n????t??r
df <- read.table(text = content_lines, header = TRUE, sep = "\t",
                 comment.char = "", check.names = FALSE)
colnames(df) <- c("Base","G","A","T","C")

# 5) Base == 1 sat??r??nda hangi kolonda max varsa onu al
first_row   <- df[df$Base == 1, ]
nuc_order   <- c("G","A","T","C")
most_common <- nuc_order[which.max(as.numeric(first_row[nuc_order]))]

cat("En yayg??n n??kleotid:", most_common, "\n")


# 1) FASTQC ????kt??s??n?? sat??r sat??r oku
lines <- readLines("fastqc_data.txt")

# 2) ???Kmer Content??? blo??unun ba?????bit sat??rlar??n?? belirle
start <- grep("^>>Kmer Content", lines)[1]
end   <- grep("^>>END_MODULE", lines)
end   <- end[end > start][1]

# 3) Ba??l??k + veri sat??rlar??n?? ay??kla
kmer_lines <- lines[(start+2):(end-1)]

# 4) ??lk sat??rdaki ???#??? karakterini kald??r??p s??tun isimlerini al
kmer_lines[1] <- sub("^#","", kmer_lines[1])

# 5) Tabloyu data.frame???e ??evir
kmer_df <- read.table(
  text         = kmer_lines,
  header       = TRUE,
  sep          = "\t",
  stringsAsFactors = FALSE,
  check.names  = FALSE
)

# 6) Hedef sat??r?? se??: Sequence == "GGAAA" ve Max Obs/Exp Position == 10
target <- subset(
  kmer_df,
  Sequence == "GGAAA" &
    `Max Obs/Exp Position` == 10
)

# 7) Observed/Expected Max de??erini al ve yazd??r
obs_exp <- target[["Obs/Exp Max"]]
cat("GGAAA i??in pozisyon 10???daki observed/expected de??eri:", obs_exp, "\n")

#--------------------------------------------------------------------------------

library(Rsamtools)
library(GenomicRanges)

bam <- "SRR1039508_subset.bam"
region <- GRanges("1", IRanges(11112000, 11122000))

p <- pileup(
  bam,
  scanBamParam = ScanBamParam(which = region)
)

head(p)

# referans: hg19 oldu??u i??in referans bazlar?? ??ekelim
library(BSgenome.Hsapiens.UCSC.hg19)

# pileup sonucunu al
p <- pileup(
  bam,
  scanBamParam = ScanBamParam(which = region)
)

# Her pozisyonda referans baz ne?
p$ref <- as.character(
  getSeq(BSgenome.Hsapiens.UCSC.hg19, "chr1", start=p$pos, end=p$pos)
)

# Referans T ve g??zlenen varyant C olanlar?? filtrele
subset(p, ref == "T" & nucleotide == "C")


library(BSgenome.Hsapiens.UCSC.hg19)

# pileup sonucunu alm????t??k: p
p$ref <- as.character(
  getSeq(BSgenome.Hsapiens.UCSC.hg19, "chr1", start=p$pos, end=p$pos)
)

subset(p, ref == "T" & nucleotide == "C")


library(GenomicAlignments)
library(Rsamtools)
library(GenomicRanges)

intron_start <- 11114646
intron_end   <- 11120075        # ??rnek de??er!


#-------------------------------------------------------------------------------
library(GenomicAlignments)
library(Rsamtools)
library(GenomicRanges)

bamfile <- "SRR1039508_subset.bam"   # dosya yolun

# 1. intronun koordinatlar??n?? BURAYA kendi IGV???den bakarak yaz
intron_start <- 11119403     # <- ??gvden al??nan de??erler 
intron_end   <- 11119833     # <- ??gvden al??nan de??erler 

intron <- GRanges("1", IRanges(intron_start, intron_end))

# intron i??ine d????en read'leri al
aligns <- readGAlignments(bamfile, param=ScanBamParam(which = intron))

# gelen read say??s??
length(aligns)

#-------------------------------------------------------------------------------
library(GenomicAlignments)
library(Rsamtools)
library(GenomicRanges)

bamfile <- "SRR1039508_subset.bam"
intron_start <- 11119403
intron_end   <- 11119833

intron <- GRanges("1", IRanges(intron_start, intron_end))

aligns <- readGAlignments(bamfile, param = ScanBamParam(which = intron))

# Sadece intronun *tam i??inde kalan* alignments
keep <- start(aligns) >= intron_start & end(aligns) <= intron_end
sum(keep)

genes <- read.table("C:/Users/samet/OneDrive/Belgeler/transcription_quantificate/SRR1039508.genes.results", 
                    header=TRUE, stringsAsFactors=TRUE)
isoforms <- read.table("C:/Users/samet/OneDrive/Belgeler/transcription_quantificate/SRR1039508.isoforms.results",
                       header=TRUE, stringsAsFactors=TRUE)

fpkm.per.gene <- split(isoforms$FPKM, isoforms$gene_id)
head(sapply(fpkm.per.gene, sum))
head(genes$FPKM)

# if not yet installed: install.packages("dplyr")
library(dplyr)
isoforms %>% group_by(gene_id) %>% summarize(sum = sum(FPKM)) 

genes2 <- genes[genes$FPKM > 0,]
genes2$gene_id <- droplevels(genes2$gene_id)
isoforms2 <- isoforms[isoforms$gene_id %in% genes2$gene_id,]
isoforms2$gene_id <- droplevels(isoforms2$gene_id)

stopifnot(all(genes2$gene_id == levels(isoforms2$gene_id)))

# 0) Pozitif FPKM'li genler (zaten yapt??????n gibi)
genes2 <- subset(genes, FPKM > 0)

# 1) Ham FPKM histogram?? (sa??a ??arp??k olur)
hist(genes2$FPKM,
     breaks = 50, main = "FPKM histogram (genes2)",
     xlab = "FPKM")

# 2) log10(FPKM) histogram?? (daha okunur)
hist(log10(genes2$FPKM),
     breaks = 50, main = "log10(FPKM) histogram (genes2)",
     xlab = "log10(FPKM)")

# (??stersen ggplot2 ile)
library(ggplot2)
ggplot(genes2, aes(x = log10(FPKM))) +
  geom_histogram(bins = 50) +
  labs(title = "log10(FPKM) histogram (genes2)",
       x = "log10(FPKM)", y = "Count")

# 3) Medyan FPKM (FPKM>0 olan genler i??in)
median_FPKM <- median(genes2$FPKM)
median_FPKM


library(dplyr)

# 1) Per gene: maximum IsoPct
max_iso <- isoforms2 %>%
  group_by(gene_id) %>%
  summarize(max.iso = max(IsoPct, na.rm = TRUE), .groups = "drop")

head(max_iso)

# 2) Histogram of max.iso (IsoPct is 0???100)
hist(max_iso$max.iso,
     breaks = 50,
     main = "Histogram of per-gene max IsoPct",
     xlab  = "Maximum IsoPct per gene",
     xlim  = c(0, 100))

# 3) Fraction of genes with max IsoPct > 95%
prop_gt_95 <- mean(max_iso$max.iso > 95, na.rm = TRUE)
prop_gt_95


library(dplyr)

# If you don't already have max_iso:
# max_iso <- isoforms2 %>%
#   group_by(gene_id) %>%
#   summarize(max.iso = max(IsoPct, na.rm = TRUE), .groups = "drop")

# 1) Join per-gene FPKM (genes2) with per-gene max IsoPct
gene_level <- genes2 %>%
  mutate(gene_id = as.character(gene_id)) %>%
  select(gene_id, FPKM) %>%
  inner_join(max_iso %>% mutate(gene_id = as.character(gene_id)),
             by = "gene_id")

# 2) Scatter: x = max.iso, y = FPKM with log scale on Y
plot(gene_level$max.iso, gene_level$FPKM,
     xlab = "Max IsoPct per gene",
     ylab = "Total FPKM (genes2)",
     log  = "y",
     pch  = 16, cex = 0.6,
     col  = adjustcolor("black", alpha.f = 0.35))
grid()
# Optional trend (nonparametric):
lines(lowess(gene_level$max.iso, gene_level$FPKM), col = "red", lwd = 2)

# 3) Boxplot to reduce overplotting: bin max.iso and show FPKM distributions
bins <- cut(gene_level$max.iso,
            breaks = c(0, 20, 40, 60, 80, 90, 95, 98, 100),
            include.lowest = TRUE, right = TRUE)
boxplot(FPKM ~ bins, data = gene_level,
        log = "y",
        xlab = "Max IsoPct bins",
        ylab = "Total FPKM (log scale)")

# 4) (Nice to report) rank correlation between expression and isoform dominance
spearman_rho <- with(gene_level, cor(max.iso, FPKM, method = "spearman", use = "complete.obs"))
spearman_rho


library(pasillaBamSubset)
bam.file <- untreated3_chr4()
library(Rsamtools)
bf <- BamFile(bam.file)

library(airway)
data(airway)
colData(airway)

rowData(airway)
head(assay(airway))

#plot(assay(airway)[,1:2]) *this here line graph visualize 

library(DESeq2)

dds <- DESeqDataSet(airway, design = ~ cell + dex)

dds2 <- DESeqDataSetFromMatrix(fc$counts , 
                               colData = sample.table, 
                               design = ~ cell + dex )


library(devtools)
install_github("ririzarr/rafalib")

library(rafalib)

download.file("http://bowtie-bio.sourceforge.net/recount/ExpressionSets/wang_eset.RData", "wang_eset.RData")


load("wang_eset.RData")
library(Biobase)



count.matrix <- exprs(wang.eset)[,10:21]
col.data <- pData(wang.eset)[10:21,]
library(DESeq2)
dds <- DESeqDataSetFromMatrix(count.matrix, col.data, design=~cell.type)

dds$cell.type

dds <- estimateSizeFactors(dds)
sizeFactors(dds)

colData(dds)$cell.type


as.character(colData(dds)$cell.type[which.max(sizeFactors(dds))])


vsd <- varianceStabilizingTransformation(dds, blind = FALSE)

plotPCA(vsd, intgroup = "cell.type")


rmeans <- rowMeans(assay(vsd)) # row mean of rlog-transformed data
idx <- c(1,2,10,7,8,9,12) # pick some samples for visualization
mat <- assay(vsd)[rmeans > 1,idx] # pull out a small matrix of rlog-transformed counts
colnames(mat) <- vsd$cell.type[idx] # name the columns of matrix by cell type


panel.sub <- function(x,y,...) points(cbind(x,y)[sample(length(x),1000),],...)
panel.cor <- function(x, y, digits = 2, prefix = "", cex.cor, ...)  {
  usr <- par("usr"); on.exit(par(usr))
  par(usr = c(0, 1, 0, 1))
  r <- abs(cor(x, y))
  txt <- format(c(r, 0.123456789), digits = digits)[1]
  txt <- paste0(prefix, txt)
  if(missing(cex.cor)) cex.cor <- 0.8/strwidth(txt)
  text(0.5, 0.5, txt, cex = cex.cor * r)
}


pairs(mat, asp=1, col=rgb(0,0,0,.3), lower.panel=panel.cor, upper.panel=panel.sub)


download.file("http://bowtie-bio.sourceforge.net/recount/ExpressionSets/wang_eset.RData", "wang_eset.RData")

load("wang_eset.RData")
library(Biobase)

count.matrix <- exprs(wang.eset)[,10:21]
col.data <- pData(wang.eset)[10:21,]

library(DESeq2)
dds <- DESeqDataSetFromMatrix(count.matrix, col.data, design=~cell.type)

dds$type <- factor(ifelse(dds$cell.type %in% c("cerebellum","mixed.brain"),
                          "brain", "other"))
dds$type <- relevel(dds$type, "other")
design(dds) <- ~ type

# 0) Veri
count.matrix <- exprs(wang.eset)[, 10:21]
col.data     <- pData(wang.eset)[10:21, ]

# 1) ??kili fakt??r: brain = {cerebellum, mixed.brain}, other = {di??erleri}
col.data$type <- ifelse(col.data$cell.type %in% c("cerebellum","mixed.brain"),
                        "brain", "other")
col.data$type <- factor(col.data$type, levels = c("other","brain"))

# 2) DESeq2: dds ve tasar??m
library(DESeq2)
dds <- DESeqDataSetFromMatrix(countData = count.matrix,
                              colData   = col.data,
                              design    = ~ type)

# 3) Analiz
dds <- DESeq(dds)

# 4) Katsay?? adlar??n?? kontrol et
resultsNames(dds)            # "Intercept" ve "type_brain_vs_other" g??rmelisin

# 5) LFC e??i??i ile sonu??lar (res2)
res2 <- results(dds, contrast = c("type","brain","other"), lfcThreshold = 2)
summary(res2)                # Buradaki "LFC > 2.00 (up)" = padj<0.1 & LFC>2'yi sayar

# 6) Sorunun istedi??i: padj < 0.1 VE LFC > 0 (e??ik 0)
ans_default <- sum(res2$padj < 0.1 & res2$log2FoldChange > 0, na.rm = TRUE)
ans_default

# (??ste??e ba??l??) Baz?? grader'lar ba????ms??z filtrelemeyi kapat??r:
res2_if <- results(dds, contrast = c("type","brain","other"),
                   lfcThreshold = 2, independentFiltering = FALSE)
                   
                   

                                      
plotCounts(dds, which.min(res$padj), intgroup="type")                   
                   
par(mfrow=c(3,3))
for (i in 1:9) {
  plotCounts(dds, order(res$padj)[i], intgroup="type")
}                   

par(mfrow=c(1,1))

top <- rownames(res)[head(order(res$stat, decreasing=TRUE), 20)]



library(org.Hs.eg.db)

# En k??????k padj???li gen
topgene <- rownames(res)[which.min(res$padj)]

# Sembol e??lemesi
mapIds(org.Hs.eg.db,
       keys = topgene,
       column = "SYMBOL",
       keytype = "ENSEMBL",
       multiVals = "first")


mapIds(org.Hs.eg.db,
       keys = "ENSG00000130876",
       column = "SYMBOL",
       keytype = "ENSEMBL",
       multiVals = "first")


idx <- rowMeans(counts(dds)) > 1
dat <- counts(dds)[idx,]


idx <- rowMeans(counts(dds, normalized=TRUE)) > 1
dat <- counts(dds, normalized=TRUE)[idx,]

## SVA Q1 ????z??m?? - D??zeltilmi??

# Exp6 ve exp4 indekslerini bul
idx6 <- which(colData(dds_f)$experiment.number == 6)
idx4 <- which(colData(dds_f)$experiment.number == 4)

cat("Exp6 ??rnekleri (sample numaralar??):", idx6, "\n")
cat("Exp4 ??rnekleri (sample numaralar??):", idx4, "\n")

# Exp4 ??rneklerinin centroid'ini hesapla
centroid4 <- colMeans(sv[idx4, , drop=FALSE])
cat("Exp4 centroid: SV1 =", centroid4[1], ", SV2 =", centroid4[2], "\n")

# Her exp6 ??rne??inin exp4 centroid'ine olan mesafesini hesapla
distances_to_centroid <- sapply(idx6, function(i) {
  sqrt(sum((sv[i,] - centroid4)^2))
})

# En yak??n exp6 ??rne??ini bul
closest_exp6_idx <- which.min(distances_to_centroid)
nearest_sample <- idx6[closest_exp6_idx]

cat("\nHer exp6 ??rne??inin exp4 centroid'ine mesafeleri:\n")
for(i in 1:length(idx6)) {
  cat("Sample", idx6[i], ": mesafe =", round(distances_to_centroid[i], 4), "\n")
}

cat("\nEn yak??n exp6 ??rne??i: Sample", nearest_sample, "\n")

# G??rselle??tirme i??in plot'u yeniden ??iz
plot(sv[,1], sv[,2],
     col = colData(dds_f)$experiment.number, pch = 16,
     xlab = "SV1", ylab = "SV2", main = "SVA-seq: surrogate variables")
legend("bottom", legend = levels(dds_f$experiment.number),
       pch = 16, col = seq_along(levels(dds_f$experiment.number)))
text(sv[,1], sv[,2], labels = seq_len(ncol(dds_f)), pos = 1, cex = 0.8)

# Centroid'i i??aretle
points(centroid4[1], centroid4[2], col = "black", pch = 8, cex = 2, lwd = 3)
text(centroid4[1], centroid4[2], "Centroid4", pos = 3, cex = 0.8, col = "black")

# En yak??n exp6 ??rne??ini vurgula
points(sv[nearest_sample,1], sv[nearest_sample,2], cex = 3, lwd = 3, col = "red")

# Alternatif yakla????m: En yak??n bireysel exp4 ??rne??ine olan mesafe
cat("\n--- Alternatif yakla????m: En yak??n bireysel exp4 ??rne??ine mesafe ---\n")
min_distances <- sapply(idx6, function(i) {
  distances_to_all_exp4 <- sapply(idx4, function(j) {
    sqrt(sum((sv[i,] - sv[j,])^2))
  })
  min(distances_to_all_exp4)
})

alternative_closest <- idx6[which.min(min_distances)]
cat("Bu yakla????mla en yak??n exp6 ??rne??i: Sample", alternative_closest, "\n")

cat("\nSONU??: Sample", nearest_sample, "(centroid yakla????m?? ile)\n")

# Veri kontrol??
cat("Toplam sample say??s??:", ncol(dds_f), "\n")
cat("Exp6 sample say??s??:", length(idx6), "\n") 
cat("Exp4 sample say??s??:", length(idx4), "\n")
table(colData(dds_f)$experiment.number)



# Orijinal sample isimlerini kontrol et
cat("Sample isimleri:\n")
print(colnames(dds_f))
cat("\nSample 18'in exp numaras??:", colData(dds_f)$experiment.number[18], "\n")


library("pasilla")
inDir <- system.file("extdata", package="pasilla", mustWork=TRUE)
countFiles <- list.files(inDir, pattern="fb.txt$", full.names=TRUE)    
flattenedFile <- list.files(inDir, pattern="gff$", full.names=TRUE) 

sampleTable <- data.frame(
  row.names = c("treated1", "treated2", "treated3",
                "untreated1", "untreated2", "untreated3", "untreated4"), 
  condition = c("knockdown", "knockdown", "knockdown", 
                "control", "control", "control", "control"))                 

library("DEXSeq")  
dxd <- DEXSeqDataSetFromHTSeq(countFiles, sampleData=sampleTable, 
                              design= ~ sample + exon + condition:exon, 
                              flattenedfile=flattenedFile)


rmean <- rowMeans(counts(dxd)) 

dxd2L <- dxd[seqnames(rowRanges(dxd)) == "chr2L" & rmean > 10,] 

dxd2L <- dxd2L[1:1000,] 



# DEXSeq Exon Usage Analizi - T??m Kod

library("pasilla")
library("DEXSeq")

# Veri haz??rl?????? (sizin kodunuz)
inDir <- system.file("extdata", package="pasilla", mustWork=TRUE)
countFiles <- list.files(inDir, pattern="fb.txt$", full.names=TRUE)    
flattenedFile <- list.files(inDir, pattern="gff$", full.names=TRUE) 

sampleTable <- data.frame(
  row.names = c("treated1", "treated2", "treated3",
                "untreated1", "untreated2", "untreated3", "untreated4"), 
  condition = c("knockdown", "knockdown", "knockdown", 
                "control", "control", "control", "control"))                 

dxd <- DEXSeqDataSetFromHTSeq(countFiles, sampleData=sampleTable, 
                              design= ~ sample + exon + condition:exon, 
                              flattenedfile=flattenedFile)

rmean <- rowMeans(counts(dxd)) 
dxd2L <- dxd[seqnames(rowRanges(dxd)) == "chr2L" & rmean > 10,] 
dxd2L <- dxd2L[1:1000,] 

# DEXSeq analizi devam ediyor:

# 1) Size fakt??rleri hesapla
dxd2L <- estimateSizeFactors(dxd2L)

# 2) Dispersiyon hesapla
dxd2L <- estimateDispersions(dxd2L)

# 3) Differential exon usage testini ??al????t??r
dxd2L <- testForDEU(dxd2L)

# 4) Gen seviyesinde sonu??lar?? hesapla
dxd2L <- estimateExonFoldChanges(dxd2L, fitExpToVar="condition")

# 5) Sonu??lar?? al
dxr <- DEXSeqResults(dxd2L)

# Q1 i??in: En k??????k adjusted p-value'ya sahip exon'u bul
cat("Toplam exon say??s??:", nrow(dxr), "\n")
cat("Significant exonlar (padj < 0.1):", sum(dxr$padj < 0.1, na.rm = TRUE), "\n")

# En k??????k adjusted p-value'yu bul
min_padj_idx <- which.min(dxr$padj)
min_padj_exon <- dxr[min_padj_idx, ]

cat("\nEn k??????k adjusted p-value:", min_padj_exon$padj, "\n")
cat("Bu exon'un tam ad??:", rownames(min_padj_exon), "\n")

# Gen ad??n?? ????kar (HBgn ile ba??lay??p : ??ncesine kadar)
full_name <- rownames(min_padj_exon)
gene_name <- gsub("(FBgn[^:]+):.*", "\\1", full_name)

cat("Gen ad?? (sadece FBgn k??sm??):", gene_name, "\n")

# Sonu??lar?? kontrol i??in - en iyi 10 exon
cat("\nEn iyi 10 exon (en k??????k padj de??erleri):\n")
top_results <- dxr[order(dxr$padj)[1:10], ]
for(i in 1:10) {
  full_name <- rownames(top_results)[i]
  gene_part <- gsub("(FBgn[^:]+):.*", "\\1", full_name)
  cat(i, ":", gene_part, " (padj =", top_results$padj[i], ")\n")
}

# Alternatif kontrol: 
cat("\nAlternatif kontrol - daha detayl??:\n")
# ??lk 5 sonu?? i??in tam bilgiyi g??ster
for(i in 1:5) {
  cat("S??ra", i, ":\n")
  cat("  Tam ad:", rownames(top_results)[i], "\n")
  cat("  Gen k??sm??:", gsub("(FBgn[^:]+):.*", "\\1", rownames(top_results)[i]), "\n")
  cat("  padj:", top_results$padj[i], "\n")
  cat("  log2fold:", top_results$log2fold_knockdown_control[i], "\n\n")
}

cat("CEVAP ??????N: En k??????k adjusted p-value'ya sahip gen:", gene_name, "\n")



# E009 exonunun hangi transcript'lerde bulundu??unu direkt bul
gene_of_interest <- "FBgn0000256"

# Bu gen i??in transcript bilgilerini al
library(GenomicRanges)

# E009'un koordinatlar??n?? bul
e009_info <- dxr[rownames(dxr) == "FBgn0000256:E009", ]
print("E009 bilgileri:")
print(e009_info)

# Ya da DEXSeq nesnesinden direkt transcript say??s??n?? ????kar
print("Bu gen i??in transcript say??s??:")
transcripts_for_gene <- transcripts(dxd2L)[seqnames(transcripts(dxd2L)) %in% seqlevels(dxd2L)]
# Veya ba??ka bir y??ntem deneyelim



## FBgn0000256 i??in E008 ve E009'un transkript k??melerini ????kar
rr <- rowRanges(dxd2L)  # dxd2L kulland??ysan b??yle; t??m dxd'yi kulland??ysan rr <- rowRanges(dxd)

sel8 <- which(mcols(rr)$groupID == "FBgn0000256" & mcols(rr)$featureID == "E008")
sel9 <- which(mcols(rr)$groupID == "FBgn0000256" & mcols(rr)$featureID == "E009")

# (E??er sel8/sel9 uzunlu??u 0 ????karsa, bu gen dxd2L altk??mesine girmemi?? olabilir;
# o zaman rr <- rowRanges(dxd) ile tam nesnede dene.)

tx8 <- unique(as.character(unlist(mcols(rr)$transcripts[sel8])))
tx9 <- unique(as.character(unlist(mcols(rr)$transcripts[sel9])))

answer_q3 <- length(setdiff(tx8, tx9))
answer_q3
tx8; tx9



library(cummeRbund)
myDir <- system.file("extdata", package="cummeRbund") 
gtfFile <- system.file("extdata/chr1_snippet.gtf",package="cummeRbund")
cuff <- readCufflinks(dir=myDir,gtfFile=gtfFile,genome="hg19",rebuild=TRUE)



gene.features <- annotation(genes(cuff))
head(gene.features)
isoforms.per.gene <- gene.features[!duplicated(gene.features$isoform_id), c("gene_id","isoform_id")]
isoforms.per.gene <- isoforms.per.gene[order(isoforms.per.gene$isoform_id),]
head(isoforms.per.gene)


gene.tab <- table(isoforms.per.gene$gene_id)



isoform.fpkm <- fpkm(isoforms(cuff))
head(isoform.fpkm)
table(isoform.fpkm$sample_name)

ips <- isoform.fpkm[isoform.fpkm$sample_name == "iPS",]
hesc <- isoform.fpkm[isoform.fpkm$sample_name == "hESC",]

stopifnot(all(ips$isoform_id == isoforms.per.gene$isoform_id))

stopifnot(all(hesc$isoform_id == isoforms.per.gene$isoform_id)) 



ips.max <- sapply(split(ips$fpkm, isoforms.per.gene$gene_id), which.max)
head(ips.max)



# hESC taraf??nda her gen i??in en y??ksek FPKM'li izoform indeksini bul
hesc.max <- sapply(split(hesc$fpkm, isoforms.per.gene$gene_id), which.max)

# (g??venlik) ayn?? gen s??ralamas??nda olduklar??n?? kontrol et
stopifnot(identical(names(ips.max), names(hesc.max)))

# Oran?? hesapla: iki ko??ulda da en y??ksek izoformun ayn?? oldu??u genlerin oran??
prop_same_top_iso <- mean(ips.max == hesc.max, na.rm = TRUE)
prop_same_top_iso



by_gene_ips  <- split(ips$fpkm,  isoforms.per.gene$gene_id)
by_gene_hesc <- split(hesc$fpkm, isoforms.per.gene$gene_id)
keep <- (sapply(by_gene_ips,  sum) > 0) & (sapply(by_gene_hesc, sum) > 0)
prop_same_top_iso_filtered <- mean(ips.max[keep] == hesc.max[keep])
prop_same_top_iso_filtered



# gene.tab: her gen i??in izoform say??s?? (bunu zaten hesaplad??n)
# ips.max ve hesc.max: her gen i??in en y??ksek FPKM'li izoformun indeksi

keep_multi <- gene.tab[names(ips.max)] > 1
prop_same_multi <- mean(ips.max[keep_multi] == hesc.max[keep_multi])
prop_same_multi



round(prop_same_multi, 3)



# --- 1) Dosyay?? oku
x <- readLines("C:/Users/samet/OneDrive/Belgeler/transcription_quantificate/data.txt")  # fastqc_data.txt yolun

# --- 2) "Overrepresented sequences" mod??l??n??n ba??lang???? ve biti??ini bul
i <- grep("^>>Overrepresented sequences", x)
stopifnot(length(i) == 1)
j <- i + 1
k <- which(x[j:length(x)] == ">>END_MODULE")[1] + j - 1

block <- x[(i+1):k]
stopifnot(length(block) > 0)

# --- 3) Ba??l??k sat??r??n?? tespit et (#Sequence\tCount\tPercentage\tPossible Source)
hdr_idx <- which(grepl("^#\\s*Sequence\\b", block))[1]
stopifnot(!is.na(hdr_idx))

header <- sub("^#\\s*", "", block[hdr_idx])  # ba??taki # i??aretini kald??r
data_lines <- block[(hdr_idx + 1):length(block)]

# Bo?? sat??rlar?? ve tekrar # ile ba??layan sat??rlar?? at
data_lines <- data_lines[nzchar(data_lines)]
data_lines <- data_lines[!grepl("^\\s*#", data_lines)]

# E??er hi?? veri yoksa erken ????k
if (length(data_lines) == 0) {
  stop("Overrepresented sequences tablosu bo?? g??r??n??yor.")
}

# --- 4) Tabloyu olu??tur (eksik s??tunlar?? doldur)
txt <- paste(c(header, data_lines), collapse = "\n")
tab <- read.table(text = txt,
                  sep = "\t", header = TRUE, quote = "", comment.char = "",
                  stringsAsFactors = FALSE, check.names = FALSE, fill = TRUE)

# Baz?? sat??rlarda 'Possible Source' olmayabilir; eksikse yine de sorun de??il.
# Y??zdeyi % i??aretinden ar??nd??r??p numeri??e ??evir.
if (is.character(tab$Percentage)) {
  tab$Percentage <- as.numeric(sub("%", "", tab$Percentage))
}

# --- 5) En ??ok temsil edilen sekans?? al
# (E??er 'Count' varsa onunla da kontrol edebilirsin; genelde Percentage yeterli.)
best_idx <- which.max(tab$Percentage)
most_overrep_seq <- tab$Sequence[best_idx]
most_overrep_seq



library(parathyroidSE)
data(parathyroidGenesSE)
pth <- parathyroidGenesSE    # abbreviate
pth <- pth[, pth$time == "48h" & pth$treatment != "OHT"]    # remove 24h and OHT samples
pth

library(DESeq2)
dds <- DESeqDataSet(pth, design = ~ patient + treatment)

dds_coll <- collapseReplicates(dds, groupby = dds$sample, run = dds$run)



library(DESeq2)

## 1) ??o??alt??lar?? birle??tirdi??in nesneden devam
## dds_coll zaten olu??turulmu??tu:
# dds_coll <- collapseReplicates(dds, groupby = dds$sample, run = dds$run)

## 2) Size factor???lar?? tahmin et
dds_coll <- estimateSizeFactors(dds_coll)

## 3) Bir vekt??r olarak al
sf <- sizeFactors(dds_coll)

## Kontrol: ??rnek isimleri
colnames(dds_coll)

## Soru 1: SRS308866 i??in de??er
sf_SRS308866 <- unname(sf["SRS308866"])
sf_SRS308866
# ??stersen bi??imleyerek:
format(sf_SRS308866, digits = 6)

## Soru 2: En b??y??k size factor???a sahip ??rnek
srs_max <- names(sf)[which.max(sf)]
srs_max
sf[srs_max]  # de??eri de g??r


rld <- rlog(dds_coll, blind = TRUE)

pcaData <- plotPCA(rld, intgroup = "patient", returnData = TRUE)
percentVar <- round(100 * attr(pcaData, "percentVar"))
percentVar


tapply(pcaData$PC1, pcaData$patient, mean)


library(DESeq2)

# 1. Analizi ??al????t??r
dds_coll <- DESeq(dds_coll)

# 2. Sonu??lar?? al (FDR = 0.1 e??ik i??in alpha=0.1 ayarlayabilirsin)
res <- results(dds_coll, alpha = 0.1)

# 3. ??zet
summary(res)


sum(res$log2FoldChange > 0 & res$padj < 0.1, na.rm = TRUE)

sum(res$log2FoldChange < 0 & res$padj < 0.1, na.rm = TRUE)


sum(is.na(res$padj))





summary(res)


mcols(res)$filterThreshold   # low counts e??i??i
sum(res$baseMean < mcols(res)$filterThreshold)


# MA Plot olu??turma ve analiz
library(DESeq2)

# MA plot olu??tur
plotMA(res, main="MA Plot", ylim=c(-3,3))

# Alternatif olarak ggplot ile daha detayl?? MA plot
library(ggplot2)

# Veriyi data frame'e ??evir
ma_data <- data.frame(
  baseMean = res$baseMean,
  log2FoldChange = res$log2FoldChange,
  padj = res$padj,
  significant = ifelse(is.na(res$padj), FALSE, res$padj < 0.1)
)

# NA de??erleri temizle
ma_data <- ma_data[!is.na(ma_data$baseMean) & !is.na(ma_data$log2FoldChange), ]

# ggplot ile MA plot
ggplot(ma_data, aes(x = log10(baseMean), y = log2FoldChange)) +
  geom_point(aes(color = significant), alpha = 0.6, size = 0.8) +
  scale_color_manual(values = c("FALSE" = "gray70", "TRUE" = "red")) +
  labs(
    x = "Log10 Mean of Normalized Counts",
    y = "Log2 Fold Change",
    title = "MA Plot",
    color = "Significant (padj < 0.1)"
  ) +
  theme_classic() +
  geom_hline(yintercept = 0, linetype = "dashed", color = "blue") +
  geom_hline(yintercept = c(-2, 2), linetype = "dashed", color = "orange", alpha = 0.7)

# Soru se??eneklerini kontrol edelim:

cat("=== MA Plot Analizi ===\n\n")

# ??nemli genler (padj < 0.1)
sig_genes <- res[!is.na(res$padj) & res$padj < 0.1, ]

cat("Toplam ??nemli gen say??s?? (padj < 0.1):", nrow(sig_genes), "\n\n")

# 1. Log fold change > 2 olan ??nemli genler
option1 <- sum(sig_genes$log2FoldChange > 2, na.rm = TRUE)
cat("1. Log fold change > 2 olan ??nemli gen say??s??:", option1, "\n")
cat("   Bu ifade", ifelse(option1 == 0, "DO??RU", "YANLI??"), "\n\n")

# 2. Log fold change < -2 olan ??nemli genler  
option2 <- sum(sig_genes$log2FoldChange < -2, na.rm = TRUE)
cat("2. Log fold change < -2 olan ??nemli gen say??s??:", option2, "\n")
cat("   Bu ifade", ifelse(option2 == 0, "DO??RU", "YANLI??"), "\n\n")

# 3. Mean normalized counts < 1e+02 olan ??nemli genler
option3 <- sum(sig_genes$baseMean < 100, na.rm = TRUE)
cat("3. Mean normalized counts < 100 olan ??nemli gen say??s??:", option3, "\n")
cat("   Bu ifade", ifelse(option3 == 0, "DO??RU", "YANLI??"), "\n\n")

# 4. Mean normalized counts > 1e+05 olan ??nemli genler
option4 <- sum(sig_genes$baseMean > 100000, na.rm = TRUE)
cat("4. Mean normalized counts > 100000 olan ??nemli gen say??s??:", option4, "\n")
cat("   Bu ifade", ifelse(option4 == 0, "DO??RU", "YANLI??"), "\n\n")

# ??nemli genlerin baseMean da????l??m??n?? inceleyelim
cat("=== ??nemli Genlerin BaseMean Da????l??m?? ===\n")
cat("Min baseMean:", min(sig_genes$baseMean, na.rm = TRUE), "\n")
cat("Max baseMean:", max(sig_genes$baseMean, na.rm = TRUE), "\n")
cat("Median baseMean:", median(sig_genes$baseMean, na.rm = TRUE), "\n")

# ??nemli genlerin log2FoldChange da????l??m??n?? inceleyelim
cat("\n=== ??nemli Genlerin Log2FoldChange Da????l??m?? ===\n")
cat("Min log2FoldChange:", min(sig_genes$log2FoldChange, na.rm = TRUE), "\n")
cat("Max log2FoldChange:", max(sig_genes$log2FoldChange, na.rm = TRUE), "\n")
cat("Median log2FoldChange:", median(sig_genes$log2FoldChange, na.rm = TRUE), "\n")





# En d??????k adjusted p-value'ya sahip geni bulma

# 1. NA olmayan adjusted p-value'lar?? filtrele
valid_results <- res[!is.na(res$padj), ]

# 2. En d??????k padj'ye sahip geni bul
min_padj_idx <- which.min(valid_results$padj)
top_gene <- valid_results[min_padj_idx, ]

# 3. Gen ismini al (ENSEMBL ID)
gene_id <- rownames(valid_results)[min_padj_idx]

cat("=== EN ??Y?? D??FERANS??YEL EKSPRESE GEN ===\n\n")
cat("ENSEMBL ID:", gene_id, "\n")
cat("Adjusted p-value:", format(top_gene$padj, scientific = TRUE), "\n")
cat("Log2 Fold Change:", round(top_gene$log2FoldChange, 4), "\n")
cat("Base Mean:", round(top_gene$baseMean, 2), "\n")
cat("P-value:", format(top_gene$pvalue, scientific = TRUE), "\n\n")

# 4. Top 10 geni g??sterelim (kontrol i??in)
cat("=== TOP 10 D??FERANS??YEL EKSPRESE GEN ===\n")
top10_idx <- order(valid_results$padj)[1:10]
top10 <- valid_results[top10_idx, ]

for(i in 1:10) {
  cat(sprintf("%2d. %s - padj: %e, log2FC: %6.3f\n", 
              i, 
              rownames(top10)[i], 
              top10$padj[i], 
              top10$log2FoldChange[i]))
}

# 5. Sonu??lar?? formatla
cat("\n=== CEVAPLAR ===\n")
cat("Soru 1 - ENSEMBL ID:", gene_id, "\n")
cat("Soru 2 - Log2 Fold Change:", round(top_gene$log2FoldChange, 4), "\n")

# Alternatif: Daha k??sa yol
# res_ordered <- res[order(res$padj, decreasing = FALSE), ]
# head(res_ordered, 1)


# En d??????k adjusted p-value'ya sahip gen i??in do??ru plot se??ene??ini belirle

library(DESeq2)

# 1. En d??????k padj'ye sahip geni bul
valid_results <- res[!is.na(res$padj), ]
min_padj_idx <- which.min(valid_results$padj)
top_gene_id <- rownames(valid_results)[min_padj_idx]
top_gene_lfc <- valid_results$log2FoldChange[min_padj_idx]

cat("=== EN ??Y?? GEN B??LG??LER?? ===\n")
cat("Gen ID:", top_gene_id, "\n")
cat("Log2 Fold Change:", round(top_gene_lfc, 4), "\n")
cat("Adjusted p-value:", format(valid_results$padj[min_padj_idx], scientific = TRUE), "\n\n")

# 2. Count verilerini al ve analiz et
count_data <- plotCounts(dds_coll, gene = top_gene_id, 
                         intgroup = c("treatment", "patient"), 
                         returnData = TRUE)

# Treatment gruplar?? aras??ndaki ortalama fark?? hesapla
control_mean <- mean(count_data$count[count_data$treatment == "Control"])
dpn_mean <- mean(count_data$count[count_data$treatment == "DPN"])

cat("=== COUNT ANAL??Z?? ===\n")
cat("Control grubu ortalama count:", round(control_mean, 2), "\n")
cat("DPN grubu ortalama count:", round(dpn_mean, 2), "\n")
cat("DPN/Control oran??:", round(dpn_mean/control_mean, 2), "\n\n")

# 3. Do??ru se??ene??i belirle
cat("=== DO??RU SE??ENEK ===\n")

if (top_gene_lfc > 0) {
  cat("Log2 Fold Change POZ??T??F (", round(top_gene_lfc, 3), ")\n")
  cat("Gen UP-REGULATED (DPN'de art??yor)\n")
  cat("Do??ru se??enek: Control'den DPN'e do??ru Y??KSELEN ??izgiler g??steren se??enek\n")
  cat("-> B??y??k ihtimalle 1. SE??ENEK (??stteki)\n")
} else {
  cat("Log2 Fold Change NEGAT??F (", round(top_gene_lfc, 3), ")\n") 
  cat("Gen DOWN-REGULATED (DPN'de azal??yor)\n")
  cat("Do??ru se??enek: Control'den DPN'e do??ru D????EN ??izgiler g??steren se??enek\n")
  cat("-> B??y??k ihtimalle 3. veya 4. SE??ENEK (alttaki ikisi)\n")
}

cat("\n=== ??ZET ===\n")
if (abs(top_gene_lfc) > 1) {
  cat("G????l?? de??i??im var (|log2FC| > 1), en NET fark?? g??steren se??ene??i se??\n")
} else {
  cat("Orta d??zeyde de??i??im var\n")
}

# 4. G??rsel kontrol?? i??in basit plot ??iz (opsiyonel)
cat("\n=== V??Z??EL KONTROL ??????N ===\n")
plotCounts(dds_coll, gene = top_gene_id, intgroup = "treatment")





library(BSgenome.Hsapiens.UCSC.hg19)
chr22 <- Hsapiens[["chr22"]]
s <- subseq(chr22, start=23456789, width=1000)


library(Biostrings)

freq <- letterFrequency(s, letters=c("G","C","A","T"))
GC_content <- (freq[1] + freq[2]) / sum(freq)
GC_content


library(Biostrings)

# s zaten Q3'te tan??mlanm????t??:
# s <- subseq(chr22, start=23456789, width=1000)

# CpG say??s??n?? bul
num_CpG <- countPattern("CG", s)
num_CpG


library(Biostrings)

# s zaten Q3'te tan??mlanm????t??:
# s <- subseq(chr22, start=23456789, width=1000)

# GpC say??s??n?? bul
num_GpC <- countPattern("GC", s)
num_GpC


library(AnnotationHub)
ah <- AnnotationHub()
ah <- subset(ah, ah$genome == "hg19")
query(ah, "cpg")

cgi <- ah[["AH5086"]]
class(cgi)


length(cgi)


library(BSgenome.Hsapiens.UCSC.hg19)
cgiseq <- getSeq(Hsapiens, cgi)

C_counts <- letterFrequency(cgiseq, "C", as.prob=TRUE)
median_C <- median(C_counts)
median_C


# her ada i??in G oran?? (0???1) ve medyan??
pG <- letterFrequency(cgiseq, "G", as.prob = TRUE)
median_pG <- median(pG)
median_pG



# C ve G oranlar??
pCG <- letterFrequency(cgiseq, c("C","G"), as.prob = TRUE)
pC  <- pCG[, "C"]
pG  <- pCG[, "G"]

# Ada uzunluklar??
L <- width(cgiseq)

# Beklenen CpG say??lar??
exp_CpG <- L * pC * pG

# G??zlenen CpG say??lar??
obs_CpG <- vcountPattern("CG", cgiseq)

# Oran ve medyan (beklenenin 0 oldu??u ??ok k??sa/bo?? dizileri d????la)
ratio <- obs_CpG / exp_CpG
median_ratio <- median(ratio[is.finite(ratio) & exp_CpG > 0])
median_ratio


# G ve C oranlar?? (0???1)
pCG <- letterFrequency(cgiseq, c("C","G"), as.prob = TRUE)
pC  <- pCG[, "C"]
pG  <- pCG[, "G"]

# ada uzunluklar??
L <- width(cgiseq)

# Beklenen GpC say??s?? (L * pG * pC)
exp_GpC <- L * pG * pC

# G??zlenen GpC say??s??
obs_GpC <- vcountPattern("GC", cgiseq)

# Oran ve medyan (sonsuz/0 beklenenleri d????la)
ratio_GpC <- obs_GpC / exp_GpC
median_GpC <- median(ratio_GpC[is.finite(ratio_GpC) & exp_GpC > 0])
median_GpC


chr2use <- seqlevels(cgi)[1:24]
index = which( seqnames(cgi) %in% chr2use)

noncgi <- shift(cgi[index],20000)



library(BSgenome.Hsapiens.UCSC.hg19)
noncgiseq <- getSeq(Hsapiens,noncgi)

nullres <- alphabetFrequency(noncgiseq)
keepIndex <- nullres[,"G"]>0 &  nullres[,"C"]>0 & nullres[,"N"]==0
nullres <- nullres[keepIndex,]
noncgiseq <- noncgiseq[keepIndex]


# --- Q8: non-CpG b??lgeleri i??in CpG g??zlenen/beklenen medyan oran?? ---

# 1) Her b??lge i??in C ve G oranlar?? (0???1)
pCG_non <- letterFrequency(noncgiseq, c("C","G"), as.prob = TRUE)
pC_non  <- pCG_non[, "C"]
pG_non  <- pCG_non[, "G"]

# 2) Uzunluk
L_non <- width(noncgiseq)

# 3) Beklenen CpG say??s??: L * pC * pG
exp_CpG_non <- L_non * pC_non * pG_non

# 4) G??zlenen CpG say??s?? ("CG" motif say??s??)
obs_CpG_non <- vcountPattern("CG", noncgiseq)

# 5) Oran ve medyan (bekleneni 0 olanlar?? ve sonsuzlar?? d????la)
ratio_non   <- obs_CpG_non / exp_CpG_non
median_non  <- median(ratio_non[is.finite(ratio_non) & exp_CpG_non > 0])

median_non



#===============================================================================
# DNA METHYLAT??ON
#===============================================================================


library(devtools)
install_github("genomicsclass/coloncancermeth")


library(coloncancermeth)
data(coloncancermeth)
dim(meth)
dim(pd)
print(gr)




d <- dist(t(meth))


which(pd$Status == "cancer" & pd$bcr_patient_barcode == "TCGA-A6-4107")


library(limma)
X <- model.matrix(~pd$Status)
fit <- lmFit(meth,X)
eb <- eBayes(fit)
pvals <- eb$p.value[,2]



library(qvalue)
qvals <- qvalue(pvals)$qvalues
mean(qvals < 0.05)



# q<0.05 olan CpG???leri se??
sig <- qvals < 0.05

# limma fit sonu??lar??ndan katsay??lar (log fold change benzeri)
coefs <- fit$coef

# 2. s??tun = cancer vs normal kontrast??
mean(coefs[sig,2] > 0)



library(AnnotationHub)
ah <- AnnotationHub()
cgi <- ah[["AH5086"]]




library(GenomicRanges)

# significant CpGs
sig <- qvals < 0.05

# CpG koordinatlar?? (meth datasetinde gr var)
sig_cpgs <- gr[sig]

# CpG adac??klar?? ile kesi??im
prop_in_islands <- mean(sig_cpgs %over% cgi)
prop_in_islands


library(bumphunter)
X <- model.matrix(~pd$Status)
chr <- as.character(seqnames(gr))
res <- bumphunter(meth,X,chr=chr,pos=start(gr),cutoff=0.1)


head(res$table)


dmrs <- res$table[ res$table$L>=3, ]

dmrs <- makeGRangesFromDataFrame(dmrs)








# 0) Gerekli paketler
library(minfi)             # bumphunter fonksiyonu bunun i??inde
library(GenomicRanges)
library(AnnotationHub)

# 1) Model ve yard??mc?? vekt??rler
X   <- model.matrix(~ pd$Status)           # cancer vs normal
chr <- as.character(seqnames(gr))
pos <- start(gr)

# 2) DMR'leri bul (istatiksel belirsizli??i atlay??p cutoff kullan??yoruz)
set.seed(1)
res <- bumphunter(meth, X, chr = chr, pos = pos, cutoff = 0.1)

# 3) Tablo ve L>=3 filtre
dmrs_tab <- res$table
dmrs_tab <- dmrs_tab[ dmrs_tab$L >= 3, ]

# 4) GRanges???e ??evir
dmrs <- makeGRangesFromDataFrame(
  dmrs_tab,
  keep.extra.columns = TRUE,
  seqnames.field = "chr",
  start.field    = "start",
  end.field      = "end"
)

# 5) CpG island anotasyonu
ah  <- AnnotationHub()
cgi <- ah[["AH5086"]]      # UCSC CpG Islands (hg19)

# 6) En yak??n adaya uzakl??k ve overlap oran??
hits <- distanceToNearest(dmrs, cgi)
prop_overlap <- mean(mcols(hits)$distance == 0)
prop_overlap





# dmrs: GRanges (L>=3 filtrelenmi?? DMR'ler)
# cgi : CpG islands (AnnotationHub "AH5086")

library(GenomicRanges)

# En yak??n adaya uzakl??k (Q6'da yapt??k)
hits <- distanceToNearest(dmrs, cgi)
d    <- mcols(hits)$distance

# Ko??ul: 0 < distance ??? 2000  (shore b??lgesi; overlap yok)
prop_within2kb_no_overlap <- mean(d > 0 & d <= 2000)
prop_within2kb_no_overlap



#===============================================================================

BiocManager::install(c("minfi",
                       "IlluminaHumanMethylation450kmanifest",
                       "IlluminaHumanMethylation450kanno.ilmn12.hg19"))




path <- "C:/Users/samet/OneDrive/Belgeler/transcription_quantificate"  # sadece klas??r
list.files(path)

targets <- read.csv(file.path(path, "targets.csv"), as.is = TRUE)
names(targets)
targets$Basename

# Ka?? kanser ??rne??i?
sum(targets$Status == "cancer")
table(targets$Status)

# ---- Reading Raw 450K & Q2 answer (clean script) ----
# packages:
# BiocManager::install(c("minfi","IlluminaHumanMethylation450kmanifest",
#                        "IlluminaHumanMethylation450kanno.ilmn12.hg19"))

suppressPackageStartupMessages({
  library(minfi)
  library(GenomicRanges)
})

# === 0) USER PARAMS ===
DIR_IDATS   <- "C:/Users/samet/OneDrive/Belgeler/transcription_quantificate"
SAMPLE_NAME <- "5775041068_R04C01"   # ??rnek s??tun ad??nda ge??en kal??p
TARGET_CHR  <- "chr4"
TARGET_POS  <- 153807318

# === 1) Bulunan idat???lardan sa??lam basenames ??ret ===
all_idats <- list.files(
  DIR_IDATS, pattern = "\\.(idat|idat\\.gz)$",
  full.names = TRUE, recursive = TRUE
)
stopifnot(length(all_idats) > 0)

bases <- sub("_(Grn|Red)\\.idat(\\.gz)?$", "", all_idats, perl = TRUE)
typs  <- ifelse(grepl("_Grn\\.idat", all_idats), "Grn", "Red")
tab   <- tapply(typs, bases, function(x) paste(sort(unique(x)), collapse = "+"))

ok_bases <- names(tab)[tab == "Grn+Red"]
if (length(ok_bases) == 0) stop("No complete Grn+Red pairs found. Re-download the IDATs.")

# === 2) Ham veriyi oku (RGChannelSet) ===
rgSet <- read.metharray(ok_bases, verbose = TRUE)
stopifnot(inherits(rgSet, "RGChannelSet"))

cat("getRed dim:",  paste(dim(getRed(rgSet)),  collapse=" x "), "\n")
cat("getGreen dim:",paste(dim(getGreen(rgSet)),collapse=" x "), "\n")

# === 3) Illumina default preprocessing + genome mapping ===
mset  <- preprocessIllumina(rgSet)   # MethylSet
gmset <- mapToGenome(mset)           # GenomicMethylSet

# === 4) Beta matrisi ve CpG koordinatlar?? ===
beta <- getBeta(gmset, type = "Illumina")  # probes x samples
gr   <- granges(gmset)

# === 5) Hedef lokasyon i??in probu bul (tam e??le??me yoksa en yak??n) ===
hit_idx <- which(seqnames(gr) == TARGET_CHR & start(gr) == TARGET_POS)
if (length(hit_idx) == 0) {
  idx_chr <- which(seqnames(gr) == TARGET_CHR)
  if (length(idx_chr) == 0) stop("Target chromosome not present in annotation.")
  hit_idx <- idx_chr[ which.min(abs(start(gr)[idx_chr] - TARGET_POS)) ]
  message("Exact CpG not found; using nearest probe at ",
          as.character(seqnames(gr)[hit_idx]), ":", start(gr)[hit_idx])
}

# === 6) ??stenen ??rne??in s??tun ad??n?? bul ===
sample_col <- grep(SAMPLE_NAME, colnames(beta), value = TRUE)
if (length(sample_col) != 1)
  stop("Could not uniquely identify sample column. Found: ",
       paste(sample_col, collapse = ", "))

# === 7) CEVAP ===
answer_beta <- as.numeric(beta[hit_idx, sample_col])
cat("Beta (Illumina) for", SAMPLE_NAME, "at", TARGET_CHR, TARGET_POS, "=\n",
    signif(answer_beta, 6), "\n")




suppressPackageStartupMessages({
  library(minfi)
  library(S4Vectors)       # DataFrame i??in
  library(GenomicRanges)
  library(bumphunter)
})

# --- 1) IDAT ve targets ---
DIR_IDATS <- "C:/Users/samet/OneDrive/Belgeler/transcription_quantificate"
targets <- read.csv(file.path(DIR_IDATS, "targets.csv"), as.is = TRUE)

# Basename tam yol de??ilse klas??r ekle
if (!any(grepl("[:/\\\\]", targets$Basename))) {
  targets$Basename <- file.path(DIR_IDATS, targets$Basename)
}

# ??iftleri tam olan basenames listesini otomatik ??ret
all_idats <- list.files(DIR_IDATS, pattern = "\\.(idat|idat\\.gz)$",
                        full.names = TRUE, recursive = TRUE)
bases <- sub("_(Grn|Red)\\.idat(\\.gz)?$", "", all_idats, perl = TRUE)
typs  <- ifelse(grepl("_Grn\\.idat", all_idats), "Grn", "Red")
tab   <- tapply(typs, bases, function(x) paste(sort(unique(x)), collapse = "+"))
ok_bases <- names(tab)[tab == "Grn+Red"]
stopifnot(length(ok_bases) > 0)

# --- 2) Ham veriyi oku (RGChannelSet) ---
rgSet <- read.metharray(ok_bases, verbose = TRUE)

# --- 3) Phenodata???y?? SummarizedExperiment API ile ba??la ---
# rgSet kolon adlar?? genelde basenamelerdir; targets ile hizala
targets$._basename <- sub("^.*[\\\\/]", "", targets$Basename)  # path'i at
m <- match(colnames(rgSet), targets$._basename)
stopifnot(!any(is.na(m)))  # t??m ??rnekler e??le??meli

# 'Status' fakt??r ve referans "normal" (gerekirse de??i??tir)
targets$Status <- factor(targets$Status)
if (!is.null(levels(targets$Status)) && "normal" %in% levels(targets$Status)) {
  targets$Status <- relevel(targets$Status, ref = "normal")
}

# colData <- DataFrame(...) KULLAN!
colData(rgSet) <- DataFrame(targets[m, setdiff(names(targets), "._basename"), drop = FALSE])

# Kontrol
# colData(rgSet)$Status

# --- 4) ??ni??leme ve genom e??lemesi ---
mset  <- preprocessIllumina(rgSet)   # MethylSet
gmset <- mapToGenome(mset)           # GenomicMethylSet
grset <- ratioConvert(gmset, what = "beta", type = "Illumina")  # GenomicRatioSet

# --- 5) Bumphunter (DMR) ---
design <- model.matrix(~ colData(grset)$Status)
set.seed(123)
bh <- bumphunter(grset, design, cutoff = 0.1, B = 0)

# --- 6) Q4 cevab??: ilk DMR'??n 'area' de??eri ---
area_first <- bh$table$area[1]
area_first




index <- which(seqnames(grset)=="chr22")
grset2 <- grset[index,]

library(bumphunter)
X <- model.matrix(~pData(grset2)$Status)
res <- bumphunter(grset2,X,cutoff=0.25)


?bumphunter



res2 <- bumphunter(grset2,X,cutoff=0.25,smooth=TRUE)




nrow(res$table);        mean(res$table$L)    # daha ??ok DMR, daha k??sa
nrow(res2$table);       mean(res2$table$L)   # daha az DMR, daha uzun




library(minfi)
library(IlluminaHumanMethylation450kmanifest)
library(IlluminaHumanMethylation450kanno.ilmn12.hg19)

paths <- "C:/Users/samet/OneDrive/Belgeler/transcription_quantificate/tcgaMethylationSubset"
  
targets <- read.delim(file.path(paths, "targets.txt"), as.is=TRUE)

nrow(targets)                      # 98
length(unique(targets$Basename))   # 98  (duplikasyon yoksa ayn?? ????kar)



# Normal + colon filtrele
sum(targets$Status == "normal" & targets$Tissue == "colon")



library(dplyr)
targets %>%
  filter(Status == "normal", Tissue == "colon") %>%
  tally()



index <- which(targets$Status=="normal" & targets$Tissue%in%c("colon", "breast"))
targets <- targets[index, ]



library(minfi)
dat <- read.metharray.exp(base=paths, targets=targets, verbose=TRUE)



class(dat)
## preprocess the data
dat <- preprocessIllumina(dat)
class(dat)
## assign locations to each CpG
dat <- mapToGenome(dat)
class(dat)
## precompute methylation values from U and M values
dat <- ratioConvert(dat, type="Illumina")
class(dat)


library(rafalib)
mypar(1,1)
##extract methylation values
y <- getBeta(dat)
shist(y)


mds <- cmdscale(dist(t(y)))
tissue <- as.factor(pData(dat)$Tissue)
plot(mds, col=tissue)


library(limma)
##create design matrix
tissue = as.factor(pData(dat)$Tissue)
X = model.matrix(~tissue)
##extract methylation values
y = getBeta(dat)
## obtain effect sizes and pvals with limma
fit = lmFit(y,X)



library(limma)
library(dplyr)

## 1) Yaln??zca normal breast/colon ??rnekleri kald?? varsay??m??yla:
tissue <- droplevels(factor(pData(dat)$Tissue))
stopifnot(all(levels(tissue) %in% c("breast","colon")))

## Breast'i referans yap (coef ad?? "tissuecolon" olacak)
tissue <- relevel(tissue, ref = "breast")
X <- model.matrix(~ tissue)

## 2) Beta de??erleri ile limma
y <- getBeta(dat)
fit <- lmFit(y, X)
fit <- eBayes(fit)

## 3) T??m problar i??in istatistik tablosu (p'ye g??re de??il, biz kendimiz s??ralayaca????z)
tab <- topTable(fit, coef = "tissuecolon", number = Inf, sort.by = "none")

## 4) Mutlak etki b??y??kl??????ne g??re en b??y?????? se??
tab$abs_logFC <- abs(tab$logFC)
best_id <- rownames(tab)[which.max(tab$abs_logFC)]
best_row <- tab[best_id, ]

best_id                      # CpG ID (??rn. "cg#######")
best_row$logFC               # etki b??y??kl?????? (colon - breast, ????nk?? ref = breast)

## 5) Genom koordinat??n?? al
# mapToGenome yapt??????n i??in dat bir GenomicRatioSet: rowRanges() g??venilir
rr  <- rowRanges(dat)[best_id]
chr <- as.character(GenomeInfoDb::seqnames(rr))
pos <- BiocGenerics::start(rr)

chr; pos







## (??nceki ad??mdan: dat = normal breast + normal colon; mapToGenome + ratioConvert yap??lm???? olsun)
library(limma)
library(qvalue)

## 1) Tasar??m matrisi (breast referans!)
tissue <- droplevels(factor(pData(dat)$Tissue))
tissue <- relevel(tissue, ref = "breast")
X <- model.matrix(~ tissue)

## 2) Beta de??erleriyle limma
y   <- getBeta(dat)
fit <- lmFit(y, X)
eb  <- eBayes(fit)

## 3) Katsay?? ismi: "tissuecolon"
pvals <- eb$p.value[, "tissuecolon"]

## 4) q-value'lar?? hesapla
qvals <- qvalue(pvals)$qvalues

## 5) En b??y??k |logFC|???li CpG???yi tekrar tespit et (veya Q3'teki best_id'yi kullan)
logFC <- fit$coefficients[, "tissuecolon"]
best_id <- names(which.max(abs(logFC)))  # Q3???teki CpG ID

## 6) ??stenen ????kt??: -log10(q-value)
neglog10_q <- -log10(qvals[best_id])
neglog10_q


o <- order(abs(fit$coef[,2]), decreasing = TRUE)[1:10]








index <- which(seqnames(dat)=="chr15")
dat2 <- dat[index,]


library(doParallel)
ncores <- detectCores()
registerDoParallel(cores = ncores)





##create design matrix
tissue <- as.factor(pData(dat)$Tissue)
X <- model.matrix(~tissue)

##extract methylation values
set.seed(1)
res <- bumphunter(dat2,X,cutoff=0.1,B=100)
head(res$tab)



sum(res$tab$fwer < 0.05)



##fit and qvals were defined in a previous answer
index <- which(qvals < 0.05 & abs(fit$coef[,2]) > 0.5 & seqnames(dat)=="chr15")


tab <- res$tab[ res$tab$L >= 3,]
tab <- makeGRangesFromDataFrame(tab)




library(GenomicRanges)
library(GenomeInfoDb)

## 1) CpG koordinatlar?? (index zaten Q < 0.05 & |logFC|>0.5 & chr15 filtresiyle se??ildi)
cpgs <- rowRanges(dat)[index]

## 2) B??lgeler (sen zaten L>=3 filtreledin ve GRanges'e ??evirdin)
regs <- tab                              # senin kodunda: tab <- makeGRangesFromDataFrame(tab)

## (??sim stilleri uyumlu olsun)
seqlevelsStyle(regs) <- seqlevelsStyle(cpgs)

## 3) ??rt????meleri bul
hits <- findOverlaps(cpgs, regs, ignore.strand = TRUE)

## 4) Oran: b??lgelerin i??inde kalan benzersiz CpG say??s?? / se??ili CpG say??s??
n_in   <- length(unique(queryHits(hits)))
n_all  <- length(cpgs)
prop_in <- n_in / n_all

n_in; n_all; prop_in




library(AnnotationHub)
cgi <- AnnotationHub()[["AH5086"]]

tab <- res$tab[res$tab$fwer <= 0.05,]
tab <- makeGRangesFromDataFrame(tab)



library(GenomicRanges)
library(GenomeInfoDb)

# cgi: AH5086'dan gelen CpG islands (hg19)
# tab: res$tab'tan GRanges'e ??evrilmi?? FWER<=0.05 b??lgeler

# Stil uyumu (chr isimleri ayn?? formatta olsun)
seqlevelsStyle(tab) <- seqlevelsStyle(cgi)

# 1) Ada ile ??ak????an b??lgeleri ????kar
over_island <- overlapsAny(tab, cgi, ignore.strand = TRUE)

# 2) ??ak????mayanlar i??in en yak??n adaya mesafeyi ??l??
hits <- distanceToNearest(tab[!over_island], cgi, ignore.strand = TRUE)

# 3) Shore ko??ulu: mesafe ??? 2000 bp
shore_flag <- logical(length(tab))
shore_flag[!over_island] <- mcols(hits)$distance <= 2000

# 4) Oran
prop_shore <- sum(shore_flag) / length(tab)
prop_shore  # cevaba bunu yaz





library(minfi)
grset <- getGenomicRatioSetFromGEO("GSE32148")

class(grset)




library("BSgenome.Hsapiens.UCSC.hg19")
chr22 <- Hsapiens[["chr22"]]

library(Biostrings)
hits <- matchPattern("CCGG", chr22)

length(hits)

library(BSgenome.Hsapiens.UCSC.hg19)
library(Biostrings)

# 1) chr22 dizisini al
chr22 <- Hsapiens[["chr22"]]

# 2) CCGG motiflerinin pozisyonlar??n?? bul
hits <- matchPattern("CCGG", chr22)
pos  <- start(hits)

# 3) Fragman uzunluklar??n?? hesapla
frag_sizes <- diff(pos)

# 4) 40???220 bp aras??nda kalanlar??n oran??
prop <- mean(frag_sizes >= 40 & frag_sizes <= 220)
prop



library(BSgenome.Hsapiens.UCSC.hg19)
library(Biostrings)

chr22 <- Hsapiens[["chr22"]]
hits <- matchPattern("CCGG", chr22)
pos  <- start(hits)

# Fragman uzunluklar?? (ard??????k kesimler aras?? mesafe)
frag_sizes <- diff(pos)

# 40???220 bp aral??????ndaki fragmanlar
keep <- frag_sizes >= 40 & frag_sizes <= 220
selected <- frag_sizes[keep]

# Q3 (kontrol): oran
prop <- mean(keep)

# Q4: sekanslanacak baz say??s?? = se??ilen fragman uzunluklar??n??n toplam??
needed_bases <- sum(selected)
needed_bases


library(minfi)
path <- "C:/Users/samet/OneDrive/Belgeler/transcription_quantificate/tcgaMethylationSubset"    # same as CpGIslandShores assessment
targets <- read.delim(file.path (path,"targets.txt"),as.is=TRUE)
index <- which( targets$Tissue=="colon")
targets <- targets[index,]
dat <- read.metharray.exp(base=path, targets=targets, verbose=TRUE)


dat <- preprocessIllumina(dat)
dat <- mapToGenome(dat)

cdat <- cpgCollapse(dat)

cdat <- cpgCollapse(dat)
n_regions <- nrow(cdat)  # ka?? tane collapsed b??lge oldu??unu verir
n_regions


# 1) cdat'in ne d??nd??rd??????n?? g??r
class(cdat); names(cdat)

# 2a) E??er cdat bir SummarizedExperiment/GenomicRatioSet ise:
if (inherits(cdat, "SummarizedExperiment")) {
  n_regions <- length(rowRanges(cdat))   # veya nrow(cdat)
} else {
  # 2b) E??er cdat bir liste ise: ilk eleman genelde collapsed obje olur
  grs <- if ("object" %in% names(cdat)) cdat$object else
    if ("GRset" %in% names(cdat))  cdat$GRset  else
      cdat[[1]]
  n_regions <- length(rowRanges(grs))    # veya nrow(grs)
}

n_regions



# E??er cdat bir listeyse ve collapsed obje 'obj' i??inde tutuluyorsa:
gr <- granges(cdat$obj)

# tip kolonunu kontrol et
table(gr$type)

# OpenSea oran??
prop_opensea <- mean(gr$type == "OpenSea")
prop_opensea


status <- factor(pData(cdat$obj)$Status,
                 level=c("normal","cancer"))
X <- model.matrix(~status)
res <- blockFinder(cdat$obj,X,cutoff=0.05)

head(res$table)


# 1) Do??ru ???levels??? ve design:
status <- factor(pData(cdat$obj)$Status, levels = c("normal","cancer"))
X <- model.matrix(~ status)

# 2) Bloklar?? bul:
res <- blockFinder(cdat$obj, X, cutoff = 0.05)

# 3) Kanserde hipometile bloklar??n oran??:
tab <- res$table
# katsay?? s??tunu ad?? genelde "coef" olur; emin olmak i??in esnek se??elim
coef_col <- if ("coef" %in% names(tab)) "coef" else grep("coef|status", names(tab), value = TRUE)[1]
prop_hypo <- mean(tab[[coef_col]] < 0, na.rm = TRUE)
prop_hypo



## path to the downloaded file collection
patht <- "C:/Users/samet/OneDrive/Belgeler/transcription_quantificate/colonCancerWGBS"

## read in sample metadata table
targets <- read.table(file.path(patht,"targets.txt"), header = TRUE, sep = "	")
targets


library("bsseq")

## turn metadata into DataFrame w/ sample names as rownames
targets <- DataFrame(targets, row.names = as.character(targets$Run))

## specify path to files in same order as targets table
covfiles <- file.path(patht, paste0(rownames(targets), ".chr22.cov"))

## read coverage files
colonCancerWGBS <- read.bismark(files = covfiles, rmZeroCov = TRUE,
                                colData = targets)




colonCancerWGBS

# phenotypic information
pData(colonCancerWGBS)

# granges object
granges(colonCancerWGBS)




cov <- getCoverage(colonCancerWGBS,type = "Cov")
m <- getCoverage(colonCancerWGBS,type = "M")




library(bsseq)
# Toplam coverage (M+U); sat??rlar CpG???ler, s??tunlar ??rnekler
cov <- getCoverage(colonCancerWGBS, type = "Cov")

# T??m ??rneklerde coverage > 0 olan CpG???ler (TRUE/FALSE)
has_cov_all <- rowSums(cov > 0) == ncol(cov)

# Oran (ve say??lar)
prop_all   <- mean(has_cov_all)
n_all_cov  <- sum(has_cov_all)
n_cpgs     <- nrow(cov)

prop_all
n_all_cov
n_cpgs



# 0) Paketler
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("GEOquery","minfi"), ask = FALSE, update = FALSE)
install.packages("stringr")
install.packages("R.utils")   # gunzip i??in

library(GEOquery)
library(minfi)
library(stringr)
library(R.utils)

# 1) ??al????ma klas??r??: OneDrive d??????nda, k??sa ve ASCII
base_dir <- "C:/Rdata/GSE68777"
if (!dir.exists(base_dir)) dir.create(base_dir, recursive = TRUE)
setwd(base_dir)

# (??ste??e ba??l??) Windows???ta yava?? indirmeler i??in s??reyi art??r
options(timeout = max(3000, getOption("timeout")))

# 2) GEO supplementary (idat) dosyalar??n?? indir
getGEOSuppFiles("GSE68777", baseDir = base_dir)

# 3) inen ana .tar????? a??
tarfile <- file.path(base_dir, "GSE68777", "GSE68777_RAW.tar")
untar(tarfile, exdir = file.path(base_dir, "GSE68777", "idat"))

# 4) .idat.gz dosyalar??n?? ????z (R.utils::gunzip)
idat_dir  <- file.path(base_dir, "GSE68777", "idat")
idat_gz   <- list.files(idat_dir, pattern = "idat\\.gz$", full.names = TRUE)
# Her dosyay?? .gz'den ????kar, orijinali tutma:
invisible(lapply(idat_gz, function(z) R.utils::gunzip(z, overwrite = TRUE)))

# 5) IDAT???lar?? RGChannelSet olarak oku
rg_68777 <- read.metharray.exp(idat_dir)

# 6) GEO pData???s??n?? indir ve e??le
geo <- getGEO("GSE68777")        # ~100 MB iner
pdat <- pData(geo[[1]])

# Sat??r adlar??n?? rg_68777 ??rnek adlar?? ile e??leyecek ??ekilde bi??imlendir
rownames(pdat) <- paste0(pdat$geo_accession, "_", pdat$title)

# Grup/metadata ??rne??i (orijinal notasyona g??re alan adlar?? de??i??ebilir)
# Gerekirse names(pdat) ile s??tun adlar??na bak??n
pdat$group <- as.factor(str_remove(pdat$characteristics_ch1.1, "^diagnosis: *"))
pdat$sex   <- as.factor(str_remove(pdat$characteristics_ch1.2, "^sex: *"))
pdat       <- pdat[, c("group","sex")]

# pData s??ras??n?? RGChannelSet ??rnek adlar??yla hizala
pdat <- pdat[sampleNames(rg_68777), , drop = FALSE]

# pData???y?? objeye ba??la
pData(rg_68777) <- as(pdat, "DataFrame")

# Kontrol:
cat("??rnek say??s??:", length(sampleNames(rg_68777)), "\n")
cat("pData boyutu:", nrow(pData(rg_68777)), "x", ncol(pData(rg_68777)), "\n")



## Q1 ??? Dataset characteristics
n_features <- nrow(rg_68777)                    # ka?? ??zellik/prob (feature)
n_samples  <- ncol(rg_68777)                    # ka?? ??rnek (sample)

# Gruplar??/sex alanlar??n?? g??venli bi??imde say (b??y??k-k??????k harf, bo??luk vs.)
grp <- tolower(trimws(pData(rg_68777)$group))
sx  <- tolower(trimws(pData(rg_68777)$sex))

n_mania       <- sum(grepl("^mania", grp), na.rm = TRUE)
n_mania_male  <- sum(grepl("^mania", grp) & sx %in% c("male","m","erkek"), na.rm = TRUE)

cat("Features in rg_68777:", n_features, "\n")
cat("Samples in rg_68777:",  n_samples,  "\n")
cat("Samples in Mania group:", n_mania, "\n")
cat("Mania group that are Male:", n_mania_male, "\n")

# H??zl?? kontrol:
print(table(Group=grp, Sex=sx, useNA="ifany"))


# "sex: male" / "sex: female" ??nekini temizle
sx <- tolower(trimws(pData(rg_68777)$sex))
sx <- sub("^sex:\\s*", "", sx)  # "sex: " k??sm??n?? at

# say??mlar?? tekrar yap
grp <- tolower(trimws(pData(rg_68777)$group))

n_features    <- nrow(rg_68777)
n_samples     <- ncol(rg_68777)
n_mania       <- sum(grepl("^mania", grp), na.rm = TRUE)
n_mania_male  <- sum(grepl("^mania", grp) & sx %in% c("male","m","erkek"), na.rm = TRUE)

n_features; n_samples; n_mania; n_mania_male
table(Group=grp, Sex=sx)


# Beta de??erlerini al
y <- getBeta(rg_68777)

# cg14008030 i??in t??m ??rneklerdeki de??erler
vals <- y["cg14008030", ]

# Ortalama de??er
mean_val <- mean(vals, na.rm = TRUE)
mean_val



library(limma)

# 1) Beta matrisi
y <- getBeta(rg_68777)

# 2) Grup fakt??r??n?? temizle ve referans?? 'ctr' yap
group <- tolower(trimws(pData(rg_68777)$group))
group <- factor(group)
group <- droplevels(group)
group <- relevel(group, ref = "ctr")   # kontrol referans

# Kontrol ama??l??
print(table(group))

# 3) Tasar??m matrisi ve limma
X <- model.matrix(~ group)             # cols: (Intercept), group<level>
fit <- lmFit(y, X)
fit <- eBayes(fit)

# 4) Katsay?? s??tununun ad??n?? g??venle se?? (Intercept d??????ndaki)
coef_name <- setdiff(colnames(X), "(Intercept)")[1]
coef_name
# Alternatif: grep("^group", colnames(X), value = TRUE, ignore.case = TRUE)[1]

# 5) Etki b??y??kl??kleri (mania - ctr)
effects <- fit$coefficients[, coef_name]

# 6) En b??y??k pozitif etki
max_cpg <- names(which.max(effects))
max_cpg

# 7) Genom bilgisi
gr <- granges(rg_68777)
chr <- as.character(GenomicRanges::seqnames(gr[max_cpg]))
pos <- GenomicRanges::start(gr[max_cpg])
effect_size <- effects[max_cpg]

cat("CpG site:", max_cpg, "\n")
cat("Chromosome:", chr, "\n")
cat("Position:", pos, "\n")
cat("Effect size:", effect_size, "\n")




# fit objesi zaten eBayes'ten ge??mi?? olmal??
pvals <- fit$p.value[, coef_name]   # group etkisinin p-de??erleri

library(qvalue)
qobj <- qvalue(pvals)
qval <- qobj$qvalues

sum(qval < 0.05, na.rm = TRUE)



# 1) q<0.05 olan CpG adlar??
cpg_q <- names(qval[qval < 0.05])   # obje ad??n qval de??ilse qvals yaz

# 2) Genom koordinatlar??
gr <- granges(rg_68777)

# 3) Bu CpG???lerin chr15???te olanlar??
idx_15 <- intersect(cpg_q, names(gr))            # g??venli kesi??im
chr_vec <- as.character(GenomicRanges::seqnames(gr[idx_15]))

# UCSC tarz?? isimler: "chr15" beklenir; baz?? kurulumlarda "15" olabilir
on_chr15 <- which(chr_vec %in% c("chr15","15"))

# 4) Say??
length(on_chr15)



