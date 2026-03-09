library(readxl)
library(limma)  # Replace 'limma' with the name of the Bioconductor package you installed
library (tidyverse)
library (openxlsx)
library (reshape2)
library (readr)
library (ggrepel)
library(dplyr)
library(edgeR)

dropdupl <- read_excel("d0-d84_raw.xlsx")
head(dropdupl)
dim (dropdupl)
dropduplPr = dropdupl %>%
  filter (., gene_biotype == "protein coding")
dim (dropduplPr)
head (dropduplPr)
seqdata <- dropduplPr[ , c(1:ncol(dropduplPr))]  #get rid of dupl ensembl id
head(seqdata)
x = seqdata %>%
  dplyr::select(.,-(hgnc_symbol:strand)) %>% 
  round ()
head(x)
#x <- read_excel("count_matrix.xlsx")
#x <- round(x)
head(x)
df <- as.data.frame(x)
rownames(df) = seqdata$hgnc_symbol
x = df
head(x)


annotation = seqdata %>% 
  dplyr::select(., (hgnc_symbol:strand))
#annotation <- read_excel("only_annotation.xlsx")
head (annotation)
#view(annotation)
dim(annotation)

#sort colnames
x = x[ , order(names(x))]

sampleinfo = as.vector (colnames (x))
sampleinfo <- reshape2::colsplit(sampleinfo, "_", c("day","ind")) #,"pool" pool is confounded with biology ?
sampleinfo <- as.data.frame(unclass(sampleinfo))
sampleinfo$sample <- colnames (x)
Group <- factor(paste(sampleinfo$day, sep="_"))
sampleinfo = cbind(sampleinfo,Group=Group)
head (sampleinfo)

#table(colnames(x)==met$sample)

##ANONYMOUS FOR PUBLICATION (TRANSLATION FILE)
met = read.table ("met.csv", sep = ";", header = T)
table(colnames(x)==met$sample)
head (met)

met = met %>%
  filter (., sample %in% sampleinfo$sample)

table(colnames(x)==met$sample)
colnames (met)
length(colnames(x))
length(met$sample)
setdiff(colnames(x), met$sample)
setdiff(met$sample, colnames(x))
comparison <- data.frame(
  x_cols = c(colnames(x), rep(NA, max(0, length(met$sample) - length(colnames(x))))),
  met_samples = c(met$sample, rep(NA, max(0, length(colnames(x)) - length(met$sample))))
)
#View(comparison)
match_result <- data.frame(
  x_cols = colnames(x),
  met_samples = met$sample[1:length(colnames(x))],
  matches = colnames(x) == met$sample[1:length(colnames(x))]
)
#View(match_result)

library(data.table)
#install.packages("pander")
library (pander)

#https://www.dataindeed.io/2018/03/10/assigning-columns-as-factors-in-data-table/

did_recode_columns <- function(dt, cols, type = c("as.numeric", "as.factor", "as.character", "as.interger", "as.double") ) {
  # function used to convert data.table columns
  # to factor, numeric, or character
  library(data.table)
  dt[,(cols) := lapply(.SD, type), .SDcols = cols]
  
}

dt <- data.table(a = sample(5), b = sample(5), c = sample(5), d = sample(5), e = sample(5))

pander(sapply(dt, class))

met = read.table ("met.csv", sep = ";", header = T)
head (met)

met = met %>%
  filter (., sample %in% sampleinfo$sample)

table(colnames(x)==met$sample)

met = data.table (met)
head (met)

cols = c("day", "ind", "sex")

did_recode_columns(met, cols, type = "as.factor")

pander(sapply(met, class))

any(is.na(x))
which(is.na(x), arr.ind = TRUE)
x_clean <- x[complete.cases(x), ]

y <- DGEList (counts =x, group = Group, genes = rownames (x))
head (y$counts)
head (y$samples)

df <- data.frame(sample = (rownames(y$samples)), 
                 readcountsums = y$samples$lib.size, 
                 group = y$samples$group) 

str (df)


keep <- filterByExpr(y)
table(keep)
keep
y <- y[keep, , keep.lib.sizes=FALSE]

y <- calcNormFactors(y, method = "TMM")
a <- cpm(y, normalized.lib.sizes=TRUE)
#View(y)
head(y)
head(a)

logcpm <- cpm(y, log=TRUE,normalized.lib.sizes=TRUE) #, prior.count = 7)
logcpm = as.data.frame (logcpm )
logcpm <- logcpm[ order(row.names(logcpm)), ]
head(logcpm)
colnames(logcpm)
logcpm = logcpm %>%
  rownames_to_column ("hgnc_symbol")
dim (logcpm)
head(logcpm)
#view(logcpm)


#Data_Exploration
fig <- function(width, heigth){
  options(repr.plot.width = width, repr.plot.height = heigth) }
plotMDS(y)

fig (10,15)

point <- scales::format_format(big.mark = " ", decimal.mark = ",", scientific = FALSE)

p<-ggplot(data=df, 
          aes(x= reorder(sample, -readcountsums), 
              y=readcountsums, 
              fill = Group))+ 
  geom_bar(stat="identity",width = .8)+
  geom_vline(xintercept = 3000000)+
  theme_classic(base_size = 14)+ 
  
  scale_fill_manual(values = c('d0'="#008474", 
                               'd84'="#EA0000"
  ))+
  coord_flip()+ theme(legend.position = "none")+ 
  scale_y_continuous(labels = point,
                     expand = expansion(mult = c(0, 0.04))) +
  xlab("Library size (protein-coding genes)") + ylab("Sample")
p
#ggsave(plot = p, filename = "libsizes.svg", device = "svg", width = 10, height = 15)

fig(10,10)
#col.series <- c("blue", "turquoise","purple", "red", "orange")[sampleinfo$time]
#data.frame(sampleinfo$series,col.series)
MDS = plotMDS(y,
              #col=col.series, 
              cex = 0.7, #labels=sampleinfo$sample,
              labels=met$sample) #works too
MDS_Treatmentplot <- data.frame(MDS$x, MDS$y)
MDS_Treatmentplot2 <- data.frame(MDS$x, MDS$y, Label = met$sample)
head (MDS_Treatmentplot2)
write.xlsx(MDS_Treatmentplot2, "MDS_values.xlsx", rowNames =F)
head (sampleinfo)
levels (sampleinfo$Group)
met$sex

MDS = ggplot(MDS_Treatmentplot, 
             aes(x = MDS.x, 
                 y = MDS.y,
                 # color=met$sex, 
                 color=sampleinfo$day,
                 # shape = sampleinfo$day,
                 shape = met$sex,
                 label = sampleinfo$ind
                 
             )) +  #sample
  geom_point(size =3, alpha = 1) +
  xlab(paste0("Leading logFC dim 1")) +
  ylab(paste0("Leading logFC dim 2")) +
  
  #  coord_fixed(ratio =0.85)+  
  scale_shape_manual(values=c(
    "M" = 17,
    "F" = 16
    #                  "d0" = 1, "d1" = 17
  ))+
  scale_color_manual(values = c(
    #  "F"="red",
    #  "M"="blue"
    #'d0'="#8E8C94",
    #    'd04h'="lightgreen",
    #    'd08h'="darkgreen",
    #'d1'="red"#,
    #    "d2" = "purple",
    #    "d30" = "black",
    'd0'="#90ee90", 
    'd1'="#008474",
    'd28'="#ff8c00",
    'd29'="#EA0000",
    'd56'="#6495ed",
    'd57'="#483d8b",
    'd84'="#800000"
  ))+ #
  theme_classic(base_size = 12,base_family = "sans")+  #classic
  theme(axis.text=element_text(size=12), 
        axis.title=element_text(size=12), #, face = "bold"
        
        legend.title = element_text(color = "black", size = 12),
        legend.text = element_text(color = "black", size = 12))+
  labs(
    colour = "day",
    shape = "supl"
  )+
  guides(color=guide_legend(title="day", override.aes = list(size = 2.1))) +
  theme(axis.title.x = element_text(vjust=-1)) +
  theme( 
    legend.title = element_text(color = "black", size = 12),
    legend.text = element_text(color = "black", size = 12),
    axis.line.x = element_line(linewidth = 0.33),
    axis.line.y = element_line(linewidth = 0.33))+
  guides(fill = guide_legend(reverse=TRUE))

MDS
MDS2 = MDS + geom_text_repel(size =3, max.overlaps = Inf)
MDS2
MDS_vivo = MDS2 + theme(aspect.ratio = 1)
MDS_vivo
#ggsave("MDS_11x11.svg", MDS_vivo, width = 11, height = 11)


# Filter for only d0 and d84 and add the day column directly to the dataframe
MDS_filtered <- MDS_Treatmentplot %>%
  mutate(day = sampleinfo$day) %>%
  filter(day %in% c('d0', 'd84'))

# Calculate centers for each group
centers <- MDS_filtered %>%
  group_by(day) %>%
  summarise(center_x = mean(MDS.x),
            center_y = mean(MDS.y))

# Assuming MDS_filtered and centers are already created as in the previous script

# Create the plot
MDS <- ggplot(MDS_filtered, aes(x = MDS.x, y = MDS.y, color = day, fill = day)) +
  # Add colored ellipses for each group
  stat_ellipse(geom = "polygon", alpha = 0.2, level = 0.95) +
  
  # Add center points
  geom_point(data = centers, aes(x = center_x, y = center_y), size = 5, shape = 18) +
  
  # Labels and theme
  labs(x = "Leading logFC dim 1",
       y = "Leading logFC dim 2",
       color = "Day",
       fill = "Day") +
  scale_color_manual(values = c('d0' = "#90ee90", 'd84' = "#800000")) +
  scale_fill_manual(values = c('d0' = "#90ee90", 'd84' = "#800000")) +
  theme_classic(base_size = 12, base_family = "sans") +
  theme(
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 12),
    legend.title = element_text(color = "black", size = 12),
    legend.text = element_text(color = "black", size = 12),
    axis.line.x = element_line(linewidth = 0.33),
    axis.line.y = element_line(linewidth = 0.33),
    legend.position = "right"
  ) +
  coord_fixed(ratio = 1)  # To maintain aspect ratio

# Display the plot
print(MDS)

#GENERATE THE OUTPUT EXCEL FILE AND SAVING THE DIFFERENTIAL EXPRESSION STATISTICS CALCULATION
cols = read.csv("Order.csv", header = T, sep = ";")
head(cols)
head (cols, n=2)
col_order = cols$ids
head(col_order)
head(a)
z <- a[, col_order]

#b <- colnames(a)
#identical(col_order,b)
#c <- b[b %!in% col_order]
#head(b)

head (z)
head(col_order)
dim(a)

zd = as.data.frame(z)
#https://stackoverflow.com/questions/30493258/dividing-each-column-by-previous-column-in-r
func <- function(x) {
  numcols <- ! sapply(x, class) %in% c('character','factor')
  nc <- sum(numcols)
  if (nc > 1) {
    m <- x[,numcols]
    x[,numcols] <- m[,2:nc] / m[,1:(nc-1)]
  }
  x
}

zFC = func(zd)
head(zFC)

#remove every 2nd column: https://stackoverflow.com/questions/61327783/deleting-every-nth-column-from-a-dataframe-in-r
n <- 2
zFC = zFC[, c(rep(TRUE, n - 1), FALSE)]
head(zFC)

zlfc = log2(zFC)
colnames(zlfc) <- gsub("d0_","logFC_",as.character(colnames(zlfc)))
head (zlfc)


geneexpr = zlfc %>%
  mutate (howmany_absFC_1.2 = rowSums(abs(zlfc) > log2(1.2), na.rm = TRUE))%>%
  mutate (howmany_absFC_1.3 = rowSums(abs(zlfc) > log2(1.3), na.rm = TRUE))%>%
  mutate (howmany_absFC_1.4 = rowSums(abs(zlfc) > log2(1.4), na.rm = TRUE))%>%
  mutate (howmany_absFC_1.5 = rowSums(abs(zlfc) > log2(1.5), na.rm = TRUE))%>%
  mutate (howmany_absFC_2 = rowSums(abs(zlfc) > log2(2), na.rm = TRUE))

head(geneexpr)
dim (geneexpr)


geneexpr = geneexpr %>%
  mutate (howmany_up_FC_1.2 = rowSums(zlfc > log2(1.2), na.rm = TRUE))%>%
  mutate (howmany_down_FC_1.2 = rowSums(zlfc < -log2(1.2), na.rm = TRUE)) %>%
  
  mutate (howmany_up_FC_1.3 = rowSums(zlfc > log2(1.3), na.rm = TRUE))%>%
  mutate (howmany_down_FC_1.3 = rowSums(zlfc < -log2(1.3), na.rm = TRUE)) %>%
  
  mutate (howmany_up_FC_1.4 = rowSums(zlfc > log2(1.4), na.rm = TRUE))%>%
  mutate (howmany_down_FC_1.4 = rowSums(zlfc < -log2(1.4), na.rm = TRUE)) %>%
  
  mutate (howmany_up_FC_1.5 = rowSums(zlfc > log2(1.5), na.rm = TRUE))%>%
  mutate (howmany_down_FC_1.5 = rowSums(zlfc < -log2(1.5), na.rm = TRUE)) %>%
  
  mutate (howmany_up_FC_2 = rowSums(zlfc > log2(2), na.rm = TRUE))%>%
  mutate (howmany_down_FC_2 = rowSums(zlfc < -log2(2), na.rm = TRUE))
head(geneexpr)
#write.xlsx (geneexpr, "gene_exp.xlsx")

# Assuming geneexpr is a data frame or vector you want to add to zd
zfinal <- zd %>%
  add_column(geneexpr)


head(zfinal)

#write.xlsx (zfinal, "gene_expression.xlsx")
geo_expr <- zfinal %>%
  rownames_to_column("hgnc_symbol")
mrg = merge(annotation, geo_expr, by = "hgnc_symbol", all.geo_expr = T, all.annotation = T)
#mrg = merge(x=geo_expr,y=annotation,by.x ="hgnc_symbol",all.x=TRUE)

head(mrg)
#write.xlsx (mrg, "merged_table.xlsx")
#mrg = mrg %>%
#dplyr::select(., -c(ensembl_gene_id, strand))

res <- mrg %>%
  mutate(d0_avg = rowMeans(dplyr::select(., starts_with("d0")))) %>% #note: do not use "match" here, gave wrong result
  mutate(d84_avg= rowMeans(dplyr::select(., starts_with("d84"))))
dim(res)
head (res)

write.xlsx (res, "d0-d84.xlsx")

# Assuming mrg is a list
mrg_df <- as.data.frame(mrg)

# Now you can use write.xlsx
#write.xlsx(mrg_df, "expression_filtered.xlsx")


##MODEL MATRIX
head (sampleinfo)
head (met)
dim (met)
Subject <- factor(met$ind)
Treat <- factor(met$group, levels=c("d0","d84"))
#design <- model.matrix(~Subject+Treat)
design <- model.matrix(~0+Subject+Treat)
#design <- model.matrix(~met$ind+met$day)
head (design)

#Estimate dispersion
y <- estimateDisp(y, design, robust=TRUE) #The estimation is also robustiﬁed against potential outlier genes.
y$common.dispersion
sqrt(y$common.dispersion)

summary (sqrt(y$trended.dispersion))
summary(sqrt(y$tagwise.dispersion))

BCV = plotBCV(y, cex = 0.1)

fit <- glmQLFit(y,design, robust=TRUE) #Setting robust=TRUE in glmQLFit is strongly recommended 
plotQLDisp(fit)
summary(fit$df.prior)

qlf <- glmQLFTest(fit)
topTags(qlf)
sumTr <- summary(decideTests(qlf, method="separate", adjust.method="BH", p.value=0.05,lfc=0))
sumTr

##ALTERNATIVE THRESHOLD TEST
tr <- glmTreat(fit, lfc=log2(1.1))
sumTr <- summary(decideTests(tr, method="separate", adjust.method="BH", p.value=0.05,lfc=0))
sumTr

#install.packages("kableExtra")
library(kableExtra)

x = topTags (
  tr, n=Inf, sort.by = "p.value",  adjust.method ="BH", 
  p.value=0.05
)
dt = x %>%
  as.data.frame() %>%
  dplyr::select(., contains("logFC"), contains("FDR"),contains("F"),contains("PValue"),contains("logCPM"))

top_vivo <- 
  topTags (
    qlf, n=Inf, sort.by = "none",  adjust.method ="BH", 
    #  p.value=0.05
  )


targets_vivo <- as.data.frame(top_vivo) %>%
  mutate(absLogFC_vivo = abs(logFC)) %>%
  mutate(Target_FDR005 = ifelse(FDR < 0.05, "yes", "no")) %>%
  mutate(Target_FDR01 = ifelse(FDR < 0.1, "yes", "no")) %>%
  mutate(thr_10 = ifelse(logCPM > log2(10), "yes", "no")) %>%
  mutate(target = ifelse(Target_FDR005 == "yes" & thr_10 == "yes", "yes", "no"))

targets_vivo %>%
  filter (.,target == "yes") %>%
  arrange (desc (absLogFC_vivo)) %>%
  head ()
dim (targets_vivo)
table (targets_vivo$target)
vector_EdgeR_expressed = targets_vivo$genes
#write.table(targets_vivo, "DGE.tsv", sep = '\t', row.names =F)

##Merge expression values table with stats table
d = read.xlsx ("d0-d84.xlsx")
head (d)
dim (d)

expressed = as.data.frame (d$hgnc_symbol)
colnames(expressed) <- c("genes")
head(expressed)

mrg <- full_join(expressed, targets_vivo, 
                 by = c("genes" = "genes")) %>%
  mutate_all(~replace(., is.na(.), 0))

head (mrg)
dim (mrg)

mrg = mrg %>%
  mutate (EdgeR_expressed = ifelse (genes %in% vector_EdgeR_expressed, "yes", "no"))

#write.xlsx (mrg, "d0-d84_threshold.xlsx")

dim(mrg)
dim(d)

final = d %>%
  add_column (mrg)

head (final)
dim(final)
colnames(final)
#view(final)
#write.table(final, "d0d84_final.tsv", sep = '\t', row.names =F)
write.xlsx (final, "d084_final.xlsx")
