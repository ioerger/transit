args = commandArgs(trailingOnly=TRUE)

metadata = args[1]
countsfile = args[2]
expcond = args[3]
refcond = args[4]
outfile = args[5]

samples = read.table(metadata,sep='\t',head=T,stringsAsFactors=F,comment='#')
rownames(samples) = samples$sample

#print(samples)

data = read.table(countsfile,head=T,sep='\t',stringsAsFactors=F)

#print(head(data))

if (ncol(data)-4 != nrow(samples)) { print("error: mismatch of number of samples between metadata and counts file"); quit("no") }
for (sample in samples$sample) {
  if (! sample %in% colnames(data)) { print("error: mismatch of names of samples between metadata and counts file"); quit("no") } }

counts = data[,samples$sample] # make sure col order is the same
counts = apply(counts,2,as.integer)
genes = paste0(data[,1],'/',data[,2])
rownames(counts) = genes

#print(dim(counts))

###############################################

require(DESeq2)

ds = DESeqDataSetFromMatrix(countData=counts,colData=samples,design = ~ condition)
obj = DESeq(ds,betaPrior=T)

res = results(obj,contrast=c("condition",expcond,refcond))
res$hit = res$padj<0.05 & abs(res$log2FoldChange)>1.0
write.table(res,outfile,sep='\t',quote=F) 



