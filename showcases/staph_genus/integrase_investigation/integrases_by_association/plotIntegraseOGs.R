library(ggplot2)

dat <- read.table("Integrase_OGs_Across_Methods.txt", header=T, sep='\t')
# method  og      og_tot_prots    cat     count

pdf("Integrase_OGs_Across_Methods.pdf", height=5, width=10)
ggplot(dat, aes(x=reorder(og, og_tot_prots), y=count, fill=cat)) + geom_bar(stat='identity') + theme_classic() + facet_grid(.~method, scales='free_x', space='free') + scale_fill_manual(values=c('#9F9B9C', '#AF3C52', '#0f0f0f'))
dev.off()
