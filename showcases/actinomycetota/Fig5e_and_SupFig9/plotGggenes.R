library(ggplot2)
library(gggenes)

dat <- read.table("OG027430_ggenes_input.txt", header=T, sep='\t')

colors <- c('#bcc75d', '#41b064', '#e882c1', '#2c3e99')
names(colors) <- c ('OG013335', 'OG013336', 'OG019235', 'OG027430')

pdf("OG027430.pdf", height=4, width=10)
ggplot(dat, aes(xmin = start, xmax = end, y = bgc_id, fill = ortholog_group)) +
  geom_gene_arrow(arrowhead_height = unit(3, "mm"), arrowhead_width = unit(1, "mm")) +
  facet_wrap(~ bgc_id, scales='free_y',  ncol = 1) + #+ xlim(0,200000) + 
  scale_fill_manual(values = colors) +
  theme_genes()
dev.off()


dat <- read.table("OG020557_ggenes_input.txt", header=T, sep='\t')

colors <- c("#bcc75d", "#41b064", "#a8717d", "#6c7fe0", '#b58f2d')
names(colors) <- c('OG013335', 'OG013336', 'OG016776', 'OG020556', 'OG020557')

pdf("OG020557.pdf", height=4, width=10)
ggplot(dat, aes(xmin = start, xmax = end, y = bgc_id, fill = ortholog_group)) +
  geom_gene_arrow(arrowhead_height = unit(3, "mm"), arrowhead_width = unit(1, "mm")) +
  facet_wrap(~ bgc_id,  ncol = 1, scales='free_y') + 
  scale_fill_manual(values = colors) +
  theme_genes()
dev.off()
