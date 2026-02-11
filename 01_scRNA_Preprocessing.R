library(dplyr)
library(cowplot)
library(Seurat)
library(harmony)

# Set clustering resolution (High resolution used to capture fine-grained sub-clusters)
res=3
Idents(Stroke)<- Stroke@meta.data[, paste0("RNA_snn_res.", res)]

# Remove low-quality or unknown cell clusters identified during preliminary analysis
idents= c(27,42,43,46)  ##remove the unknown cells##
# idents= c(0,1,2)  ##remove the unknown cells##
cells.use = rownames(Stroke@meta.data)[!Idents(Stroke) %in% idents]
Stroke<- subset(x = Stroke, cells =cells.use , invert = FALSE)  ##get count mat##

# Map original cluster IDs to biological cell types
new.cluster.ids <-c("Microglia", "Microglia", "Microglia", "Endothelial cells", "Microglia", "Macrophages", "Endothelial cells", "Astrocytes", "Microglia", "Astrocytes", "Microglia", "Macrophages", "Microglia", "Astrocytes", "Endothelial cells", "Astrocytes", "Oligodendrocytes", "Microglia", "Microglia", "Microglia", "Pericytes", "Macrophages", "DCs", "Astrocytes", "Microglia", "Granulocytes", "Endothelial cells", "Endothelial cells", "Astrocytes", "Endothelial cells", "Monocytes", "Macrophages", "OPCs", "Microglia", "Vascular smooth muscle cells", "Microglia", "T cells", "Endothelial cells", "Endothelial cells", "DCs", "Endothelial cells", "Vascular smooth muscle cells", "Oligodendrocytes", "Astrocytes", "B cells", "Oligodendrocytes", "Fibroblast-like cells", "Fibroblast-like cells", "Astrocytes", "Neurons", "Oligodendrocytes", "Endothelial cells", "Monocytes", "Oligodendrocytes")
levels(Stroke)<-setdiff(c(0:57),idents)
names(new.cluster.ids) <- levels(Stroke)
Stroke <- RenameIdents(Stroke, new.cluster.ids)  #combine and rename cell clusters 