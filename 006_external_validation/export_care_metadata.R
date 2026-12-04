# Use the two CARE author releases described in the Nature data availability section.
celltype <- readRDS("snrna_celltype_meta_data (1).RDS")
state <- readRDS("snrna_malignant_meta_data (1).RDS")
samples <- read.csv("006_external_validation/results/care_astrocytoma_samples.csv",
                    fileEncoding="UTF-8-BOM", stringsAsFactors=FALSE)

# CARE CellID combines library name and the original 10x barcode.
celltype <- celltype[celltype$care_id %in% samples$care_id, ]
matched_state <- match(celltype$CellID, state$CellID)
output <- data.frame(
  gsm=samples$gsm[match(celltype$care_id, samples$care_id)],
  care_id=celltype$care_id,
  barcode=sub("^.*-([ACGT]+-[0-9]+)$", "\\1", celltype$CellID),
  author_celltype=celltype$CellType,
  predicted_subclass=celltype$predicted.subclass,
  author_state=state$cell_state[matched_state]
)
write.csv(output, "006_external_validation/results/care_author_cell_annotations.csv",
          row.names=FALSE)
write.csv(output[output$author_celltype == "Malignant", c("gsm", "barcode")],
          "006_external_validation/results/care_author_malignant_barcodes.csv",
          row.names=FALSE)
print(table(output$author_celltype))
print(table(samples$grade[match(output$care_id, samples$care_id)],
            output$author_celltype == "Malignant"))
