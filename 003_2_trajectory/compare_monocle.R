baseline <- "003_trajectory"
adjusted <- "003_2_trajectory"
cell_data <- function(directory) {
  read.csv(file.path(directory, "monocle_cells.csv"))
}
before <- cell_data(baseline)
after <- cell_data(adjusted)
obs <- read.csv(file.path(baseline, "cells.csv"))
before <- before[match(after$cell, before$cell), ]
obs <- obs[match(after$cell, obs$cell), ]

# 在相同细胞中比较拟时序秩，并报告每位患者及患者内中位数。
time_correlation <- function(index) {
  cor(before$Pseudotime[index], after$Pseudotime[index], method="spearman")
}
by_patient <- split(seq_len(nrow(after)), obs$patient)
rho <- vapply(by_patient, time_correlation, numeric(1))
write.csv(data.frame(group=c("All cells", "Patient median", names(rho)),
  spearman=c(time_correlation(seq_len(nrow(after))), median(rho, na.rm=TRUE), rho)),
  file.path(adjusted, "pseudotime_comparison.csv"), row.names=FALSE)

# 各 State 分别报告患者覆盖、最大患者比例和原表达状态评分中位数。
programs <- c("NPC_like","OC_like","AC_like","MES_like","cycling")
state_summary <- function(states, model) {
  idx <- split(seq_along(states), states)
  do.call(rbind, lapply(names(idx), function(state) {
    group <- obs[idx[[state]], ]
    patients <- sort(table(group$patient), decreasing=TRUE)
    data.frame(model=model, state=state, cells=nrow(group), patients=length(patients),
      top_patient=names(patients)[1], top_fraction=as.numeric(patients[1])/nrow(group),
      t(vapply(group[programs], median, numeric(1), na.rm=TRUE)))
  }))
}
segments <- read.csv(file.path(adjusted, "monocle_path_segments.csv"))
write.csv(rbind(state_summary(before$State, "003-1 State"),
  state_summary(after$State, "003-2 State"),
  state_summary(segments$TrajectoryPath[match(after$cell, segments$cell)], "003-2 Path")),
  file.path(adjusted, "state_patient_programs.csv"), row.names=FALSE)

write.csv(as.data.frame.matrix(table(uncorrected=before$State, corrected=after$State)),
  file.path(adjusted, "state_overlap.csv"))

# 比较每位患者内状态分数沿拟时序的变化方向。
program_trends <- function(cells, model) {
  do.call(rbind, lapply(names(by_patient), function(patient) {
    idx <- by_patient[[patient]]
    data.frame(model=model, patient=patient,
      t(vapply(obs[idx, programs], function(score) {
        cor(score, cells$Pseudotime[idx], method="spearman", use="complete.obs")
      }, numeric(1))))
  }))
}
trends <- rbind(program_trends(before, "003-1"), program_trends(after, "003-2"))
write.csv(trends, file.path(adjusted, "program_patient_trends.csv"), row.names=FALSE)
