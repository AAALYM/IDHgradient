# Preserve approximate total marker area relative to the previously annotated
# pilot. This changes rendering only; every nucleus is passed to Monocle.
care_plot_size <- function(nuclei) {
  prior <- "006_external_validation/care_monocle_labelled_pilot_converged/patient_adjusted.topology.csv"
  pilot <- read.csv(prior)$nuclei
  0.9 * sqrt(pilot / nuclei)
}
