source("simulate.R")
source("check_EM_scaling.R")
source("check_EM_scaling_p100.R")

run_scaling <- function() {
  designs <- make_designs()$designs
  f <- tempfile(fileext=".rds")
  on.exit(unlink(f))
  saveRDS(list(design=designs$s4_p20_d0p025),f)
  small <- check_EM_scaling(B=100L,design_file=f)
  saveRDS(list(design=designs$s4_p100_d0p0025),f)
  large <- check_EM_scaling_p100(B=100L,design_file=f)
  list(p20=small$summary,p100=large$summary)
}
