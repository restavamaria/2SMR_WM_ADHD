
library(TwoSampleMR)

## GRAPHS


mr_singlesnp <- mr_singlesnp(
  dat,
  parameters = default_parameters(),
  single_method = "mr_wald_ratio",
  all_method = c("mr_ivw", "mr_egger_regression")
)

leaveoneout_results <- mr_leaveoneout(dat)
singlesnp_results <- mr_singlesnp
mr_results <- res

tiff('avgFA_density_plot.tiff', units="in", width=9, height=5, res=800, compression = 'lzw')

(avgFA_density_plot = mr_density_plot(
  singlesnp_results,
  mr_results,
  exponentiate = FALSE,
  bandwidth = "nrd0"))

tiff('avgFA_florest_plot.tiff', units="in", width=9, height=5, res=800, compression = 'lzw')

(avgFA_florest_plot = mr_forest_plot(singlesnp_results, exponentiate = FALSE))

tiff('avgFA_funnel_plot.tiff', units="in", width=9, height=5, res=800, compression = 'lzw')

(avgFA_funnel_plot = mr_funnel_plot(singlesnp_results))

tiff('avgFA_leaveoneout.tiff', units="in", width=9, height=5, res=800, compression = 'lzw')

(avgFA_leaveoneout = mr_leaveoneout_plot(leaveoneout_results))


library(TwoSampleMR)

## GRAPHS


mr_singlesnp <- mr_singlesnp(
  dat,
  parameters = default_parameters(),
  single_method = "mr_wald_ratio",
  all_method = c("mr_ivw", "mr_egger_regression")
)

leaveoneout_results <- mr_leaveoneout(dat)
singlesnp_results <- mr_singlesnp
mr_results <- res

tiff('ACR_density_plot.tiff', units="in", width=9, height=5, res=800, compression = 'lzw')

(ACR_density_plot = mr_density_plot(
  singlesnp_results,
  mr_results,
  exponentiate = FALSE,
  bandwidth = "nrd0"))

tiff('ACR_florest_plot.tiff', units="in", width=9, height=5, res=800, compression = 'lzw')

(ACR_florest_plot = mr_forest_plot(singlesnp_results, exponentiate = FALSE))

tiff('ACR_funnel_plot.tiff', units="in", width=9, height=5, res=800, compression = 'lzw')

(ACR_funnel_plot = mr_funnel_plot(singlesnp_results))

tiff('ACR_leaveoneout.tiff', units="in", width=9, height=5, res=800, compression = 'lzw')

(ACR_leaveoneout = mr_leaveoneout_plot(leaveoneout_results))

library(mr.raps)

mr.raps.overdispersed.robust(b_exp, b_out, se_exp, se_out, diagnosis=TRUE)



