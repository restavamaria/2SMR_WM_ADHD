
#library(TwoSampleMR)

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

tiff('SFO_density_plot.tiff', units="in", width=9, height=5, res=800, compression = 'lzw')

(SFO_density_plot = mr_density_plot(
  singlesnp_results,
  mr_results,
  exponentiate = FALSE,
  bandwidth = "nrd0"))

tiff('SFO_florest_plot.tiff', units="in", width=9, height=5, res=800, compression = 'lzw')

(SFO_florest_plot = mr_forest_plot(singlesnp_results, exponentiate = FALSE))

tiff('SFO_funnel_plot.tiff', units="in", width=9, height=5, res=800, compression = 'lzw')

(SFO_funnel_plot = mr_funnel_plot(singlesnp_results))

tiff('SFO_leaveoneout.tiff', units="in", width=9, height=5, res=800, compression = 'lzw')

(SFO_leaveoneout = mr_leaveoneout_plot(leaveoneout_results))


