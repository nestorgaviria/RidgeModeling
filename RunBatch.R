# Run first dataset
cat("Starting Meteoric analysis at:", format(Sys.time()), "\n")
res_met_n    <- run_analysis_engine_optimized(df_meteoric, Mdls_ensemble, "Meteoric_10Be", config)
cat("Finished Meteoric analysis at:", format(Sys.time()), "\n")


# Run second dataset
cat("Starting Insitu analysis at:", format(Sys.time()), "\n")
res_ins_n    <- run_analysis_engine_optimized(df_insitu, Mdls_ensemble, "Insitu_10Be", config)
cat("Finished Insitu analysis at:", format(Sys.time()), "\n")

# Run Gauging dataset
cat("Starting Gauging analysis at:", format(Sys.time()), "\n")
res_gauging_n    <- run_analysis_engine_optimized(df_Gauging, Mdls_ensemble, "Gauging", config)
cat("Finished Gauging analysis at:", format(Sys.time()), "\n")

