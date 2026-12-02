# Writes the fixed effects and random effect SDs of the final (p < 0.05) vital rate models
# to results/supp_model_table.csv, for Table S3 of the manuscript.
suppressMessages({library(tidyverse); library(broom.mixed)})
m <- readRDS(file.path(here::here(), "results", "sigTermModels.rds"))
cat("Models in file:", paste(names(m), collapse = ", "), "\n")
ph <- unlist(m$phase)
out <- map_dfr(setdiff(names(m), "phase"), function(v)
  map_dfr(seq_along(ph), function(i) {
    fit <- m[[v]][[i]]
    if (is.null(fit)) return(NULL)
    tidy(fit) %>% mutate(model = v, phase = ph[i], n = nobs(fit))
  }))
out <- out %>% select(model, phase, any_of("component"), effect, any_of("group"), term, estimate, std.error, any_of("p.value"), n)
write_csv(out, file.path(here::here(), "results", "supp_model_table.csv"))
print(out, n = 200)
