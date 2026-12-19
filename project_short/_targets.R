# _targets.R file
library(targets)
# lapply(grep("R$", list.files("R"), value = TRUE), function(x) source(file.path("R", x)))
source("R/functions_data.R")
source("R/functions_fit.R")
packages.in <- c("rworldmap","stringr","ggplot2","tidyr","dplyr","terra","factoextra",
                 "rworldmap","modi","tibble","mastif")
for(i in 1:length(packages.in)) if(!(packages.in[i] %in% rownames(installed.packages()))) install.packages(packages.in[i])
options(tidyverse.quiet = TRUE)
sf::sf_use_s2(FALSE)
tar_option_set(packages = packages.in)
fecundity.am_clim=readRDS("_targets/objects/fecundity.am_clim")
fecundity.eu_clim=readRDS("_targets/objects/fecundity.eu_clim")
list(
  #%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  # - BLUR DATA ---- %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  #%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  # was done using complete dataset
  # tar_target(fecundity.am_clim,
  #            blur_nfi(nfi.file="data/not_public/fecundity.am_clim")),
  # tar_target(fecundity.eu_clim,
  #            blur_nfi(nfi.file="data/not_public/fecundity.eu_clim")),

    #%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  # - SPECIES SELECTION ---- %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  #%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

  tar_target(
    species.select,
    read.csv("data/species_meta.csv")[,-1]),
  tar_target(
    species_selection,
    species.select$species
  ),
  
  #%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  # - PREPARE DATA FOR FIT---- %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  #%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  tar_target(
    fecundity.fit.1, # margin set with 10th percentiles
    raw_data_margin(fecundity.eu_clim,
                    fecundity.am_clim,
                    species.select,
                    species_selection,
                    thresh=0.1)
  ),
  tar_target(
    fecundity.fit.25, # margin set with 25th percentiles
    raw_data_margin(fecundity.eu_clim,
                    fecundity.am_clim,
                    species.select,
                    species_selection,
                    thresh=0.25)
  ),
  tar_target(
    species.biome,
    get_biome(fecundity.fit.1)
  ),
  
  #%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  # - FIT MODEL ---- %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  #%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  tar_target(
    fitcontinentdiscrete_25,
    fit.continent.discrete(fecundity.fit.25,
                           folder="model/continent_discrete_25_margin")
  ),
   tar_target(
    fitspecies_25,
    fit.species(fecundity.fit.25,
                folder="model/species_continuous_25_margin")
  ),
  tar_target(
    fitbiomecontinuous_25,
    fit.biome.continuous(subset(fecundity.fit.25,dh_valid),
                         species.biome,
                         folder="model/biome_continous_25_margin")
  ),
  tar_target(
    fitbiomediscrete_25,
    fit.biome.discrete(fecundity.fit.25,
                       species.biome,
                       folder="model/biome_discrete_25_margin")
  ),
  NULL
)
