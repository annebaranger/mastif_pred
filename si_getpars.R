library(targets)
library(dplyr)
fecundity<-rbind(tar_read(fecundity.eu_clim,store="target_nfi"),
                 tar_read(fecundity.am_clim,store="target_nfi"))

fecundity |> 
  group_by(species) |> 
  summarise(mean_cv=median(cv_plot,na.rm=TRUE)) |> 
  View()

fecundity |> filter(species=="sorbusAucupari") |> View()
dim(table(fecundity$species))


## parameters
phylo.select=tar_read(phylo.select_margin,store="target_nfi") #|>
# filter(species%in%species_selection_narrow)
species_selection=phylo.select$species
file="data/latest.mastif.tar/latest.mastif/latest/"
# load("data/latest.mastif.tar/latest.mastif/latest/europe/abies/parameters.rdata")
# parameters$betaFec

pars_tot=data.frame(species= character(),
              parameter=character(),
              estimate=numeric(),
              SE=numeric(),
              CI_025=numeric(),
              CI_975=numeric(),
              sig95=character())
phylo.select=tar_read(phylo.select_margin,store="target_nfi") |> 
  mutate(file=paste0("data/latest.mastif.tar/latest.mastif/latest/",zone,"/",tolower(genus),"/"))


for (i in 1:dim(phylo.select)[1]){
  print(i)
  file.sp=phylo.select$file[i]
  load(file.path(file.sp,"parameters.rdata"))
  load(file.path(file.sp,"inputs.rdata"))  
  sp=phylo.select$species[i]
  if(length(inputs$specNames)>1){
    pars=parameters$betaFec[grepl(sp,rownames(parameters$betaFec)),] |> 
      rownames_to_column(var="species") |> 
      separate(species,into=c("species","parameter"),sep=":")
  }else{
    pars=parameters$betaFec |> 
      rownames_to_column(var="parameter") |> 
      mutate(species=sp)
    }
  
  pars_tot=rbind(pars_tot,pars)
  rm(sp,file.sp,parameters,pars)
}
# save(pars_tot,file="output/pars_tot.rdata")
load("output/pars_tot.rdata")
pars_tot |> 
  rowwise() |> 
  mutate(species=case_when(substr(species,1,7)=="species"~substr(species,8,30),
                           TRUE~species)) |> 
  left_join(phylo.select[,c("species","species_l")]) |> 
  select(species_l,parameter,estimate,CI_025,CI_975,sig95) |> 
  arrange(species_l) |> 
  mutate(parameter=case_when(is.na(parameter)~"intercept",
                             TRUE~parameter)) |> 
  mutate(across(c(estimate, CI_025, CI_975),
                ~ ifelse(abs(.) < 0.001, 
                         format(., scientific = TRUE, digits = 2), 
                         format(., digits = 3)))) -> pars_final
save(pars_final,file="output/pars_final.rdata")

print(
  xtable::xtable(pars_final),
  include.rownames = FALSE,
  sanitize.text.function = identity   # keep scientific notation as text
)

genus_select=phylo.select |> 
  select(genus,zone) |> 
  mutate(genus=tolower(genus),
         region=zone) |> 
  select(-zone) |> 
  unique() |> 
  left_join(read.csv("data/mastif_obs_anne_geb.csv")) |> 
  arrange(genus)

print(
  xtable::xtable(genus_select),
  include.rownames = FALSE
)
