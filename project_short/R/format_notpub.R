tar_load(species.phylo) # all species from mastif
tar_load(species_class) # all species from nfi


species.meta<-species_class |> 
  left_join(species.phylo) |> 
  # mutate(species_name=species,
  #        species=as.numeric(as.factor(species))) |> 
  select(species,block,zone,mean_lon) #species_name


write.csv(species.meta,"species.meta.csv")


gbif<-gbif_niche[,c("species","mat.qhigh","mat.qlow","mat.rhigh","mat.rlow",
              "dh.qhigh","dh.qlow","dh.rhigh","dh.rlow")]|> 
  separate(species,into=c("genus","sp")) |> 
  mutate(species=paste0(substr(tolower(genus),1,8),substr(str_to_title(sp),1,8))) |> 
  rename(species_name=species) |> 
  left_join(species.meta[,c("species","species_name")],by=c("species_name")) |> 
  select(-species_name) |> 
  filter(!is.na(species)) |> 
  select(-c("sp","genus"))

write.csv(gbif,"data/sp_gbif_climate.csv")

species.select |> left_join(species.meta) |> 
  filter(!species_name %in% phylo.select$species)



loadRData <- function(fileName){
  #loads an RData file, and returns it
  load(fileName)
  get(ls()[ls() != "fileName"])
}



folder="model/species_continuous_25_margin"
species.meta=read.csv("data/not_public/species.meta.csv")
folder_bis="model/species_continuous_25_margin"
listf=list.files(folder)
for (f in listf){
  print(f)
  species_name=strsplit(f,"_")[[1]][2]
  species=species.meta[species.meta$species_name==species_name,"species"]
  mod<-loadRData(file.path(folder,f))
  save(mod, file = paste0("model/species_continuous_25_margin_2/ancova_",species,"_lin.RData"))
}


## final modif with species names
phylo.select<-readRDS("../target_nfi/objects/phylo.select_margin")
species_meta<-phylo.select |> 
  select(species,species_l,s_p,genus,species_only,family,order,taxa,
         block,zone,mean_lon,dh_valid,hot_valid,cold_valid)
write.csv(species_meta,"data/species_meta.csv")
