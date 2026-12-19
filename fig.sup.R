tar_load(c(species.phylo,species_class,species_selection_large,species_selection_nfi,species_selection_gbif))

phylo.select<-species.phylo |>
  inner_join(species_class) |>  # keep only species present in nfi and mastif
  filter(species %in% species_selection_large) |> 
  separate(species_l,into=c("genus","species_only"),remove=FALSE) |> 
  mutate(s_p=str_replace(species_l," ","_"),
         sp_little=paste0(tolower(substr(genus,1,4)),substr(species_only,1,4)),
         dir.sp=case_when(block=="america"~paste0("data/USTreeAtlas-main/shp/",sp_little),
                           block=="europe"~paste0("data/chorological_maps_dataset/",species_l,"/shapefiles")),
         direx=dir.exists(dir.sp)) |> 
  filter(direx) |> 
  mutate(
         file.sp=case_when(block=="america"~sp_little,
                          block=="europe"~paste0(s_p,"_plg")),
         file.sp=case_when(species=="fagusSylvatic"~"Fagus_sylvatica_sylvatica_plg",
                           species=="quercusIlex"~"Quercus_ilex_ilex_plg",
                           TRUE~file.sp),
         filex=file.exists(file.path(dir.sp,paste0(file.sp,".shp"))) 
  ) |>
  filter(filex)

map_raster=terra::rast("data/CHELSA/CHELSA_bio12_1981-2010_V.2.1.tif")
pet_raster=terra::rast("data/CHELSA/CHELSA_pet_penman_mean_1981-2010_V.2.1.tif")
mat_raster=terra::rast("data/CHELSA/CHELSA_bio1_1981-2010_V.2.1.tif")
dh_raster=pet_raster-map_raster/12
list_rast=list(mat=mat_raster,
               dh=dh_raster)
list_rast_min <- lapply(list_rast, function(r) {
  aggregate(r, fact = 10,fun="min")
})
list_rast_max <- lapply(list_rast, function(r) {
  aggregate(r, fact =10,fun="max")
})

sf::sf_use_s2(FALSE)
usmap <- sf::st_as_sf(getMap(resolution = "high")) |> 
  # filter(GEOUNIT%in% c("United States of America","Canada")) |> 
  sf::st_crop(xmin=-170,xmax=-55,ymin=025,ymax=90)
eumap <- sf::st_as_sf(getMap(resolution = "high")) |> 
  sf::st_crop(xmin=-10,xmax=35,ymin=35,ymax=70)
df_extrema<-data.frame(species=phylo.select$species) |> 
  crossing(clim=c("mat","dh")) |> group_by(species,clim) |> 
  crossing(limit=c("qhigh","qlow")) |> 
  left_join(species_selection_gbif$df.quant) |> 
  left_join(species_selection_nfi$df.quant) |> 
  select(species,clim,limit,value_gbif,range_gbif,value_nfi,range.nfi) |> 
  mutate(value_exp=NA,range_exp=NA)
for(sp in unique(phylo.select$species)){
  print(sp)
  if(phylo.select[phylo.select$species==sp,"block"]=="america"){
    continent.map=usmap$geometry
  }
  if(phylo.select[phylo.select$species==sp,"block"]=="europe"){
    continent.map=eumap$geometry
  }
  
  sp_map=sf::read_sf(dsn=phylo.select[phylo.select$species==sp,"dir.sp"],
                     layer=phylo.select[phylo.select$species==sp,"file.sp"]) |>
    sf::st_set_crs(sf::st_crs(continent.map)) |> 
    sf::st_intersection(continent.map)
  
  for(i in 1:length(list_rast)){
    terra::mask(list_rast_min[[i]],vect(sp_map))->mask_min
    terra::mask(list_rast_max[[i]],vect(sp_map))->mask_max
    q05=global(mask_min, quantile, probs=c(0.05), na.rm=TRUE)[["X5."]]
    q95=global(mask_min, quantile, probs=c(0.95), na.rm=TRUE)[["X95."]]
    df_extrema[df_extrema$species==sp &
                 df_extrema$clim==names(list_rast)[i]&
                 df_extrema$limit=="qhigh",c("value_exp","range_exp")]=list(q95,
                                                                            q95-q05)
    df_extrema[df_extrema$species==sp &
                 df_extrema$clim==names(list_rast)[i]&
                 df_extrema$limit=="qlow",c("value_exp","range_exp")]=list(q05,
                                                                           q95-q05)
  }
  
}

df=select_species_expert(map_file="data/CHELSA/CHELSA_bio12_1981-2010_V.2.1.tif",
                         pet_file="data/CHELSA/CHELSA_pet_penman_mean_1981-2010_V.2.1.tif",
                         mat_file="data/CHELSA/CHELSA_bio1_1981-2010_V.2.1.tif",
                         species_selection_gbif,
                         species_selection_nfi,
                         phylo.select
                         )
