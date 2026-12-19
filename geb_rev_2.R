library(targets)
library(dplyr)
library(tidyr)
library(modi)
library(ggplot2)

phylo.select=tar_read(phylo.select_margin,store="target_nfi") #|>
# filter(species%in%species_selection_narrow)
species_selection=phylo.select$species

df.tree=rbind(tar_read(mastif.am,store="target_data")$df.tree,
              tar_read(mastif.eu,store="target_data")$df.tree) %>% 
  filter(species%in%species_selection)


tar_load(fecundity.fit.25,store="target_fit")
species_margins=fecundity.fit.25 %>% 
  select(species,mat,margin.temp) %>% 
  filter(!is.na(margin.temp)) %>% 
  unique()

thresh=0.4
margins=rbind(tar_read(fecundity.eu_clim,store="target_nfi") |> mutate(block="europe"),
              tar_read(fecundity.am_clim,store="target_nfi")|> mutate(block="america")) |>
  dplyr::select(plot,lon,lat,species,BA,ISP,map,mat,block) |>
  filter(BA!=0) |> #rm absences
  # mutate(dh=12*pet-map) |> 
  filter(!is.na(ISP)) |> 
  filter(species %in% species_selection) |> 
  group_by(species) |> 
  # compute weighted quantiles of sgdd and wai, and correlation between wai and sgdd
  mutate(hot=weighted.quantile(mat,prob=1-thresh)[[1]],
         cold=weighted.quantile(mat, prob=thresh)[[1]],
         mid_up=weighted.quantile(mat, prob=0.5+thresh/2)[[1]],
         mid_low=weighted.quantile(mat, prob=0.5-thresh/2)[[1]]) %>% 
  select(species,hot,cold,mid_up,mid_low) %>% 
  unique()

fec=df.tree %>% 
  left_join(margins) %>% 
  mutate(margin.temp=case_when(mat<=cold~"cold",
                               mat<mid_up&
                                 mat>mid_low~"midtemp",
                               mat>=hot~"hot"),
         ISP=fecEstMu/(diam^2),
         margin.temp=factor(margin.temp,levels=c("cold","midtemp","hot"))) %>% 
  filter(!is.na(margin.temp))

midfec=df.tree %>% 
  # filter(fecEstMu)
  group_by(plotID,species) |> 
  summarise(n_plot=n(),
            fecEstMu_plot=mean(fecEstMu,na.rm=TRUE),
            ISP_plot=mean(fecEstMu/diam^2,na.rm=TRUE),
            se_plot=sqrt(sum(fecEstSe^2)/n_plot),
            cv_plot=se_plot/fecEstMu_plot,
            .groups="drop") %>% 
  group_by(species) %>% 
  summarise(fecmean=mean(fecEstMu_plot),
            ispmean=mean(ISP_plot))

fec %>% 
  left_join(midfec) %>% 
  mutate(rel_ISP=ISP/fecmean) %>% 
  filter(margin.temp!="midtemp") %>% 
  filter(!is.na(rel_ISP)) %>% 
  ggplot(aes(margin.temp,rel_ISP))+
  geom_boxplot()+
  geom_hline(yintercept = 0)+
  facet_wrap(~species,scale="free_y")


df.tree %>% 
  left_join(margins) %>% 
  mutate(margin.temp=case_when(mat<=cold~"cold",
                               mat<mid_up&
                                 mat>mid_low~"midtemp",
                               mat>=hot~"hot"),
         ISP=log(fecEstMu/(diam^2)),
         margin.temp=factor(margin.temp,levels=c("cold","midtemp","hot")),
         year=as.numeric(year)) %>% 
  filter(!is.na(margin.temp)) %>% 
  ggplot(aes(margin.temp,year))+
  geom_jitter(alpha=0.2)+
  facet_wrap(~species,scale="free_y")
    


### example with fagus grandif
# species_subselect=df.tree %>%select(species,plotID,year) %>% unique() %>%  group_by(species) %>%
#   summarise(n=n(),.groups = "drop") %>%
#   arrange(desc(n)) %>%
#   slice(60:64) %>% pull(species)

species_subselect=c("fagusSylvatic","fagusGrandifo") #,"pinusPonderos","pinusEdulis","quercusRubra","quercusAlba"
fec=df.tree %>% 
  filter(species%in%species_subselect) %>%
  left_join(margins) %>%
  mutate(margin.temp=case_when(mat<=cold~"cold",
                               mat<mid_up&
                                 mat>mid_low~"midtemp",
                               mat>=hot~"hot"),
         margin.temp=factor(margin.temp,levels=c("cold","midtemp","hot")),
         year=case_when(length(year)>4~as.numeric(substr(year,1,4)),
                        TRUE~as.numeric(year))) %>% 
  filter(!is.na(margin.temp)) %>% 
  group_by(margin.temp,plotID,year,species) |> 
  summarise(n_plot=n(),
            fecEstMu_plot=mean(fecEstMu,na.rm=TRUE),
            ISP_plot=mean(fecEstMu/diam^2,na.rm=TRUE),
            se_plot=sqrt(sum(fecEstSe^2)/n_plot),
            cv_plot=se_plot/fecEstMu_plot,
            .groups="drop") %>% 
  left_join(midfec) %>% 
  mutate(rel_ISP=log(ISP_plot/ispmean)) %>% 
  filter(margin.temp!="midtemp") %>% 
  filter(rel_ISP!=-Inf) %>% 
  mutate(species=case_when(species=="fagusSylvatic"~"Fagus sylvatica",
                           species=="fagusGrandifo"~"Fagus grandifolia"))

df_mean <- fec %>%
  group_by(margin.temp, year,species) %>%
  summarise(rel_ISP = mean(ISP_plot, na.rm = TRUE), .groups = "drop")

# Position x pour les boxplots (à droite du dernier point temporel)
x_box <- max(fec$year, na.rm = TRUE) + 15

ggplot() +
  # Séries individuelles
  geom_point(
    data = fec,
    aes(x = year, y = ISP_plot, color = margin.temp),
    alpha = 0.4,size=0.8
  ) +
  geom_line(
    data = fec,
    aes(x = year, y = ISP_plot, group = plotID, color = margin.temp,
        linewidth="ISP per plot"),
    alpha = 0.35
  ) +
  # Moyennes par margin.temp
  geom_line(
    data = df_mean,
    aes(x = year, y = rel_ISP, color = margin.temp,
        linewidth = "ISP per margin"),
  ) +
  # Boxplots "collés" à droite
  geom_boxplot(
    data = fec,
    aes(x = x_box, y = ISP_plot, fill = margin.temp, color = margin.temp),
    width = 10,
    alpha = 0.35,
    inherit.aes = FALSE,
    position = position_dodge(width = 15),
    outliers = FALSE
  ) +
  # scale_x_continuous(
  #   breaks = c(sort(unique(fec$year)), x_box),
  #   labels = c(sort(unique(fec$year)), "Distribution ISP")
  # ) +
  geom_hline(yintercept = 0)+
  labs(x = "Year", y = "ISP (g/m2)", color = "Margin", fill = "Margin",
       linewidth = "Series type") +
  theme_minimal() +
  scale_color_manual(values=c("steelblue","orange"))+
  scale_fill_manual(values=c("steelblue","orange"))+
  scale_linewidth_manual(
    values = c("ISP per plot" = 0.6,
               "ISP per margin"  = 1.4)
  )+
  scale_y_log10(breaks=c(0.0001,0.01,1,100),
                labels = c("0.0001","0.01","1","100"))+
  scale_x_continuous(breaks=c(1980,2000,2020))+
  theme(legend.position = "bottom",
        axis.text.x=element_text(angle=0.45))+
  facet_wrap(~species,#scales="free_y",
             ncol=2)


### check parameters values
load("output/pars_final.rdata")
thresh=0.3
species_selection=phylo.select %>% filter(cold_valid) %>% pull(species)
margins=rbind(tar_read(fecundity.eu_clim,store="target_nfi") |> mutate(block="europe"),
              tar_read(fecundity.am_clim,store="target_nfi")|> mutate(block="america")) |>
  dplyr::select(plot,lon,lat,species,BA,ISP,map,mat,block) |>
  filter(BA!=0) |> #rm absences
  # mutate(dh=12*pet-map) |> 
  filter(!is.na(ISP)) |> 
  filter(species %in% species_selection) |> 
  group_by(species) |> 
  # compute weighted quantiles of sgdd and wai, and correlation between wai and sgdd
  mutate(min=min(mat)[[1]],
         max=max(mat)[[1]],
         hot=weighted.quantile(mat,prob=1-thresh)[[1]],
         cold=weighted.quantile(mat, prob=thresh)[[1]],
         mid_low=weighted.quantile(mat, prob=0.5-thresh/2)[[1]],
         mid_up=weighted.quantile(mat, prob=0.5+thresh/2)[[1]]) %>% 
  select(species,hot,cold,mid_low,mid_up,min,max) %>% 
  unique()

is_increasing_quad <- function(a, b, Tcold, Thot, strict = FALSE) {
  d_cold <- 2 * a * Tcold + b
  d_hot  <- 2 * a * Thot  + b
  
  if (strict) {
    return(d_cold > 0 & d_hot > 0)
  } else {
    return(d_cold >= 0 & d_hot >= 0)
  }
}
pars_final %>% 
  ungroup() %>% 
  filter(grepl(pattern="tempSite",parameter)) %>% 
  # mutate(estimate=case_when(sig95!="*"~"0",
  #                           TRUE~estimate)) %>% 
  left_join(phylo.select[,c("species","species_l")]) %>% 
  left_join(margins) %>%
  dplyr::select(-CI_025,-CI_975,-sig95) %>%
  pivot_wider(names_from = parameter,
              values_from = estimate, 
              values_fn = as.numeric) %>% 
  mutate(tempSite=if_else(is.na(tempSite),0,tempSite),
         `I(tempSite^2)`=if_else(is.na(`I(tempSite^2)`),0,`I(tempSite^2)`)) %>% 
  filter(species %in% species_selection)->pars_test
  # mutate(fec_incr=is_increasing_quad(as.numeric(`I(tempSite^2)`),
  #                                    as.numeric(tempSite),
  #                                    cold,
  #                                    mid_low))->pars_resp


### compute mean predicted fecundiyt over the margin
fec_incr=data.frame(species= character(),
                    fec_cold=numeric(),
                    fec_mid=numeric(),
                    fec_hot=numeric(),
                    fec_incr=numeric())

for (sp in pars_test$species_l){
  pars_sp=pars_test[pars_test$species_l==sp,]
  up=unique(pars_sp[,"max"])[[1]]
  low=unique(pars_sp[,"min"])[[1]]
  pars_sp %>% 
    expand_grid(temp=seq(low,up,length.out=200)) %>% 
    mutate(fec=as.numeric(`I(tempSite^2)`)*temp^2+as.numeric(tempSite)*temp) %>% 
    mutate(margin=case_when(temp<cold~"cold",
                            temp>mid_low&temp<mid_up~"mid",
                            temp>hot~"hot")) %>% 
    group_by(margin) %>% 
    summarise(meanfec=mean(fec)) %>% filter(!is.na(margin))->fec_sp
  fec_incr=rbind(fec_incr,
                 data.frame(species= sp,
                            fec_cold=fec_sp[fec_sp$margin=="cold","meanfec"][[1]],
                            fec_mid=fec_sp[fec_sp$margin=="mid","meanfec"][[1]],
                            fec_hot=fec_sp[fec_sp$margin=="hot","meanfec"][[1]],
                            fec_incr=fec_sp[fec_sp$margin=="mid","meanfec"][[1]]-fec_sp[fec_sp$margin=="cold","meanfec"][[1]]
                            )
                 )
}

### compute difference between lowest temperature of the niche and center of the climatic range

fec_incr=data.frame(species= character(),
                    fec_cold=numeric(),
                    fec_mid=numeric(),
                    fec_incr=numeric())

for (sp in pars_test$species_l){
  pars_sp=pars_test[pars_test$species_l==sp,]
  temp=pars_sp$tempSite
  temp2=pars_sp$`I(tempSite^2)`
  min_fec=temp2*pars_sp$min^2+temp*pars_sp$min
  mid=(pars_sp$mid_low+pars_sp$mid_up)/2
  mid_fec=temp2*mid^2+temp*mid
  fec_incr=rbind(fec_incr,
                 data.frame(species= sp,
                            fec_cold=min_fec,
                            fec_mid=mid_fec,
                            fec_incr=mid_fec-min_fec
                 )
  )
}

fec_incr %>% 
  mutate(across(matches("fec"),
                ~round(.,digits=1)))->table
print(xtable::xtable(table),include.rownames=FALSE)

### analysis on fits
tar_load(fitspecies_25,store="target_fit_margin")
fitspecies_25 %>% 
  group_by(species, margin.temp) %>% 
  summarise(meanfec=mean(posterior)) %>% 
  pivot_wider(names_from = margin.temp,
              values_from = meanfec) %>% 
  mutate(cold_dif=(mid-cold)>0) %>% 
  ungroup() %>% View()
  summarise(perc_true=sum(cold_dif,na.rm=TRUE)/(sum(!cold_dif,na.rm=TRUE)+sum(cold_dif,na.rm=TRUE)))
