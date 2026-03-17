#####Quantifying Seawater Vertical Chemistry Variability from the Puerto Rico Coral Reef Monitoring Program Sites####
#Author: Catherine Hernandez, Travis Courtney, Juanita Carballeira
#Date: TBD

####Load Libraries####
library(performance)
library(tidyverse)
library(seacarb)
library(tigris)
library(ggthemes)
library(ggspatial)

#####Import Data, Mutate columns for consistent regions, and Calculate Surface - Bottom (T, S, rho, DO, BOD, TA, DIC, pH, Omega)####

#Catherine, please revise and make sure this is correct as you understand it, otherwise we can discuss

data= 
  read_csv("PRCRMP_WaterQualityData_2023-2025_v1.csv")  %>% 
  mutate(Region = str_replace_all(Region, pattern = "Southwest", replacement = "South")) %>% 
  mutate(Region = str_replace_all(Region, pattern = "Southeast", replacement = "South")) %>% 
  mutate(Region = str_replace_all(Region, pattern = "Mona/Desecheo", replacement = "West")) %>% 
  mutate(Surface_TA_umol_kg= as.numeric(Surface_TA_umol_kg)) %>% 
  mutate(Bottom_TA_umol_kg = as.numeric(Bottom_TA_umol_kg)) %>% 
  drop_na(Surface_Temp_C,Bottom_Temp_C,Surface_Sal_psu,Bottom_Sal_psu,Surface_DIC_umol_kg,Bottom_DIC_umol_kg,Surface_TA_umol_kg,Bottom_TA_umol_kg,Surface_pH,Bottom_pH,Surface_Van_Dorn_Depth_m,Bottom_Van_Dorn_Depth_m) %>% 
  mutate(Surface_p_dbar=gsw_p_from_z(Surface_Van_Dorn_Depth_m*-1, Latitude)) %>% 
  mutate(Surface_sal_g_kg=gsw_SA_from_SP(Surface_Sal_psu, Surface_p_dbar, Longitude, Latitude)) %>% 
  mutate(Surface_T_conserv_C=gsw_CT_from_t(Surface_sal_g_kg,Surface_Temp_C,Surface_p_dbar)) %>% 
  mutate(Surface_rho_kg_m3=gsw_rho(Surface_sal_g_kg,Surface_T_conserv_C,Surface_p_dbar)) %>% 
  mutate(Bottom_p_dbar=gsw_p_from_z(Bottom_Van_Dorn_Depth_m*-1, Latitude)) %>% 
  mutate(Bottom_sal_g_kg=gsw_SA_from_SP(Bottom_Sal_psu, Bottom_p_dbar, Longitude, Latitude)) %>% 
  mutate(Bottom_T_conserv_C=gsw_CT_from_t(Bottom_sal_g_kg,Bottom_Temp_C,Bottom_p_dbar)) %>% 
  mutate(Botttom_rho_kg_m3=gsw_rho(Bottom_sal_g_kg,Bottom_T_conserv_C,Bottom_p_dbar)) %>% 
  mutate(Surface_pH_T=
           carb(flag=15, var1=Surface_TA_umol_kg*10^-6, var2=Surface_DIC_umol_kg*10^-6 , S=Surface_Sal_psu,  T=Surface_Temp_C,Patm=1, 
                P=Surface_p_dbar/10, Pt=0, Sit=0,k1k2="x", kf="l", ks="d", pHscale="T", b="u74", gas="potential", warn="y", 
                eos="teos10", long=Longitude, lat=Latitude)$pH) %>% 
  mutate(Surface_Omega_ar=
           carb(flag=15, var1=Surface_TA_umol_kg*10^-6, var2=Surface_DIC_umol_kg*10^-6 , S=Surface_Sal_psu,  T=Surface_Temp_C,Patm=1, 
                P=Surface_p_dbar/10, Pt=0, Sit=0,k1k2="x", kf="l", ks="d", pHscale="T", b="u74", gas="potential", warn="y", 
                eos="teos10", long=Longitude, lat=Latitude)$OmegaAragonite) %>%
  mutate(Bottom_pH_T=
           carb(flag=15, var1=Bottom_TA_umol_kg*10^-6, var2=Bottom_DIC_umol_kg*10^-6 , S=Bottom_Sal_psu,  T=Bottom_Temp_C,Patm=1, 
                P=Bottom_p_dbar/10, Pt=0, Sit=0,k1k2="x", kf="l", ks="d", pHscale="T", b="u74", gas="potential", warn="y", 
                eos="teos10", long=Longitude, lat=Latitude)$pH) %>% 
  mutate(Bottom_Omega_ar=
           carb(flag=15, var1=Bottom_TA_umol_kg*10^-6, var2=Bottom_DIC_umol_kg*10^-6 , S=Bottom_Sal_psu,  T=Bottom_Temp_C,Patm=1, 
                P=Bottom_p_dbar/10, Pt=0, Sit=0,k1k2="x", kf="l", ks="d", pHscale="T", b="u74", gas="potential", warn="y", 
                eos="teos10", long=Longitude, lat=Latitude)$OmegaAragonite)%>% 
  mutate(depth=Bottom_Van_Dorn_Depth_m) %>% 
  mutate(temp_difference=Surface_Temp_C-Bottom_Temp_C) %>% 
  mutate(sal_difference_gkg=Surface_sal_g_kg-Bottom_sal_g_kg) %>%
  mutate(do_difference_mgL=Surface_DO_mg_L-Bottom_DO_mg_L) %>% 
  mutate(bod_difference_mgL=Surface_BOD_mg_L- Bottom_BOD_mg_L) %>% 
  mutate(density_difference=Surface_rho_kg_m3- Botttom_rho_kg_m3) %>% 
  mutate(dic_difference=Surface_DIC_umol_kg- Bottom_DIC_umol_kg) %>% 
  mutate(ta_difference=Surface_TA_umol_kg- Bottom_TA_umol_kg) %>% 
  mutate(pH_difference=Surface_pH_T - Bottom_pH_T) %>% 
  mutate(omega_arg_difference=Surface_Omega_ar- Bottom_Omega_ar) 

####Figure 1####
options(tigris_class = "sf")
PRmap=counties(state = "PR", cb = TRUE)

sitemapdata=data %>% 
  filter(Sampling_Cycle==3) %>% 
  filter(!str_detect(Site_Code,"-R"))

PRCRMP_map=
  ggplot()+
  geom_sf(data=PRmap,fill = '#A9A9A9', aes (geometry = geometry, fill='white'))+
  annotation_scale(location="br")+
  geom_point(sitemapdata, mapping=aes(x= Longitude, y = Latitude,color=as.factor(Region),fill=as.factor(Region),shape=as.factor(Depth),alpha=as.factor(Depth)),size= 3)+
  annotate("text", x = -67.4, y = 18.2, label = "West",color='#a1dab4',family='sans', fontface =2)+
  annotate("text", x = -66.75, y = 17.88, label = "South",color='#41b6c4',family='sans', fontface =2)+
  annotate("text", x = -65.3, y = 18.2, label = "Vieques/Culebra",color='#2c7fb8',family='sans', fontface =2)+
  annotate("text", x = -65.8, y = 18.51, label = "North/Northeast",color='#253494',family='sans', fontface =2)+
  scale_color_manual(name = 'Region',
                    values = c('West' = '#a1dab4', 'South' = '#41b6c4','Vieques/Culebra' = '#2c7fb8', 'North/Northeast' = '#253494'),
                    guide="none")+ 
    scale_fill_manual(name = 'Region',
                    values = c('West' = '#a1dab4', 'South' = '#41b6c4','Vieques/Culebra' = '#2c7fb8', 'North/Northeast' = '#253494'),
                               guide="none")+ 
  scale_shape_manual(name = 'Site Depth (m)',
                     values = c('5' = 21, '10' = 22, '15' = 23,'20' = 24, '30' = 25)) + 
  scale_alpha_discrete(name = 'Site Depth (m)',range = c(1, 0.2, 0.2))+
  scale_y_continuous(limits = c(17.85,18.55), expand = c(0, 0)) +
  scale_x_continuous(limits = c(-67.6,-65), expand = c(0, 0)) +
  xlab("")+
  ylab("")+
  theme_tufte()+
  theme(text = element_text(size=12,family="sans"),
        legend.position = "top",
        axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        strip.background = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.background = element_blank())
PRCRMP_map

ggsave('Figure_1.jpg', PRCRMP_map, width = 7, height = 3, dpi = 300)

####Table 1: Decomposition of Variance####

# Travis will do this

library(vegan)
library(reshape2)

temperature=
  melt(melt(data,
            id.vars=c("Region","Location","Site_Code","Date","Surface_Temp_C", "Bottom_Temp_C"),
            measure.vars=c("Surface_Temp_Depth_m", "Bottom_Temp_Depth_m" ),
            variable.name="Depth",
            value.name="Sample Depth"),
       id.vars=c("Region","Location","Site_Code","Date","Sample Depth"),
       measure.vars=c("Surface_Temp_C", "Bottom_Temp_C"),
       value.name="Temperature") %>% 
  rename(Depth="Sample Depth") %>% 
  select(!variable)


####Figure 2: Plot the distribution (points, box plot, + violin colored by region) for surface and depth for each sampling quarter for each parameter T, S, density, BOD, DO, pH, DIC, TA, Omega####

# Catherine will do this





####Figure 3: Plot the distribution (points, box plot, violin colored by region) for the depth gradients for each parameter T, S, density, BOD, DO, pH, DIC, TA, Omega####

# Catherine will do this, I recommend adding mutate lines to the above main coding script to calculate the depth gradients for each parameter as a new variable

# depth gradient = absolute value[(Surface - Bottom)/(site_depth)]

# modify this line in the above code to match the above equation: mutate(temp_difference=Surface_Temp_C-Bottom_Temp_C) %>% 

# for depth_gradient_temperature




####Figure 4: Plot the distribution (points, box plot, violin colored by region) for the gradients for each parameter T, S, BOD, DO, pH, DIC, TA, Omega vs density gradients####

# Catherine will do this

# depth gradients from Figure 3, but plotting each of them vs the density depth gradient

# density_gradient_temperature=depth_gradient_temperature/depth_gradient_density

# add mutate line to the above code to do this