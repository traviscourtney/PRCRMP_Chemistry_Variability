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
install.packages("forstringr")
library(forstringr)

#####Import Data, Mutate columns for consistent regions, and Calculate Surface - Bottom (T, S, rho, DO, BOD, TA, DIC, pH, Omega)####

#Import data and calculate surface and bottom density and pressure
data= 
  read_csv("PRCRMP_WaterQualityData_2023-2025_v1.csv")  %>% 
  mutate(Region = str_replace_all(Region, pattern = "Southwest", replacement = "South")) %>% 
  mutate(Region = str_replace_all(Region, pattern = "Southeast", replacement = "South")) %>% 
  mutate(Region = str_replace_all(Region, pattern = "Mona/Desecheo", replacement = "West")) %>% 
  mutate(Surface_TA_umol_kg= as.numeric(Surface_TA_umol_kg)) %>% 
  mutate(Bottom_TA_umol_kg = as.numeric(Bottom_TA_umol_kg)) %>% 
  mutate(Surface_p_dbar=gsw_p_from_z(Surface_Van_Dorn_Depth_m*-1, Latitude)) %>% 
  mutate(Surface_sal_g_kg=gsw_SA_from_SP(Surface_Sal_psu, Surface_p_dbar, Longitude, Latitude)) %>% 
  mutate(Surface_T_conserv_C=gsw_CT_from_t(Surface_sal_g_kg,Surface_Temp_C,Surface_p_dbar)) %>% 
  mutate(Surface_rho_kg_m3=gsw_rho(Surface_sal_g_kg,Surface_T_conserv_C,Surface_p_dbar)) %>% 
  mutate(Bottom_p_dbar=gsw_p_from_z(Bottom_Van_Dorn_Depth_m*-1, Latitude)) %>% 
  mutate(Bottom_sal_g_kg=gsw_SA_from_SP(Bottom_Sal_psu, Bottom_p_dbar, Longitude, Latitude)) %>% 
  mutate(Bottom_T_conserv_C=gsw_CT_from_t(Bottom_sal_g_kg,Bottom_Temp_C,Bottom_p_dbar)) %>% 
  mutate(Bottom_rho_kg_m3=gsw_rho(Bottom_sal_g_kg,Bottom_T_conserv_C,Bottom_p_dbar))

#Select all data containing NA flags that would interfere with seacarb calculations to separate data for subsequent re-merge
data_seacarb_removed_na=
  data %>% 
  filter(is.na(Surface_Temp_C) | is.na(Bottom_Temp_C) | is.na(Surface_Sal_psu) | is.na(Bottom_Sal_psu) | is.na(Surface_DIC_umol_kg) | is.na(Bottom_DIC_umol_kg) | is.na(Surface_TA_umol_kg) | is.na(Bottom_TA_umol_kg) | is.na(Surface_pH) | is.na(Bottom_pH) | is.na(Surface_Van_Dorn_Depth_m) | is.na(Bottom_Van_Dorn_Depth_m)) %>% 
  mutate(Surface_pH_T=NA) %>% 
  mutate(Surface_Omega_ar=NA) %>% 
  mutate(Bottom_pH_T=NA) %>% 
  mutate(Bottom_Omega_ar=NA)

#Evaluate seacarb to calculate pH and seawater saturation state on the data with NA removed to avoid error messages
data_seacarb=
  data %>% 
  drop_na(Surface_Temp_C,Bottom_Temp_C,Surface_Sal_psu,Bottom_Sal_psu,Surface_DIC_umol_kg,Bottom_DIC_umol_kg,Surface_TA_umol_kg,Bottom_TA_umol_kg,Surface_pH,Bottom_pH,Surface_Van_Dorn_Depth_m,Bottom_Van_Dorn_Depth_m) %>% 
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
                eos="teos10", long=Longitude, lat=Latitude)$OmegaAragonite)

#merge na removed and seacarb calculated data into one data frame to calculate vertical variability for full dataset with no data points removed
data_all = rbind(data_seacarb_removed_na,data_seacarb) %>% 
  mutate(depth=Bottom_Van_Dorn_Depth_m) %>% 
  
  #surface-bottom differences  
  mutate(temp_difference=Surface_Temp_C-Bottom_Temp_C) %>% 
  mutate(sal_difference_gkg=Surface_sal_g_kg-Bottom_sal_g_kg) %>%
  mutate(do_difference_mgL=Surface_DO_mg_L-Bottom_DO_mg_L) %>% 
  mutate(bod_difference_mgL=Surface_BOD_mg_L- Bottom_BOD_mg_L) %>% 
  mutate(density_difference=Surface_rho_kg_m3- Bottom_rho_kg_m3) %>% 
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
library(forstringr)

temperature=
  melt(melt(data_all,
            id.vars=c("Sampling_Cycle","Region","Location","Site_Code","Month","Day","Year","Date","Depth","Surface_Temp_C", "Bottom_Temp_C"),
            measure.vars=c("Surface_Temp_Depth_m", "Bottom_Temp_Depth_m" ),
            variable.name="Depth",
            value.name="Sample Depth"),
       id.vars=c("Sampling_Cycle","Region","Location","Site_Code","Month","Day","Year","Date","Depth","Sample Depth"),
       measure.vars=c("Surface_Temp_C", "Bottom_Temp_C"),
       value.name="Temperature") %>% 
  mutate("Reef"=substr(Site_Code,1,4)) %>% 
  mutate("Year_2"=str_right(Year, 2)) %>% 
  rename(Quarter="Sampling_Cycle") %>% 
  select("Quarter","Region","Location","Reef","Depth","Site_Code","Date","Month","Day","Year_2","Sample Depth","Temperature") %>% 
  rename(Year="Year_2")

write.csv(temperature,"temperature.csv",row.names=FALSE)

####Figure 2: Plot the distribution (points, box plot, + violin colored by region) for surface and depth for each sampling quarter for each parameter T, S, density, BOD, DO, pH, DIC, TA, Omega####

# Catherine will do this
region_colors <- c("West" = "#a1dab4","South" = "#41b6c4","Vieques/Culebra" = "#2c7fb8","North/Northeast" = "#253494")
depth_shapes <- c("5" = 21,"10" = 22,"15" = 23,"20" = 24,"30" = 25)
depth_alpha <- c("5" = 1.00,"10" = 0.85,"15" = 0.70,"20" = 0.50,"30" = 0.30)

fig2_sites <- bind_rows(
  data_all %>%
    transmute(
      Sampling_Cycle,
      Region,
      Site_Code,
      Site_Depth = as.character(Depth),
      Depth_Position = "Surface",
      Parameter = "Temp",
      Value = Surface_Temp_C
    ),
  data_all %>%
    transmute(
      Sampling_Cycle,
      Region,
      Site_Code,
      Site_Depth = as.character(Depth),
      Depth_Position = "Bottom",
      Parameter = "Temp",
      Value = Bottom_Temp_C
    ),
  data_all %>%
    transmute(
      Sampling_Cycle,
      Region,
      Site_Code,
      Site_Depth = as.character(Depth),
      Depth_Position = "Surface",
      Parameter = "Salinity",
      Value = Surface_Sal_psu
    ),
  data_all %>%
    transmute(
      Sampling_Cycle,
      Region,
      Site_Code,
      Site_Depth = as.character(Depth),
      Depth_Position = "Bottom",
      Parameter = "Salinity",
      Value = Bottom_Sal_psu
    ),
  data_all %>%
    transmute(
      Sampling_Cycle,
      Region,
      Site_Code,
      Site_Depth = as.character(Depth),
      Depth_Position = "Surface",
      Parameter = "Density",
      Value = Surface_rho_kg_m3
    ),
  data_all %>%
    transmute(
      Sampling_Cycle,
      Region,
      Site_Code,
      Site_Depth = as.character(Depth),
      Depth_Position = "Bottom",
      Parameter = "Density",
      Value = Bottom_rho_kg_m3
    ),
  data_all %>%
    transmute(
      Sampling_Cycle,
      Region,
      Site_Code,
      Site_Depth = as.character(Depth),
      Depth_Position = "Surface",
      Parameter = "BOD",
      Value = Surface_BOD_mg_L
    ),
  data_all %>%
    transmute(
      Sampling_Cycle,
      Region,
      Site_Code,
      Site_Depth = as.character(Depth),
      Depth_Position = "Bottom",
      Parameter = "BOD",
      Value = Bottom_BOD_mg_L
    ),
  data_all %>%
    transmute(
      Sampling_Cycle,
      Region,
      Site_Code,
      Site_Depth = as.character(Depth),
      Depth_Position = "Surface",
      Parameter = "DO",
      Value = Surface_DO_mg_L
    ),
  data_all %>%
    transmute(
      Sampling_Cycle,
      Region,
      Site_Code,
      Site_Depth = as.character(Depth),
      Depth_Position = "Bottom",
      Parameter = "DO",
      Value = Bottom_DO_mg_L
    ),
  data_all %>%
    transmute(
      Sampling_Cycle,
      Region,
      Site_Code,
      Site_Depth = as.character(Depth),
      Depth_Position = "Surface",
      Parameter = "pH",
      Value = Surface_pH_T
    ),
  data_all %>%
    transmute(
      Sampling_Cycle,
      Region,
      Site_Code,
      Site_Depth = as.character(Depth),
      Depth_Position = "Bottom",
      Parameter = "pH",
      Value = Bottom_pH_T
    ),
  data_all %>%
    transmute(
      Sampling_Cycle,
      Region,
      Site_Code,
      Site_Depth = as.character(Depth),
      Depth_Position = "Surface",
      Parameter = "DIC",
      Value = Surface_DIC_umol_kg
    ),
  data_all %>%
    transmute(
      Sampling_Cycle,
      Region,
      Site_Code,
      Site_Depth = as.character(Depth),
      Depth_Position = "Bottom",
      Parameter = "DIC",
      Value = Bottom_DIC_umol_kg
    ),
  data_all %>%
    transmute(
      Sampling_Cycle,
      Region,
      Site_Code,
      Site_Depth = as.character(Depth),
      Depth_Position = "Surface",
      Parameter = "TA",
      Value = Surface_TA_umol_kg
    ),
  data_all %>%
    transmute(
      Sampling_Cycle,
      Region,
      Site_Code,
      Site_Depth = as.character(Depth),
      Depth_Position = "Bottom",
      Parameter = "TA",
      Value = Bottom_TA_umol_kg
    ),
  data_all %>%
    transmute(
      Sampling_Cycle,
      Region,
      Site_Code,
      Site_Depth = as.character(Depth),
      Depth_Position = "Surface",
      Parameter = "Omega",
      Value = Surface_Omega_ar
    ),
  data_all %>%
    transmute(
      Sampling_Cycle,
      Region,
      Site_Code,
      Site_Depth = as.character(Depth),
      Depth_Position = "Bottom",
      Parameter = "Omega",
      Value = Bottom_Omega_ar
    )
) %>%
  filter(!is.na(Value)) %>%
  mutate(
    Region = factor(Region, levels = c("West", "South", "Vieques/Culebra", "North/Northeast")),
    Sampling_Cycle = factor(Sampling_Cycle, levels = c(1, 2, 3, 4, 5, 6, 7, 8)),
    Site_Depth = factor(Site_Depth, levels = c("5", "10", "15", "20", "30"))
  )


#### Temperature plots ####

temp_plot_data <- fig2_sites %>%
  filter(Parameter == "Temp") %>%
  mutate(Region = factor(Region, levels = c("West", "South", "Vieques/Culebra", "North/Northeast")),
         Sampling_Cycle = factor(Sampling_Cycle, levels = c(1, 2, 3, 4, 5, 6, 7, 8)),
         Site_Depth = factor(Site_Depth, levels = c("5", "10", "15", "20", "30")))

#Surface plot
temp_surface_plot <- ggplot(
  temp_plot_data %>% filter(Depth_Position == "Surface"),
  aes(x = Sampling_Cycle, y = Value, group = interaction(Sampling_Cycle, Region))) +
  geom_vline( xintercept = seq(1.5, 7.5, by = 1),color = "grey85",linewidth = 0.4) +
  geom_violin(aes(fill = Region, color = Region), alpha = 0.14, trim = FALSE, position = position_dodge(width =     0.75),linewidth = 0.35) +
  geom_boxplot(aes(fill = Region, color = Region),width = 0.17, outlier.shape = NA,alpha = 0.45,  position =        position_dodge(width = 0.75),linewidth = 0.65) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),size = 3.0,stroke = 1.0,
             position = position_jitterdodge(jitter.width = 0.05,dodge.width = 0.75)) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  scale_x_discrete(labels = c("1" = "Q1", "2" = "Q2", "3" = "Q3", "4" = "Q4","5" = "Q5", "6" = "Q6", "7" = "Q7",     "8" = "Q8")) +
  scale_y_continuous(
    breaks = seq(floor(min(temp_plot_data$Value[temp_plot_data$Depth_Position == "Surface"], na.rm = TRUE)),
                 ceiling(max(temp_plot_data$Value[temp_plot_data$Depth_Position == "Surface"], na.rm = TRUE)),by = 1)) +
  coord_cartesian(ylim = c(floor(min(temp_plot_data$Value[temp_plot_data$Depth_Position == "Surface"], na.rm =      TRUE)),ceiling(max(temp_plot_data$Value[temp_plot_data$Depth_Position == "Surface"], na.rm = TRUE)))) +
  guides(color = guide_legend(order = 1,override.aes = list(shape = 22,fill = unname(region_colors),alpha = 1,
                                                            size = 5,stroke = 1)),shape = guide_legend(order = 2, override.aes = list(color = "grey35",fill = "white",
                                                                                                                                      alpha = c(1.00, 0.85, 0.70, 0.50, 0.30),size = 5,stroke = 1))) +
  labs(title = "Surface",
       x = "Sampling Quarter",
       y = "Temperature (°C)") +
  theme_tufte() +theme(
    text = element_text(size = 12, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0.5, color = "black"),
    axis.title = element_text(face = "bold", color = "black"),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "top",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank())


#Bottom plot
temp_bottom_plot <- ggplot(
  temp_plot_data %>% filter(Depth_Position == "Bottom"),
  aes(x = Sampling_Cycle, y = Value, group = interaction(Sampling_Cycle, Region))) +
  geom_vline( xintercept = seq(1.5, 7.5, by = 1),
              color = "grey85",linewidth = 0.4) +
  geom_violin(aes(fill = Region, color = Region), alpha = 0.14, trim = FALSE, position = position_dodge(width =     0.75),linewidth = 0.35) +
  geom_boxplot(aes(fill = Region, color = Region),width = 0.17, outlier.shape = NA,alpha = 0.45,  
               position =    position_dodge(width = 0.75),linewidth = 0.65) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),size = 3.0,stroke = 1.0,
             position = position_jitterdodge(jitter.width = 0.05,dodge.width = 0.75)) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  scale_x_discrete(labels = c("1" = "Q1", "2" = "Q2", "3" = "Q3", "4" = "Q4","5" = "Q5", "6" = "Q6", "7" = "Q7",     "8" = "Q8")) +
  scale_y_continuous(
    breaks = seq(floor(min(temp_plot_data$Value[temp_plot_data$Depth_Position == "Bottom"], na.rm = TRUE)),
                 ceiling(max(temp_plot_data$Value[temp_plot_data$Depth_Position == "Bottom"], na.rm = TRUE)),by = 1)) +
  coord_cartesian(ylim = c(floor(min(temp_plot_data$Value[temp_plot_data$Depth_Position == "Bottom"], na.rm =      TRUE)),ceiling(max(temp_plot_data$Value[temp_plot_data$Depth_Position == "Bottom"], na.rm = TRUE)))) +
  guides(color = guide_legend(order = 1,override.aes = list(shape = 22,fill = unname(region_colors),alpha = 1,
                                                            size = 5,stroke = 1)),shape = guide_legend(order = 2, override.aes = list(color = "grey35",fill = "white",
                                                                                                                                      alpha = c(1.00, 0.85, 0.70, 0.50, 0.30),size = 5,stroke = 1))) +
  labs(title = "Bottom",
       x = "Sampling Quarter",
       y = "Temperature (°C)") +
  theme_tufte() +theme(
    text = element_text(size = 12, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0.5, color = "black"),
    axis.title = element_text(face = "bold", color = "black"),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "top",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank())



#### Salinity plots ####

sal_plot_data <- fig2_sites %>%
  filter(Parameter == "Salinity") %>%
  mutate(
    Region = factor(Region, levels = c("West", "South", "Vieques/Culebra", "North/Northeast")),
    Sampling_Cycle = factor(Sampling_Cycle, levels = c(1, 2, 3, 4, 5, 6, 7, 8)),
    Site_Depth = factor(Site_Depth, levels = c("5", "10", "15", "20", "30")))

#Surface plot
sal_surface_plot <- ggplot(
  sal_plot_data %>% filter(Depth_Position == "Surface"),
  aes(x = Sampling_Cycle, y = Value, group = interaction(Sampling_Cycle, Region))) +
  geom_vline( xintercept = seq(1.5, 7.5, by = 1),
              color = "grey85",linewidth = 0.4) +
  geom_violin(aes(fill = Region, color = Region), alpha = 0.14, trim = FALSE, position = position_dodge(width =     0.75),
              linewidth = 0.35) +
  geom_boxplot(aes(fill = Region, color = Region),width = 0.17, outlier.shape = NA,alpha = 0.45,
               position =    position_dodge(width = 0.75),
               linewidth = 0.65) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),size = 3.0,stroke = 1.0,
             position = position_jitterdodge(jitter.width = 0.05,dodge.width = 0.75)) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  scale_x_discrete(labels = c("1" = "Q1", "2" = "Q2", "3" = "Q3", "4" = "Q4","5" = "Q5", "6" = "Q6", "7" = "Q7",     "8" = "Q8")) +
  scale_y_continuous(
    breaks = seq(floor(min(sal_plot_data$Value[sal_plot_data$Depth_Position == "Surface"], na.rm = TRUE)),
                 ceiling(max(sal_plot_data$Value[sal_plot_data$Depth_Position == "Surface"], na.rm = TRUE)),
                 by = 1)) +
  coord_cartesian(ylim = c(floor(min(sal_plot_data$Value[sal_plot_data$Depth_Position == "Surface"], na.rm =      TRUE)),ceiling(max(sal_plot_data$Value[sal_plot_data$Depth_Position == "Surface"], na.rm = TRUE)))) +
  guides(color = guide_legend(order = 1,override.aes = list(shape = 22,fill = unname(region_colors),alpha = 1,
                                                            size = 5,stroke = 1)),
         shape = guide_legend(order = 2, override.aes = list(color = "grey35",fill = "white",
                                                             alpha = c(1.00, 0.85, 0.70, 0.50, 0.30),size = 5,stroke = 1))) +
  labs(title = "Surface",
       x = "Sampling Quarter",
       y = "Salinity (psu)") +
  theme_tufte() +theme(
    text = element_text(size = 12, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0.5, color = "black"),
    axis.title = element_text(face = "bold", color = "black"),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "top",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank())

#Bottom plot
sal_bottom_plot <- ggplot(
  sal_plot_data %>% filter(Depth_Position == "Bottom"),
  aes(x = Sampling_Cycle, y = Value, group = interaction(Sampling_Cycle, Region))) +
  geom_vline( xintercept = seq(1.5, 7.5, by = 1),
              color = "grey85",linewidth = 0.4) +
  geom_violin(aes(fill = Region, color = Region), alpha = 0.14, trim = FALSE, position = position_dodge(width =     0.75),
              linewidth = 0.35) +
  geom_boxplot(aes(fill = Region, color = Region),width = 0.17, outlier.shape = NA,alpha = 0.45,
               position =    position_dodge(width = 0.75),
               linewidth = 0.65) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),size = 3.0,stroke = 1.0,
             position = position_jitterdodge(jitter.width = 0.05,dodge.width = 0.75)) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  scale_x_discrete(labels = c("1" = "Q1", "2" = "Q2", "3" = "Q3", "4" = "Q4","5" = "Q5", "6" = "Q6", "7" = "Q7",     "8" = "Q8")) +
  scale_y_continuous(
    breaks = seq(floor(min(sal_plot_data$Value[sal_plot_data$Depth_Position == "Bottom"], na.rm = TRUE)),
                 ceiling(max(sal_plot_data$Value[sal_plot_data$Depth_Position == "Bottom"], na.rm = TRUE)),
                 by = 1)) +
  coord_cartesian(ylim = c(floor(min(sal_plot_data$Value[sal_plot_data$Depth_Position == "Bottom"], na.rm =      TRUE)),ceiling(max(sal_plot_data$Value[sal_plot_data$Depth_Position == "Bottom"], na.rm = TRUE)))) +
  guides(color = guide_legend(order = 1,override.aes = list(shape = 22,fill = unname(region_colors),alpha = 1,
                                                            size = 5,stroke = 1)),
         shape = guide_legend(order = 2, override.aes = list(color = "grey35",fill = "white",
                                                             alpha = c(1.00, 0.85, 0.70, 0.50, 0.30),size = 5,stroke = 1))) +
  labs(title = "Bottom",
       x = "Sampling Quarter",
       y = "Salinity (psu)") +
  theme_tufte() +theme(
    text = element_text(size = 12, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0.5, color = "black"),
    axis.title = element_text(face = "bold", color = "black"),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "top",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank())

#### Density plots ####
dens_plot_data <- fig2_sites %>%
  filter(Parameter == "Density") %>%
  mutate(
    Region = factor(Region, levels = c("West", "South", "Vieques/Culebra", "North/Northeast")),
    Sampling_Cycle = factor(Sampling_Cycle, levels = c(1, 2, 3, 4, 5, 6, 7, 8)),
    Site_Depth = factor(Site_Depth, levels = c("5", "10", "15", "20", "30")))

#Surface plot
dens_surface_plot <- ggplot(
  dens_plot_data %>% filter(Depth_Position == "Surface"),
  aes(x = Sampling_Cycle, y = Value, group = interaction(Sampling_Cycle, Region))) +
  geom_vline( xintercept = seq(1.5, 7.5, by = 1),
              color = "grey85",linewidth = 0.4) +
  geom_violin(aes(fill = Region, color = Region), alpha = 0.14, trim = FALSE, position = position_dodge(width =     0.75),
              linewidth = 0.35) +
  geom_boxplot(aes(fill = Region, color = Region),width = 0.17, outlier.shape = NA,alpha = 0.45,
               position =    position_dodge(width = 0.75),
               linewidth = 0.65) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),size = 3.0,stroke = 1.0,
             position = position_jitterdodge(jitter.width = 0.05,dodge.width = 0.75)) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  scale_x_discrete(labels = c("1" = "Q1", "2" = "Q2", "3" = "Q3", "4" = "Q4","5" = "Q5", "6" = "Q6", "7" = "Q7",     "8" = "Q8")) +
  scale_y_continuous(
    breaks = seq(floor(min(dens_plot_data$Value[dens_plot_data$Depth_Position == "Surface"], na.rm = TRUE)),
                 ceiling(max(dens_plot_data$Value[dens_plot_data$Depth_Position == "Surface"], na.rm = TRUE)),
                 by = 1)) +
  coord_cartesian(ylim = c(floor(min(dens_plot_data$Value[dens_plot_data$Depth_Position == "Surface"], na.rm =      TRUE)),ceiling(max(dens_plot_data$Value[dens_plot_data$Depth_Position == "Surface"], na.rm = TRUE)))) +
  guides(color = guide_legend(order = 1,override.aes = list(shape = 22,fill = unname(region_colors),alpha = 1,
                                                            size = 5,stroke = 1)),
         shape = guide_legend(order = 2, override.aes = list(color = "grey35",fill = "white",
                                                             alpha = c(1.00, 0.85, 0.70, 0.50, 0.30),size = 5,stroke = 1))) +
  labs(title = "Surface",
       x = "Sampling Quarter",
       y = expression(bold(paste("Density (kg ", m^{-3}, ")")))) +
  theme_tufte() +theme(
    text = element_text(size = 12, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0.5, color = "black"),
    axis.title = element_text(color = "black"),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "top",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank())

#Bottom plot
dens_bottom_plot <- ggplot(
  dens_plot_data %>% filter(Depth_Position == "Bottom"),
  aes(x = Sampling_Cycle, y = Value, group = interaction(Sampling_Cycle, Region))) +
  geom_vline( xintercept = seq(1.5, 7.5, by = 1),
              color = "grey85",linewidth = 0.4) +
  geom_violin(aes(fill = Region, color = Region), alpha = 0.14, trim = FALSE, position = position_dodge(width =     0.75),
              linewidth = 0.35) +
  geom_boxplot(aes(fill = Region, color = Region),width = 0.17, outlier.shape = NA,alpha = 0.45,
               position =    position_dodge(width = 0.75),
               linewidth = 0.65) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),size = 3.0,stroke = 1.0,
             position = position_jitterdodge(jitter.width = 0.05,dodge.width = 0.75)) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  scale_x_discrete(labels = c("1" = "Q1", "2" = "Q2", "3" = "Q3", "4" = "Q4","5" = "Q5", "6" = "Q6", "7" = "Q7",     "8" = "Q8")) +
  scale_y_continuous(
    breaks = seq(floor(min(dens_plot_data$Value[dens_plot_data$Depth_Position == "Bottom"], na.rm = TRUE)),
                 ceiling(max(dens_plot_data$Value[dens_plot_data$Depth_Position == "Bottom"], na.rm = TRUE)),
                 by = 1)) +
  coord_cartesian(ylim = c(floor(min(dens_plot_data$Value[dens_plot_data$Depth_Position == "Bottom"], na.rm =      TRUE)),ceiling(max(dens_plot_data$Value[dens_plot_data$Depth_Position == "Bottom"], na.rm = TRUE)))) +
  guides(color = guide_legend(order = 1,override.aes = list(shape = 22,fill = unname(region_colors),alpha = 1,
                                                            size = 5,stroke = 1)),
         shape = guide_legend(order = 2, override.aes = list(color = "grey35",fill = "white",
                                                             alpha = c(1.00, 0.85, 0.70, 0.50, 0.30),size = 5,stroke = 1))) +
  labs(title = "Bottom",
       x = "Sampling Quarter",
       y = expression(bold(paste("Density (kg ", m^{-3}, ")")))) +
  theme_tufte() +theme(
    text = element_text(size = 12, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0.5, color = "black"),
    axis.title = element_text(color = "black"),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "top",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank())


#### BOD plots ####
bod_plot_data <- fig2_sites %>%
  filter(Parameter == "BOD") %>%
  mutate(
    Region = factor(Region, levels = c("West", "South", "Vieques/Culebra", "North/Northeast")),
    Sampling_Cycle = factor(Sampling_Cycle, levels = c(1, 2, 3, 4, 5, 6, 7, 8)),
    Site_Depth = factor(Site_Depth, levels = c("5", "10", "15", "20", "30"))
  )

#Surface plot
BOD_surface_plot <- ggplot(
  bod_plot_data %>% filter(Depth_Position == "Surface"),
  aes(x = Sampling_Cycle, y = Value, group = interaction(Sampling_Cycle, Region))) +
  geom_vline( xintercept = seq(1.5, 7.5, by = 1),
              color = "grey85",linewidth = 0.4) +
  geom_violin(aes(fill = Region, color = Region), alpha = 0.14, trim = FALSE, position = position_dodge(width =     0.75),
              linewidth = 0.35) +
  geom_boxplot(aes(fill = Region, color = Region),width = 0.17, outlier.shape = NA,alpha = 0.45,
               position =    position_dodge(width = 0.75),
               linewidth = 0.65) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),size = 3.0,stroke = 1.0,
             position = position_jitterdodge(jitter.width = 0.05,dodge.width = 0.75)) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  scale_x_discrete(labels = c("1" = "Q1", "2" = "Q2", "3" = "Q3", "4" = "Q4","5" = "Q5", "6" = "Q6", "7" = "Q7",     "8" = "Q8")) +
  scale_y_continuous(
    breaks = seq(floor(min(bod_plot_data$Value[bod_plot_data$Depth_Position == "Surface"], na.rm = TRUE)),
                 ceiling(max(bod_plot_data$Value[bod_plot_data$Depth_Position == "Surface"], na.rm = TRUE)),
                 by = 1)) +
  coord_cartesian(ylim = c(floor(min(bod_plot_data$Value[bod_plot_data$Depth_Position == "Surface"], na.rm =      TRUE)),ceiling(max(bod_plot_data$Value[bod_plot_data$Depth_Position == "Surface"], na.rm = TRUE)))) +
  guides(color = guide_legend(order = 1,override.aes = list(shape = 22,fill = unname(region_colors),alpha = 1,
                                                            size = 5,stroke = 1)),
         shape = guide_legend(order = 2, override.aes = list(color = "grey35",fill = "white",
                                                             alpha = c(1.00, 0.85, 0.70, 0.50, 0.30),size = 5,stroke = 1))) +
  labs(title = "Surface",
       x = "Sampling Quarter",
       y = expression(bold(paste("BOD (mg ", L^{-1}, ")")))) +
  theme_tufte() +theme(
    text = element_text(size = 12, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0.5, color = "black"),
    axis.title = element_text(color = "black"),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "top",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank())

#Bottom plot
BOD_bottom_plot <- ggplot(
  bod_plot_data %>% filter(Depth_Position == "Bottom"),
  aes(x = Sampling_Cycle, y = Value, group = interaction(Sampling_Cycle, Region))) +
  geom_vline( xintercept = seq(1.5, 7.5, by = 1),
              color = "grey85",linewidth = 0.4) +
  geom_violin(aes(fill = Region, color = Region), alpha = 0.14, trim = FALSE, position = position_dodge(width =     0.75),
              linewidth = 0.35) +
  geom_boxplot(aes(fill = Region, color = Region),width = 0.17, outlier.shape = NA,alpha = 0.45,
               position =    position_dodge(width = 0.75),
               linewidth = 0.65) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),size = 3.0,stroke = 1.0,
             position = position_jitterdodge(jitter.width = 0.05,dodge.width = 0.75)) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  scale_x_discrete(labels = c("1" = "Q1", "2" = "Q2", "3" = "Q3", "4" = "Q4","5" = "Q5", "6" = "Q6", "7" = "Q7",     "8" = "Q8")) +
  scale_y_continuous(
    breaks = seq(floor(min(bod_plot_data$Value[bod_plot_data$Depth_Position == "Bottom"], na.rm = TRUE)),
                 ceiling(max(bod_plot_data$Value[bod_plot_data$Depth_Position == "Bottom"], na.rm = TRUE)),
                 by = 1)) +
  coord_cartesian(ylim = c(floor(min(bod_plot_data$Value[bod_plot_data$Depth_Position == "Bottom"], na.rm =      TRUE)),ceiling(max(bod_plot_data$Value[bod_plot_data$Depth_Position == "Bottom"], na.rm = TRUE)))) +
  guides(color = guide_legend(order = 1,override.aes = list(shape = 22,fill = unname(region_colors),alpha = 1,
                                                            size = 5,stroke = 1)),
         shape = guide_legend(order = 2, override.aes = list(color = "grey35",fill = "white",
                                                             alpha = c(1.00, 0.85, 0.70, 0.50, 0.30),size = 5,stroke = 1))) +
  labs(title = "Bottom",
       x = "Sampling Quarter",
       y = expression(bold(paste("BOD (mg ", L^{-1}, ")")))) +
  theme_tufte() +theme(
    text = element_text(size = 12, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0.5, color = "black"),
    axis.title = element_text(color = "black"),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "top",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank())


#### DO plots ####
do_plot_data <- fig2_sites %>%
  filter(Parameter == "DO") %>%
  mutate(
    Region = factor(Region, levels = c("West", "South", "Vieques/Culebra", "North/Northeast")),
    Sampling_Cycle = factor(Sampling_Cycle, levels = c(1, 2, 3, 4, 5, 6, 7, 8)),
    Site_Depth = factor(Site_Depth, levels = c("5", "10", "15", "20", "30"))
  )

#Surface plot
DO_surface_plot <- ggplot(
  do_plot_data %>% filter(Depth_Position == "Surface"),
  aes(x = Sampling_Cycle, y = Value, group = interaction(Sampling_Cycle, Region))) +
  geom_vline( xintercept = seq(1.5, 7.5, by = 1),
              color = "grey85",linewidth = 0.4) +
  geom_violin(aes(fill = Region, color = Region), alpha = 0.14, trim = FALSE, position = position_dodge(width =     0.75),
              linewidth = 0.35) +
  geom_boxplot(aes(fill = Region, color = Region),width = 0.17, outlier.shape = NA,alpha = 0.45,
               position =    position_dodge(width = 0.75),
               linewidth = 0.65) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),size = 3.0,stroke = 1.0,
             position = position_jitterdodge(jitter.width = 0.05,dodge.width = 0.75)) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  scale_x_discrete(labels = c("1" = "Q1", "2" = "Q2", "3" = "Q3", "4" = "Q4","5" = "Q5", "6" = "Q6", "7" = "Q7",     "8" = "Q8")) +
  scale_y_continuous(
    breaks = seq(floor(min(do_plot_data$Value[do_plot_data$Depth_Position == "Surface"], na.rm = TRUE)),
                 ceiling(max(do_plot_data$Value[do_plot_data$Depth_Position == "Surface"], na.rm = TRUE)),
                 by = 1)) +
  coord_cartesian(ylim = c(floor(min(do_plot_data$Value[do_plot_data$Depth_Position == "Surface"], na.rm =      TRUE)),ceiling(max(do_plot_data$Value[do_plot_data$Depth_Position == "Surface"], na.rm = TRUE)))) +
  guides(color = guide_legend(order = 1,override.aes = list(shape = 22,fill = unname(region_colors),alpha = 1,
                                                            size = 5,stroke = 1)),
         shape = guide_legend(order = 2, override.aes = list(color = "grey35",fill = "white",
                                                             alpha = c(1.00, 0.85, 0.70, 0.50, 0.30),size = 5,stroke = 1))) +
  labs(title = "Surface",
       x = "Sampling Quarter",
       y = expression(bold(paste("DO (mg ", L^{-1}, ")")))) +
  theme_tufte() +theme(
    text = element_text(size = 12, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0.5, color = "black"),
    axis.title = element_text(color = "black"),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "top",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank())

#Bottom plot
DO_bottom_plot <- ggplot(
  do_plot_data %>% filter(Depth_Position == "Bottom"),
  aes(x = Sampling_Cycle, y = Value, group = interaction(Sampling_Cycle, Region))) +
  geom_vline( xintercept = seq(1.5, 7.5, by = 1),
              color = "grey85",linewidth = 0.4) +
  geom_violin(aes(fill = Region, color = Region), alpha = 0.14, trim = FALSE, position = position_dodge(width =     0.75),
              linewidth = 0.35) +
  geom_boxplot(aes(fill = Region, color = Region),width = 0.17, outlier.shape = NA,alpha = 0.45,
               position =    position_dodge(width = 0.75),
               linewidth = 0.65) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),size = 3.0,stroke = 1.0,
             position = position_jitterdodge(jitter.width = 0.05,dodge.width = 0.75)) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  scale_x_discrete(labels = c("1" = "Q1", "2" = "Q2", "3" = "Q3", "4" = "Q4","5" = "Q5", "6" = "Q6", "7" = "Q7",     "8" = "Q8")) +
  scale_y_continuous(
    breaks = seq(floor(min(do_plot_data$Value[do_plot_data$Depth_Position == "Bottom"], na.rm = TRUE)),
                 ceiling(max(do_plot_data$Value[do_plot_data$Depth_Position == "Bottom"], na.rm = TRUE)),
                 by = 1)) +
  coord_cartesian(ylim = c(floor(min(do_plot_data$Value[do_plot_data$Depth_Position == "Bottom"], na.rm =      TRUE)),ceiling(max(do_plot_data$Value[do_plot_data$Depth_Position == "Bottom"], na.rm = TRUE)))) +
  guides(color = guide_legend(order = 1,override.aes = list(shape = 22,fill = unname(region_colors),alpha = 1,
                                                            size = 5,stroke = 1)),
         shape = guide_legend(order = 2, override.aes = list(color = "grey35",fill = "white",
                                                             alpha = c(1.00, 0.85, 0.70, 0.50, 0.30),size = 5,stroke = 1))) +
  labs(title = "Bottom",
       x = "Sampling Quarter",
       y = expression(bold(paste("DO (mg ", L^{-1}, ")")))) +
  theme_tufte() +theme(
    text = element_text(size = 12, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0.5, color = "black"),
    axis.title = element_text(color = "black"),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "top",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank())

#### pH plots ####
ph_plot_data <- fig2_sites %>%
  filter(Parameter == "pH") %>%
  mutate(
    Region = factor(Region, levels = c("West", "South", "Vieques/Culebra", "North/Northeast")),
    Sampling_Cycle = factor(Sampling_Cycle, levels = c(1, 2, 3, 4, 5, 6, 7, 8)),
    Site_Depth = factor(Site_Depth, levels = c("5", "10", "15", "20", "30"))
  )

#Surface plot
pH_surface_plot <- ggplot(
  ph_plot_data %>% filter(Depth_Position == "Surface"),
  aes(x = Sampling_Cycle, y = Value, group = interaction(Sampling_Cycle, Region))) +
  geom_vline( xintercept = seq(1.5, 7.5, by = 1),
              color = "grey85",linewidth = 0.4) +
  geom_violin(aes(fill = Region, color = Region), alpha = 0.14, trim = FALSE, position = position_dodge(width =     0.75),
              linewidth = 0.35) +
  geom_boxplot(aes(fill = Region, color = Region),width = 0.17, outlier.shape = NA,alpha = 0.45,
               position =    position_dodge(width = 0.75),
               linewidth = 0.65) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),size = 3.0,stroke = 1.0,
             position = position_jitterdodge(jitter.width = 0.05,dodge.width = 0.75)) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  scale_x_discrete(labels = c("1" = "Q1", "2" = "Q2", "3" = "Q3", "4" = "Q4","5" = "Q5", "6" = "Q6", "7" = "Q7",     "8" = "Q8")) +
  scale_y_continuous(
    breaks = seq(floor(min(ph_plot_data$Value[ph_plot_data$Depth_Position == "Surface"], na.rm = TRUE) * 10) / 10,
                 ceiling(max(ph_plot_data$Value[ph_plot_data$Depth_Position == "Surface"], na.rm = TRUE) * 10) / 10,
                 by = 0.1)) +
  coord_cartesian(ylim = c(floor(min(ph_plot_data$Value[ph_plot_data$Depth_Position == "Surface"], na.rm =      TRUE) * 10) / 10,ceiling(max(ph_plot_data$Value[ph_plot_data$Depth_Position == "Surface"], na.rm = TRUE) * 10) / 10)) +
  guides(color = guide_legend(order = 1,override.aes = list(shape = 22,fill = unname(region_colors),alpha = 1,
                                                            size = 5,stroke = 1)),
         shape = guide_legend(order = 2, override.aes = list(color = "grey35",fill = "white",
                                                             alpha = c(1.00, 0.85, 0.70, 0.50, 0.30),size = 5,stroke = 1))) +
  labs(title = "Surface",
       x = "Sampling Quarter",
       y = "pH (total scale)") +
  theme_tufte() +theme(
    text = element_text(size = 12, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0.5, color = "black"),
    axis.title = element_text(face = "bold", color = "black"),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "top",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank())

#Bottom plot
ph_bottom_plot <- ggplot(
  ph_plot_data %>% filter(Depth_Position == "Bottom"),
  aes(x = Sampling_Cycle, y = Value, group = interaction(Sampling_Cycle, Region))) +
  geom_vline( xintercept = seq(1.5, 7.5, by = 1),
              color = "grey85",linewidth = 0.4) +
  geom_violin(aes(fill = Region, color = Region), alpha = 0.14, trim = FALSE, position = position_dodge(width =     0.75),
              linewidth = 0.35) +
  geom_boxplot(aes(fill = Region, color = Region),width = 0.17, outlier.shape = NA,alpha = 0.45,
               position =    position_dodge(width = 0.75),
               linewidth = 0.65) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),size = 3.0,stroke = 1.0,
             position = position_jitterdodge(jitter.width = 0.05,dodge.width = 0.75)) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  scale_x_discrete(labels = c("1" = "Q1", "2" = "Q2", "3" = "Q3", "4" = "Q4","5" = "Q5", "6" = "Q6", "7" = "Q7",     "8" = "Q8")) +
  scale_y_continuous(
    breaks = seq(floor(min(ph_plot_data$Value[ph_plot_data$Depth_Position == "Bottom"], na.rm = TRUE) * 10) / 10,
                 ceiling(max(ph_plot_data$Value[ph_plot_data$Depth_Position == "Bottom"], na.rm = TRUE) * 10) / 10,
                 by = 0.1)) +
  coord_cartesian(ylim = c(floor(min(ph_plot_data$Value[ph_plot_data$Depth_Position == "Bottom"], na.rm =      TRUE) * 10) / 10,ceiling(max(ph_plot_data$Value[ph_plot_data$Depth_Position == "Bottom"], na.rm = TRUE) * 10) / 10)) +
  guides(color = guide_legend(order = 1,override.aes = list(shape = 22,fill = unname(region_colors),alpha = 1,
                                                            size = 5,stroke = 1)),
         shape = guide_legend(order = 2, override.aes = list(color = "grey35",fill = "white",
                                                             alpha = c(1.00, 0.85, 0.70, 0.50, 0.30),size = 5,stroke = 1))) +
  labs(title = "Bottom",
       x = "Sampling Quarter",
       y = "pH (total scale)") +
  theme_tufte() +theme(
    text = element_text(size = 12, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0.5, color = "black"),
    axis.title = element_text(face = "bold", color = "black"),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "top",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank())


#### DIC plots ####
dic_plot_data <- fig2_sites %>%
  filter(Parameter == "DIC") %>%
  mutate(
    Region = factor(Region, levels = c("West", "South", "Vieques/Culebra", "North/Northeast")),
    Sampling_Cycle = factor(Sampling_Cycle, levels = c(1, 2, 3, 4, 5, 6, 7, 8)),
    Site_Depth = factor(Site_Depth, levels = c("5", "10", "15", "20", "30"))
  )

#Surface plot
DIC_surface_plot <- ggplot(
  dic_plot_data %>% filter(Depth_Position == "Surface"),
  aes(x = Sampling_Cycle, y = Value, group = interaction(Sampling_Cycle, Region))) +
  geom_vline( xintercept = seq(1.5, 7.5, by = 1),
              color = "grey85",linewidth = 0.4) +
  geom_violin(aes(fill = Region, color = Region), alpha = 0.14, trim = FALSE, position = position_dodge(width =     0.75),
              linewidth = 0.35) +
  geom_boxplot(aes(fill = Region, color = Region),width = 0.17, outlier.shape = NA,alpha = 0.45,
               position =    position_dodge(width = 0.75),
               linewidth = 0.65) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),size = 3.0,stroke = 1.0,
             position = position_jitterdodge(jitter.width = 0.05,dodge.width = 0.75)) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  scale_x_discrete(labels = c("1" = "Q1", "2" = "Q2", "3" = "Q3", "4" = "Q4","5" = "Q5", "6" = "Q6", "7" = "Q7",     "8" = "Q8")) +
  scale_y_continuous(
    breaks = seq(floor(min(dic_plot_data$Value[dic_plot_data$Depth_Position == "Surface"], na.rm = TRUE) / 50) * 50,
                 ceiling(max(dic_plot_data$Value[dic_plot_data$Depth_Position == "Surface"], na.rm = TRUE) / 50) * 50,
                 by = 50)) +
  coord_cartesian(ylim = c(floor(min(dic_plot_data$Value[dic_plot_data$Depth_Position == "Surface"], na.rm =      TRUE) / 50) * 50,ceiling(max(dic_plot_data$Value[dic_plot_data$Depth_Position == "Surface"], na.rm = TRUE) / 50) * 50)) +
  guides(color = guide_legend(order = 1,override.aes = list(shape = 22,fill = unname(region_colors),alpha = 1,
                                                            size = 5,stroke = 1)),
         shape = guide_legend(order = 2, override.aes = list(color = "grey35",fill = "white",
                                                             alpha = c(1.00, 0.85, 0.70, 0.50, 0.30),size = 5,stroke = 1))) +
  labs(title = "Surface",
       x = "Sampling Quarter",
       y = expression(bold(paste("DIC (", mu, "mol kg"^{-1}, ")")))) +
  theme_tufte() +theme(
    text = element_text(size = 12, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0.5, color = "black"),
    axis.title = element_text(color = "black"),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "top",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank())

#Bottom plot
DIC_bottom_plot <- ggplot(
  dic_plot_data %>% filter(Depth_Position == "Bottom"),
  aes(x = Sampling_Cycle, y = Value, group = interaction(Sampling_Cycle, Region))) +
  geom_vline( xintercept = seq(1.5, 7.5, by = 1),
              color = "grey85",linewidth = 0.4) +
  geom_violin(aes(fill = Region, color = Region), alpha = 0.14, trim = FALSE, position = position_dodge(width =     0.75),
              linewidth = 0.35) +
  geom_boxplot(aes(fill = Region, color = Region),width = 0.17, outlier.shape = NA,alpha = 0.45,
               position =    position_dodge(width = 0.75),
               linewidth = 0.65) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),size = 3.0,stroke = 1.0,
             position = position_jitterdodge(jitter.width = 0.05,dodge.width = 0.75)) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  scale_x_discrete(labels = c("1" = "Q1", "2" = "Q2", "3" = "Q3", "4" = "Q4","5" = "Q5", "6" = "Q6", "7" = "Q7",     "8" = "Q8")) +
  scale_y_continuous(
    breaks = seq(floor(min(dic_plot_data$Value[dic_plot_data$Depth_Position == "Bottom"], na.rm = TRUE) / 50) * 50,
                 ceiling(max(dic_plot_data$Value[dic_plot_data$Depth_Position == "Bottom"], na.rm = TRUE) / 50) * 50,
                 by = 50)) +
  coord_cartesian(ylim = c(floor(min(dic_plot_data$Value[dic_plot_data$Depth_Position == "Bottom"], na.rm =      TRUE) / 50) * 50,ceiling(max(dic_plot_data$Value[dic_plot_data$Depth_Position == "Bottom"], na.rm = TRUE) / 50) * 50)) +
  guides(color = guide_legend(order = 1,override.aes = list(shape = 22,fill = unname(region_colors),alpha = 1,
                                                            size = 5,stroke = 1)),
         shape = guide_legend(order = 2, override.aes = list(color = "grey35",fill = "white",
                                                             alpha = c(1.00, 0.85, 0.70, 0.50, 0.30),size = 5,stroke = 1))) +
  labs(title = "Bottom",
       x = "Sampling Quarter",
       y = expression(bold(paste("DIC (", mu, "mol kg"^{-1}, ")")))) +
  theme_tufte() +theme(
    text = element_text(size = 12, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0.5, color = "black"),
    axis.title = element_text(color = "black"),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "top",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank())


#### TA plots ####
ta_plot_data <- fig2_sites %>%
  filter(Parameter == "TA") %>%
  mutate(
    Region = factor(Region, levels = c("West", "South", "Vieques/Culebra", "North/Northeast")),
    Sampling_Cycle = factor(Sampling_Cycle, levels = c(1, 2, 3, 4, 5, 6, 7, 8)),
    Site_Depth = factor(Site_Depth, levels = c("5", "10", "15", "20", "30"))
  )

#Surface plot
TA_surface_plot <- ggplot(
  ta_plot_data %>% filter(Depth_Position == "Surface"),
  aes(x = Sampling_Cycle, y = Value, group = interaction(Sampling_Cycle, Region))) +
  geom_vline( xintercept = seq(1.5, 7.5, by = 1),
              color = "grey85",linewidth = 0.4) +
  geom_violin(aes(fill = Region, color = Region), alpha = 0.14, trim = FALSE, position = position_dodge(width =     0.75),
              linewidth = 0.35) +
  geom_boxplot(aes(fill = Region, color = Region),width = 0.17, outlier.shape = NA,alpha = 0.45,
               position =    position_dodge(width = 0.75),
               linewidth = 0.65) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),size = 3.0,stroke = 1.0,
             position = position_jitterdodge(jitter.width = 0.05,dodge.width = 0.75)) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  scale_x_discrete(labels = c("1" = "Q1", "2" = "Q2", "3" = "Q3", "4" = "Q4","5" = "Q5", "6" = "Q6", "7" = "Q7",     "8" = "Q8")) +
  scale_y_continuous(
    breaks = seq(floor(min(ta_plot_data$Value[ta_plot_data$Depth_Position == "Surface"], na.rm = TRUE) / 50) * 50,
                 ceiling(max(ta_plot_data$Value[ta_plot_data$Depth_Position == "Surface"], na.rm = TRUE) / 50) * 50,
                 by = 50)) +
  coord_cartesian(ylim = c(floor(min(ta_plot_data$Value[ta_plot_data$Depth_Position == "Surface"], na.rm =      TRUE) / 50) * 50,ceiling(max(ta_plot_data$Value[ta_plot_data$Depth_Position == "Surface"], na.rm = TRUE) / 50) * 50)) +
  guides(color = guide_legend(order = 1,override.aes = list(shape = 22,fill = unname(region_colors),alpha = 1,
                                                            size = 5,stroke = 1)),
         shape = guide_legend(order = 2, override.aes = list(color = "grey35",fill = "white",
                                                             alpha = c(1.00, 0.85, 0.70, 0.50, 0.30),size = 5,stroke = 1))) +
  labs(title = "Surface",
       x = "Sampling Quarter",
       y = expression(bold(paste("TA (", mu, "mol kg"^{-1}, ")")))) +
  theme_tufte() +theme(
    text = element_text(size = 12, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0.5, color = "black"),
    axis.title = element_text(color = "black"),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "top",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank())

#Bottom plot
TA_bottom_plot <- ggplot(
  ta_plot_data %>% filter(Depth_Position == "Bottom"),
  aes(x = Sampling_Cycle, y = Value, group = interaction(Sampling_Cycle, Region))) +
  geom_vline( xintercept = seq(1.5, 7.5, by = 1),
              color = "grey85",linewidth = 0.4) +
  geom_violin(aes(fill = Region, color = Region), alpha = 0.14, trim = FALSE, position = position_dodge(width =     0.75),
              linewidth = 0.35) +
  geom_boxplot(aes(fill = Region, color = Region),width = 0.17, outlier.shape = NA,alpha = 0.45,
               position =    position_dodge(width = 0.75),
               linewidth = 0.65) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),size = 3.0,stroke = 1.0,
             position = position_jitterdodge(jitter.width = 0.05,dodge.width = 0.75)) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  scale_x_discrete(labels = c("1" = "Q1", "2" = "Q2", "3" = "Q3", "4" = "Q4","5" = "Q5", "6" = "Q6", "7" = "Q7",     "8" = "Q8")) +
  scale_y_continuous(
    breaks = seq(floor(min(ta_plot_data$Value[ta_plot_data$Depth_Position == "Bottom"], na.rm = TRUE) / 50) * 50,
                 ceiling(max(ta_plot_data$Value[ta_plot_data$Depth_Position == "Bottom"], na.rm = TRUE) / 50) * 50,
                 by = 50)) +
  coord_cartesian(ylim = c(floor(min(ta_plot_data$Value[ta_plot_data$Depth_Position == "Bottom"], na.rm =      TRUE) / 50) * 50,ceiling(max(ta_plot_data$Value[ta_plot_data$Depth_Position == "Bottom"], na.rm = TRUE) / 50) * 50)) +
  guides(color = guide_legend(order = 1,override.aes = list(shape = 22,fill = unname(region_colors),alpha = 1,
                                                            size = 5,stroke = 1)),
         shape = guide_legend(order = 2, override.aes = list(color = "grey35",fill = "white",
                                                             alpha = c(1.00, 0.85, 0.70, 0.50, 0.30),size = 5,stroke = 1))) +
  labs(title = "Bottom",
       x = "Sampling Quarter",
       y = expression(bold(paste("TA (", mu, "mol kg"^{-1}, ")")))) +
  theme_tufte() +theme(
    text = element_text(size = 12, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0.5, color = "black"),
    axis.title = element_text(color = "black"),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "top",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank())


#### Omega plots ####
omega_plot_data <- fig2_sites %>%
  filter(Parameter == "Omega") %>%
  mutate(
    Region = factor(Region, levels = c("West", "South", "Vieques/Culebra", "North/Northeast")),
    Sampling_Cycle = factor(Sampling_Cycle, levels = c(1, 2, 3, 4, 5, 6, 7, 8)),
    Site_Depth = factor(Site_Depth, levels = c("5", "10", "15", "20", "30"))
  )

#Surface plot
omega_surface_plot <- ggplot(
  omega_plot_data %>% filter(Depth_Position == "Surface"),
  aes(x = Sampling_Cycle, y = Value, group = interaction(Sampling_Cycle, Region))) +
  geom_vline( xintercept = seq(1.5, 7.5, by = 1),
              color = "grey85",linewidth = 0.4) +
  geom_violin(aes(fill = Region, color = Region), alpha = 0.14, trim = FALSE, position = position_dodge(width =     0.75),
              linewidth = 0.35) +
  geom_boxplot(aes(fill = Region, color = Region),width = 0.17, outlier.shape = NA,alpha = 0.45,
               position =    position_dodge(width = 0.75),
               linewidth = 0.65) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),size = 3.0,stroke = 1.0,
             position = position_jitterdodge(jitter.width = 0.05,dodge.width = 0.75)) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  scale_x_discrete(labels = c("1" = "Q1", "2" = "Q2", "3" = "Q3", "4" = "Q4","5" = "Q5", "6" = "Q6", "7" = "Q7",     "8" = "Q8")) +
  scale_y_continuous(
    breaks = seq(floor(min(omega_plot_data$Value[omega_plot_data$Depth_Position == "Surface"], na.rm = TRUE) * 2) / 2,
                 ceiling(max(omega_plot_data$Value[omega_plot_data$Depth_Position == "Surface"], na.rm = TRUE) * 2) / 2,
                 by = 0.5)) +
  coord_cartesian(ylim = c(floor(min(omega_plot_data$Value[omega_plot_data$Depth_Position == "Surface"], na.rm =      TRUE) * 2) / 2,ceiling(max(omega_plot_data$Value[omega_plot_data$Depth_Position == "Surface"], na.rm = TRUE) * 2) / 2)) +
  guides(color = guide_legend(order = 1,override.aes = list(shape = 22,fill = unname(region_colors),alpha = 1,
                                                            size = 5,stroke = 1)),
         shape = guide_legend(order = 2, override.aes = list(color = "grey35",fill = "white",
                                                             alpha = c(1.00, 0.85, 0.70, 0.50, 0.30),size = 5,stroke = 1))) +
  labs(title = "Surface",
       x = "Sampling Quarter",
       y = expression(bold(Omega[Aragonite]))) +
  theme_tufte() +theme(
    text = element_text(size = 12, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0.5, color = "black"),
    axis.title = element_text(color = "black"),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "top",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank())

#Bottom plot
omega_bottom_plot <- ggplot(
  omega_plot_data %>% filter(Depth_Position == "Bottom"),
  aes(x = Sampling_Cycle, y = Value, group = interaction(Sampling_Cycle, Region))) +
  geom_vline( xintercept = seq(1.5, 7.5, by = 1),
              color = "grey85",linewidth = 0.4) +
  geom_violin(aes(fill = Region, color = Region), alpha = 0.14, trim = FALSE, position = position_dodge(width =     0.75),
              linewidth = 0.35) +
  geom_boxplot(aes(fill = Region, color = Region),width = 0.17, outlier.shape = NA,alpha = 0.45,
               position =    position_dodge(width = 0.75),
               linewidth = 0.65) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),size = 3.0,stroke = 1.0,
             position = position_jitterdodge(jitter.width = 0.05,dodge.width = 0.75)) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  scale_x_discrete(labels = c("1" = "Q1", "2" = "Q2", "3" = "Q3", "4" = "Q4","5" = "Q5", "6" = "Q6", "7" = "Q7",     "8" = "Q8")) +
  scale_y_continuous(
    breaks = seq(floor(min(omega_plot_data$Value[omega_plot_data$Depth_Position == "Bottom"], na.rm = TRUE) * 2) / 2,
                 ceiling(max(omega_plot_data$Value[omega_plot_data$Depth_Position == "Bottom"], na.rm = TRUE) * 2) / 2,
                 by = 0.5)) +
  coord_cartesian(ylim = c(floor(min(omega_plot_data$Value[omega_plot_data$Depth_Position == "Bottom"], na.rm =      TRUE) * 2) / 2,ceiling(max(omega_plot_data$Value[omega_plot_data$Depth_Position == "Bottom"], na.rm = TRUE) * 2) / 2)) +
  guides(color = guide_legend(order = 1,override.aes = list(shape = 22,fill = unname(region_colors),alpha = 1,
                                                            size = 5,stroke = 1)),
         shape = guide_legend(order = 2, override.aes = list(color = "grey35",fill = "white",
                                                             alpha = c(1.00, 0.85, 0.70, 0.50, 0.30),size = 5,stroke = 1))) +
  labs(title = "Bottom",
       x = "Sampling Quarter",
       y = expression(bold(Omega[Aragonite]))) +
  theme_tufte() +theme(
    text = element_text(size = 12, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0.5, color = "black"),
    axis.title = element_text(color = "black"),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "top",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank())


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