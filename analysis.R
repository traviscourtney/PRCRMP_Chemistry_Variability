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
library(reshape2)
library(forstringr)
library(patchwork)
library(psych)
library(readxl)

#####Import Data, Mutate columns for consistent regions, and Calculate Surface - Bottom (T, S, rho, DO, pH, TA, DIC)####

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
  mutate(depth=Bottom_Van_Dorn_Depth_m-Surface_Van_Dorn_Depth_m) %>% 
  #calculate absolute value of surface-bottom differences divided by site depth
  mutate(temp_difference=abs(Surface_Temp_C-Bottom_Temp_C)/depth)%>% 
  mutate(sal_difference=abs(Surface_sal_g_kg-Bottom_sal_g_kg)/depth)%>% 
  mutate(do_difference=abs(Surface_DO_mg_L-Bottom_DO_mg_L)/depth)%>% 
  mutate(density_difference=abs(Surface_rho_kg_m3- Bottom_rho_kg_m3)/depth)%>%
  mutate(dic_difference=abs(Surface_DIC_umol_kg- Bottom_DIC_umol_kg)/depth)%>%
  mutate(ta_difference=abs(Surface_TA_umol_kg- Bottom_TA_umol_kg)/depth)%>%
  mutate(pH_difference=abs(Surface_pH_T - Bottom_pH_T)/depth)

write.csv(data_all,"PRCRMP_WaterQualityData_2023-2025_v1_with_vertical_variability.csv",row.names=FALSE)

####Calculate mean and standard deviation of local time of day of sampling####

mean(as.POSIXct(data$Time_In, "HH:mm"))
sd(as.POSIXct(data$Time_In, "HH:mm"))/(60*60)
min(as.POSIXct(data$Time_In, "HH:mm"))
max(as.POSIXct(data$Time_In, "HH:mm"))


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
#Create temperature data frame for decomposition of variance in PRIMER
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
  select("Quarter","Region","Location","Reef","Depth","Site_Code","Month","Day","Year_2","Sample Depth","Temperature") %>% 
  rename(Year="Year_2")
write.csv(temperature,"temperature.csv",row.names=FALSE)

#Create salinity data frame for decomposition of variance in PRIMER
salinity=
  melt(melt(data_all,
            id.vars=c("Sampling_Cycle","Region","Location","Site_Code","Month","Day","Year","Date","Depth","Surface_Sal_psu", "Bottom_Sal_psu"),
            measure.vars=c("Surface_Sal_Depth_m", "Bottom_Sal_Depth_m" ),
            variable.name="Depth",
            value.name="Sample Depth"),
       id.vars=c("Sampling_Cycle","Region","Location","Site_Code","Month","Day","Year","Date","Depth","Sample Depth"),
       measure.vars=c("Surface_Sal_psu", "Bottom_Sal_psu"),
       value.name="salinity") %>% 
  mutate("Reef"=substr(Site_Code,1,4)) %>% 
  mutate("Year_2"=str_right(Year, 2)) %>% 
  rename(Quarter="Sampling_Cycle") %>% 
  select("Quarter","Region","Location","Reef","Depth","Site_Code","Month","Day","Year_2","Sample Depth","salinity") %>% 
  rename(Year="Year_2")
write.csv(salinity,"salinity.csv",row.names=FALSE)

#Create density data frame for decomposition of variance in PRIMER
density=
  melt(melt(data_all,
            id.vars=c("Sampling_Cycle","Region","Location","Site_Code","Month","Day","Year","Date","Depth","Surface_rho_kg_m3", "Bottom_rho_kg_m3"),
            measure.vars=c("Surface_Sal_Depth_m", "Bottom_Sal_Depth_m" ),
            variable.name="Depth",
            value.name="Sample Depth"),
       id.vars=c("Sampling_Cycle","Region","Location","Site_Code","Month","Day","Year","Date","Depth","Sample Depth"),
       measure.vars=c("Surface_rho_kg_m3", "Bottom_rho_kg_m3"),
       value.name="density") %>% 
  mutate("Reef"=substr(Site_Code,1,4)) %>% 
  mutate("Year_2"=str_right(Year, 2)) %>% 
  rename(Quarter="Sampling_Cycle") %>% 
  select("Quarter","Region","Location","Reef","Depth","Site_Code","Month","Day","Year_2","Sample Depth","density") %>% 
  rename(Year="Year_2")
write.csv(density,"density.csv",row.names=FALSE)

#Create do data frame for decomposition of variance in PRIMER
do=
  melt(melt(data_all,
            id.vars=c("Sampling_Cycle","Region","Location","Site_Code","Month","Day","Year","Date","Depth","Surface_DO_mg_L", "Bottom_DO_mg_L"),
            measure.vars=c("Surface_DO_Depth_m", "Bottom_DO_Depth_m" ),
            variable.name="Depth",
            value.name="Sample Depth"),
       id.vars=c("Sampling_Cycle","Region","Location","Site_Code","Month","Day","Year","Date","Depth","Sample Depth"),
       measure.vars=c("Surface_DO_mg_L", "Bottom_DO_mg_L"),
       value.name="do") %>% 
  mutate("Reef"=substr(Site_Code,1,4)) %>% 
  mutate("Year_2"=str_right(Year, 2)) %>% 
  rename(Quarter="Sampling_Cycle") %>% 
  select("Quarter","Region","Location","Reef","Depth","Site_Code","Month","Day","Year_2","Sample Depth","do") %>% 
  rename(Year="Year_2")
write.csv(do,"do.csv",row.names=FALSE)

#Create pH data frame for decomposition of variance in PRIMER
pH=
  melt(melt(data_all,
            id.vars=c("Sampling_Cycle","Region","Location","Site_Code","Month","Day","Year","Date","Depth","Surface_pH_T", "Bottom_pH_T"),
            measure.vars=c("Surface_Van_Dorn_Depth_m", "Bottom_Van_Dorn_Depth_m" ),
            variable.name="Depth",
            value.name="Sample Depth"),
       id.vars=c("Sampling_Cycle","Region","Location","Site_Code","Month","Day","Year","Date","Depth","Sample Depth"),
       measure.vars=c("Surface_pH_T", "Bottom_pH_T"),
       value.name="pH") %>% 
  mutate("Reef"=substr(Site_Code,1,4)) %>% 
  mutate("Year_2"=str_right(Year, 2)) %>% 
  rename(Quarter="Sampling_Cycle") %>% 
  select("Quarter","Region","Location","Reef","Depth","Site_Code","Month","Day","Year_2","Sample Depth","pH") %>% 
  rename(Year="Year_2")
write.csv(pH,"pH.csv",row.names=FALSE)

#Create DIC data frame for decomposition of variance in PRIMER
DIC=
  melt(melt(data_all,
            id.vars=c("Sampling_Cycle","Region","Location","Site_Code","Month","Day","Year","Date","Depth","Surface_DIC_umol_kg", "Bottom_DIC_umol_kg"),
            measure.vars=c("Surface_Van_Dorn_Depth_m", "Bottom_Van_Dorn_Depth_m" ),
            variable.name="Depth",
            value.name="Sample Depth"),
       id.vars=c("Sampling_Cycle","Region","Location","Site_Code","Month","Day","Year","Date","Depth","Sample Depth"),
       measure.vars=c("Surface_DIC_umol_kg", "Bottom_DIC_umol_kg"),
       value.name="DIC") %>% 
  mutate("Reef"=substr(Site_Code,1,4)) %>% 
  mutate("Year_2"=str_right(Year, 2)) %>% 
  rename(Quarter="Sampling_Cycle") %>% 
  select("Quarter","Region","Location","Reef","Depth","Site_Code","Month","Day","Year_2","Sample Depth","DIC") %>% 
  rename(Year="Year_2")
write.csv(DIC,"DIC.csv",row.names=FALSE)

#Create TA data frame for decomposition of variance in PRIMER
TA=
  melt(melt(data_all,
            id.vars=c("Sampling_Cycle","Region","Location","Site_Code","Month","Day","Year","Date","Depth","Surface_TA_umol_kg", "Bottom_TA_umol_kg"),
            measure.vars=c("Surface_Van_Dorn_Depth_m", "Bottom_Van_Dorn_Depth_m" ),
            variable.name="Depth",
            value.name="Sample Depth"),
       id.vars=c("Sampling_Cycle","Region","Location","Site_Code","Month","Day","Year","Date","Depth","Sample Depth"),
       measure.vars=c("Surface_TA_umol_kg", "Bottom_TA_umol_kg"),
       value.name="TA") %>% 
  mutate("Reef"=substr(Site_Code,1,4)) %>% 
  mutate("Year_2"=str_right(Year, 2)) %>% 
  rename(Quarter="Sampling_Cycle") %>% 
  select("Quarter","Region","Location","Reef","Depth","Site_Code","Month","Day","Year_2","Sample Depth","TA") %>% 
  rename(Year="Year_2")
write.csv(TA,"TA.csv",row.names=FALSE)

#Create differences data frame for decomposition of variance in PRIMER
differences=data_all %>% 
  mutate("Reef"=substr(Site_Code,1,4)) %>% 
  mutate("Year_2"=str_right(Year, 2)) %>% 
  rename(temperature_difference_per_m="temp_difference") %>% 
  rename(salinity_difference_per_m="sal_difference") %>% 
  rename(dissolved_oxygen_difference_per_m="do_difference") %>% 
  rename(density_difference_per_m="density_difference") %>% 
  rename(dissolved_inorganic_carbon_difference_per_m="dic_difference") %>% 
  rename(total_alkalinity_difference_per_m="ta_difference") %>% 
  rename(pH_difference_per_m="pH_difference") %>% 
  select("Sampling_Cycle","Region","Location","Reef","Depth","Site_Code","Date","Month","Day","Year_2",
         "temperature_difference_per_m","salinity_difference_per_m","density_difference_per_m","dissolved_oxygen_difference_per_m","pH_difference_per_m","dissolved_inorganic_carbon_difference_per_m","total_alkalinity_difference_per_m") %>% 
  rename(Year="Year_2")
write.csv(differences,"differences.csv",row.names=FALSE)

####Figure 2: Plot the distribution (points, box plot, + violin colored by region) for surface and depth for each sampling quarter for each parameter T, S, density, DO, pH, DIC, TA####

#organize data to generate plots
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
    )
) %>%
  filter(!is.na(Value)) %>%
  mutate(
    Region = factor(Region, levels = c("West", "South", "Vieques/Culebra", "North/Northeast")),
    Sampling_Cycle = factor(Sampling_Cycle, levels = c(1, 2, 3, 4, 5, 6, 7, 8)),
    Site_Depth = factor(Site_Depth, levels = c("5", "10", "15", "20", "30"))
  )

temp_plot_data <- fig2_sites %>%
  filter(Parameter == "Temp") %>%
  mutate(Region = factor(Region, levels = c("West", "South", "Vieques/Culebra", "North/Northeast")),
         Sampling_Cycle = factor(Sampling_Cycle, levels = c(1, 2, 3, 4, 5, 6, 7, 8)),
         Site_Depth = factor(Site_Depth, levels = c("5", "10", "15", "20", "30")))

sal_plot_data <- fig2_sites %>%
  filter(Parameter == "Salinity") %>%
  mutate(
    Region = factor(Region, levels = c("West", "South", "Vieques/Culebra", "North/Northeast")),
    Sampling_Cycle = factor(Sampling_Cycle, levels = c(1, 2, 3, 4, 5, 6, 7, 8)),
    Site_Depth = factor(Site_Depth, levels = c("5", "10", "15", "20", "30")))

dens_plot_data <- fig2_sites %>%
  filter(Parameter == "Density") %>%
  mutate(
    Region = factor(Region, levels = c("West", "South", "Vieques/Culebra", "North/Northeast")),
    Sampling_Cycle = factor(Sampling_Cycle, levels = c(1, 2, 3, 4, 5, 6, 7, 8)),
    Site_Depth = factor(Site_Depth, levels = c("5", "10", "15", "20", "30")))

do_plot_data <- fig2_sites %>%
  filter(Parameter == "DO") %>%
  mutate(
    Region = factor(Region, levels = c("West", "South", "Vieques/Culebra", "North/Northeast")),
    Sampling_Cycle = factor(Sampling_Cycle, levels = c(1, 2, 3, 4, 5, 6, 7, 8)),
    Site_Depth = factor(Site_Depth, levels = c("5", "10", "15", "20", "30"))
  )

ph_plot_data <- fig2_sites %>%
  filter(Parameter == "pH") %>%
  mutate(
    Region = factor(Region, levels = c("West", "South", "Vieques/Culebra", "North/Northeast")),
    Sampling_Cycle = factor(Sampling_Cycle, levels = c(1, 2, 3, 4, 5, 6, 7, 8)),
    Site_Depth = factor(Site_Depth, levels = c("5", "10", "15", "20", "30"))
  )

ph_plot_q2_na <- data.frame("Sampling_Cycle"= c(2,2,2,2),"Region"= c("West", "South", "Vieques/Culebra", "North/Northeast"), "Site_Code"= c(NA,NA,NA,NA),"Site_Depth"= c("5", "10", "15", "20"),"Depth_Position"= c("Surface","Bottom"),"Parameter"= c("pH","pH","pH","pH"),"Value"= c(NA,NA,NA,NA))

ph_plot_data_all = rbind(ph_plot_data,ph_plot_q2_na)

dic_plot_data <- fig2_sites %>%
  filter(Parameter == "DIC") %>%
  mutate(
    Region = factor(Region, levels = c("West", "South", "Vieques/Culebra", "North/Northeast")),
    Sampling_Cycle = factor(Sampling_Cycle, levels = c(1, 2, 3, 4, 5, 6, 7, 8)),
    Site_Depth = factor(Site_Depth, levels = c("5", "10", "15", "20", "30"))
  )

ta_plot_data <- fig2_sites %>%
  filter(Parameter == "TA") %>%
  mutate(
    Region = factor(Region, levels = c("West", "South", "Vieques/Culebra", "North/Northeast")),
    Sampling_Cycle = factor(Sampling_Cycle, levels = c(1, 2, 3, 4, 5, 6, 7, 8)),
    Site_Depth = factor(Site_Depth, levels = c("5", "10", "15", "20", "30"))
  )

ta_plot_q2_na <- data.frame("Sampling_Cycle"= c(2,2,2,2),"Region"= c("West", "South", "Vieques/Culebra", "North/Northeast"), "Site_Code"= c(NA,NA,NA,NA),"Site_Depth"= c("5", "10", "15", "20"),"Depth_Position"= c("Surface","Bottom"),"Parameter"= c("TA","TA","TA","TA"),"Value"= c(NA,NA,NA,NA))

ta_plot_data_all = rbind(ta_plot_data,ta_plot_q2_na)

#generate plots

temp_plot=
  ggplot(
    temp_plot_data,
    aes(x = Sampling_Cycle, y = Value, group = interaction(Sampling_Cycle, Depth_Position))) +
  geom_vline( xintercept = seq(1.5, 7.5, by = 1),color = "grey85",linewidth = 0.4) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),size = 1,stroke = 1.0,
             position = position_jitterdodge(jitter.width = 0.1,dodge.width = 0.75)) +
  geom_violin(aes(fill = Region, color = Region), alpha = 0.14, trim = FALSE, position = position_dodge(width =     0.75),linewidth = 0.35) +
  geom_boxplot(aes(fill = Region, color = Region),width = 0.17, outlier.shape = NA,alpha = 0.45,  position =        position_dodge(width = 0.75),linewidth = 0.65) +
  geom_text(data = temp_plot_data,
            aes(label = Depth_Position,
                y = max(density(temp_plot_data$Value)[[1]])),
            hjust = 0.5, vjust = 0, size = 5,position=position_dodge(width=1),family="sans")+
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  scale_x_discrete(labels = c("1" = "May-June 2023", "2" = "Sept-Oct 2023", "3" = "Jan-Feb 2024", "4" = "April-May 2024","5" = "June-July 2024", "6" = "Aug-Sept 2024", "7" = "Nov-Feb 2024",     "8" = "Feb-April 2025")) +
  scale_y_continuous(
    breaks = seq(floor(min(temp_plot_data$Value, na.rm = TRUE)),
                 ceiling(max(temp_plot_data$Value, na.rm = TRUE)),by = 1)) +
  coord_cartesian(ylim = c(floor(min(temp_plot_data$Value, na.rm =TRUE)),ceiling(max(temp_plot_data$Value, na.rm = TRUE)+1))) +
  guides(color = guide_legend(order = 1,override.aes = list(shape = 22,fill = unname(region_colors),alpha = 1,
                                                            size = 5,stroke = 1)),shape = guide_legend(order = 2, override.aes = list(color = "grey35",fill = "white",
                                                                                                                                      alpha = c(1.00, 0.85, 0.70, 0.50, 0.30),size = 5,stroke = 1))) +
  labs(
       x = "Sampling Quarter",
       y = "Temperature (°C)") +
  theme_tufte() +theme(
    text = element_text(size = 14, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0, color = "black"),
    axis.title = element_text(face = "bold", color = "black"),
    axis.title.x = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(color = "black"),
    legend.position = "bottom",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank())

sal_plot=
  ggplot(
    sal_plot_data,
    aes(x = Sampling_Cycle, y = Value, group = interaction(Sampling_Cycle, Depth_Position))) +
  geom_vline( xintercept = seq(1.5, 7.5, by = 1),color = "grey85",linewidth = 0.4) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),size = 1,stroke = 1.0,
             position = position_jitterdodge(jitter.width = 0.1,dodge.width = 0.75)) +
  geom_violin(aes(fill = Region, color = Region), alpha = 0.14, trim = FALSE, position = position_dodge(width =     0.75),linewidth = 0.35) +
  geom_boxplot(aes(fill = Region, color = Region),width = 0.17, outlier.shape = NA,alpha = 0.45,  position =        position_dodge(width = 0.75),linewidth = 0.65) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  scale_x_discrete(labels = c("1" = "May-June 2023", "2" = "Sept-Oct 2023", "3" = "Jan-Feb 2024", "4" = "April-May 2024","5" = "June-July 2024", "6" = "Aug-Sept 2024", "7" = "Nov-Feb 2024",     "8" = "Feb-April 2025")) +
  scale_y_continuous(
    breaks = seq(floor(min(sal_plot_data$Value, na.rm = TRUE)),
                 ceiling(max(sal_plot_data$Value, na.rm = TRUE)),by = 1)) +
  coord_cartesian(ylim = c(floor(min(sal_plot_data$Value, na.rm = TRUE)),ceiling(max(sal_plot_data$Value, na.rm = TRUE)+1))) +
  guides(color = guide_legend(order = 1,override.aes = list(shape = 22,fill = unname(region_colors),alpha = 1,
                                                            size = 5,stroke = 1)),shape = guide_legend(order = 2, override.aes = list(color = "grey35",fill = "white",
                                                                                                                                      alpha = c(1.00, 0.85, 0.70, 0.50, 0.30),size = 5,stroke = 1))) +
  labs(
       x = "Sampling Quarter",
       y = "Salinity (psu)") +
  theme_tufte() +theme(
    text = element_text(size = 14, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0, color = "black"),
    axis.title = element_text(face = "bold", color = "black"),
    axis.title.x = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(color = "black"),
    legend.position = "bottom",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank())

dens_plot=
  ggplot(
    dens_plot_data,
    aes(x = Sampling_Cycle, y = Value, group = interaction(Sampling_Cycle, Depth_Position))) +
  geom_vline( xintercept = seq(1.5, 7.5, by = 1),color = "grey85",linewidth = 0.4) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),size = 1,stroke = 1.0,
             position = position_jitterdodge(jitter.width = 0.1,dodge.width = 0.75)) +
  geom_violin(aes(fill = Region, color = Region), alpha = 0.14, trim = FALSE, position = position_dodge(width =     0.75),linewidth = 0.35) +
  geom_boxplot(aes(fill = Region, color = Region),width = 0.17, outlier.shape = NA,alpha = 0.45,  position =        position_dodge(width = 0.75),linewidth = 0.65) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  scale_x_discrete(labels = c("1" = "May-June 2023", "2" = "Sept-Oct 2023", "3" = "Jan-Feb 2024", "4" = "April-May 2024","5" = "June-July 2024", "6" = "Aug-Sept 2024", "7" = "Nov-Feb 2024",     "8" = "Feb-April 2025")) +
  scale_y_continuous(
    breaks = seq(floor(min(dens_plot_data$Value, na.rm = TRUE)),
                 ceiling(max(dens_plot_data$Value, na.rm = TRUE)),by = 1)) +
  coord_cartesian(ylim = c(floor(min(dens_plot_data$Value, na.rm =TRUE)),ceiling(max(dens_plot_data$Value, na.rm = TRUE)+1))) +
  guides(color = guide_legend(order = 1,override.aes = list(shape = 22,fill = unname(region_colors),alpha = 1,
                                                            size = 5,stroke = 1)),shape = guide_legend(order = 2, override.aes = list(color = "grey35",fill = "white",
                                                                                                                                      alpha = c(1.00, 0.85, 0.70, 0.50, 0.30),size = 5,stroke = 1))) +
  labs(
       x = "Sampling Quarter",
       y = expression(bold(paste("Density (kg ", m^{-3}, ")")))) +
  theme_tufte() +theme(
    text = element_text(size = 14, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0, color = "black"),
    axis.title = element_text(face = "bold", color = "black"),
    axis.title.x = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(color = "black"),
    legend.position = "bottom",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank())

do_plot=
  ggplot(
    do_plot_data,
    aes(x = Sampling_Cycle, y = Value, group = interaction(Sampling_Cycle, Depth_Position))) +
  geom_vline( xintercept = seq(1.5, 7.5, by = 1),color = "grey85",linewidth = 0.4) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),size = 1,stroke = 1.0,
             position = position_jitterdodge(jitter.width = 0.1,dodge.width = 0.75)) +
  geom_violin(aes(fill = Region, color = Region), alpha = 0.14, trim = FALSE, position = position_dodge(width =     0.75),linewidth = 0.35) +
  geom_boxplot(aes(fill = Region, color = Region),width = 0.17, outlier.shape = NA,alpha = 0.45,  position =        position_dodge(width = 0.75),linewidth = 0.65) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  scale_x_discrete(labels = c("1" = "May-June 2023", "2" = "Sept-Oct 2023", "3" = "Jan-Feb 2024", "4" = "April-May 2024","5" = "June-July 2024", "6" = "Aug-Sept 2024", "7" = "Nov-Feb 2024",     "8" = "Feb-April 2025")) +
  scale_y_continuous(
    breaks = seq(floor(min(do_plot_data$Value, na.rm = TRUE)),
                 ceiling(max(do_plot_data$Value, na.rm = TRUE)),by = 1)) +
  coord_cartesian(ylim = c(floor(min(do_plot_data$Value, na.rm =      TRUE)),ceiling(max(do_plot_data$Value, na.rm = TRUE)))) +
  guides(color = guide_legend(order = 1,override.aes = list(shape = 22,fill = unname(region_colors),alpha = 1,
                                                            size = 5,stroke = 1)),shape = guide_legend(order = 2, override.aes = list(color = "grey35",fill = "white",
                                                                                                                                      alpha = c(1.00, 0.85, 0.70, 0.50, 0.30),size = 5,stroke = 1))) +
  labs(
       x = "Sampling Quarter",
       y = expression(bold(paste("DO (mg ", L^{-1}, ")")))) +
  theme_tufte() +theme(
    text = element_text(size = 14, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0, color = "black"),
    axis.title = element_text(face = "bold", color = "black"),
    axis.title.x = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(color = "black"),
    legend.position = "bottom",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank())

ph_plot=
  ggplot(
    ph_plot_data_all,
    aes(x = Sampling_Cycle, y = Value, group = interaction(Sampling_Cycle, Depth_Position))) +
  geom_vline( xintercept = seq(1.5, 7.5, by = 1),color = "grey85",linewidth = 0.4) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),size = 1,stroke = 1.0,
             position = position_jitterdodge(jitter.width = 0.1,dodge.width = 0.75)) +
  geom_violin(aes(fill = Region, color = Region), alpha = 0.14, trim = FALSE, position = position_dodge(width =     0.75),linewidth = 0.35) +
  geom_boxplot(aes(fill = Region, color = Region),width = 0.17, outlier.shape = NA,alpha = 0.45,  position =        position_dodge(width = 0.75),linewidth = 0.65) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  scale_x_discrete(labels = c("1" = "May-June 2023", "2" = "Sept-Oct 2023", "3" = "Jan-Feb 2024", "4" = "April-May 2024","5" = "June-July 2024", "6" = "Aug-Sept 2024", "7" = "Nov-Feb 2024",     "8" = "Feb-April 2025")) +
  scale_y_continuous(
    breaks = seq(floor(min(ph_plot_data$Value, na.rm = TRUE) * 10) / 10,
                 ceiling(max(ph_plot_data$Value, na.rm = TRUE) * 10) / 10,
                 by = 0.1)) +
  coord_cartesian(ylim = c(floor(min(ph_plot_data$Value, na.rm =TRUE) * 10) / 10,(ceiling(max(ph_plot_data$Value, na.rm = TRUE) * 10) / 10)+0.05)) +
  guides(color = guide_legend(order = 1,override.aes = list(shape = 22,fill = unname(region_colors),alpha = 1,
                                                            size = 5,stroke = 1)),shape = guide_legend(order = 2, override.aes = list(color = "grey35",fill = "white",
                                                                                                                                      alpha = c(1.00, 0.85, 0.70, 0.50, 0.30),size = 5,stroke = 1))) +
  labs(
       x = "Sampling Quarter",
       y = expression(pH[T])) +
  theme_tufte() +theme(
    text = element_text(size = 14, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0, color = "black"),
    axis.title = element_text(face = "bold", color = "black"),
    axis.title.x = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(color = "black"),
    legend.position = "bottom",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank())

dic_plot=
  ggplot(
    dic_plot_data,
    aes(x = Sampling_Cycle, y = Value, group = interaction(Sampling_Cycle, Depth_Position))) +
  geom_vline( xintercept = seq(1.5, 7.5, by = 1),color = "grey85",linewidth = 0.4) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),size = 1,stroke = 1.0,
             position = position_jitterdodge(jitter.width = 0.1,dodge.width = 0.75)) +
  geom_violin(aes(fill = Region, color = Region), alpha = 0.14, trim = FALSE, position = position_dodge(width =     0.75),linewidth = 0.35) +
  geom_boxplot(aes(fill = Region, color = Region),width = 0.17, outlier.shape = NA,alpha = 0.45,  position =        position_dodge(width = 0.75),linewidth = 0.65) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  scale_x_discrete(labels = c("1" = "May-June 2023", "2" = "Sept-Oct 2023", "3" = "Jan-Feb 2024", "4" = "April-May 2024","5" = "June-July 2024", "6" = "Aug-Sept 2024", "7" = "Nov-Feb 2024",     "8" = "Feb-April 2025")) +
  scale_y_continuous(
    breaks = seq(floor(min(dic_plot_data$Value, na.rm = TRUE) / 50) * 50,
                 ceiling(max(dic_plot_data$Value, na.rm = TRUE) / 50) * 50,
                 by = 50)) +
  coord_cartesian(ylim = c(floor(min(dic_plot_data$Value, na.rm =      TRUE) / 50) * 50,(ceiling(max(dic_plot_data$Value, na.rm = TRUE) / 50) * 50)+50)) +
  guides(color = guide_legend(order = 1,override.aes = list(shape = 22,fill = unname(region_colors),alpha = 1,
                                                            size = 5,stroke = 1)),shape = guide_legend(order = 2, override.aes = list(color = "grey35",fill = "white",
                                                                                                                                      alpha = c(1.00, 0.85, 0.70, 0.50, 0.30),size = 5,stroke = 1))) +
  labs(
       x = "Sampling Quarter",
       y = expression(bold(paste("DIC (", mu, "mol kg"^{-1}, ")")))) +
  theme_tufte() +theme(
    text = element_text(size = 14, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0, color = "black"),
    axis.title = element_text(face = "bold", color = "black"),
    axis.title.x = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(color = "black"),
    legend.position = "bottom",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank())

ta_plot=
  ggplot(
    ta_plot_data_all,
    aes(x = Sampling_Cycle, y = Value, group = interaction(Sampling_Cycle, Depth_Position))) +
  geom_vline( xintercept = seq(1.5, 7.5, by = 1),color = "grey85",linewidth = 0.4) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),size = 1,stroke = 1.0,
             position = position_jitterdodge(jitter.width = 0.1,dodge.width = 0.75)) +
  geom_violin(aes(fill = Region, color = Region), alpha = 0.14, trim = FALSE, position = position_dodge(width =     0.75),linewidth = 0.35) +
  geom_boxplot(aes(fill = Region, color = Region),width = 0.17, outlier.shape = NA,alpha = 0.45,  position =        position_dodge(width = 0.75),linewidth = 0.65) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  scale_x_discrete(labels = c("1" = "May-June 2023", "2" = "Sept-Oct 2023", "3" = "Jan-Feb 2024", "4" = "April-May 2024","5" = "June-July 2024", "6" = "Aug-Sept 2024", "7" = "Nov-Feb 2024",     "8" = "Feb-April 2025")) +
  scale_y_continuous(
    breaks = seq(floor(min(ta_plot_data$Value, na.rm = TRUE) / 50) * 50,
                 ceiling(max(ta_plot_data$Value, na.rm = TRUE) / 50) * 50,
                 by = 50)) +
  coord_cartesian(ylim = c(floor(min(ta_plot_data$Value, na.rm =      TRUE) / 50) * 50,ceiling(max(ta_plot_data$Value+25, na.rm = TRUE) / 50) * 50)) +
  guides(color = guide_legend(order = 1,override.aes = list(shape = 22,fill = unname(region_colors),alpha = 1,
                                                            size = 5,stroke = 1)),shape = guide_legend(order = 2, override.aes = list(color = "grey35",fill = "white",
                                                                                                                                      alpha = c(1.00, 0.85, 0.70, 0.50, 0.30),size = 5,stroke = 1))) +
  labs(
       x = "Sampling Quarter",
       y = expression(bold(paste("TA (", mu, "mol kg"^{-1}, ")")))) +
  theme_tufte() +theme(
    text = element_text(size = 14, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0, color = "black"),
    axis.title = element_text(face = "bold", color = "black"),
    axis.title.x = element_blank(),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks.x = element_blank(),
    legend.position = "bottom",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank())

Figure2=temp_plot/sal_plot/dens_plot/do_plot/ph_plot/dic_plot/ta_plot + plot_layout(guides = 'collect')& 
  plot_annotation(tag_levels = 'A') & 
  theme(legend.position = "bottom",
        plot.tag = element_text(size = 14, face = "bold", margin = margin(b = -10)),
        plot.margin = margin(t = 2, r = 5, b = 2, l = 5))
ggsave("Figure_2.jpg",Figure2, width = 13, height = 16, dpi = 300)

####Figure 3: Plot the distribution (points, box plot, violin colored by region) for the depth gradients for each parameter T, S, density, DO, pH, DIC, TA####

#organize data to generate plots
fig3_sites <- bind_rows(
  data_all %>%
    transmute(Sampling_Cycle, Region, Site_Code,
              Site_Depth = as.character(Depth),
              Parameter = "Temp",
              Value = temp_difference),
  
  data_all %>%
    transmute(Sampling_Cycle, Region, Site_Code,
              Site_Depth = as.character(Depth),
              Parameter = "Salinity",
              Value = sal_difference),
  
  data_all %>%
    transmute(Sampling_Cycle, Region, Site_Code,
              Site_Depth = as.character(Depth),
              Parameter = "Density",
              Value = density_difference),
  
  data_all %>%
    transmute(Sampling_Cycle, Region, Site_Code,
              Site_Depth = as.character(Depth),
              Parameter = "DO",
              Value = do_difference),
  
  data_all %>%
    transmute(Sampling_Cycle, Region, Site_Code,
              Site_Depth = as.character(Depth),
              Parameter = "pH",
              Value = pH_difference),
  
  data_all %>%
    transmute(Sampling_Cycle, Region, Site_Code,
              Site_Depth = as.character(Depth),
              Parameter = "DIC",
              Value = dic_difference),
  
  data_all %>%
    transmute(Sampling_Cycle, Region, Site_Code,
              Site_Depth = as.character(Depth),
              Parameter = "TA",
              Value = ta_difference)
) %>%
  filter(!is.na(Value)) %>%
  mutate(
    Region = factor(Region, levels = c("West", "South", "Vieques/Culebra", "North/Northeast")),
    Sampling_Cycle = factor(Sampling_Cycle, levels = c(1,2,3,4,5,6,7,8)),
    Site_Depth = factor(Site_Depth, levels = c("5","10","15","20","30"))
  )

## grad filtered data
temp_grad_plot_data <- fig3_sites %>% filter(Parameter == "Temp")
sal_grad_plot_data  <- fig3_sites %>% filter(Parameter == "Salinity")
dens_grad_plot_data <- fig3_sites %>% filter(Parameter == "Density")
do_grad_plot_data   <- fig3_sites %>% filter(Parameter == "DO")
ph_grad_plot_data   <- fig3_sites %>% filter(Parameter == "pH")
dic_grad_plot_data  <- fig3_sites %>% filter(Parameter == "DIC")
ta_grad_plot_data   <- fig3_sites %>% filter(Parameter == "TA")

# Second Quarter NA
ph_grad_q2_na <- data.frame(
  Sampling_Cycle = factor(c(2,2,2,2), levels = c(1,2,3,4,5,6,7,8)),
  Region = factor(c("West", "South", "Vieques/Culebra", "North/Northeast"),
                  levels = c("West", "South", "Vieques/Culebra", "North/Northeast")),
  Site_Code = c(NA, NA, NA, NA),
  Site_Depth = factor(c("5", "10", "15", "20"), levels = c("5","10","15","20","30")),
  Parameter = c("pH","pH","pH","pH"),
  Value = c(NA, NA, NA, NA)
)
ph_grad_plot_data_all <- rbind(ph_grad_plot_data, ph_grad_q2_na)

ta_grad_q2_na <- data.frame(
  Sampling_Cycle = factor(c(2,2,2,2), levels = c(1,2,3,4,5,6,7,8)),
  Region = factor(c("West", "South", "Vieques/Culebra", "North/Northeast"),
                  levels = c("West", "South", "Vieques/Culebra", "North/Northeast")),
  Site_Code = c(NA, NA, NA, NA),
  Site_Depth = factor(c("5", "10", "15", "20"), levels = c("5","10","15","20","30")),
  Parameter = c("TA","TA","TA","TA"),
  Value = c(NA, NA, NA, NA)
)
ta_grad_plot_data_all <- rbind(ta_grad_plot_data, ta_grad_q2_na)

#generate plots

temp_grad_plot=
  ggplot(
    temp_grad_plot_data,
    aes(x = Sampling_Cycle, y = Value)
  ) +
  geom_vline(xintercept = seq(1.5, 7.5, by = 1), color = "grey85", linewidth = 0.4) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),
             size = 1.0, stroke = 1.0,
             position = position_jitter(width = 0.05, height = 0), na.rm = TRUE) +
  geom_violin(alpha = 0.14,  trim = FALSE, linewidth = 0.35, na.rm = TRUE) +
  geom_boxplot(alpha = 0.14, width = 0.17, outlier.shape = NA, linewidth = 0.65, na.rm = TRUE) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  scale_x_discrete(labels = c(
    "1" = "May-June 2023", "2" = "Sept-Oct 2023", "3" = "Jan-Feb 2024",
    "4" = "April-May 2024", "5" = "June-July 2024", "6" = "Aug-Sept 2024",
    "7" = "Nov-Feb 2024", "8" = "Feb-April 2025"
  )) +
  guides(color = guide_legend(order = 1, override.aes = list(shape = 22, fill = unname(region_colors), alpha = 1,
                                                             size = 5, stroke = 1)),
         shape = guide_legend(order = 2, override.aes = list(color = "grey35", fill = "white",
                                                             alpha = c(1.00, 0.85, 0.70, 0.50, 0.30),
                                                             size = 5, stroke = 1))) +
  labs(
       x = NULL,
       y = expression(Delta * "Temperature " * "(|" * degree * "C|/m)")
  )+
  theme_tufte() + theme(
    text = element_text(size = 14, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0, color = "black"),
    plot.subtitle = element_text(face = "bold", hjust = 0, color = "black", size = 14),
    axis.title = element_text(face = "bold", color = "black"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(color = "black"),
    legend.position = "bottom",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank()
  )

sal_grad_plot=
  ggplot(
    sal_grad_plot_data,
    aes(x = Sampling_Cycle, y = Value)
  ) +
  geom_vline(xintercept = seq(1.5, 7.5, by = 1), color = "grey85", linewidth = 0.4) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),
             size = 1.0, stroke = 1.0,
             position = position_jitter(width = 0.05, height = 0), na.rm = TRUE) +
  geom_violin(alpha = 0.14,  trim = FALSE, linewidth = 0.35, na.rm = TRUE) +
  geom_boxplot(alpha = 0.14, width = 0.17, outlier.shape = NA, linewidth = 0.65, na.rm = TRUE) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  scale_x_discrete(labels = c(
    "1" = "May-June 2023", "2" = "Sept-Oct 2023", "3" = "Jan-Feb 2024",
    "4" = "April-May 2024", "5" = "June-July 2024", "6" = "Aug-Sept 2024",
    "7" = "Nov-Feb 2024", "8" = "Feb-April 2025"
  )) +
  guides(color = guide_legend(order = 1, override.aes = list(shape = 22, fill = unname(region_colors), alpha = 1,
                                                             size = 5, stroke = 1)),
         shape = guide_legend(order = 2, override.aes = list(color = "grey35", fill = "white",
                                                             alpha = c(1.00, 0.85, 0.70, 0.50, 0.30),
                                                             size = 5, stroke = 1))) +
  labs(
       x = NULL,
       y = expression(Delta * "Salinity (|" * "psu|/m)")
  )+
  theme_tufte() + theme(
    text = element_text(size = 14, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0, color = "black"),
    plot.subtitle = element_text(face = "bold", hjust = 0, color = "black", size = 14),
    axis.title = element_text(face = "bold", color = "black"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(color = "black"),
    legend.position = "bottom",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank()
  )

dens_grad_plot=
  ggplot(
    dens_grad_plot_data,
    aes(x = Sampling_Cycle, y = Value)
  ) +
  geom_vline(xintercept = seq(1.5, 7.5, by = 1), color = "grey85", linewidth = 0.4) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),
             size = 1.0, stroke = 1.0,
             position = position_jitter(width = 0.05, height = 0), na.rm = TRUE) +
  geom_violin(alpha = 0.14,  trim = FALSE, linewidth = 0.35, na.rm = TRUE) +
  geom_boxplot(alpha = 0.14, width = 0.17, outlier.shape = NA, linewidth = 0.65, na.rm = TRUE) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  scale_x_discrete(labels = c(
    "1" = "May-June 2023", "2" = "Sept-Oct 2023", "3" = "Jan-Feb 2024",
    "4" = "April-May 2024", "5" = "June-July 2024", "6" = "Aug-Sept 2024",
    "7" = "Nov-Feb 2024", "8" = "Feb-April 2025"
  )) +
  guides(color = guide_legend(order = 1, override.aes = list(shape = 22, fill = unname(region_colors), alpha = 1,
                                                             size = 5, stroke = 1)),
         shape = guide_legend(order = 2, override.aes = list(color = "grey35", fill = "white",
                                                             alpha = c(1.00, 0.85, 0.70, 0.50, 0.30),
                                                             size = 5, stroke = 1))) +
  labs(
       x = NULL,
       y = expression(Delta * "Density (|kg m"^{-3} * "|/m)")
  )+
  theme_tufte() + theme(
    text = element_text(size = 14, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0, color = "black"),
    plot.subtitle = element_text(face = "bold", hjust = 0, color = "black", size = 14),
    axis.title = element_text(face = "bold", color = "black"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(color = "black"),
    legend.position = "bottom",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank()
  )

do_grad_plot=
  ggplot(
    do_grad_plot_data,
    aes(x = Sampling_Cycle, y = Value)
  ) +
  geom_vline(xintercept = seq(1.5, 7.5, by = 1), color = "grey85", linewidth = 0.4) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),
             size = 1.0, stroke = 1.0,
             position = position_jitter(width = 0.05, height = 0), na.rm = TRUE) +
  geom_violin(alpha = 0.14,  trim = FALSE, linewidth = 0.35, na.rm = TRUE) +
  geom_boxplot(alpha = 0.14, width = 0.17, outlier.shape = NA, linewidth = 0.65, na.rm = TRUE) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  scale_x_discrete(labels = c(
    "1" = "May-June 2023", "2" = "Sept-Oct 2023", "3" = "Jan-Feb 2024",
    "4" = "April-May 2024", "5" = "June-July 2024", "6" = "Aug-Sept 2024",
    "7" = "Nov-Feb 2024", "8" = "Feb-April 2025"
  )) +
  guides(color = guide_legend(order = 1, override.aes = list(shape = 22, fill = unname(region_colors), alpha = 1,
                                                             size = 5, stroke = 1)),
         shape = guide_legend(order = 2, override.aes = list(color = "grey35", fill = "white",
                                                             alpha = c(1.00, 0.85, 0.70, 0.50, 0.30),
                                                             size = 5, stroke = 1))) +
  labs(
       x = NULL,
       y = expression(Delta * "DO (|mg " * L^{-1} * "|/m)")
  )+
  theme_tufte() + theme(
    text = element_text(size = 14, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0, color = "black"),
    plot.subtitle = element_text(face = "bold", hjust = 0, color = "black", size = 14),
    axis.title = element_text(face = "bold", color = "black"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(color = "black"),
    legend.position = "bottom",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank()
  )

ph_grad_plot=
  ggplot(
    ph_grad_plot_data_all,
    aes(x = Sampling_Cycle, y = Value)
  ) +
  geom_vline(xintercept = seq(1.5, 7.5, by = 1), color = "grey85", linewidth = 0.4) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),
             size = 1.0, stroke = 1.0,
             position = position_jitter(width = 0.05, height = 0), na.rm = TRUE) +
  geom_violin(alpha = 0.14,  trim = FALSE, linewidth = 0.35, na.rm = TRUE) +
  geom_boxplot(alpha = 0.14, width = 0.17, outlier.shape = NA, linewidth = 0.65, na.rm = TRUE) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  scale_x_discrete(labels = c(
    "1" = "May-June 2023", "2" = "Sept-Oct 2023", "3" = "Jan-Feb 2024",
    "4" = "April-May 2024", "5" = "June-July 2024", "6" = "Aug-Sept 2024",
    "7" = "Nov-Feb 2024", "8" = "Feb-April 2025"
  )) +
  guides(color = guide_legend(order = 1, override.aes = list(shape = 22, fill = unname(region_colors), alpha = 1,
                                                             size = 5, stroke = 1)),
         shape = guide_legend(order = 2, override.aes = list(color = "grey35", fill = "white",
                                                             alpha = c(1.00, 0.85, 0.70, 0.50, 0.30),
                                                             size = 5, stroke = 1))) +
  labs(
       x = NULL,
       y = expression(Delta * pH[T]* "(||/m)")
  )+
  theme_tufte() + theme(
    text = element_text(size = 14, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0, color = "black"),
    plot.subtitle = element_text(face = "bold", hjust = 0, color = "black", size = 14),
    axis.title = element_text(face = "bold", color = "black"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(color = "black"),
    legend.position = "bottom",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank()
  )

dic_grad_plot=
  ggplot(
    dic_grad_plot_data,
    aes(x = Sampling_Cycle, y = Value)
  ) +
  geom_vline(xintercept = seq(1.5, 7.5, by = 1), color = "grey85", linewidth = 0.4) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),
             size = 1.0, stroke = 1.0,
             position = position_jitter(width = 0.05, height = 0), na.rm = TRUE) +
  geom_violin(alpha = 0.14,  trim = FALSE, linewidth = 0.35, na.rm = TRUE) +
  geom_boxplot(alpha = 0.14, width = 0.17, outlier.shape = NA, linewidth = 0.65, na.rm = TRUE) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  scale_x_discrete(labels = c(
    "1" = "May-June 2023", "2" = "Sept-Oct 2023", "3" = "Jan-Feb 2024",
    "4" = "April-May 2024", "5" = "June-July 2024", "6" = "Aug-Sept 2024",
    "7" = "Nov-Feb 2024", "8" = "Feb-April 2025"
  )) +
  guides(color = guide_legend(order = 1, override.aes = list(shape = 22, fill = unname(region_colors), alpha = 1,
                                                             size = 5, stroke = 1)),
         shape = guide_legend(order = 2, override.aes = list(color = "grey35", fill = "white",
                                                             alpha = c(1.00, 0.85, 0.70, 0.50, 0.30),
                                                             size = 5, stroke = 1))) +
  labs(
       x = NULL,
       y = expression(Delta * "DIC (|" *mu * "mol kg"^{-1}* "|/m)")
  )+
  theme_tufte() + theme(
    text = element_text(size = 14, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0, color = "black"),
    plot.subtitle = element_text(face = "bold", hjust = 0, color = "black", size = 14),
    axis.title = element_text(face = "bold", color = "black"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(color = "black"),
    legend.position = "bottom",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank()
  )

ta_grad_plot=
  ggplot(
    ta_grad_plot_data_all,
    aes(x = Sampling_Cycle, y = Value)
  ) +
  geom_vline(xintercept = seq(1.5, 7.5, by = 1), color = "grey85", linewidth = 0.4) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),
             size = 1.0, stroke = 1.0,
             position = position_jitter(width = 0.05, height = 0), na.rm = TRUE) +
  geom_violin(alpha = 0.14,  trim = FALSE, linewidth = 0.35, na.rm = TRUE) +
  geom_boxplot(alpha = 0.14, width = 0.17, outlier.shape = NA, linewidth = 0.65, na.rm = TRUE) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  scale_x_discrete(labels = c(
    "1" = "May-June 2023", "2" = "Sept-Oct 2023", "3" = "Jan-Feb 2024",
    "4" = "April-May 2024", "5" = "June-July 2024", "6" = "Aug-Sept 2024",
    "7" = "Nov-Feb 2024", "8" = "Feb-April 2025"
  )) +
  guides(color = guide_legend(order = 1, override.aes = list(shape = 22, fill = unname(region_colors), alpha = 1,
                                                             size = 5, stroke = 1)),
         shape = guide_legend(order = 2, override.aes = list(color = "grey35", fill = "white",
                                                             alpha = c(1.00, 0.85, 0.70, 0.50, 0.30),
                                                             size = 5, stroke = 1))) +
  labs(
       x = NULL,
       y = expression(Delta * "TA (|" *mu * "mol kg"^{-1}* "|/m)")
  )+
  theme_tufte() + theme(
    text = element_text(size = 14, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0, color = "black"),
    plot.subtitle = element_text(face = "bold", hjust = 0, color = "black", size = 14),
    axis.title = element_text(face = "bold", color = "black"),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "bottom",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank()
  )


Figure_3 <- (temp_grad_plot /sal_grad_plot /dens_grad_plot /do_grad_plot /ph_grad_plot /dic_grad_plot /ta_grad_plot) +plot_layout(guides = "collect") &
  plot_annotation(tag_levels = 'A') & 
  theme(legend.position = "bottom",
    plot.tag = element_text(size = 14, face = "bold", margin = margin(b = -10)),
    plot.margin = margin(t = 2, r = 5, b = 2, l = 5))

ggsave("Figure_3.jpg",Figure_3,width = 13,height = 16,dpi = 300)


####Figure 4: Plot the distribution (points, box plot, violin colored by region) for the gradients for each parameter T, S, DO, pH, DIC, TA vs density gradients####

# organize data to generate plots 
fig4_sites <- bind_rows(
  data_all %>%
    transmute(
      Sampling_Cycle,
      Region,
      Site_Code,
      Site_Depth = as.character(Depth),
      x = density_difference,
      y = temp_difference,
      Parameter = "Temp"
    ),
  data_all %>%
    transmute(
      Sampling_Cycle,
      Region,
      Site_Code,
      Site_Depth = as.character(Depth),
      x = density_difference,
      y = sal_difference,
      Parameter = "Salinity"
    ),
  data_all %>%
    transmute(
      Sampling_Cycle,
      Region,
      Site_Code,
      Site_Depth = as.character(Depth),
      x = density_difference,
      y = do_difference,
      Parameter = "DO"
    ),
  data_all %>%
    transmute(
      Sampling_Cycle,
      Region,
      Site_Code,
      Site_Depth = as.character(Depth),
      x = density_difference,
      y = pH_difference,
      Parameter = "pH"
    ),
  data_all %>%
    transmute(
      Sampling_Cycle,
      Region,
      Site_Code,
      Site_Depth = as.character(Depth),
      x = density_difference,
      y = dic_difference,
      Parameter = "DIC"
    ),
  data_all %>%
    transmute(
      Sampling_Cycle,
      Region,
      Site_Code,
      Site_Depth = as.character(Depth),
      x = density_difference,
      y = ta_difference,
      Parameter = "TA"
    )
) %>%
  filter(!is.na(x), !is.na(y)) %>%
  mutate(
    Region = factor(Region, levels = c("West", "South", "Vieques/Culebra", "North/Northeast")),
    Sampling_Cycle = factor(Sampling_Cycle, levels = c(1, 2, 3, 4, 5, 6, 7, 8)),
    Site_Depth = factor(Site_Depth, levels = c("5", "10", "15", "20", "30"))
  )

temp_vs_dens_plot_data <- fig4_sites %>% filter(Parameter == "Temp")
sal_vs_dens_plot_data  <- fig4_sites %>% filter(Parameter == "Salinity")
do_vs_dens_plot_data   <- fig4_sites %>% filter(Parameter == "DO")
ph_vs_dens_plot_data   <- fig4_sites %>% filter(Parameter == "pH")
dic_vs_dens_plot_data  <- fig4_sites %>% filter(Parameter == "DIC")
ta_vs_dens_plot_data   <- fig4_sites %>% filter(Parameter == "TA")

#generate plots

temp_vs_dens_plot=
  ggplot(
    temp_vs_dens_plot_data,
    aes(x = x, y = y)
  ) +
  geom_vline(xintercept = 0, color = "grey85", linewidth = 0.4) +
  geom_hline(yintercept = 0, color = "grey85", linewidth = 0.4) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),
             size = 3.0, stroke = 1.0, na.rm = TRUE) +
  geom_smooth(method = "lm", se = FALSE, color = "black", linewidth = 0.6, na.rm = TRUE) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  labs(
    title = expression("(A)"),
    x = expression("|" * Delta * " Density (kg m"^{-3} * ")| / m"),
    y = expression("|" * Delta * "Temperature " * "(" * degree * "C)| / m")
  ) +
  scale_x_continuous(breaks = seq(0,0.2,by=0.05),limits=c(0,0.2)) +
  theme_tufte() + theme(
    text = element_text(size = 14, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0, color = "black"),
    axis.title = element_text(face = "bold", color = "black"),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "bottom",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank()
  )
temp_vs_dens_plot



sal_vs_dens_plot=
  ggplot(
    sal_vs_dens_plot_data,
    aes(x = x, y = y)
  ) +
  geom_vline(xintercept = 0, color = "grey85", linewidth = 0.4) +
  geom_hline(yintercept = 0, color = "grey85", linewidth = 0.4) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),
             size = 3.0, stroke = 1.0, na.rm = TRUE) +
  geom_smooth(method = "lm", se = FALSE, color = "black", linewidth = 0.6, na.rm = TRUE) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  labs(
    title = expression("(B)"),
    x = expression("|" * Delta * " Density (kg m"^{-3} * ")| / m"),
    y = expression("|" * Delta * "Salinity (psu)| / m")
  ) +
  scale_x_continuous(breaks = seq(0,0.2,by=0.05),limits=c(0,0.2)) +
  theme_tufte() + theme(
    text = element_text(size = 14, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0, color = "black"),
    axis.title = element_text(face = "bold", color = "black"),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "bottom",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank()
  )
sal_vs_dens_plot


do_vs_dens_plot=
  ggplot(
    do_vs_dens_plot_data,
    aes(x = x, y = y)
  ) +
  geom_vline(xintercept = 0, color = "grey85", linewidth = 0.4) +
  geom_hline(yintercept = 0, color = "grey85", linewidth = 0.4) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),
             size = 3.0, stroke = 1.0, na.rm = TRUE) +
  geom_smooth(method = "lm", se = FALSE, color = "black", linewidth = 0.6, na.rm = TRUE) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  labs(
    title = expression("(C)"),
    x = expression("|" * Delta * " Density (kg m"^{-3} * ")| / m"),
    y = expression("|" * Delta * "DO (mg " * L^{-1} * ")| / m")
  ) +
  scale_x_continuous(breaks = seq(0,0.2,by=0.05),limits=c(0,0.2)) +
  theme_tufte() + theme(
    text = element_text(size = 14, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0, color = "black"),
    axis.title = element_text(face = "bold", color = "black"),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "bottom",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank()
  )
do_vs_dens_plot


ph_vs_dens_plot=
  ggplot(
    ph_vs_dens_plot_data,
    aes(x = x, y = y)
  ) +
  geom_vline(xintercept = 0, color = "grey85", linewidth = 0.4) +
  geom_hline(yintercept = 0, color = "grey85", linewidth = 0.4) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),
             size = 3.0, stroke = 1.0, na.rm = TRUE) +
  geom_smooth(method = "lm", se = FALSE, color = "black", linewidth = 0.6, na.rm = TRUE) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  labs(title = expression("(D)"),
    x = expression("|" * Delta * " Density (kg m"^{-3} * ")| / m"),
    y = expression("|" * Delta *pH[T]* "| / m")
  ) +
  scale_x_continuous(breaks = seq(0,0.2,by=0.05),limits=c(0,0.2)) +
  theme_tufte() + theme(
    text = element_text(size = 14, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0, color = "black"),
    axis.title = element_text(face = "bold", color = "black"),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "bottom",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank()
  )
ph_vs_dens_plot


dic_vs_dens_plot=
  ggplot(
    dic_vs_dens_plot_data,
    aes(x = x, y = y)
  ) +
  geom_vline(xintercept = 0, color = "grey85", linewidth = 0.4) +
  geom_hline(yintercept = 0, color = "grey85", linewidth = 0.4) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),
             size = 3.0, stroke = 1.0, na.rm = TRUE) +
  geom_smooth(method = "lm", se = FALSE, color = "black", linewidth = 0.6, na.rm = TRUE) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  labs(
    title = expression("(E)"),
    x = expression("|" * Delta * " Density (kg m"^{-3} * ")| / m"),
    y = expression("|" * Delta * "DIC (" *mu * "mol kg"^{-1}* ")| / m")
  ) +
  scale_x_continuous(breaks = seq(0,0.2,by=0.05),limits=c(0,0.2)) +
  theme_tufte() + theme(
    text = element_text(size = 14, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0, color = "black"),
    axis.title = element_text(face = "bold", color = "black"),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "bottom",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank()
  )
dic_vs_dens_plot


ta_vs_dens_plot=
  ggplot(
    ta_vs_dens_plot_data,
    aes(x = x, y = y)
  ) +
  geom_vline(xintercept = 0, color = "grey85", linewidth = 0.4) +
  geom_hline(yintercept = 0, color = "grey85", linewidth = 0.4) +
  geom_point(aes(color = Region, fill = Region, shape = Site_Depth, alpha = Site_Depth),
             size = 3.0, stroke = 1.0, na.rm = TRUE) +
  geom_smooth(method = "lm", se = FALSE, color = "black", linewidth = 0.6, na.rm = TRUE) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_shape_manual(values = depth_shapes, name = "Site Depth (m)") +
  scale_alpha_manual(values = depth_alpha, guide = "none") +
  labs(
    title = expression("(F)"),
    x = expression("|" * Delta * " Density (kg m"^{-3} * ")| / m"),
    y = expression("|" * Delta * "TA (" *mu * "mol kg"^{-1}* ")| / m")
  ) +
  scale_x_continuous(breaks = seq(0,0.2,by=0.05),limits=c(0,0.2)) +
  theme_tufte() + theme(
    text = element_text(size = 14, family = "sans", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0, color = "black"),
    axis.title = element_text(face = "bold", color = "black"),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "bottom",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_blank()
  )
ta_vs_dens_plot



Figure4 <- temp_vs_dens_plot / sal_vs_dens_plot /do_vs_dens_plot / ph_vs_dens_plot /dic_vs_dens_plot /ta_vs_dens_plot +plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

ggsave("Figure_4.jpg", Figure4, width = 11, height = 15, dpi = 300)

####Table 2: Summary of Data####
summary_table=data_all %>% 
  rename(temp_gradient=temp_difference) %>% 
  rename(sal_gradient=sal_difference) %>% 
  rename(do_gradient=do_difference) %>% 
  rename(density_gradient=density_difference) %>% 
  rename(dic_gradient=dic_difference) %>% 
  rename(ta_gradient=ta_difference) %>% 
  rename(pH_gradient=pH_difference) %>% 
  mutate(temp_difference=abs(Surface_Temp_C-Bottom_Temp_C))%>% 
  mutate(sal_difference=abs(Surface_sal_g_kg-Bottom_sal_g_kg))%>% 
  mutate(do_difference=abs(Surface_DO_mg_L-Bottom_DO_mg_L))%>% 
  mutate(density_difference=abs(Surface_rho_kg_m3- Bottom_rho_kg_m3))%>%
  mutate(dic_difference=abs(Surface_DIC_umol_kg- Bottom_DIC_umol_kg))%>%
  mutate(ta_difference=abs(Surface_TA_umol_kg- Bottom_TA_umol_kg))%>%
  mutate(pH_difference=abs(Surface_pH_T - Bottom_pH_T)) %>% 
  select(c(
    "Surface_Temp_C",
    "Bottom_Temp_C",
    "Surface_Sal_psu",
    "Bottom_Sal_psu",
    "Surface_rho_kg_m3",
    "Bottom_rho_kg_m3",
    "Surface_DO_mg_L",
    "Bottom_DO_mg_L",
    "Surface_pH_T",
    "Bottom_pH_T",
    "Surface_DIC_umol_kg",
    "Bottom_DIC_umol_kg",
    "Surface_TA_umol_kg",   
    "Bottom_TA_umol_kg",
                  "temp_difference",
                  "sal_difference",
                  "do_difference",
                  "density_difference",
                  "dic_difference",
                  "ta_difference",
                  "pH_difference",
                  "temp_gradient",
                  "sal_gradient",
                  "do_gradient",
                  "density_gradient",
                  "dic_gradient",
                  "ta_gradient",
                  "pH_gradient")) %>% 
  mutate_if(is.character, as.numeric) %>% 
  describe(fast=TRUE) %>% 
  select(!c(vars,median,range,skew,kurtosis,se)) %>% 
  round(2)

write.csv(summary_table,"summary_table.csv",row.names=TRUE)

#Calculate depth, temperature, salinity, density, DO sonde precision as the sd of measurement deviations from known values

Sonde_Accuracy=read_excel("Data/Sonde_Daily_Checks.xlsx") %>% 
  mutate(Temp_accuracy=((as.numeric(T_meas)-as.numeric(T_std))))%>% 
  mutate(Salinity_measured=gsw_SP_from_C(as.numeric(S_meas),as.numeric(T_meas),0)) %>% 
  mutate(Salinity_standard=gsw_SP_from_C(as.numeric(S_std),as.numeric(T_meas),0)) %>% 
  mutate(S_accuracy=((Salinity_measured-Salinity_standard)))%>% 
  mutate(DO_accuracy=((as.numeric(DO_meas)-as.numeric(DO_std)))) %>% 
  summarize(mean_Temp_accuracy=mean(Temp_accuracy,na.rm=TRUE),
            mean_Temp_precision=sd(Temp_accuracy,na.rm=TRUE),
            mean_S_accuracy=mean(S_accuracy,na.rm=TRUE),
            mean_S_precision=sd(S_accuracy,na.rm=TRUE),
            mean_DO_accuracy=mean(DO_accuracy,na.rm=TRUE),
            mean_DO_precision=sd(DO_accuracy,na.rm=TRUE),
            mean_density_accuracy=mean(gsw_SP_from_C(as.numeric(S_meas)+mean_S_accuracy,as.numeric(T_meas)+mean_Temp_accuracy,0)-
                                       gsw_SP_from_C(as.numeric(S_meas),as.numeric(T_meas),0),na.rm=TRUE),
            mean_density_precision=sd(gsw_SP_from_C(as.numeric(S_meas)+mean_S_accuracy,as.numeric(T_meas)+mean_Temp_accuracy,0)-
                                         gsw_SP_from_C(as.numeric(S_meas),as.numeric(T_meas),0),na.rm=TRUE))

#Calculate TA Lab precision as the sd of measurement deviations from known values
TA_Q1=read_excel("Data/1st_quarter_Lab_parameters.xlsx",sheet="TA") %>% 
  filter(`QA Flag`=="A") %>% 
  filter(str_detect(`Sample ID`,  regex("CRM", ignore_case = TRUE))) %>% 
  select(`Sample ID`,`Corrected Total Alkalinity (uM)`) %>% 
  rename(`TA (uM)`=`Corrected Total Alkalinity (uM)`) %>% 
  rename(`Sample Name`=`Sample ID`)

TA_Q2=read_excel("Data/2nd quarter_ Data field and Lab_parameters.xlsx",sheet="TA") %>% 
  filter(`QA Flag`=="A") %>% 
  filter(str_detect(`Sample ID`,  regex("CRM", ignore_case = TRUE)))%>% 
  select(`Sample ID`,`TA (uM)`) %>% 
  rename(`Sample Name`=`Sample ID`)

TA_Q3=read_excel("Data/3rd_quarter_ Lab_parameters.xlsx",sheet="All TA raw data") %>% 
  filter(`QA Flag`=="A") %>% 
  filter(str_detect(`Sample Name`,  regex("CRM", ignore_case = TRUE)))%>% 
  select(`Sample Name`,`Total Alkalinity (uM)`) %>% 
  rename(`TA (uM)`=`Total Alkalinity (uM)`)

TA_Q4=read_excel("Data/4th_quarter_ Lab_parameters.xlsx",sheet="All TA raw data") %>% 
  filter(`QA Flag`=="A") %>% 
  filter(str_detect(`Sample Name`,  regex("CRM", ignore_case = TRUE)))%>% 
  select(`Sample Name`,`Total Alkalinity (uM)`) %>% 
  rename(`TA (uM)`=`Total Alkalinity (uM)`)

TA_Q5=read_excel("Data/5th_quarter_ Lab_parameters.xlsx",sheet="All TA raw data") %>% 
  filter(`QA Flag`=="A") %>% 
  filter(str_detect(`Sample Name`,  regex("CRM", ignore_case = TRUE)))%>% 
  select(`Sample Name`,`Total Alkalinity (uM)`) %>% 
  rename(`TA (uM)`=`Total Alkalinity (uM)`)

TA_Q6=read_excel("Data/6th_quarter_ Lab_parameters.xlsx",sheet="All TA raw data") %>% 
  filter(`QA Flag`=="A") %>% 
  filter(str_detect(`Sample Name`,  regex("CRM", ignore_case = TRUE)))%>% 
  select(`Sample Name`,`Total Alkalinity (uM)`) %>% 
  rename(`TA (uM)`=`Total Alkalinity (uM)`)

TA_Q7=read_excel("Data/7th_quarter_ Lab_parameters.xlsx",sheet="All TA raw data") %>% 
  filter(`QA Flag`=="A") %>% 
  filter(str_detect(`Sample Name`,  regex("CRM", ignore_case = TRUE)))%>% 
  select(`Sample Name`,`Total Alkalinity (uM)`) %>% 
  rename(`TA (uM)`=`Total Alkalinity (uM)`)

TA_Q8=read_excel("Data/8th_quarter_ Lab_parameters.xlsx",sheet="All TA raw data") %>% 
  filter(`QA Flag`=="A") %>% 
  filter(str_detect(`Sample Name`,  regex("CRM", ignore_case = TRUE)))%>% 
  select(`Sample Name`,`Total Alkalinity (uM)`) %>% 
  rename(`TA (uM)`=`Total Alkalinity (uM)`)

TA_CRM=rbind(TA_Q1,TA_Q2,TA_Q3,TA_Q4,TA_Q5,TA_Q6,TA_Q7,TA_Q8) %>% 
  mutate(CRM=as.numeric(substr(`Sample Name`,5,7)))

TA_CRM_known=read_excel("Data/CRM_TA_DIC.xlsx") %>% 
  select(`CRM`,`TA (uM)`) %>% 
  rename(`CRM TA (uM)`=`TA (uM)`)

TA_CRM_accuracy=left_join(TA_CRM,TA_CRM_known,by="CRM") %>% 
  summarize(accuracy=mean(((as.numeric(`TA (uM)`)-`CRM TA (uM)`)),na.rm=TRUE),
            precision=sd(((as.numeric(`TA (uM)`)-`CRM TA (uM)`)),na.rm=TRUE))

#Calculate DIC Lab precision as the sd of measurement deviations from known values

DIC_Q1=read_excel("Data/1st_quarter_Lab_parameters.xlsx",sheet="DIC") %>% 
  filter(`QA Flag`==c("A","Q")) %>% 
  filter(str_detect(`Sample Name`,  regex("CRM", ignore_case = TRUE))) %>% 
  group_by(`Sample # In Batch`) %>% 
  mutate(`DIC (uM)`=mean(as.numeric(`DIC_final (uM)`))) %>% 
  filter (! duplicated(`Sample # In Batch`)) %>% 
  ungroup() %>% 
  select(`Sample Name`,`DIC (uM)`)

DIC_Q2=read_excel("Data/2nd quarter_ Data field and Lab_parameters.xlsx",sheet="DIC") %>% 
  filter(`QA Flag`=="A") %>% 
  filter(str_detect(`Sample ID`,  regex("CRM", ignore_case = TRUE))) %>% 
  ungroup() %>% 
  select(`Sample ID`,`DIC (uM)`) %>% 
  rename(`Sample Name`=`Sample ID`)

DIC_Q3=read_excel("Data/3rd_quarter_ Lab_parameters.xlsx",sheet="All DIC raw data") %>% 
  filter(str_detect(`Sample Name`,  regex("CRM", ignore_case = TRUE))) %>% 
  group_by(`Sample # In Batch`) %>% 
  mutate(`DIC (uM)`=mean(as.numeric(DIC_final_uM))) %>% 
  filter (! duplicated(`Sample # In Batch`)) %>% 
  ungroup() %>% 
  select(`Sample Name`,`DIC (uM)`)

DIC_Q4=read_excel("Data/4th_quarter_ Lab_parameters.xlsx",sheet="All DIC raw data") %>% 
  filter(`QA`=="A") %>% 
  filter(str_detect(`Sample Name`,  regex("CRM", ignore_case = TRUE))) %>% 
  group_by(`Sample # In Batch`) %>% 
  mutate(`DIC (uM)`=mean(`DIC (uM)`)) %>% 
  filter (! duplicated(`Sample # In Batch`)) %>% 
  ungroup() %>% 
  select(`Sample Name`,`DIC (uM)`)

DIC_Q5=read_excel("Data/5th_quarter_ Lab_parameters.xlsx",sheet="All DIC raw data") %>% 
  filter(`QA`=="A") %>% 
  filter(str_detect(`Sample Name`,  regex("CRM", ignore_case = TRUE))) %>% 
  group_by(`Sample # In Batch`) %>% 
  mutate(`DIC (uM)`=mean(`DIC (uM)`)) %>% 
  filter (! duplicated(`Sample # In Batch`)) %>% 
  ungroup() %>% 
  select(`Sample Name`,`DIC (uM)`)

DIC_Q6=read_excel("Data/6th_quarter_ Lab_parameters.xlsx",sheet="All DIC raw data") %>% 
  filter(`QA`=="A") %>% 
  filter(str_detect(`Sample Name`,  regex("CRM", ignore_case = TRUE))) %>% 
  group_by(`Sample # In Batch`) %>% 
  mutate(`DIC (uM)`=mean(`DIC (uM)`)) %>% 
  filter (! duplicated(`Sample # In Batch`)) %>% 
  ungroup() %>% 
  select(`Sample Name`,`DIC (uM)`)

DIC_Q7=read_excel("Data/7th_quarter_ Lab_parameters.xlsx",sheet="All DIC raw data") %>% 
  filter(`QA Flag`=="A") %>% 
  filter(str_detect(`Sample Name`,  regex("CRM", ignore_case = TRUE))) %>% 
  group_by(`Sample # In Batch`) %>% 
  mutate(`DIC (uM)`=mean(`DIC_corr (uM)`)) %>% 
  filter (! duplicated(`Sample # In Batch`)) %>% 
  ungroup() %>% 
  select(`Sample Name`,`DIC (uM)`)

DIC_Q8=read_excel("Data/8th_quarter_ Lab_parameters.xlsx",sheet="All DIC raw data") %>% 
  filter(`QA Flag`=="A") %>% 
  filter(str_detect(`Sample Name`,  regex("CRM", ignore_case = TRUE))) %>% 
  group_by(`Sample # In Batch`) %>% 
  mutate(`DIC (uM)`=mean(`DIC_corr (uM)`)) %>% 
  filter (! duplicated(`Sample # In Batch`)) %>% 
  ungroup() %>% 
  select(`Sample Name`,`DIC (uM)`)

DIC_CRM_Q1=DIC_Q1 %>% 
  mutate(CRM=as.numeric(substr(`Sample Name`,5,7)))

DIC_CRM=rbind(DIC_Q2,DIC_Q3,DIC_Q4,DIC_Q5,DIC_Q6,DIC_Q7,DIC_Q8) %>% 
  mutate(CRM=as.numeric(substr(`Sample Name`,5,7)))

#CRM in Q1 were analyzed as umol/kg whereas later quarters were analyzed as uM and converted to umol/kg in subsequent calculations so Q1 must be treated differently for evaluation of CRM
DIC_CRM_known_Q1=read_excel("Data/CRM_TA_DIC.xlsx") %>% 
    filter(CRM==204) %>% 
    select(`CRM`,`DIC (umol/kg)`) %>% 
    rename(`CRM DIC`=`DIC (umol/kg)`)

DIC_CRM_known_other=read_excel("Data/CRM_TA_DIC.xlsx") %>% 
    filter(CRM!=204) %>% 
    select(`CRM`,`DIC (uM)`) %>% 
    rename(`CRM DIC`=`DIC (uM)`)

DIC_CRM_accuracy=rbind(
  left_join(DIC_CRM_Q1,DIC_CRM_known_Q1,by="CRM"),
  left_join(DIC_CRM,DIC_CRM_known_other,by="CRM")) %>% 
  summarize(accuracy=mean(((as.numeric(`DIC (uM)`)-`CRM DIC`)),na.rm=TRUE),
            precision=sd(((as.numeric(`DIC (uM)`)-`CRM DIC`)),na.rm=TRUE))

#estimate pH precision from CRM batch material via seacarb and precision for DIC, TA, T, and S from this study

#CRM Batch 204 DIC = 2028.23 ± 0.49 μmol·kg–1, TA = 2202.12 ± 0.81 μmol·kg–1, Salinity = 33.494
carbonate_chem_errors = errors(flag=15, 2202.12, 2028.23, S=33.494, T=25, Patm=1, P=0, Pt=0, Sit=0, 
       evar1=3, evar2=6, eS=0.5, eT=0.05, ePt=0, eSit=0, 
       epK=c(0.002, 0.0075, 0.015, 0.01, 0.01, 0.02, 0.02),
       eBt=0.02, method = "ga", r=0.0, runs=10000,
       k1k2='x', kf='x', ks="d", pHscale="T", b="u74", gas="potential", 
       warn="y", eos = "eos80", long = 1e+20, lat = 1e+20)

#determine total number of vertical chemistry differences that exceeded analytical precision
percentage_exceeding_measurement_uncertainty=rbind(data_seacarb_removed_na,data_seacarb) %>% 
  #calculate absolute value of surface-bottom differences divided by site depth
  mutate(temp_difference=as.numeric(abs(Surface_Temp_C-Bottom_Temp_C)))%>% 
  mutate(sal_difference=as.numeric(abs(Surface_sal_g_kg-Bottom_sal_g_kg)))%>% 
  mutate(do_difference=as.numeric(abs(Surface_DO_mg_L-Bottom_DO_mg_L)))%>% 
  mutate(density_difference=as.numeric(abs(Surface_rho_kg_m3- Bottom_rho_kg_m3)))%>%
  mutate(dic_difference=as.numeric(abs(Surface_DIC_umol_kg- Bottom_DIC_umol_kg)))%>%
  mutate(ta_difference=as.numeric(abs(Surface_TA_umol_kg- Bottom_TA_umol_kg)))%>%
  mutate(pH_difference=as.numeric(abs(Surface_pH_T - Bottom_pH_T))) %>% 
  summarise(temp_exceedances = (sum(temp_difference > sqrt(0.06^2+0.06^2),na.rm=TRUE)/sum(!is.na(temp_difference)))*100,
            sal_exceedances = (sum(sal_difference > sqrt(0.5^2+0.5^2),na.rm=TRUE)/sum(!is.na(sal_difference)))*100,
            do_exceedances = (sum(do_difference > sqrt(0.6^2+0.6^2),na.rm=TRUE)/sum(!is.na(do_difference)))*100,
            density_exceedances = (sum(density_difference > sqrt(0.01^2+0.01^2),na.rm=TRUE)/sum(!is.na(density_difference)))*100,
            dic_exceedances = (sum(dic_difference > sqrt(6^2+6^2),na.rm=TRUE)/sum(!is.na(dic_difference)))*100,
            ta_exceedances = (sum(ta_difference > sqrt(3^2+3^2),na.rm=TRUE)/sum(!is.na(ta_difference)))*100,
            pH_exceedances = (sum(pH_difference > sqrt(0.02^2+0.02^2),na.rm=TRUE)/sum(!is.na(pH_difference)))*100)
