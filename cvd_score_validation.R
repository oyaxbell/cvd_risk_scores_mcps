## Data Analysis: Daniel Ramírez-García, Jerónimo Perezalonso Espinosa & Omar Yaxmehen Bello-Chavolla
## Latest version of Analysis: August 2025
## For any question regarding analysis contact:
## Omar Yaxmehen Bello-Chavolla at oyaxbell@yahoo.com.mx

#### Package load ####
require(pacman)
pacman::p_load(rmda,dcurves,splines,globorisk, pec, whoishRisk, flextable,CVrisk,naniar,dcurves,haven,tidyverse,ggpubr,lmtest,nortest,gtools,data.table,caret,glmnet,survival,blandr,BlandAltmanLeh,corrplot,
               rms,bestNormalize,flexsurv,pROC,timeROC,fmsb,factoextra,gridExtra,nhanesA,wesanderson,forestmodel,ggedit,dummy,
               FactoMineR,fpc,NbClust,ggimage,ggsci,survminer,cluster,ggplotify,UpSetR,officer,viridis,magrittr,tidytidbits,
               mice,finalfit,miceadds,mitools,VIM,datasets,devtools,dcurves,gtsummary,dplyr,tidyr,riskRegression,rms, Hmisc, epiR)
library(flextable); library(gtsummary); library(tidyverse); library(officer); library(splines)
#remotes::install_github("DylanRJCollins/whoishRisk", force = TRUE) 
#remotes::install_github("boyercb/globorisk", force = TRUE) 

#### 1. Dataset management####
setwd("~/Mi unidad (obello@facmed.unam.mx)/Mexico City Cohort Study/")

#Encuesta basal MCPS
mcps_basal= read.csv("Data/2021-004 MCPS BASELINE.csv")
#Mortalidad 
mcps_mort = read.csv("Proyectos/CVD risk scores/2022-012 MCPS MORTALITY.csv")
#Laboratorio
mcps_nmr = read.csv("Data/2022-012_OmarBelloChavolla_NMR_Second_Release-Corrected/2022-012 MCPS BASE_NMR_DATA_RECALIB-corrected.csv")
#Resurvey
mcps_resurvey = read.csv("Data/2022-012 MCPS RESURVEY.csv")

#Unión de todas las bases de datos
mcps_unidos=mcps_basal %>% 
  full_join(mcps_mort, by= "PATID") %>%  
  full_join(mcps_resurvey, by = "PATID") %>%  
  full_join(mcps_nmr, by = "PATID") #Union de mcps basal, resurvey, nmr y mortalidad

mcps_unidos$YEAR_RECRUITED2<-mcps_unidos$YEAR_RECRUITED
mcps_unidos$YEAR_RECRUITED2[mcps_unidos$YEAR_RECRUITED<2000]<-2000   

#### 2. Creación de variables  ####
mcps <- mcps_unidos %>%
  filter(BASE_HEARTATTACK == 0 & BASE_ANGINA == 0 & BASE_STROKE == 0) %>% 
  mutate(smoke = case_when(SMOKEGP %in% c(3, 4, 5) ~ 1,
                           SMOKEGP %in% c(1, 2) ~ 0,
                           .default = NA),
         cvd_fatal = if_else(D001 == 1 | D008 == 1, 1, 0), #Desenlaces Globorisk
         mi_fatal = if_else(D001 == 1, 1, 0), #Desenlaces WHO MI
         str_fatal = if_else(D008 == 1, 1, 0), #Desenlaces WHO Stroke
         death = case_when(STATUS == "A" ~ 0,
                           STATUS == "D" ~ 1,
                           STATUS == "U" ~ NA)) %>% 
  mutate(anihtatx = ifelse(((DRUG_A1==1)|(DRUG_A2==1)|(DRUG_A3==1)|(DRUG_A4==1)|(DRUG_A5==1)|(DRUG_A6==1)|(DRUG_A7==1)|(DRUG_A8==1)|(DRUG_A9==1)|(DRUG_A10==1)|(DRUG_A11==1)),1,0)) %>%  
  mutate(statin = ifelse((DRUG_E1==1),1,0)) %>%  
  mutate(SBPpromediada= ifelse(is.na(SBP1), (ifelse(is.na(SBP2),SBP3, ((SBP2+SBP3)/2))),(ifelse(is.na(SBP2),(ifelse(is.na(SBP3), SBP1, ((SBP1+SBP3)/2))),(ifelse(is.na(SBP3), ((SBP1+SBP2)/2), ((SBP1+SBP2+SBP3)/3))))))) %>%
  mutate(diabeticosnodx=ifelse(((BASE_DIABETES ==0)&((DRUG_D1==1)|(DRUG_D2==1)|(DRUG_D3==1)|(DRUG_D4==1)|(BASE_HBA1C>= 6.5)|(Glucose>=11.1))),1,0)) %>% 
  mutate(diabeticostotales=ifelse((diabeticosnodx==1|BASE_DIABETES==1),1,0)) %>%
  mutate(FEMALE = ifelse(MALE ==1,0,1)) %>% 
  mutate(imc= (WEIGHT)/((HEIGHT/100)^2)) %>% 
  select(PATID, PERSON_YEARS, YEAR_RECRUITED, YEAR_RECRUITED2, death, MALE, FEMALE, AGE, Total_C, HDL_C, 
         SBPpromediada, HEIGHT, WEIGHT, imc, diabeticostotales, BASE_DIABETES, smoke, D001, D008, statin,
         EDU_LEVEL, COYOACAN, BASE_HEARTATTACK, BASE_HYPERTENSION, BASE_HBA1C, anihtatx, cvd_fatal, mi_fatal, str_fatal) %>% 
  drop_na() %>% 
  filter(AGE <= 80 & AGE >= 40) %>%
  filter(!((SBPpromediada > 250) | (SBPpromediada < 70))) %>% 
  filter(!((Total_C >10) | (Total_C<1.75))) %>%
  filter(!((imc > 80) | (imc < 10)))

mcps_unidos$missing<- ifelse(mcps_unidos$PATID %in% mcps$PATID,0,1)

#General variables and CVD fatal events at 10-years of follow-up
mcps_unidos %>% 
  mutate(smoke = case_when(SMOKEGP %in% c(3, 4, 5) ~ 1,
                           SMOKEGP %in% c(1, 2) ~ 0,
                           .default = NA),
         cvd_fatal = if_else(D001 == 1 | D008 == 1, 1, 0), #Desenlaces Globorisk
         mi_fatal = if_else(D001 == 1, 1, 0), #Desenlaces WHO MI
         str_fatal = if_else(D008 == 1, 1, 0), #Desenlaces WHO Stroke
         death = case_when(STATUS == "A" ~ 0,
                           STATUS == "D" ~ 1,
                           STATUS == "U" ~ NA)) %>% 
  mutate(anihtatx = ifelse(((DRUG_A1==1)|(DRUG_A2==1)|(DRUG_A3==1)|(DRUG_A4==1)|(DRUG_A5==1)|(DRUG_A6==1)|(DRUG_A7==1)|(DRUG_A8==1)|(DRUG_A9==1)|(DRUG_A10==1)|(DRUG_A11==1)),1,0)) %>%  
  mutate(statin = ifelse((DRUG_E1==1),1,0)) %>%  
  mutate(SBPpromediada= ifelse(is.na(SBP1), (ifelse(is.na(SBP2),SBP3, ((SBP2+SBP3)/2))),(ifelse(is.na(SBP2),(ifelse(is.na(SBP3), SBP1, ((SBP1+SBP3)/2))),(ifelse(is.na(SBP3), ((SBP1+SBP2)/2), ((SBP1+SBP2+SBP3)/3))))))) %>%
  mutate(diabeticosnodx=ifelse(((BASE_DIABETES ==0)&((DRUG_D1==1)|(DRUG_D2==1)|(DRUG_D3==1)|(DRUG_D4==1)|(BASE_HBA1C>= 6.5)|(Glucose>=11.1))),1,0)) %>% 
  mutate(diabeticostotales=ifelse((diabeticosnodx==1|BASE_DIABETES==1),1,0)) %>%
  mutate(FEMALE = ifelse(MALE ==1,0,1)) %>% 
  mutate(imc= (WEIGHT)/((HEIGHT/100)^2)) %>%
  select(AGE, FEMALE, missing,EDU_LEVEL, COYOACAN, smoke, BASE_DIABETES, BASE_HYPERTENSION,anihtatx,
         statin,imc, SBPpromediada, BASE_HBA1C, Total_C, HDL_C, cvd_fatal)  %>% 
  tbl_summary(by = missing,
              statistic = list(cvd_fatal ~ "{n}")) %>% 
  add_overall() %>%
  as_gt() %>% 
  gt::gtsave(filename = "Proyectos/CVD risk scores/tabla_1_characteristics_missing.docx")


#### 3. Predictores lineales ####
mcps_lp <- mcps %>%
  mutate(age = AGE,               
         bmi = imc,                          
         sbp = SBPpromediada,                
         tcol_mmol = Total_C,                      
         hdl_mmol = HDL_C,                        
         tcol_mg  = Total_C * 38.67,              
         hdl_mg = HDL_C  * 38.67,               
         diab = diabeticostotales,            
         male = MALE,
         statin = statin,
         bp_med = anihtatx,                     
         sbp_t  = if_else(bp_med == 1, sbp, 1), 
         sbp_no_t = if_else(bp_med == 0, sbp, 1),
         sbp10  = sbp / 10,
         bmi5 = bmi / 5,
         sbp20  = (sbp - 120) / 20,
         age_c = age - 60,
         sbp_c = sbp - 120,
         tcol_c  = tcol_mmol - 6,
         bmi_c = bmi - 25,
         age_score = (age - 60) / 5,
         sbp_score = (sbp - 120) / 20,
         tcol_score = tcol_mmol - 6,
         hdl_score = (hdl_mmol - 1.3) / 0.5,
         diab_diag = BASE_DIABETES)
  
####    3.1 Globorisk ####
# Globorisk laboratory-based (fatal)
mcps_lp <- mcps_lp %>% 
  mutate(lp_gr_fatal = if_else(male == 1,
                               0.3412*sbp10 + 0.5776*tcol_mmol + 1.4557*diab + 1.7657*smoke
                               - 0.0024*sbp10*age - 0.0063*tcol_mmol*age -0.0101*diab*age - 0.0174*smoke*age,
                               
                               0.3412*sbp10 + 0.5776*tcol_mmol + 1.4557*diab + 1.7657*smoke
                               - 0.0024*sbp10*age - 0.0063*tcol_mmol*age -0.0101*diab*age - 0.0174*smoke*age
                               + 0.4430*diab + 0.2649*smoke),

# Globorisk laboratory-based (fatal and non-fatal)
         lp_gr_lab = if_else(male == 1,
                             0.3070*sbp10 + 0.6149*tcol_mmol + 1.4753*diab + 1.8467*smoke
                             - 0.0022*sbp10*age - 0.0069*tcol_mmol*age -0.0132*diab*age - 0.0221*smoke*age,
                             
                             0.3070*sbp10 + 0.6149*tcol_mmol + 1.4753*diab + 1.8467*smoke
                             - 0.0022*sbp10*age - 0.0069*tcol_mmol*age -0.0132*diab*age - 0.0221*smoke*age
                             + 0.4050*diab + 0.3254*smoke),

# Globorisk office-based (fatal and non-fatal)
         lp_gr_off = if_else(male == 1,
                              0.3037*sbp10 + 0.3245*bmi5 + 1.7951*smoke
                              - 0.0021*sbp10*age - 0.0030*bmi5*age - 0.0215*smoke*age,
                              
                              0.3037*sbp10 + 0.3245*bmi5 + 1.7951*smoke
                              - 0.0021*sbp10*age - 0.0030*bmi5*age - 0.0215*smoke*age
                              + 0.3528*smoke))

####    3.2 Globorisk-LAC ####
# Globorisk-LAC laboratory-based (fatal and non-fatal)
mcps_lp <- mcps_lp %>% 
  mutate(lp_lac_lab = if_else(male == 1,
                              0.4189*sbp10 + 0.1203*tcol_mmol + 0.6691*diab + 0.3268*smoke
                              - 0.0034*sbp10*age,
                              
                              0.4189*sbp10 + 0.1203*tcol_mmol + 0.6691*diab + 0.3268*smoke
                              - 0.0034*sbp10*age
                              + 0.1024*diab + 0.1469*smoke),

# Globorisk-LAC office-based (fatal and non-fatal)
         lp_lac_off = if_else(male == 1,
                              0.4377*sbp10 + 0.0495*bmi5 + 0.3083*smoke
                              - 0.0035*sbp10*age,
                              
                              0.4377*sbp10 + 0.0495*bmi5 + 0.3083*smoke
                              - 0.0035*sbp10*age
                              + 0.1843*smoke + 0.0069*sbp10))

####    3.3 Framingham ####
# Framingham laboratory-based
mcps_lp <- mcps_lp %>% 
  mutate(lp_fram_lab = if_else(male == 1,
                               3.06117*log(age) + 1.12370*log(tcol_mg) -0.93263*log(hdl_mg)
                               + 1.93303*log(sbp_no_t) + 1.99881*log(sbp_t) + 0.65451*smoke + 0.57367*diab,
                              
                               2.32888*log(age) + 1.20904*log(tcol_mg) -0.70833*log(hdl_mg)
                               + 2.76157*log(sbp_no_t) + 2.82263*log(sbp_t) + 0.52873*smoke + 0.69154*diab),

# Framingham office-based                  
         lp_fram_off = if_else(male == 1,
                               3.11296*log(age) + 0.79277*log(bmi) + 1.85508*log(sbp_no_t)
                               + 1.92672*log(sbp_t) + 0.70953*smoke + 0.53160*diab,
                               
                               2.72107*log(age) + 0.51125*log(bmi) + 2.81291*log(sbp_no_t)
                               + 2.88267*log(sbp_t) + 0.61868*smoke + 0.77763*diab))

####    3.4 WHO ####
# WHO laboratory-based (MI or CHD)
mcps_lp <- mcps_lp %>% 
  mutate(lp_who_lab_mi = if_else(male == 1,
                                 0.0719227*age_c + 0.2284944*tcol_c + 0.0132183*sbp_c + 0.6410114*diab + 0.5638109*smoke
                                 - 0.0045806*tcol_c*age_c - 0.0001576*sbp_c*age_c - 0.0124966*diab*age_c - 0.0182545*smoke*age_c,
                                 
                                 0.1020713*age_c + 0.2050377*tcol_c + 0.015823*sbp_c + 1.070358*diab + 1.053223*smoke
                                 - 0.0051932*tcol_c*age_c - 0.0001378*sbp_c*age_c - 0.0234174*diab*age_c - 0.0332666*smoke*age_c), 

# WHO laboratory-based (Stroke)
         lp_who_lab_str = if_else(male == 1,
                                  0.0986578*age_c + 0.029526*tcol_c + 0.0222629*sbp_c + 0.6268712*diab + 0.4981217*smoke
                                  + 0.00142*tcol_c*age_c - 0.0004147*sbp_c*age_c - 0.026302*diab*age_c - 0.0150561*smoke*age_c,
                                  
                                  0.1056632*age_c + 0.0257782*tcol_c + 0.0206278*sbp_c + 0.8581998*diab + 0.7443627*smoke
                                  - 0.0021387*tcol_c*age_c - 0.0004897*sbp_c*age_c - 0.0209826*diab*age_c - 0.0200822*smoke*age_c))

# WHO office-based (MI or CHD)
mcps_lp <- mcps_lp %>% 
  mutate(lp_who_off_mi = if_else(male == 1,
                                 0.073593*age_c + 0.0337219*bmi_c + 0.0133937*sbp_c + 0.5954767*smoke
                                 - 0.0010432*bmi_c*age_c - 0.0001837*sbp_c*age_c - 0.0200831*smoke*age_c,
                                 
                                 0.1049418*age_c + 0.0257616*bmi_c + 0.016726*sbp_c + 1.093132*smoke
                                 - 0.0006537*bmi_c*age_c - 0.0001966*sbp_c*age_c - 0.0343739*smoke*age_c),

# WHO office-based (Stroke)
         lp_who_off_str = if_else(male == 1,
                                  0.097674*age_c + 0.0159518*bmi_c + 0.0227294*sbp_c + 0.4999862*smoke
                                  - 0.0003516*bmi_c*age_c - 0.0004374*sbp_c*age_c - 0.0153895*smoke*age_c,
                                  
                                  0.1046105*age_c + 0.0036406*bmi_c + 0.0216741*sbp_c + 0.7399405*smoke
                                  - 0.0000129*bmi_c*age_c - 0.0005311*sbp_c*age_c - 0.0203997*smoke*age_c))

####    3.5 SCORE2 ####
# SCORE2
mcps_lp <- mcps_lp %>% 
  mutate(lp_score = if_else(male == 1,
                            0.3742*age_score + 0.6012*smoke + 0.2777*sbp_score + 0.1458*tcol_score - 0.2698*hdl_score
                            - 0.0755*smoke*age_score - 0.0255*sbp_score*age_score - 0.0281*tcol_score*age_score + 0.0426*hdl_score*age_score,
                            
                            0.4648*age_score + 0.7744*smoke + 0.3131*sbp_score + 0.1002*tcol_score - 0.2606*hdl_score
                            - 0.1088*smoke*age_score - 0.0277*sbp_score*age_score - 0.0226*tcol_score*age_score + 0.0613*hdl_score*age_score))

#### 4. Cálculo de riesgos ####
####    4.1 Globorisk ####
# Globorisk laboratory-based (fatal)
mcps_lp <- mcps_lp %>% 
  mutate(gr_risk_fat = globorisk(sex = male,
                                 age = age,
                                 sbp = sbp,
                                 tc = tcol_mmol,
                                 dm = diab,
                                 smk = smoke,
                                 iso = "MEX",
                                 year = YEAR_RECRUITED2,
                                 version = "fatal",
                                 type = "risk"),

# Globorisk laboratory-based (fatal and non-fatal)
         gr_risk_lab = globorisk(sex = male,
                                 age = age,
                                 sbp = sbp,
                                 tc = tcol_mmol,
                                 dm = diab,
                                 smk = smoke,
                                 iso = "MEX",
                                 year = YEAR_RECRUITED2,
                                 version = "lab",
                                 type = "risk"),

# Globorisk officed-based (fatal and non-fatal)
         gr_risk_off = globorisk(sex = male,
                                 age = age,
                                 sbp = sbp,
                                 smk = smoke,
                                 bmi = bmi,
                                 iso = "MEX",
                                 year = YEAR_RECRUITED2,
                                 version = "office",
                                 type = "risk"),

####    4.2 Globorisk-LAC ####
#Globorisk-LAC laboratory-based (fatal and non-fatal)
         gr_lac_lab = globorisk(sex = male,
                                age = age,
                                sbp = sbp,
                                tc = tcol_mmol,
                                dm = diab,
                                smk = smoke,
                                iso = "MEX",
                                year = YEAR_RECRUITED2,
                                version = "lab",
                                type= "risk",
                                updated_lac = TRUE),

#Globorisk-LAC officed-based (fatal and non-fatal)
         gr_lac_off = globorisk(sex = male,
                                age = age,
                                sbp = sbp,
                                bmi = bmi,
                                smk = smoke,
                                iso = "MEX",
                                year = YEAR_RECRUITED2,
                                version = "office",
                                type= "risk",
                                updated_lac = TRUE))

####    4.3 Framingham ####
# Framingham laboratory-based
mcps_lp <- mcps_lp %>% 
  mutate(fram_risk_lab = if_else(male == 1,
                                 1 - 0.88936^exp(lp_fram_lab - 23.9802),
                                 
                                 1 - 0.95012^exp(lp_fram_lab - 26.1931)),

# Framingham office-based
         fram_risk_off = if_else(male == 1,
                                 1 - 0.88431^exp(lp_fram_off - 23.9388),
                                 
                                 1 - 0.94833^exp(lp_fram_off - 26.0145)))

mcps_lp$fram_risk_lab <- pmin(pmax(mcps_lp$fram_risk_lab, 1e-8), 1-1e-8)

####    4.4 WHO ####
# WHO laboratory-based (MI or CHD)
mcps_lp <- mcps_lp %>% 
  mutate(who_risk_mi_lab = if_else(male == 1,
                                   1 - 0.954^exp(lp_who_lab_mi),
                                   
                                   1 - 0.989^exp(lp_who_lab_mi)),

# WHO laboratory-based (Stroke)
         who_risk_str_lab = if_else(male == 1,
                                    1 - 0.985^exp(lp_who_lab_str),
                                   
                                    1 - 0.989^exp(lp_who_lab_str)),

# WHO office-based (MI or CHD)
         who_risk_mi_off = if_else(male == 1,
                                   1 - 0.954^exp(lp_who_off_mi),
                                   
                                   1 - 0.989^exp(lp_who_off_mi)),

# WHO office-based (Stroke)
         who_risk_str_off = if_else(male == 1,
                                    1 - 0.985^exp(lp_who_off_str),
                                   
                                    1 - 0.989^exp(lp_who_off_str)))

####    4.5 SCORE2 ####
mcps_lp <- mcps_lp %>% 
  mutate(score_risk_uncabil = if_else(male == 1,
                                      1 - 0.9605^exp(lp_score),
                                      
                                      1 - 0.9776^exp(lp_score)),

         #Calibration according to high risk region scaling factors
         score_risk = if_else(male == 1,
                              1-exp(-exp(0.3207 + 0.9360 * log(-log(1 - score_risk_uncabil)))),
                              
                              1-exp(-exp(0.5710 + 0.9369 * log(-log(1 - score_risk_uncabil))))))

#### 5. Cox models ####
#10-year administrative censoring
#CVD fatal outcomes
mcpx_pre_cox <- survSplit(Surv(PERSON_YEARS, cvd_fatal) ~ ., data = mcps_lp, end = "tstop", cut = c(10), episode = "cut")
mcps_cox <- subset(mcpx_pre_cox, cut == 1)

#MI fatal outcomes
mcpx_pre_mi <- survSplit(Surv(PERSON_YEARS, mi_fatal) ~ ., data = mcps_lp, end = "tstop", cut = c(10), episode = "cut")
mcps_cox_mi <- subset(mcpx_pre_mi, cut == 1)

#Stroke fatal outcomes
mcpx_pre_str <- survSplit(Surv(PERSON_YEARS, str_fatal) ~ ., data = mcps_lp, end = "tstop", cut = c(10), episode = "cut")
mcps_cox_str <- subset(mcpx_pre_str, cut == 1)

####    5.1 Globorisk ####
cox_gr_fatal <- coxph(Surv(tstop, cvd_fatal) ~ log(-log(1-gr_risk_fat)), x = TRUE, data = mcps_cox)
cox_gr_lab <- coxph(Surv(tstop, cvd_fatal) ~ log(-log(1-gr_risk_lab)), x = TRUE, data = mcps_cox)
cox_gr_off <- coxph(Surv(tstop, cvd_fatal) ~ log(-log(1-gr_risk_off)), x = TRUE, data = mcps_cox)
cox_lac_lab <- coxph(Surv(tstop, cvd_fatal) ~ log(-log(1-gr_lac_lab)), x = TRUE, data = mcps_cox)
cox_lac_off <- coxph(Surv(tstop, cvd_fatal) ~ log(-log(1-gr_lac_off)), x = TRUE, data = mcps_cox)

####    5.2 Framingham ####
cox_fram_lab <- coxph(Surv(tstop, cvd_fatal) ~ log(-log(1 - fram_risk_lab)), x = TRUE, data = mcps_cox)
cox_fram_off <- coxph(Surv(tstop, cvd_fatal) ~ log(-log(1 - fram_risk_off)), x = TRUE, data = mcps_cox)

####    5.3 WHO ####
cox_who_lab_mi <- coxph(Surv(tstop, mi_fatal) ~ log(-log(1-who_risk_mi_lab)), x = TRUE, data = mcps_cox_mi)
cox_who_lab_str <- coxph(Surv(tstop, str_fatal) ~ log(-log(1-who_risk_str_lab)), x = TRUE, data = mcps_cox_str)
cox_who_off_mi <- coxph(Surv(tstop, mi_fatal) ~ log(-log(1-who_risk_mi_off)), x = TRUE, data = mcps_cox_mi)
cox_who_off_str <- coxph(Surv(tstop, str_fatal) ~ log(-log(1-who_risk_str_off)), x = TRUE, data = mcps_cox_str)

####    5.4 SCORE2 ####
cox_score <- coxph(Surv(tstop, cvd_fatal) ~ log(-log(1-score_risk)), x = TRUE, data = mcps_cox, subset = (BASE_DIABETES != 1))

####    5.5 Modelos por sexo ####
vars_cvd <- list("gr_risk_fat", "gr_risk_lab", "gr_risk_off", "gr_lac_lab", 
                 "gr_lac_off", "fram_risk_lab", "fram_risk_off")
vars_mi <- list("who_risk_mi_lab", "who_risk_mi_off") 
vars_str <- list("who_risk_str_lab", "who_risk_str_off")
vars_score <- list("score_risk")

#CVD outcomes
models_cvd_men <- vars_cvd %>% 
  map(function(x) {
    formula <- as.formula(paste0("Surv(tstop, cvd_fatal) ~ log(-log(1-", x, "))"))
    model_men <- coxph(formula, x = TRUE, data = mcps_cox, subset = (MALE == 1))
  })

models_cvd_women <- vars_cvd %>% 
  map(function(x) {
    formula <- as.formula(paste0("Surv(tstop, cvd_fatal) ~ log(-log(1-", x, "))"))
    model_women <- coxph(formula, x = TRUE, data = mcps_cox, subset = (MALE == 0))
  })

#MI
models_mi_men <- vars_mi %>% 
  map(function(x) {
    formula <- as.formula(paste0("Surv(tstop, mi_fatal) ~ log(-log(1-", x, "))"))
    model_men <- coxph(formula, x = TRUE, data = mcps_cox_mi, subset = (MALE == 1))
  })

models_mi_women <- vars_mi %>% 
  map(function(x) {
    formula <- as.formula(paste0("Surv(tstop, mi_fatal) ~ log(-log(1-", x, "))"))
    model_women <- coxph(formula, x = TRUE, data = mcps_cox_mi, subset = (MALE == 0))
  })

#Stroke
models_str_men <- vars_str %>% 
  map(function(x) {
    formula <- as.formula(paste0("Surv(tstop, str_fatal) ~ log(-log(1-", x, "))"))
    model_men <- coxph(formula, x = TRUE, data = mcps_cox_str, subset = (MALE == 1))
  })

models_str_women <- vars_str %>% 
  map(function(x) {
    formula <- as.formula(paste0("Surv(tstop, str_fatal) ~ log(-log(1-", x, "))"))
    model_women <- coxph(formula, x = TRUE, data = mcps_cox_str, subset = (MALE == 0))
  })

#SCORE2
model_men <- coxph(Surv(tstop, cvd_fatal) ~ log(-log(1-score_risk)), x = TRUE, data = mcps_cox, subset = (BASE_DIABETES != 1 & MALE == 1))
model_women <- coxph(Surv(tstop, cvd_fatal) ~ log(-log(1-score_risk)), x = TRUE, data = mcps_cox, subset = (BASE_DIABETES != 1 & MALE == 0))

#### 6. Discriminación ####
####    6.1.1 Time range (total) ####
models <- list("Globorisk fatal" = cox_gr_fatal, 
               "Globorisk laboratory-based" = cox_gr_lab,
               "Globorisk office-based" = cox_gr_off, 
               "Globorisk-LAC laboratory-based" = cox_lac_lab,
               "Globorisk-LAC office-based" = cox_lac_off,
               "Framingham laboratory-based" = cox_fram_lab,
               "Framingham officed-based" = cox_fram_off,
               "WHO MI laboratory-based" = cox_who_lab_mi,
               "WHO stroke laboratory-based" = cox_who_lab_str,
               "WHO MI office-based" = cox_who_off_mi,
               "WHO stroke office-based" = cox_who_off_str,
               "SCORE2" = cox_score)

c_stat <- map_dbl(models, ~ round(summary(.x)$concordance[1],3))
se <- map_dbl(models, ~ round(summary(.x)$concordance[2],3))
c_stat_total <- tibble("Model" = names(models),
                       "C-statistic" = c_stat,
                       "lower" = round((c_stat - 1.96*se), 3),
                       "upper" = round((c_stat + 1.96*se),3)) %>% 
  mutate("95% CI" = paste0("(", lower, "-", upper, ")")) %>% 
  select(-3, -4)

####    6.1.2 Time range (por sexo) ####
#CVD outcomes
c_stat_men <- map_dbl(models_cvd_men, ~ round(summary(.x)$concordance[1],3))
c_stat_women <- map_dbl(models_cvd_women, ~ round(summary(.x)$concordance[1],3))

se_men <- map_dbl(models_cvd_men, ~ round(summary(.x)$concordance[2],3))
se_women <- map_dbl(models_cvd_women, ~ round(summary(.x)$concordance[2],3))

c_stat_cvd_men <- tibble(model = c("gr_risk_fat", "gr_risk_lab", "gr_risk_off", "gr_lac_lab", 
                                   "gr_lac_off", "fram_risk_lab", "fram_risk_off"),
                         sex = rep(c("male"), each = 7, times = 1),
                         c_stat = c_stat_men,
                         se = se_men,
                         lower = round((c_stat - 1.96*se), 3),
                         upper = round((c_stat + 1.96*se),3)) %>% 
  mutate("95% CI" = paste0(c_stat, " (", lower, "-", upper, ")")) 

c_stat_cvd_women <- tibble(model = c("gr_risk_fat", "gr_risk_lab", "gr_risk_off", "gr_lac_lab", 
                                     "gr_lac_off", "fram_risk_lab", "fram_risk_off"),
                           sex = rep(c("female"), each = 7, times = 1),
                           c_stat = c_stat_women,
                           se = se_women,
                           lower = round((c_stat - 1.96*se), 3),
                           upper = round((c_stat + 1.96*se),3)) %>% 
  mutate("95% CI" = paste0(c_stat, " (", lower, "-", upper, ")")) 

#MI
c_stat_men <- map_dbl(models_mi_men, ~ round(summary(.x)$concordance[1],3))
c_stat_women <- map_dbl(models_mi_women, ~ round(summary(.x)$concordance[1],3))

se_men <- map_dbl(models_mi_men, ~ round(summary(.x)$concordance[2],3))
se_women <- map_dbl(models_mi_women, ~ round(summary(.x)$concordance[2],3))

c_stat_mi_men <- tibble(model = c("who_risk_mi_lab", "who_risk_mi_off"),
                        sex = rep(c("male"), each = 2, times = 1),
                        c_stat = c_stat_men,
                        se = se_men,
                        lower = round((c_stat - 1.96*se), 3),
                        upper = round((c_stat + 1.96*se),3)) %>% 
  mutate("95% CI" = paste0(c_stat, " (", lower, "-", upper, ")")) 

c_stat_mi_women <- tibble(model = c("who_risk_mi_lab", "who_risk_mi_off"),
                          sex = rep(c("female"), each = 2, times = 1),
                          c_stat = c_stat_women,
                          se = se_women,
                          lower = round((c_stat - 1.96*se), 3),
                          upper = round((c_stat + 1.96*se),3)) %>% 
  mutate("95% CI" = paste0(c_stat, " (", lower, "-", upper, ")")) 

#Stroke
c_stat_men <- map_dbl(models_str_men, ~ round(summary(.x)$concordance[1],3))
c_stat_women <- map_dbl(models_str_women, ~ round(summary(.x)$concordance[1],3))

se_men <- map_dbl(models_str_men, ~ round(summary(.x)$concordance[2],3))
se_women <- map_dbl(models_str_women, ~ round(summary(.x)$concordance[2],3))

c_stat_str_men <- tibble(model = c("who_risk_str_lab", "who_risk_str_off"),
                         sex = rep(c("male"), each = 2, times = 1),
                         c_stat = c_stat_men,
                         se = se_men,
                         lower = round((c_stat - 1.96*se), 3),
                         upper = round((c_stat + 1.96*se),3)) %>% 
  mutate("95% CI" = paste0(c_stat, " (", lower, "-", upper, ")")) 

c_stat_str_women <- tibble(model = c("who_risk_str_lab", "who_risk_str_off"),
                           sex = rep(c("female"), each = 2, times = 1),
                           c_stat = c_stat_women,
                           se = se_women,
                           lower = round((c_stat - 1.96*se), 3),
                           upper = round((c_stat + 1.96*se),3)) %>% 
  mutate("95% CI" = paste0(c_stat, " (", lower, "-", upper, ")")) 

#No diabetes
c_stat_score_men <- tibble(model = c("score_risk"),
                           sex = "male",
                           c_stat = round(summary(model_men)$concordance[1],3),
                           se = round(summary(model_men)$concordance[2],3),
                           lower = round((c_stat - 1.96*se), 3),
                           upper = round((c_stat + 1.96*se),3)) %>% 
  mutate("95% CI" = paste0(c_stat, " (", lower, "-", upper, ")")) 

c_stat_score_women <- tibble(model = c("score_risk"),
                             sex = "female",
                             c_stat = round(summary(model_women)$concordance[1],3),
                             se = round(summary(model_women)$concordance[2],3),
                             lower = round((c_stat - 1.96*se), 3),
                             upper = round((c_stat + 1.96*se),3)) %>% 
  mutate("95% CI" = paste0(c_stat, " (", lower, "-", upper, ")")) 

#Total
c_stat_total_men <- rbind(c_stat_cvd_men, c_stat_mi_men, c_stat_str_men, c_stat_score_men)
c_stat_total_women <- rbind(c_stat_cvd_women, c_stat_mi_women, c_stat_str_women, c_stat_score_women)

####    6.2.1 Fixed time ####
#Total
times_eval <- c(1,2,3,4,5,6,7,8,9,9.99)

roc_models = Score(models,
                   formula = Surv(tstop, cvd_fatal) ~ 1,
                   data = mcps_cox, 
                   times = times_eval, 
                   conf.int = TRUE, 
                   summary = "risks",
                   metrics = "auc", 
                   plots ="roc")

#Hombres
models_men <- list("Globorisk fatal" = models_cvd_men[[1]], 
                   "Globorisk laboratory-based" = models_cvd_men[[2]],
                   "Globorisk office-based" = models_cvd_men[[3]], 
                   "Globorisk-LAC laboratory-based" = models_cvd_men[[4]],
                   "Globorisk-LAC office-based" = models_cvd_men[[5]],
                   "Framingham laboratory-based" = models_cvd_men[[6]],
                   "Framingham officed-based" = models_cvd_men[[7]],
                   "WHO MI laboratory-based" = models_mi_men[[1]],
                   "WHO stroke laboratory-based" = models_str_men[[1]],
                   "WHO MI office-based" = models_mi_men[[2]],
                   "WHO stroke office-based" = models_str_men[[2]],
                   "SCORE2" = model_men)

mcps_cox_man <- mcps_cox %>% filter(MALE == 1)

roc_models_men = Score(models_men,
                       formula = Surv(tstop, cvd_fatal) ~ 1, #Aguas con desenlace
                       data = mcps_cox_man, 
                       times = times_eval, 
                       conf.int = TRUE, 
                       summary = "risks",
                       metrics = "auc", 
                       plots ="roc")

#Mujeres
models_women <- list("Globorisk fatal" = models_cvd_women[[1]], 
                     "Globorisk laboratory-based" = models_cvd_women[[2]],
                     "Globorisk office-based" = models_cvd_women[[3]], 
                     "Globorisk-LAC laboratory-based" = models_cvd_women[[4]],
                     "Globorisk-LAC office-based" = models_cvd_women[[5]],
                     "Framingham laboratory-based" = models_cvd_women[[6]],
                     "Framingham officed-based" = models_cvd_women[[7]],
                     "WHO MI laboratory-based" = models_mi_women[[1]],
                     "WHO stroke laboratory-based" = models_str_women[[1]],
                     "WHO MI office-based" = models_mi_women[[2]],
                     "WHO stroke office-based" = models_str_women[[2]],
                     "SCORE2" = model_women)

mcps_cox_woman <- mcps_cox %>% filter(MALE == 0)

roc_models_women = Score(models_women,
                       formula = Surv(tstop, cvd_fatal) ~ 1, #Aguas con desenlace
                       data = mcps_cox_woman, 
                       times = times_eval, 
                       conf.int = TRUE, 
                       summary = "risks",
                       metrics = "auc", 
                       plots ="roc")

#### 7. Calibración ####
####    7.1 Mean calibration ####
#CVD outcomes
obs_men <- summary(survfit(Surv(tstop, cvd_fatal) ~ 1,
                       data = mcps_cox, subset = (MALE == 1)),
               times = 10)

obs_women <- summary(survfit(Surv(tstop, cvd_fatal) ~ 1,
                             data = mcps_cox, subset = (MALE == 0)),
                   times = 10)

obs_rsk_men <- 1 - obs_men$surv
obs_rsk_women <- 1 - obs_women$surv

mean_calib_cvd <- mcps_cox %>% 
  select(MALE, gr_risk_fat, gr_risk_lab, gr_risk_off, gr_lac_lab, 
         gr_lac_off, fram_risk_lab, fram_risk_off, score_risk) %>% 
  group_by(MALE) %>% 
  summarise(across(contains(c("risk", "lac")), mean)) %>% 
  mutate(obs_rsk = c(obs_rsk_women, obs_rsk_men)) %>% 
  pivot_longer(cols = contains(c("risk", "lac")), values_to = "pred_rsk") %>% 
  mutate(mean_cal = obs_rsk / pred_rsk,
         lower = case_when(MALE == 0 ~ mean_cal * exp(-qnorm(1 - 0.05 / 2) * sqrt(1 / obs_women$n.event)),
                           MALE == 1 ~ mean_cal * exp(-qnorm(1 - 0.05 / 2) * sqrt(1 / obs_men$n.event))),
         upper = case_when(MALE == 0 ~ mean_cal * exp(+qnorm(1 - 0.05 / 2) * sqrt(1 / obs_women$n.event)),
                           MALE == 1 ~ mean_cal * exp(+qnorm(1 - 0.05 / 2) * sqrt(1 / obs_men$n.event))),
         alpha = log(mean_cal))

#MI outcomes
obs_men <- summary(survfit(Surv(tstop, mi_fatal) ~ 1,
                           data = mcps_cox_mi, subset = (MALE == 1)),
                   times = 10)

obs_women <- summary(survfit(Surv(tstop, mi_fatal) ~ 1,
                             data = mcps_cox_mi, subset = (MALE == 0)),
                     times = 10)

obs_rsk_men <- 1 - obs_men$surv
obs_rsk_women <- 1 - obs_women$surv

mean_calib_mi <- mcps_cox %>% 
  select(MALE, who_risk_mi_lab, who_risk_mi_off) %>% 
  group_by(MALE) %>% 
  summarise(across(contains(c("risk")), mean)) %>% 
  mutate(obs_rsk = c(obs_rsk_women, obs_rsk_men)) %>% 
  pivot_longer(cols = contains(c("risk")), values_to = "pred_rsk") %>% 
  mutate(mean_cal = obs_rsk / pred_rsk,
         lower = case_when(MALE == 0 ~ mean_cal * exp(-qnorm(1 - 0.05 / 2) * sqrt(1 / obs_women$n.event)),
                           MALE == 1 ~ mean_cal * exp(-qnorm(1 - 0.05 / 2) * sqrt(1 / obs_men$n.event))),
         upper = case_when(MALE == 0 ~ mean_cal * exp(+qnorm(1 - 0.05 / 2) * sqrt(1 / obs_women$n.event)),
                           MALE == 1 ~ mean_cal * exp(+qnorm(1 - 0.05 / 2) * sqrt(1 / obs_men$n.event))),
         alpha = log(mean_cal))

#Stroke outcomes
obs_men <- summary(survfit(Surv(tstop, str_fatal) ~ 1,
                           data = mcps_cox_str, subset = (MALE == 1)),
                   times = 10)

obs_women <- summary(survfit(Surv(tstop, str_fatal) ~ 1,
                             data = mcps_cox_str, subset = (MALE == 0)),
                     times = 10)

obs_rsk_men <- 1 - obs_men$surv
obs_rsk_women <- 1 - obs_women$surv

mean_calib_str <- mcps_cox %>% 
  select(MALE, who_risk_str_lab, who_risk_str_off) %>% 
  group_by(MALE) %>% 
  summarise(across(contains(c("risk")), mean)) %>% 
  mutate(obs_rsk = c(obs_rsk_women, obs_rsk_men)) %>% 
  pivot_longer(cols = contains(c("risk")), values_to = "pred_rsk") %>% 
  mutate(mean_cal = obs_rsk / pred_rsk,
         lower = case_when(MALE == 0 ~ mean_cal * exp(-qnorm(1 - 0.05 / 2) * sqrt(1 / obs_women$n.event)),
                           MALE == 1 ~ mean_cal * exp(-qnorm(1 - 0.05 / 2) * sqrt(1 / obs_men$n.event))),
         upper = case_when(MALE == 0 ~ mean_cal * exp(+qnorm(1 - 0.05 / 2) * sqrt(1 / obs_women$n.event)),
                           MALE == 1 ~ mean_cal * exp(+qnorm(1 - 0.05 / 2) * sqrt(1 / obs_men$n.event))),
         alpha = log(mean_cal))

####    7.2 Weak calibration ####
#Total
slope_fun <- function(x) {
  df <- data.frame(coef = x$coef,
                   lower = x$coef - qnorm(1 - 0.05 / 2) * sqrt(x$var),
                   upper = x$coef + qnorm(1 - 0.05 / 2) * sqrt(x$var))
  df
}

slope_list <- lapply(models, slope_fun)
slope <- do.call(rbind, slope_list)
weak_calib <- slope %>% 
  rownames_to_column(var = "models") %>% 
  mutate(across(2:4, ~ round(.x, 4)),
         "95% CI" = paste0("(", lower, " - ", upper, ")")) %>% 
  select(-3, -4)

#Hombres
slope_list_men <- lapply(models_men, slope_fun)
slope_men <- do.call(rbind, slope_list_men)

#Women
slope_list_women <- lapply(models_women, slope_fun)
slope_women <- do.call(rbind, slope_list_women)

####    7.3 Moderate calibration ####
####        7.3.1 Data preparation ####
#log(-log(1 - risk))
#Total
mod_calib_cvd_df <- mcps_cox %>% 
  select(PATID, gr_risk_fat, gr_risk_lab, gr_risk_off, gr_lac_lab, 
         gr_lac_off, fram_risk_lab, fram_risk_off, score_risk, tstop, cvd_fatal) %>% 
  mutate(log_min = across(2:9, ~ log(-log(1 - .x)))) %>% 
  tidyr::unpack(log_min, names_sep = "_")

mod_calib_mi_df <- mcps_cox %>% 
  select(PATID, who_risk_mi_lab, who_risk_mi_off, tstop, mi_fatal) %>% 
  mutate(log_min = across(2:3, ~ log(-log(1 - .x)))) %>% 
  tidyr::unpack(log_min, names_sep = "_")

mod_calib_str_df <- mcps_cox %>% 
  select(PATID, who_risk_str_lab, who_risk_str_off, tstop, str_fatal) %>% 
  mutate(log_min = across(2:3, ~ log(-log(1 - .x)))) %>% 
  tidyr::unpack(log_min, names_sep = "_")

#By sex
#CVD
mod_calib_cvd_df_men <- mcps_cox %>% 
  select(PATID, MALE, gr_risk_fat, gr_risk_lab, gr_risk_off, gr_lac_lab, 
         gr_lac_off, fram_risk_lab, fram_risk_off, score_risk, tstop, cvd_fatal) %>% 
  mutate(log_min = across(c(gr_risk_fat, gr_risk_lab, gr_risk_off, gr_lac_lab, 
                            gr_lac_off, fram_risk_lab, fram_risk_off, score_risk), 
                          ~ log(-log(1 - .x)))) %>% 
  tidyr::unpack(log_min, names_sep = "_") %>% 
  filter(MALE == 1)

mod_calib_cvd_df_women <- mcps_cox %>% 
  select(PATID, MALE, gr_risk_fat, gr_risk_lab, gr_risk_off, gr_lac_lab, 
         gr_lac_off, fram_risk_lab, fram_risk_off, score_risk, tstop, cvd_fatal) %>% 
  mutate(log_min = across(c(gr_risk_fat, gr_risk_lab, gr_risk_off, gr_lac_lab, 
                            gr_lac_off, fram_risk_lab, fram_risk_off, score_risk),
                          ~ log(-log(1 - .x)))) %>% 
  tidyr::unpack(log_min, names_sep = "_") %>% 
  filter(MALE == 0)

#MI
mod_calib_mi_df_men <- mcps_cox %>% 
  select(PATID, MALE, who_risk_mi_lab, who_risk_mi_off, tstop, mi_fatal) %>% 
  mutate(log_min = across(c(who_risk_mi_lab, who_risk_mi_off), 
                          ~ log(-log(1 - .x)))) %>% 
  tidyr::unpack(log_min, names_sep = "_") %>% 
  filter(MALE == 1)

mod_calib_mi_df_women <- mcps_cox %>% 
  select(PATID, MALE, who_risk_mi_lab, who_risk_mi_off, tstop, mi_fatal) %>% 
  mutate(log_min = across(c(who_risk_mi_lab, who_risk_mi_off), 
                          ~ log(-log(1 - .x)))) %>% 
  tidyr::unpack(log_min, names_sep = "_") %>% 
  filter(MALE == 0)

#Stroke
mod_calib_str_df_men <- mcps_cox %>% 
  select(PATID, MALE, who_risk_str_lab, who_risk_str_off, tstop, str_fatal) %>% 
  mutate(log_min = across(c(who_risk_str_lab, who_risk_str_off), 
                          ~ log(-log(1 - .x)))) %>% 
  tidyr::unpack(log_min, names_sep = "_") %>% 
  filter(MALE == 1)

mod_calib_str_df_women <- mcps_cox %>% 
  select(PATID, MALE, who_risk_str_lab, who_risk_str_off, tstop, str_fatal) %>% 
  mutate(log_min = across(c(who_risk_str_lab, who_risk_str_off), 
                          ~ log(-log(1 - .x)))) %>% 
  tidyr::unpack(log_min, names_sep = "_") %>% 
  filter(MALE == 0)

#Data set split
#CVD outcomes
df1_cvd_men = mod_calib_cvd_df_men[1:10000,]
df2_cvd_men = mod_calib_cvd_df_men[10001:20000,]
df3_cvd_men = mod_calib_cvd_df_men[20001:36942,]

df1_cvd_women = mod_calib_cvd_df_women[1:10000,]
df2_cvd_women = mod_calib_cvd_df_women[10001:20000,]
df3_cvd_women = mod_calib_cvd_df_women[20001:30000,]
df4_cvd_women = mod_calib_cvd_df_women[30001:40000,]
df5_cvd_women = mod_calib_cvd_df_women[40001:50000,]
df6_cvd_women = mod_calib_cvd_df_women[50001:60000,]
df7_cvd_women = mod_calib_cvd_df_women[60001:75320,]


#MI outcomes
df1_mi_men = mod_calib_mi_df_men[1:10000,]
df2_mi_men = mod_calib_mi_df_men[10001:20000,]
df3_mi_men = mod_calib_mi_df_men[20001:36942,]

df1_mi_women = mod_calib_mi_df_women[1:10000,]
df2_mi_women = mod_calib_mi_df_women[10001:20000,]
df3_mi_women = mod_calib_mi_df_women[20001:30000,]
df4_mi_women = mod_calib_mi_df_women[30001:40000,]
df5_mi_women = mod_calib_mi_df_women[40001:50000,]
df6_mi_women = mod_calib_mi_df_women[50001:60000,]
df7_mi_women = mod_calib_mi_df_women[60001:75320,]

#Stroke outcomes
df1_str_men = mod_calib_str_df_men[1:10000,]
df2_str_men = mod_calib_str_df_men[10001:20000,]
df3_str_men = mod_calib_str_df_men[20001:36942,]

df1_str_women = mod_calib_str_df_women[1:10000,]
df2_str_women = mod_calib_str_df_women[10001:20000,]
df3_str_women = mod_calib_str_df_women[20001:30000,]
df4_str_women = mod_calib_str_df_women[30001:40000,]
df5_str_women = mod_calib_str_df_women[40001:50000,]
df6_str_women = mod_calib_str_df_women[50001:60000,]
df7_str_women = mod_calib_str_df_women[60001:75320,]

####        7.3.2 Model fitting #####
vars_cvd <- list("log_min_gr_risk_fat", "log_min_gr_risk_lab", "log_min_gr_risk_off",
                 "log_min_gr_lac_lab", "log_min_gr_lac_off", "log_min_fram_risk_lab", 
                 "log_min_fram_risk_off", "log_min_score_risk")
vars_mi <- list("log_min_who_risk_mi_lab", "log_min_who_risk_mi_off")
vars_str <- list("log_min_who_risk_str_lab", "log_min_who_risk_str_off")

dd <- datadist(mod_calib_cvd_df_men)
options(datadist="dd")

calib_models_cvd_men <- vars_cvd %>% 
  map(function(x) {
    formula <- as.formula(paste0("Surv(tstop, cvd_fatal) ~ rcs(", x, ",3)"))
    model <- cph(formula, x = TRUE, y = TRUE, surv = TRUE, data = mod_calib_cvd_df_men)
  })

dd <- datadist(mod_calib_cvd_df_women)
options(datadist="dd")

calib_models_cvd_women <- vars_cvd %>% 
  map(function(x) {
    formula <- as.formula(paste0("Surv(tstop, cvd_fatal) ~ rcs(", x, ",3)"))
    model <- cph(formula, x = TRUE, y = TRUE, surv = TRUE, data = mod_calib_cvd_df_women)
  })


dd <- datadist(mod_calib_mi_df_men)
options(datadist="dd")

calib_models_mi_men <- vars_mi %>% 
  map(function(x) {
    formula <- as.formula(paste0("Surv(tstop, mi_fatal) ~ rcs(", x, ",3)"))
    model <- cph(formula, x = TRUE, y = TRUE, surv = TRUE, data = mod_calib_mi_df_men)
  })

dd <- datadist(mod_calib_mi_df_women)
options(datadist="dd")

calib_models_mi_women <- vars_mi %>% 
  map(function(x) {
    formula <- as.formula(paste0("Surv(tstop, mi_fatal) ~ rcs(", x, ",3)"))
    model <- cph(formula, x = TRUE, y = TRUE, surv = TRUE, data = mod_calib_mi_df_women)
  })


dd <- datadist(mod_calib_str_df_men)
options(datadist="dd")

calib_models_str_men <- vars_str %>% 
  map(function(x) {
    formula <- as.formula(paste0("Surv(tstop, str_fatal) ~ rcs(", x, ",3)"))
    model <- cph(formula, x = TRUE, y = TRUE, surv = TRUE, data = mod_calib_str_df_men)
  })

dd <- datadist(mod_calib_str_df_women)
options(datadist="dd")

calib_models_str_women <- vars_str %>% 
  map(function(x) {
    formula <- as.formula(paste0("Surv(tstop, str_fatal) ~ rcs(", x, ",3)"))
    model <- cph(formula, x = TRUE, y = TRUE, surv = TRUE, data = mod_calib_str_df_women)
  })

####        7.3.3 Globorisk fatal (This section takes forever...) ####
observed1 <- survest(calib_models_cvd_men[[1]], times = 10, newdata = df1_cvd_men)
observed2 <- survest(calib_models_cvd_men[[1]], times = 10, newdata = df2_cvd_men)
observed3 <- survest(calib_models_cvd_men[[1]], times = 10, newdata = df3_cvd_men)

observed4 <- survest(calib_models_cvd_women[[1]], times = 10, newdata = df1_cvd_women)
observed5 <- survest(calib_models_cvd_women[[1]], times = 10, newdata = df2_cvd_women)
observed6 <- survest(calib_models_cvd_women[[1]], times = 10, newdata = df3_cvd_women)
observed7 <- survest(calib_models_cvd_women[[1]], times = 10, newdata = df4_cvd_women)
observed8 <- survest(calib_models_cvd_women[[1]], times = 10, newdata = df5_cvd_women)
observed9 <- survest(calib_models_cvd_women[[1]], times = 10, newdata = df6_cvd_women)
observed10 <- survest(calib_models_cvd_women[[1]], times = 10, newdata = df7_cvd_women)

obs_gr_fat_men <- data.frame(obs = 1 - c(observed1$surv, observed2$surv, observed3$surv),
                             upper = 1 - c(observed1$lower, observed2$lower, observed3$lower),
                             lower = 1 - c(observed1$upper, observed2$upper, observed3$upper),
                             pred = mod_calib_cvd_df_men$gr_risk_fat)

obs_gr_fat_women <- data.frame(obs = 1 - c(observed4$surv, observed5$surv, observed6$surv,
                                           observed7$surv, observed8$surv, observed9$surv, observed10$surv),
                               upper = 1 - c(observed4$lower, observed5$lower, observed6$lower,
                                             observed7$lower, observed8$lower, observed9$lower, observed10$lower),
                               lower = 1 - c(observed4$upper, observed5$upper, observed6$upper,
                                             observed7$upper, observed8$upper, observed9$upper, observed10$upper),
                               pred = mod_calib_cvd_df_women$gr_risk_fat)

obs_gr_fat_men <- obs_gr_fat_men[order(obs_gr_fat_men$pred), ]
obs_gr_fat_women <- obs_gr_fat_women[order(obs_gr_fat_women$pred), ]

####        7.3.4 Globorisk laboratory-based####
observed1 <- survest(calib_models_cvd_men[[2]], times = 10, newdata = df1_cvd_men)
observed2 <- survest(calib_models_cvd_men[[2]], times = 10, newdata = df2_cvd_men)
observed3 <- survest(calib_models_cvd_men[[2]], times = 10, newdata = df3_cvd_men)

observed4 <- survest(calib_models_cvd_women[[2]], times = 10, newdata = df1_cvd_women)
observed5 <- survest(calib_models_cvd_women[[2]], times = 10, newdata = df2_cvd_women)
observed6 <- survest(calib_models_cvd_women[[2]], times = 10, newdata = df3_cvd_women)
observed7 <- survest(calib_models_cvd_women[[2]], times = 10, newdata = df4_cvd_women)
observed8 <- survest(calib_models_cvd_women[[2]], times = 10, newdata = df5_cvd_women)
observed9 <- survest(calib_models_cvd_women[[2]], times = 10, newdata = df6_cvd_women)
observed10 <- survest(calib_models_cvd_women[[2]], times = 10, newdata = df7_cvd_women)

obs_gr_lab_men <- data.frame(obs = 1 - c(observed1$surv, observed2$surv, observed3$surv),
                             upper = 1 - c(observed1$lower, observed2$lower, observed3$lower),
                             lower = 1 - c(observed1$upper, observed2$upper, observed3$upper),
                             pred = mod_calib_cvd_df_men$gr_risk_lab)

obs_gr_lab_women <- data.frame(obs = 1 - c(observed4$surv, observed5$surv, observed6$surv,
                                           observed7$surv, observed8$surv, observed9$surv, observed10$surv),
                               upper = 1 - c(observed4$lower, observed5$lower, observed6$lower,
                                             observed7$lower, observed8$lower, observed9$lower, observed10$lower),
                               lower = 1 - c(observed4$upper, observed5$upper, observed6$upper,
                                             observed7$upper, observed8$upper, observed9$upper, observed10$upper),
                               pred = mod_calib_cvd_df_women$gr_risk_lab)

obs_gr_lab_men <- obs_gr_lab_men[order(obs_gr_lab_men$pred), ]
obs_gr_lab_women <- obs_gr_lab_women[order(obs_gr_lab_women$pred), ]

####        7.3.5 Globorisk office-based####
observed1 <- survest(calib_models_cvd_men[[3]], times = 10, newdata = df1_cvd_men)
observed2 <- survest(calib_models_cvd_men[[3]], times = 10, newdata = df2_cvd_men)
observed3 <- survest(calib_models_cvd_men[[3]], times = 10, newdata = df3_cvd_men)

observed4 <- survest(calib_models_cvd_women[[3]], times = 10, newdata = df1_cvd_women)
observed5 <- survest(calib_models_cvd_women[[3]], times = 10, newdata = df2_cvd_women)
observed6 <- survest(calib_models_cvd_women[[3]], times = 10, newdata = df3_cvd_women)
observed7 <- survest(calib_models_cvd_women[[3]], times = 10, newdata = df4_cvd_women)
observed8 <- survest(calib_models_cvd_women[[3]], times = 10, newdata = df5_cvd_women)
observed9 <- survest(calib_models_cvd_women[[3]], times = 10, newdata = df6_cvd_women)
observed10 <- survest(calib_models_cvd_women[[3]], times = 10, newdata = df7_cvd_women)

obs_gr_off_men <- data.frame(obs = 1 - c(observed1$surv, observed2$surv, observed3$surv),
                             upper = 1 - c(observed1$lower, observed2$lower, observed3$lower),
                             lower = 1 - c(observed1$upper, observed2$upper, observed3$upper),
                             pred = mod_calib_cvd_df_men$gr_risk_off)

obs_gr_off_women <- data.frame(obs = 1 - c(observed4$surv, observed5$surv, observed6$surv,
                                           observed7$surv, observed8$surv, observed9$surv, observed10$surv),
                               upper = 1 - c(observed4$lower, observed5$lower, observed6$lower,
                                             observed7$lower, observed8$lower, observed9$lower, observed10$lower),
                               lower = 1 - c(observed4$upper, observed5$upper, observed6$upper,
                                             observed7$upper, observed8$upper, observed9$upper, observed10$upper),
                               pred = mod_calib_cvd_df_women$gr_risk_off)

obs_gr_off_men <- obs_gr_off_men[order(obs_gr_off_men$pred), ]
obs_gr_off_women <- obs_gr_off_women[order(obs_gr_off_women$pred), ]

####        7.3.6 Globorisk-LAC laboratory-based####
observed1 <- survest(calib_models_cvd_men[[4]], times = 10, newdata = df1_cvd_men)
observed2 <- survest(calib_models_cvd_men[[4]], times = 10, newdata = df2_cvd_men)
observed3 <- survest(calib_models_cvd_men[[4]], times = 10, newdata = df3_cvd_men)

observed4 <- survest(calib_models_cvd_women[[4]], times = 10, newdata = df1_cvd_women)
observed5 <- survest(calib_models_cvd_women[[4]], times = 10, newdata = df2_cvd_women)
observed6 <- survest(calib_models_cvd_women[[4]], times = 10, newdata = df3_cvd_women)
observed7 <- survest(calib_models_cvd_women[[4]], times = 10, newdata = df4_cvd_women)
observed8 <- survest(calib_models_cvd_women[[4]], times = 10, newdata = df5_cvd_women)
observed9 <- survest(calib_models_cvd_women[[4]], times = 10, newdata = df6_cvd_women)
observed10 <- survest(calib_models_cvd_women[[4]], times = 10, newdata = df7_cvd_women)

obs_lac_lab_men <- data.frame(obs = 1 - c(observed1$surv, observed2$surv, observed3$surv),
                             upper = 1 - c(observed1$lower, observed2$lower, observed3$lower),
                             lower = 1 - c(observed1$upper, observed2$upper, observed3$upper),
                             pred = mod_calib_cvd_df_men$gr_lac_lab)

obs_lac_lab_women <- data.frame(obs = 1 - c(observed4$surv, observed5$surv, observed6$surv,
                                           observed7$surv, observed8$surv, observed9$surv, observed10$surv),
                               upper = 1 - c(observed4$lower, observed5$lower, observed6$lower,
                                             observed7$lower, observed8$lower, observed9$lower, observed10$lower),
                               lower = 1 - c(observed4$upper, observed5$upper, observed6$upper,
                                             observed7$upper, observed8$upper, observed9$upper, observed10$upper),
                               pred = mod_calib_cvd_df_women$gr_lac_lab)

obs_lac_lab_men <- obs_lac_lab_men[order(obs_lac_lab_men$pred), ]
obs_lac_lab_women <- obs_lac_lab_women[order(obs_lac_lab_women$pred), ]

####        7.3.7 Globorisk-LAC office-based####
observed1 <- survest(calib_models_cvd_men[[5]], times = 10, newdata = df1_cvd_men)
observed2 <- survest(calib_models_cvd_men[[5]], times = 10, newdata = df2_cvd_men)
observed3 <- survest(calib_models_cvd_men[[5]], times = 10, newdata = df3_cvd_men)

observed4 <- survest(calib_models_cvd_women[[5]], times = 10, newdata = df1_cvd_women)
observed5 <- survest(calib_models_cvd_women[[5]], times = 10, newdata = df2_cvd_women)
observed6 <- survest(calib_models_cvd_women[[5]], times = 10, newdata = df3_cvd_women)
observed7 <- survest(calib_models_cvd_women[[5]], times = 10, newdata = df4_cvd_women)
observed8 <- survest(calib_models_cvd_women[[5]], times = 10, newdata = df5_cvd_women)
observed9 <- survest(calib_models_cvd_women[[5]], times = 10, newdata = df6_cvd_women)
observed10 <- survest(calib_models_cvd_women[[5]], times = 10, newdata = df7_cvd_women)

obs_lac_off_men <- data.frame(obs = 1 - c(observed1$surv, observed2$surv, observed3$surv),
                              upper = 1 - c(observed1$lower, observed2$lower, observed3$lower),
                              lower = 1 - c(observed1$upper, observed2$upper, observed3$upper),
                              pred = mod_calib_cvd_df_men$gr_lac_off)

obs_lac_off_women <- data.frame(obs = 1 - c(observed4$surv, observed5$surv, observed6$surv,
                                            observed7$surv, observed8$surv, observed9$surv, observed10$surv),
                                upper = 1 - c(observed4$lower, observed5$lower, observed6$lower,
                                              observed7$lower, observed8$lower, observed9$lower, observed10$lower),
                                lower = 1 - c(observed4$upper, observed5$upper, observed6$upper,
                                              observed7$upper, observed8$upper, observed9$upper, observed10$upper),
                                pred = mod_calib_cvd_df_women$gr_lac_off)

obs_lac_off_men <- obs_lac_off_men[order(obs_lac_off_men$pred), ]
obs_lac_off_women <- obs_lac_off_women[order(obs_lac_off_women$pred), ]

####        7.3.8 Framingham laboratory-based####
observed1 <- survest(calib_models_cvd_men[[6]], times = 10, newdata = df1_cvd_men)
observed2 <- survest(calib_models_cvd_men[[6]], times = 10, newdata = df2_cvd_men)
observed3 <- survest(calib_models_cvd_men[[6]], times = 10, newdata = df3_cvd_men)

observed4 <- survest(calib_models_cvd_women[[6]], times = 10, newdata = df1_cvd_women)
observed5 <- survest(calib_models_cvd_women[[6]], times = 10, newdata = df2_cvd_women)
observed6 <- survest(calib_models_cvd_women[[6]], times = 10, newdata = df3_cvd_women)
observed7 <- survest(calib_models_cvd_women[[6]], times = 10, newdata = df4_cvd_women)
observed8 <- survest(calib_models_cvd_women[[6]], times = 10, newdata = df5_cvd_women)
observed9 <- survest(calib_models_cvd_women[[6]], times = 10, newdata = df6_cvd_women)
observed10 <- survest(calib_models_cvd_women[[6]], times = 10, newdata = df7_cvd_women)

obs_fram_lab_men <- data.frame(obs = 1 - c(observed1$surv, observed2$surv, observed3$surv),
                              upper = 1 - c(observed1$lower, observed2$lower, observed3$lower),
                              lower = 1 - c(observed1$upper, observed2$upper, observed3$upper),
                              pred = mod_calib_cvd_df_men$fram_risk_lab)

obs_fram_lab_women <- data.frame(obs = 1 - c(observed4$surv, observed5$surv, observed6$surv,
                                             observed7$surv, observed8$surv, observed9$surv, observed10$surv),
                                upper = 1 - c(observed4$lower, observed5$lower, observed6$lower,
                                              observed7$lower, observed8$lower, observed9$lower, observed10$lower),
                                lower = 1 - c(observed4$upper, observed5$upper, observed6$upper,
                                              observed7$upper, observed8$upper, observed9$upper, observed10$upper),
                                pred = mod_calib_cvd_df_women$fram_risk_lab)

obs_fram_lab_men <- obs_fram_lab_men[order(obs_fram_lab_men$pred), ]
obs_fram_lab_women <- obs_fram_lab_women[order(obs_fram_lab_women$pred), ]

####        7.3.9 Framingham office-based####
observed1 <- survest(calib_models_cvd_men[[7]], times = 10, newdata = df1_cvd_men)
observed2 <- survest(calib_models_cvd_men[[7]], times = 10, newdata = df2_cvd_men)
observed3 <- survest(calib_models_cvd_men[[7]], times = 10, newdata = df3_cvd_men)

observed4 <- survest(calib_models_cvd_women[[7]], times = 10, newdata = df1_cvd_women)
observed5 <- survest(calib_models_cvd_women[[7]], times = 10, newdata = df2_cvd_women)
observed6 <- survest(calib_models_cvd_women[[7]], times = 10, newdata = df3_cvd_women)
observed7 <- survest(calib_models_cvd_women[[7]], times = 10, newdata = df4_cvd_women)
observed8 <- survest(calib_models_cvd_women[[7]], times = 10, newdata = df5_cvd_women)
observed9 <- survest(calib_models_cvd_women[[7]], times = 10, newdata = df6_cvd_women)
observed10 <- survest(calib_models_cvd_women[[7]], times = 10, newdata = df7_cvd_women)

obs_fram_off_men <- data.frame(obs = 1 - c(observed1$surv, observed2$surv, observed3$surv),
                               upper = 1 - c(observed1$lower, observed2$lower, observed3$lower),
                               lower = 1 - c(observed1$upper, observed2$upper, observed3$upper),
                               pred = mod_calib_cvd_df_men$fram_risk_off)

obs_fram_off_women <- data.frame(obs = 1 - c(observed4$surv, observed5$surv, observed6$surv,
                                             observed7$surv, observed8$surv, observed9$surv, observed10$surv),
                                 upper = 1 - c(observed4$lower, observed5$lower, observed6$lower,
                                               observed7$lower, observed8$lower, observed9$lower, observed10$lower),
                                 lower = 1 - c(observed4$upper, observed5$upper, observed6$upper,
                                               observed7$upper, observed8$upper, observed9$upper, observed10$upper),
                                 pred = mod_calib_cvd_df_women$fram_risk_off)

obs_fram_off_men <- obs_fram_off_men[order(obs_fram_off_men$pred), ]
obs_fram_off_women <- obs_fram_off_women[order(obs_fram_off_women$pred), ]

####        7.3.10 SCORE2####
observed1 <- survest(calib_models_cvd_men[[8]], times = 10, newdata = df1_cvd_men)
observed2 <- survest(calib_models_cvd_men[[8]], times = 10, newdata = df2_cvd_men)
observed3 <- survest(calib_models_cvd_men[[8]], times = 10, newdata = df3_cvd_men)

observed4 <- survest(calib_models_cvd_women[[8]], times = 10, newdata = df1_cvd_women)
observed5 <- survest(calib_models_cvd_women[[8]], times = 10, newdata = df2_cvd_women)
observed6 <- survest(calib_models_cvd_women[[8]], times = 10, newdata = df3_cvd_women)
observed7 <- survest(calib_models_cvd_women[[8]], times = 10, newdata = df4_cvd_women)
observed8 <- survest(calib_models_cvd_women[[8]], times = 10, newdata = df5_cvd_women)
observed9 <- survest(calib_models_cvd_women[[8]], times = 10, newdata = df6_cvd_women)
observed10 <- survest(calib_models_cvd_women[[8]], times = 10, newdata = df7_cvd_women)

obs_score_men <- data.frame(obs = 1 - c(observed1$surv, observed2$surv, observed3$surv),
                               upper = 1 - c(observed1$lower, observed2$lower, observed3$lower),
                               lower = 1 - c(observed1$upper, observed2$upper, observed3$upper),
                               pred = mod_calib_cvd_df_men$score_risk)

obs_score_women <- data.frame(obs = 1 - c(observed4$surv, observed5$surv, observed6$surv,
                                          observed7$surv, observed8$surv, observed9$surv, observed10$surv),
                              upper = 1 - c(observed4$lower, observed5$lower, observed6$lower,
                                            observed7$lower, observed8$lower, observed9$lower, observed10$lower),
                              lower = 1 - c(observed4$upper, observed5$upper, observed6$upper,
                                            observed7$upper, observed8$upper, observed9$upper, observed10$upper),
                              pred = mod_calib_cvd_df_women$score_risk)

obs_score_men <- obs_score_men[order(obs_score_men$pred), ]
obs_score_women <- obs_score_women[order(obs_score_women$pred), ]

####        7.3.11 WHO MI laboratory-based####
observed1 <- survest(calib_models_mi_men[[1]], times = 10, newdata = df1_mi_men)
observed2 <- survest(calib_models_mi_men[[1]], times = 10, newdata = df2_mi_men)
observed3 <- survest(calib_models_mi_men[[1]], times = 10, newdata = df3_mi_men)

observed4 <- survest(calib_models_mi_women[[1]], times = 10, newdata = df1_mi_women)
observed5 <- survest(calib_models_mi_women[[1]], times = 10, newdata = df2_mi_women)
observed6 <- survest(calib_models_mi_women[[1]], times = 10, newdata = df3_mi_women)
observed7 <- survest(calib_models_mi_women[[1]], times = 10, newdata = df4_mi_women)
observed8 <- survest(calib_models_mi_women[[1]], times = 10, newdata = df5_mi_women)
observed9 <- survest(calib_models_mi_women[[1]], times = 10, newdata = df6_mi_women)
observed10 <- survest(calib_models_mi_women[[1]], times = 10, newdata = df7_mi_women)

obs_who_mi_lab_men <- data.frame(obs = 1 - c(observed1$surv, observed2$surv, observed3$surv),
                            upper = 1 - c(observed1$lower, observed2$lower, observed3$lower),
                            lower = 1 - c(observed1$upper, observed2$upper, observed3$upper),
                            pred = mod_calib_mi_df_men$who_risk_mi_lab)

obs_who_mi_lab_women <- data.frame(obs = 1 - c(observed4$surv, observed5$surv, observed6$surv,
                                          observed7$surv, observed8$surv, observed9$surv, observed10$surv),
                              upper = 1 - c(observed4$lower, observed5$lower, observed6$lower,
                                            observed7$lower, observed8$lower, observed9$lower, observed10$lower),
                              lower = 1 - c(observed4$upper, observed5$upper, observed6$upper,
                                            observed7$upper, observed8$upper, observed9$upper, observed10$upper),
                              pred = mod_calib_mi_df_women$who_risk_mi_lab)

obs_who_mi_lab_men <- obs_who_mi_lab_men[order(obs_who_mi_lab_men$pred), ]
obs_who_mi_lab_women <- obs_who_mi_lab_women[order(obs_who_mi_lab_women$pred), ]

####        7.3.12 WHO MI office-based####
observed1 <- survest(calib_models_mi_men[[2]], times = 10, newdata = df1_mi_men)
observed2 <- survest(calib_models_mi_men[[2]], times = 10, newdata = df2_mi_men)
observed3 <- survest(calib_models_mi_men[[2]], times = 10, newdata = df3_mi_men)

observed4 <- survest(calib_models_mi_women[[2]], times = 10, newdata = df1_mi_women)
observed5 <- survest(calib_models_mi_women[[2]], times = 10, newdata = df2_mi_women)
observed6 <- survest(calib_models_mi_women[[2]], times = 10, newdata = df3_mi_women)
observed7 <- survest(calib_models_mi_women[[2]], times = 10, newdata = df4_mi_women)
observed8 <- survest(calib_models_mi_women[[2]], times = 10, newdata = df5_mi_women)
observed9 <- survest(calib_models_mi_women[[2]], times = 10, newdata = df6_mi_women)
observed10 <- survest(calib_models_mi_women[[2]], times = 10, newdata = df7_mi_women)

obs_who_mi_off_men <- data.frame(obs = 1 - c(observed1$surv, observed2$surv, observed3$surv),
                                 upper = 1 - c(observed1$lower, observed2$lower, observed3$lower),
                                 lower = 1 - c(observed1$upper, observed2$upper, observed3$upper),
                                 pred = mod_calib_mi_df_men$who_risk_mi_off)

obs_who_mi_off_women <- data.frame(obs = 1 - c(observed4$surv, observed5$surv, observed6$surv,
                                               observed7$surv, observed8$surv, observed9$surv, observed10$surv),
                                   upper = 1 - c(observed4$lower, observed5$lower, observed6$lower,
                                                 observed7$lower, observed8$lower, observed9$lower, observed10$lower),
                                   lower = 1 - c(observed4$upper, observed5$upper, observed6$upper,
                                                 observed7$upper, observed8$upper, observed9$upper, observed10$upper),
                                   pred = mod_calib_mi_df_women$who_risk_mi_off)

obs_who_mi_off_men <- obs_who_mi_off_men[order(obs_who_mi_off_men$pred), ]
obs_who_mi_off_women <- obs_who_mi_off_women[order(obs_who_mi_off_women$pred), ]

####        7.3.13 WHO stroke laboratory-based####
observed1 <- survest(calib_models_str_men[[1]], times = 10, newdata = df1_str_men)
observed2 <- survest(calib_models_str_men[[1]], times = 10, newdata = df2_str_men)
observed3 <- survest(calib_models_str_men[[1]], times = 10, newdata = df3_str_men)

observed4 <- survest(calib_models_str_women[[1]], times = 10, newdata = df1_str_women)
observed5 <- survest(calib_models_str_women[[1]], times = 10, newdata = df2_str_women)
observed6 <- survest(calib_models_str_women[[1]], times = 10, newdata = df3_str_women)
observed7 <- survest(calib_models_str_women[[1]], times = 10, newdata = df4_str_women)
observed8 <- survest(calib_models_str_women[[1]], times = 10, newdata = df5_str_women)
observed9 <- survest(calib_models_str_women[[1]], times = 10, newdata = df6_str_women)
observed10 <- survest(calib_models_str_women[[1]], times = 10, newdata = df7_str_women)

obs_who_str_lab_men <- data.frame(obs = 1 - c(observed1$surv, observed2$surv, observed3$surv),
                                 upper = 1 - c(observed1$lower, observed2$lower, observed3$lower),
                                 lower = 1 - c(observed1$upper, observed2$upper, observed3$upper),
                                 pred = mod_calib_str_df_men$who_risk_str_lab)

obs_who_str_lab_women <- data.frame(obs = 1 - c(observed4$surv, observed5$surv, observed6$surv,
                                               observed7$surv, observed8$surv, observed9$surv, observed10$surv),
                                   upper = 1 - c(observed4$lower, observed5$lower, observed6$lower,
                                                 observed7$lower, observed8$lower, observed9$lower, observed10$lower),
                                   lower = 1 - c(observed4$upper, observed5$upper, observed6$upper,
                                                 observed7$upper, observed8$upper, observed9$upper, observed10$upper),
                                   pred = mod_calib_str_df_women$who_risk_str_lab)

obs_who_str_lab_men <- obs_who_str_lab_men[order(obs_who_str_lab_men$pred), ]
obs_who_str_lab_women <- obs_who_str_lab_women[order(obs_who_str_lab_women$pred), ]

####        7.3.14 WHO stroke office-based####
observed1 <- survest(calib_models_str_men[[2]], times = 10, newdata = df1_str_men)
observed2 <- survest(calib_models_str_men[[2]], times = 10, newdata = df2_str_men)
observed3 <- survest(calib_models_str_men[[2]], times = 10, newdata = df3_str_men)

observed4 <- survest(calib_models_str_women[[2]], times = 10, newdata = df1_str_women)
observed5 <- survest(calib_models_str_women[[2]], times = 10, newdata = df2_str_women)
observed6 <- survest(calib_models_str_women[[2]], times = 10, newdata = df3_str_women)
observed7 <- survest(calib_models_str_women[[2]], times = 10, newdata = df4_str_women)
observed8 <- survest(calib_models_str_women[[2]], times = 10, newdata = df5_str_women)
observed9 <- survest(calib_models_str_women[[2]], times = 10, newdata = df6_str_women)
observed10 <- survest(calib_models_str_women[[2]], times = 10, newdata = df7_str_women)

obs_who_str_off_men <- data.frame(obs = 1 - c(observed1$surv, observed2$surv, observed3$surv),
                                  upper = 1 - c(observed1$lower, observed2$lower, observed3$lower),
                                  lower = 1 - c(observed1$upper, observed2$upper, observed3$upper),
                                  pred = mod_calib_str_df_men$who_risk_str_off)

obs_who_str_off_women <- data.frame(obs = 1 - c(observed4$surv, observed5$surv, observed6$surv,
                                                observed7$surv, observed8$surv, observed9$surv, observed10$surv),
                                    upper = 1 - c(observed4$lower, observed5$lower, observed6$lower,
                                                  observed7$lower, observed8$lower, observed9$lower, observed10$lower),
                                    lower = 1 - c(observed4$upper, observed5$upper, observed6$upper,
                                                  observed7$upper, observed8$upper, observed9$upper, observed10$upper),
                                    pred = mod_calib_str_df_women$who_risk_str_off)

obs_who_str_off_men <- obs_who_str_off_men[order(obs_who_str_off_men$pred), ]
obs_who_str_off_women <- obs_who_str_off_women[order(obs_who_str_off_women$pred), ]

####        7.3.15 CSV export ####
#Labels in each df
apply_name <- function(x, model, sex) {
  x %>% 
    mutate(model = {{model}},
           sex = {{sex}})
}

models <- list(obs_gr_fat_men, obs_gr_fat_women,
               obs_gr_lab_men, obs_gr_lab_women,
               obs_gr_off_men, obs_gr_off_women,
               obs_lac_lab_men, obs_lac_lab_women,
               obs_lac_off_men, obs_lac_off_women,
               obs_fram_lab_men, obs_fram_lab_women,
               obs_fram_off_men, obs_fram_off_women,
               obs_score_men, obs_score_women,
               obs_who_mi_lab_men, obs_who_mi_lab_women,
               obs_who_mi_off_men, obs_who_mi_off_women,
               obs_who_str_lab_men, obs_who_str_lab_women,
               obs_who_str_off_men, obs_who_str_off_women)

names <- c("Globorisk Fatal", "Globorisk Fatal",
           "Globorisk laboratory-based", "Globorisk laboratory-based",
           "Globorisk office-based", "Globorisk office-based",
           "Globorisk-LAC laboratory-based", "Globorisk-LAC laboratory-based",
           "Globorisk-LAC office-based", "Globorisk-LAC office-based",
           "Framingham laboratory-based", "Framingham laboratory-based",
           "Framingham office-based", "Framingham office-based",
           "SCORE2", "SCORE2", 
           "WHO MI laboratory-based", "WHO MI laboratory-based",
           "WHO MI office-based", "WHO MI office-based",
           "WHO stroke laboratory-based", "WHO stroke laboratory-based",
           "WHO stroke office-based", "WHO stroke office-based")

sex <- rep(c("Males", "Females"), times = 12)

obs_sex_total <- pmap(list(models, names, sex), apply_name)
            
#All df together
obs_total <- do.call(rbind, obs_sex_total)

obs_total_men <- obs_total %>% 
  filter(sex == "Males")

obs_total_women <- obs_total %>% 
  filter(sex == "Females")

#CSV files
readr::write_csv(obs_total, "~/Desktop/obs_total_sex.csv")
readr::write_csv(obs_total_men, "~/Desktop/obs_total_men.csv")
readr::write_csv(obs_total_women, "~/Desktop/obs_total_women.csv")

#### 8. Overall performance measures####
#Data preparation
models_cvd <- list("Globorisk fatal" = cox_gr_fatal, "Globorisk laboratory-based" = cox_gr_lab, "Globorisk office-based" = cox_gr_off, 
                   "Globorisk-LAC laboratory-based" = cox_lac_lab, "Globorisk-LAC office-based" = cox_lac_off, "Framingham laboratory-based" = cox_fram_lab,
                   "Framingham officed-based" = cox_fram_off, "SCORE2" = cox_score)
                   
models_mi <- list("WHO MI laboratory-based" = cox_who_lab_mi,
                  "WHO MI office-based" = cox_who_off_mi)

models_str <- list("WHO stroke laboratory-based" = cox_who_lab_str,
                   "WHO stroke office-based" = cox_who_off_str)

#Score for models with CVD outcomes  
overall_cvd_man <- riskRegression::Score(models_cvd, 
                                         formula = Surv(tstop, cvd_fatal) ~ 1,
                                         data = mcps_cox_man, 
                                         conf.int = TRUE, 
                                         times = 10,
                                         cens.model = "km", 
                                         metrics = "brier",
                                         summary = "ipa")

overall_cvd_woman <- riskRegression::Score(models_cvd, 
                                           formula = Surv(tstop, cvd_fatal) ~ 1,
                                           data = mcps_cox_woman, 
                                           conf.int = TRUE, 
                                           times = 10,
                                           cens.model = "km", 
                                           metrics = "brier",
                                           summary = "ipa")

#Score for models with MI outcomes 
mcps_cox_mi_man <- mcps_cox_mi %>% filter(MALE == 1)
mcps_cox_mi_woman <- mcps_cox_mi %>% filter(MALE == 0)

overall_mi_man <- riskRegression::Score(models_mi, 
                                        formula = Surv(tstop, mi_fatal) ~ 1,
                                        data = mcps_cox_mi_man, 
                                        conf.int = TRUE, 
                                        times = 10,
                                        cens.model = "km", 
                                        metrics = "brier",
                                        summary = "ipa")

overall_mi_woman <- riskRegression::Score(models_mi, 
                                          formula = Surv(tstop, mi_fatal) ~ 1,
                                          data = mcps_cox_mi_woman, 
                                          conf.int = TRUE, 
                                          times = 10,
                                          cens.model = "km", 
                                          metrics = "brier",
                                          summary = "ipa")

#Score for models with stroke outcomes 
mcps_cox_str_man <- mcps_cox_str %>% filter(MALE == 1)
mcps_cox_str_woman <- mcps_cox_str %>% filter(MALE == 0)

overall_str_man <- riskRegression::Score(models_str, 
                                         formula = Surv(tstop, str_fatal) ~ 1,
                                         data = mcps_cox_str_man, 
                                         conf.int = TRUE, 
                                         times = 10,
                                         cens.model = "km", 
                                         metrics = "brier",
                                         summary = "ipa")

overall_str_woman <- riskRegression::Score(models_str, 
                                           formula = Surv(tstop, str_fatal) ~ 1,
                                           data = mcps_cox_str_woman, 
                                           conf.int = TRUE, 
                                           times = 10,
                                           cens.model = "km", 
                                           metrics = "brier",
                                           summary = "ipa")
#Overall performance
overall_scores <- list("cvd_man" = overall_cvd_man, "cvd_woman" = overall_cvd_woman,
                       "mi_man" = overall_mi_man, "mi_woman" = overall_mi_woman,
                       "str_man" = overall_str_man, "str_woman" = overall_str_woman)
names_list <- names(overall_scores)

ov_score_total <- 
  map2(overall_scores, names_list, function(x, y) {
   x %>% 
      pluck("Brier", "score") %>% 
      select(1,3,5,6,7) %>% 
      mutate(across(2:5, ~ round(.x, 4)),
             type = y,
             IPA = IPA*100) %>% 
      filter(model != "Null model")
  })

#Reordering the data for table
ov_cvd <- list(ov_score_total[["cvd_man"]],
               ov_score_total[["cvd_woman"]])
ov_pre_cvd <- do.call(rbind, ov_cvd)
ov_tot_cvd <- ov_pre_cvd %>% 
  mutate(estimate = paste0(Brier, " (", lower, "-", upper, ")")) %>% 
  pivot_wider(names_from = type, values_from = c(Brier, estimate, lower, upper, IPA)) %>% 
  relocate(contains("_woman")) %>% 
  relocate("model") %>% 
  select(!contains(c("Brier", "upper", "lower"))) %>% 
  rename(estimate_woman = estimate_cvd_woman,
         IPA_woman = IPA_cvd_woman,
         estimate_man = estimate_cvd_man,
         IPA_man = IPA_cvd_man)

ov_mi <- list(ov_score_total[["mi_man"]],
              ov_score_total[["mi_woman"]])
ov_pre_mi <- do.call(rbind, ov_mi)
ov_tot_mi <- ov_pre_mi %>% 
  mutate(estimate = paste0(Brier, " (", lower, "-", upper, ")")) %>% 
  pivot_wider(names_from = type, values_from = c(Brier, estimate, lower, upper, IPA)) %>% 
  relocate(contains("_woman")) %>% 
  relocate("model") %>% 
  select(!contains(c("Brier", "upper", "lower"))) %>% 
  rename(estimate_woman = estimate_mi_woman,
         IPA_woman = IPA_mi_woman,
         estimate_man = estimate_mi_man,
         IPA_man = IPA_mi_man)

ov_str <- list(ov_score_total[["str_man"]],
              ov_score_total[["str_woman"]])
ov_pre_str <- do.call(rbind, ov_str)
ov_tot_str <- ov_pre_str %>% 
  mutate(estimate = paste0(Brier, " (", lower, "-", upper, ")")) %>% 
  pivot_wider(names_from = type, values_from = c(Brier, estimate, lower, upper, IPA)) %>% 
  relocate(contains("_woman")) %>% 
  relocate("model") %>% 
  select(!contains(c("Brier", "upper", "lower"))) %>% 
  rename(estimate_woman = estimate_str_woman,
         IPA_woman = IPA_str_woman,
         estimate_man = estimate_str_man,
         IPA_man = IPA_str_man)

overall_total <- rbind(ov_tot_cvd, ov_tot_mi, ov_tot_str)

#### 9. Tablas ####
####    9.1 Labels ####
mcps_cox$FEMALE <- factor(mcps_cox$FEMALE, labels = c("Men", "Women"))
mcps_cox$EDU_LEVEL <- factor(mcps_cox$EDU_LEVEL, labels = c("University", "High school", "Elementary", "Other"))

setattr(mcps_cox$AGE, "label", "Age (years)") 
setattr(mcps_cox$FEMALE, "label", "Female sex") 
setattr(mcps_cox$EDU_LEVEL, "label", "Educational level")
setattr(mcps_cox$bp_med, "label", "Antihypertensive medication")
setattr(mcps_cox$statin, "label", "Statin treatment")
setattr(mcps_cox$COYOACAN, "label", "Coyoacán")
setattr(mcps_cox$smoke, "label", "Current smoking") 
setattr(mcps_cox$BASE_DIABETES, "label", "Diagnosed diabetes") 
setattr(mcps_cox$BASE_HYPERTENSION, "label", "Diagnosed hypertension")
setattr(mcps_cox$imc, "label", "BMI (Kg/m2)") 
setattr(mcps_cox$SBPpromediada, "label", "Systolic blood pressure (mmHg)")
setattr(mcps_cox$BASE_HBA1C, "label", "HbA1C (%)")
setattr(mcps_cox$Total_C, "label", "Total cholesterol (mmol/l)") 
setattr(mcps_cox$HDL_C, "label", "HDL cholesterol (mmol/l)") 
setattr(mcps_cox$cvd_fatal, "label", "CVD fatal events") 
setattr(mcps_cox_mi$mi_fatal, "label", "MI fatal events")
setattr(mcps_cox_str$str_fatal, "label", "Stroke fatal events")

####    9.2 Table 1 - Participant's characteristics ####
#General variables and CVD fatal events at 10-years of follow-up
mcps_tab_pre <- mcps_cox %>% 
  select(AGE, FEMALE, EDU_LEVEL, COYOACAN, smoke, BASE_DIABETES, BASE_HYPERTENSION,bp_med,
         statin,imc, SBPpromediada, BASE_HBA1C, Total_C, HDL_C, cvd_fatal)

#MI and stroke fatal events at 10-years of follow-up
mcps_tab_pre$mi_fatal <- mcps_cox_mi$mi_fatal
mcps_tab_pre$str_fatal <- mcps_cox_str$str_fatal

#Table
mcps_tab_pre %>% 
  tbl_summary(by = FEMALE,
              statistic = list(cvd_fatal ~ "{n}",
                               mi_fatal ~ "{n}",
                               str_fatal ~ "{n}")) %>% 
  add_overall() %>%
  as_gt() %>% 
  gt::gtsave(filename = "Proyectos/CVD risk scores/tabla_1_characteristics.docx")
  
mcps_cox$fu_time<-mcps_cox$tstop-mcps_cox$tstart
ncas <- sum(mcps_tab_pre$cvd_fatal); ntar <- sum(mcps_cox$fu_time)
tmp <- as.matrix(cbind(ncas, ntar))
epiR::epi.conf(tmp, ctype = "inc.rate", method = "exact", N = nrow(mcps_cox), design = 1, 
         conf.level = 0.95) * 1000

ncas <- sum(mcps_tab_pre$mi_fatal); ntar <- sum(mcps_cox$fu_time)
tmp <- as.matrix(cbind(ncas, ntar))
epiR::epi.conf(tmp, ctype = "inc.rate", method = "exact", N = nrow(mcps_cox), design = 1, 
               conf.level = 0.95) * 1000

ncas <- sum(mcps_tab_pre$str_fatal); ntar <- sum(mcps_cox$fu_time)
tmp <- as.matrix(cbind(ncas, ntar))
epiR::epi.conf(tmp, ctype = "inc.rate", method = "exact", N = nrow(mcps_cox), design = 1, 
               conf.level = 0.95) * 1000
####    9.3 Table 2 - Mean risk estimations ####
mcps_cox %>%
  select(MALE, contains(c("risk", "gr_lac"))) %>% 
  group_by(MALE) %>% 
  summarise(across(
    contains(c("risk", "gr_lac")),
    ~ {med <- median(.x, na.rm = TRUE)*100
      q1  <- quantile(.x, 0.25, na.rm = TRUE)*100
      q3  <- quantile(.x, 0.75, na.rm = TRUE)*100
      iqr <- q3 - q1
      sprintf("%.2f (%.2f–%.2f)", med, q1, q3)})) %>% 
  pivot_longer(cols = gr_risk_fat:gr_lac_off) %>% 
  pivot_wider(names_from = MALE, values_from = value) %>%
  gt::gt() %>% 
  gt::gtsave(filename = "Proyectos/CVD risk scores/tabla_2_median_iqr.docx")
  
####    9.4 Table 3 - C-statistic ####
c_stat_total %>% 
  gt::gt() %>% 
  gt::gtsave(filename = "tabla_3_c_stat.docx", path = "~/Desktop/")

c_stat_total_men %>% 
  gt::gt() %>% 
  gt::gtsave(filename = "tabla_3_c_stat_men.docx", path = "~/Desktop/")

c_stat_total_women %>% 
  gt::gt() %>% 
  gt::gtsave(filename = "tabla_3_c_stat_women.docx", path = "~/Desktop/")

####    9.5 Table 4 - AUC ####
roc_models %>% 
  pluck("AUC", "score") %>% 
  select(-4) %>% 
  mutate(across(3:5, ~ round(.x, 3))) %>% 
  mutate(times = if_else(times == 9.99, 10, times),
         value = paste0(AUC, " (", lower, "-", upper, ")")) %>% 
  select(-3, -4, -5) %>% 
  rename(Times = times) %>% 
  pivot_wider(names_from = model, values_from = value) %>% 
  gt::gt() %>% 
  gt::gtsave(filename = "tabla_4_auc_total.docx", path = "~/Desktop/")

roc_models_men %>% 
  pluck("AUC", "score") %>% 
  select(-4) %>% 
  mutate(across(3:5, ~ round(.x, 3))) %>% 
  mutate(times = if_else(times == 9.99, 10, times),
         value = paste0(AUC, " (", lower, "-", upper, ")")) %>% 
  select(-3, -4, -5) %>% 
  rename(Times = times) %>% 
  pivot_wider(names_from = model, values_from = value) %>% 
  gt::gt() %>% 
  gt::gtsave(filename = "tabla_4_auc_men.docx", path = "~/Desktop/")

roc_models_women %>% 
  pluck("AUC", "score") %>% 
  select(-4) %>% 
  mutate(across(3:5, ~ round(.x, 3))) %>% 
  mutate(times = if_else(times == 9.99, 10, times),
         value = paste0(AUC, " (", lower, "-", upper, ")")) %>% 
  select(-3, -4, -5) %>% 
  rename(Times = times) %>% 
  pivot_wider(names_from = model, values_from = value) %>% 
  gt::gt() %>% 
  gt::gtsave(filename = "tabla_4_auc_women.docx", path = "~/Desktop/")

####    9.5 Table 5 - Mean calibration ####
#CVD
mean_tab_cvd <- mean_calib_cvd %>% 
  select(-alpha) %>% 
  pivot_wider(names_from = MALE, 
              values_from = c(obs_rsk, pred_rsk, mean_cal, lower, upper)) %>% 
  relocate(contains("_0")) %>% 
  relocate(name, .before = obs_rsk_0)

#MI
mean_tab_mi <- mean_calib_mi %>% 
  select(-alpha) %>% 
  pivot_wider(names_from = MALE, 
              values_from = c(obs_rsk, pred_rsk, mean_cal, lower, upper)) %>% 
  relocate(contains("_0")) %>% 
  relocate(name, .before = obs_rsk_0)

#Stroke
mean_tab_str <- mean_calib_str %>% 
  select(-alpha) %>% 
  pivot_wider(names_from = MALE, 
              values_from = c(obs_rsk, pred_rsk, mean_cal, lower, upper)) %>% 
  relocate(contains("_0")) %>% 
  relocate(name, .before = obs_rsk_0)

mean_calib_total <- rbind(mean_tab_cvd, mean_tab_mi, mean_tab_str)
mean_calib_total <- mean_calib_total %>% 
  mutate(across((obs_rsk_0:upper_1), ~ round(.x, 3))) %>% 
  mutate("95% CI_women" = paste0(mean_cal_0, " (", lower_0, "-", upper_0, ")"), .after = upper_0) %>% 
  mutate("95% CI_men" = paste0(mean_cal_1, " (", lower_1, "-", upper_1, ")"))

mean_calib_total %>% 
  gt::gt() %>% 
  gt::gtsave(filename = "tabla_5_mean_calib.docx", path = "~/Desktop/")

####    9.6 Table 6 - Weak calibration ####
#Total
weak_calib %>% 
  gt::gt() %>% 
  gt::gtsave(filename = "tabla_5_weak_calib_total.docx", path = "~/Desktop/")

#Por sexo
slope_tab_men <- slope_men %>% 
  mutate(across(everything(), ~ round(.x, 4)),
         "95% CI" = paste0(" (", lower, "-", upper, ")")) %>% 
  rename_with(~ paste0(.x, "_hombres", recycle0 = TRUE)) %>% 
  rownames_to_column(var = "model")

slope_tab_women <- slope_women %>% 
  mutate(across(everything(), ~ round(.x, 4)),
         "95% CI" = paste0(" (", lower, "-", upper, ")")) %>% 
  rename_with(~ paste0(.x, "_mujeres", recycle0 = TRUE)) %>% 
  remove_rownames()

slope_sex <- cbind(slope_tab_men, slope_tab_women)
slope_sex %>% 
  gt::gt() %>% 
  gt::gtsave(filename = "tabla_5_weak_calib_sex.docx", path = "~/Desktop/")

####    9.7 Table 7 - Overall performance ####
overall_total %>% 
  gt::gt() %>% 
  gt::gtsave(filename = "tabla_7_overall.docx", path = "~/Desktop/")

#### 10.Figuras ####
####    10.1 ROC curves and AUC ####
#Total
#Data
roc_data <- roc_models %>% 
  pluck("ROC", "plotframe") %>% 
  mutate(times = if_else(times == 9.99, 10, times))

auc_data <- roc_models %>% 
  pluck("AUC", "score") %>% 
  mutate(times = if_else(times == 9.99, 10, times))

#ROC figure
fig_roc <- roc_data %>% 
  ggplot(aes(FPR, TPR, color = model)) +
  geom_line() +
  geom_abline(linetype = "dashed", color = "gray") +
  theme_bw() +
  coord_equal() +
  labs(title = "Receiver Operating Curves",
       x = "1 - Specificity",
       y = "Sensitivity",
       color = "") +
  facet_wrap(~ times, ncol = 5) +
  theme(legend.position = "bottom",
        strip.background = element_blank())

#Hombres
#Data
roc_data_men <- roc_models_men %>% 
  pluck("ROC", "plotframe") %>% 
  mutate(times = if_else(times == 9.99, 10, times))

auc_data_men <- roc_models_men %>% 
  pluck("AUC", "score") %>% 
  mutate(times = if_else(times == 9.99, 10, times))

#ROC figure
fig_roc_men <- roc_data_men %>% 
  ggplot(aes(FPR, TPR, color = model)) +
  geom_line() +
  geom_abline(linetype = "dashed", color = "gray") +
  theme_bw() +
  coord_equal() +
  labs(title = "Receiver Operating Curves (Males)",
       x = "1 - Specificity",
       y = "Sensitivity",
       color = "") +
  facet_wrap(~ times, ncol = 5) +
  theme(legend.position = "bottom",
        strip.background = element_blank())
  
#AUC figure
fig_auc_men <- auc_data_men %>% 
  ggplot(aes(factor(times), AUC, color = model)) +
  geom_line(aes(group = model)) +
  labs(title = "Area Under the Curve (Males)",
       x = "Times",
       color = "",
       group = "") +
  theme_bw() +
  geom_abline(intercept = 0.5, slope = 0, linetype = "dashed", color = "gray") +
  ylim(0.25, 1) +
  theme(legend.position = "bottom")

#Mujeres
#Data
roc_data_women <- roc_models_women %>% 
  pluck("ROC", "plotframe") %>% 
  mutate(times = if_else(times == 9.99, 10, times))

auc_data_women <- roc_models_women %>% 
  pluck("AUC", "score") %>% 
  mutate(times = if_else(times == 9.99, 10, times))

#ROC figure
fig_roc_women <- roc_data_women %>% 
  ggplot(aes(FPR, TPR, color = model)) +
  geom_line() +
  geom_abline(linetype = "dashed", color = "gray") +
  theme_bw() +
  coord_equal() +
  labs(title = "Receiver Operating Curves (Females)",
       x = "1 - Specificity",
       y = "Sensitivity",
       color = "") +
  facet_wrap(~ times, ncol = 5) +
  theme(legend.position = "bottom",
        strip.background = element_blank())

#AUC figure
fig_auc_women <- auc_data_women %>% 
  ggplot(aes(factor(times), AUC, color = model)) +
  geom_line(aes(group = model)) +
  labs(title = "Area Under the Curve (Females)",
       x = "Times",
       color = "",
       group = "") +
  theme_bw() +
  geom_abline(intercept = 0.5, slope = 0, linetype = "dashed", color = "gray") +
  ylim(0.25, 1) +
  theme(legend.position = "bottom")

roc <- ggarrange(fig_roc_women, fig_roc_men, ncol = 1, nrow = 2, 
                 labels = "AUTO", common.legend = TRUE, legend = "bottom")
ggsave(roc, file="Proyectos/CVD risk scores/fig_1_roc.jpg", bg="transparent",
       width = 30, height = 30, units = c("cm"), dpi = 600, limitsize = FALSE)

####    10.2 Moderate calibration (single curves) ####
#Data import
obs_total_sex <- read_csv("~/Desktop/obs_total_sex.csv")
obs_total_men <- read_csv("~/Desktop/obs_total_men.csv")
obs_total_women <- read_csv("~/Desktop/obs_total_women.csv")

obs_gr_fat_men <- read_csv("~/Desktop/Globorisk_Fatal_Men.csv")
obs_gr_fat_women <- read_csv("~/Desktop/Globorisk_Fatal_Women.csv")
obs_gr_lab_men <- read_csv("~/Desktop/Globorisk_laboratory-based_Men.csv")
obs_gr_lab_women <- read_csv("~/Desktop/Globorisk_laboratory-based_Women.csv")
obs_gr_off_men <- read_csv("~/Desktop/Globorisk_office-based_Men.csv")
obs_gr_off_women <- read_csv("~/Desktop/Globorisk_office-based_Women.csv")
obs_lac_lab_men <- read_csv("~/Desktop/Globorisk-LAC_laboratory-based_Men.csv")
obs_lac_lab_women <- read_csv("~/Desktop/Globorisk-LAC_laboratory-based_Women.csv")
obs_lac_off_men <- read_csv("~/Desktop/Globorisk-LAC_office-based_Men.csv")
obs_lac_off_women <- read_csv("~/Desktop/Globorisk-LAC_office-based_Women.csv")
obs_fram_lab_men <- read_csv("~/Desktop/Framingham_laboratory-based_Men.csv")
obs_fram_lab_women <- read_csv("~/Desktop/Framingham_laboratory-based_Women.csv")
obs_fram_off_men <- read_csv("~/Desktop/Framingham_office-based_Men.csv")
obs_fram_off_women <- read_csv("~/Desktop/Framingham_office-based_Women.csv")
obs_who_mi_lab_men <- read_csv("~/Desktop/WHO_MI_laboratory-based_Men.csv")
obs_who_mi_lab_women <- read_csv("~/Desktop/WHO_MI_laboratory-based_Women.csv")
obs_who_mi_off_men <- read_csv("~/Desktop/WHO_MI_office-based_Men.csv")
obs_who_mi_off_women <- read_csv("~/Desktop/WHO_MI_office-based_Women.csv")
obs_who_str_lab_men <- read_csv("~/Desktop/WHO_stroke_laboratory-based_Men.csv")
obs_who_str_lab_women <- read_csv("~/Desktop/WHO_stroke_laboratory-based_Women.csv")
obs_who_str_off_men <- read_csv("~/Desktop/WHO_stroke_office-based_Men.csv")
obs_who_str_off_women <- read_csv("~/Desktop/WHO_stroke_office-based_Women.csv")
obs_score_men <- read_csv("~/Desktop/SCORE2_Men.csv")
obs_score_women <- read_csv("~/Desktop/SCORE2_Women.csv")

models <- list(obs_gr_fat_men, obs_gr_fat_women,
               obs_gr_lab_men, obs_gr_lab_women,
               obs_gr_off_men, obs_gr_off_women,
               obs_lac_lab_men, obs_lac_lab_women,
               obs_lac_off_men, obs_lac_off_women,
               obs_fram_lab_men, obs_fram_lab_women,
               obs_fram_off_men, obs_fram_off_women,
               obs_score_men, obs_score_women,
               obs_who_mi_lab_men, obs_who_mi_lab_women,
               obs_who_mi_off_men, obs_who_mi_off_women,
               obs_who_str_lab_men, obs_who_str_lab_women,
               obs_who_str_off_men, obs_who_str_off_women)

#Figure
figs_calib <- pmap(list(models, names, sex),
                   ~ ggplot(..1, aes(x = pred, y = obs, ymin = lower, ymax = upper)) +
                     geom_line(color = "#3172B1") +
                     geom_ribbon(alpha = 0.15, show.legend = FALSE, color = NA, fill = "#3172B1") +
                     geom_abline(intercept = 0, slope = 1, color = "red") +
                     xlim(0, 1) +
                     ylim(0, 1) +
                     theme_minimal() +
                     labs(title = paste0(..2, " (", ..3, ")"),
                          x = "Predicted risk",
                          y = "Observed risk"))

fig_indiv <- ggarrange(plotlist = figs_calib, ncol = 4, nrow = 6)
ggsave(fig_indiv, file="Proyectos/CVD risk scores/supp_fig_1_mod_calib.jpg", bg="transparent",
       width = 40, height = 45, units = c("cm"), dpi = 600, limitsize = FALSE)

####    10.3 Moderate calibration (curves together) ####
fig_calib_total_men <- obs_total_men %>% 
  ggplot(aes(x = pred, y = obs, ymin = lower, ymax = upper, color = model)) +
  geom_line() +
  geom_abline(intercept = 0, slope = 1, color = "red", linetype = 2) +
  xlim(0, 1) +
  ylim(0, 1) +
  theme_minimal() +
  labs(title = "Moderate calibration (Males)",
       x = "Predicted risk",
       y = "Observed risk",
       color = "")

fig_calib_total_women <- obs_total_women %>% 
  ggplot(aes(x = pred, y = obs, ymin = lower, ymax = upper, color = model)) +
  geom_line() +
  geom_abline(intercept = 0, slope = 1, color = "red", linetype = 2) +
  xlim(0, 1) +
  ylim(0, 1) +
  theme_minimal() +
  labs(title = "Moderate calibration (Females)",
       x = "Predicted risk",
       y = "Observed risk",
       color = "")

calib <- ggarrange(fig_calib_total_women, fig_calib_total_men, ncol = 2, nrow = 1,
                   labels = "AUTO", common.legend = TRUE, legend = "bottom")
ggsave(calib, file="Proyectos/CVD risk scores/fig_2_mod_calib.jpg", bg="transparent",
       width = 22, height = 14, units = c("cm"), dpi = 600, limitsize = FALSE)


#### 11. Recalibración Globorisk Fatal ####
####    11.1 Recalibración en mujeres ####
df_women <- mcps_cox %>% 
  select(MALE, tstop, cvd_fatal, gr_risk_fat) %>% 
  filter(MALE == 0) %>% 
  mutate(surv_model = 1 - gr_risk_fat)

brakes_women <- quantile(df_women$gr_risk_fat, probs = seq(0, 1, 0.1))
df_women$risk_q <- cut(df_women$gr_risk_fat, brakes_women, labels = FALSE, include.lowest = TRUE)

d <- df_women %>% 
  group_by(risk_q) %>% 
  group_modify(function(group_data, group_key) {
    fit <- survfit(Surv(tstop, cvd_fatal) ~ 1, data = group_data)
    s <- summary(fit, times = 10, extend = TRUE)
    tibble(q = group_key$risk_q,
           n = nrow(group_data),
           surv_est = s$surv[1],
           surv_var = (s$std.err)^2,
           model_mean = mean(group_data$surv_model, na.rm = TRUE))
  }) %>% 
  ungroup()

d_women <- d %>% 
  mutate(y = log(-log(surv_est)),
         x = log(-log(model_mean)),
         var_y = (1 / (surv_est * log(surv_est)))^2 * surv_var,
         wt = 1 / var_y)

l_model_women <- lm(y ~ x, data = d_women, weights = wt) 
alpha_women <- coef(l_model_women)[1]
beta_women <- coef(l_model_women)[2]

df_women <- df_women %>% 
  mutate(log_recalib = alpha_women + beta_women * log(-log(surv_model)),
         surv_recalib = exp(-exp(log_recalib)),
         rsk_recalib = 1 - surv_recalib)

####    11.2 Recalibración en hombres ####
df_men <- mcps_cox %>% 
  select(MALE, tstop, cvd_fatal, gr_risk_fat) %>% 
  filter(MALE == 1) %>% 
  mutate(surv_model = 1 - gr_risk_fat)

brakes_men <- quantile(df_men$gr_risk_fat, probs = seq(0, 1, 0.1))
df_men$risk_q <- cut(df_men$gr_risk_fat, brakes_men, labels = FALSE, include.lowest = TRUE)

d <- df_men %>% 
  group_by(risk_q) %>% 
  group_modify(function(group_data, group_key) {
    fit <- survfit(Surv(tstop, cvd_fatal) ~ 1, data = group_data)
    s <- summary(fit, times = 10, extend = TRUE)
    tibble(q = group_key$risk_q,
           n = nrow(group_data),
           surv_est = s$surv[1],
           surv_var = (s$std.err)^2,
           model_mean = mean(group_data$surv_model, na.rm = TRUE))
  }) %>% 
  ungroup()

d_men <- d %>% 
  mutate(y = log(-log(surv_est)),
         x = log(-log(model_mean)),
         var_y = (1 / (surv_est * log(surv_est)))^2 * surv_var,
         wt = 1 / var_y)

l_model_men <- lm(y ~ x, data = d_men, weights = wt) 
alpha_men <- coef(l_model_men)[1]
beta_men <- coef(l_model_men)[2]

df_men <- df_men %>% 
  mutate(log_recalib = alpha_men + beta_men * log(-log(surv_model)),
         surv_recalib = exp(-exp(log_recalib)),
         rsk_recalib = 1 - surv_recalib)

####    11.3 Figura y tabla ####
#Figura
df_fig_women <- df_women %>% 
  group_by(risk_q) %>% 
  group_modify(function(group_data, group_key) {
    fit <- survfit(Surv(tstop, cvd_fatal) ~ 1, data = group_data)
    s <- summary(fit, times = 10, extend = TRUE)
    tibble(q = group_key$risk_q,
           obs_rsk = 1 - s$surv[1],
           model_mean = mean(group_data$gr_risk_fat, na.rm = TRUE),
           recalib_mean = mean(group_data$rsk_recalib, na.rm = TRUE))
  }) %>% 
  ungroup() %>% 
  pivot_longer(cols = c("model_mean", "recalib_mean"))

recal_fig_women <- df_fig_women %>% 
  mutate(name = if_else(name == "model_mean", "Original", "Recalibrated")) %>% 
  ggplot(aes(y = obs_rsk, x = value, color = name)) +
  geom_point() +
  geom_abline(slope = 1, intercept = 0, linetype = 2) +
  coord_equal(xlim = c(0, 0.25), ylim = c(0, 0.25)) +
  labs(title = "Females",
       x = "Predicted risk",
       y = "Observed risk",
       color = "") +
  theme_bw()

df_fig_men <- df_men %>% 
  group_by(risk_q) %>% 
  group_modify(function(group_data, group_key) {
    fit <- survfit(Surv(tstop, cvd_fatal) ~ 1, data = group_data)
    s <- summary(fit, times = 10, extend = TRUE)
    tibble(q = group_key$risk_q,
           obs_rsk = 1 - s$surv[1],
           model_mean = mean(group_data$gr_risk_fat, na.rm = TRUE),
           recalib_mean = mean(group_data$rsk_recalib, na.rm = TRUE))
  }) %>% 
  ungroup() %>% 
  pivot_longer(cols = c("model_mean", "recalib_mean"))

recal_fig_men <- df_fig_men %>% 
  mutate(name = if_else(name == "model_mean", "Original", "Recalibrated")) %>% 
  ggplot(aes(y = obs_rsk, x = value, color = name)) +
  geom_point() +
  geom_abline(slope = 1, intercept = 0, linetype = 2) +
  coord_equal(xlim = c(0, 0.25), ylim = c(0, 0.25)) +
  labs(title = "Males",
       x = "Predicted risk",
       y = "Observed risk",
       color = "") +
  theme_bw()

recalib <- ggarrange(recal_fig_women, recal_fig_men, ncol = 2, nrow = 1,
                   labels = "AUTO", common.legend = TRUE, legend = "bottom")
ggsave(recalib, file="Proyectos/CVD risk scores/fig_recalib.jpg", bg="transparent",
       width = 22, height = 14, units = c("cm"), dpi = 600, limitsize = FALSE)

#Tabla
tibble("Sex" = c("Women", "Men"),
       "Rescaling factor 1" = c(round(alpha_women, 4), round(alpha_men, 4)),
       "Rescaling factor 2" = c(round(beta_women, 4), round(beta_men, 4))) %>% 
  gt::gt() %>% 
  gt::gtsave(filename = "Proyectos/CVD risk scores/supp_tab_8_recalib_coef.docx")

#### 12.Correción del intercepto (alpha) ####
####        12.1 Data preparation #
#Intercept correction
alpha_cvd <- mean_calib_cvd %>% 
  pull(alpha, model)

alpha_mi <- mean_calib_mi %>% 
  pull(alpha, model)

alpha_str <- mean_calib_str %>% 
  pull(alpha, model)

#Quick function
shift_rsk <- function(risk, alpha) {
  1 - exp(-exp(alpha) * (-log(1 - risk)))
}

#log(-log(1 - risk))
mod_calib_cvd_df <- mcps_cox %>% 
  mutate(across(c(gr_risk_fat, gr_risk_lab, gr_risk_off, gr_lac_lab, 
                  gr_lac_off, fram_risk_lab, fram_risk_off, score_risk), 
                ~ shift_rsk(.x, alpha_cvd[cur_column()]), .names = "{.col}_new")) %>%
  select(PATID, ends_with("_new"), tstop, cvd_fatal) %>% 
  mutate(log_min = across(2:9, ~ log(-log(1 - .x)))) %>% 
  tidyr::unpack(log_min, names_sep = "_")

mod_calib_mi_df <- mcps_cox %>% 
  mutate(across(c(who_risk_mi_lab, who_risk_mi_off),
                ~ shift_rsk(.x, alpha_mi[cur_column()]), .names = "{.col}_new")) %>% 
  select(PATID, ends_with("_new"), tstop, mi_fatal) %>% 
  mutate(log_min = across(2:3, ~ log(-log(1 - .x)))) %>% 
  tidyr::unpack(log_min, names_sep = "_")

mod_calib_str_df <- mcps_cox %>% 
  mutate(across(c(who_risk_str_lab, who_risk_str_off),
                ~ shift_rsk(.x, alpha_str[cur_column()]), .names = "{.col}_new")) %>% 
  select(PATID, ends_with("_new"), tstop, str_fatal) %>% 
  mutate(log_min = across(2:3, ~ log(-log(1 - .x)))) %>% 
  tidyr::unpack(log_min, names_sep = "_")

#Data set split
#CVD outcomes
df1 = mod_calib_cvd_df[1:10000,]
df2 = mod_calib_cvd_df[10001:20000,]
df3 = mod_calib_cvd_df[20001:30000,]
df4 = mod_calib_cvd_df[30001:40000,]
df5 = mod_calib_cvd_df[40001:50000,]
df6 = mod_calib_cvd_df[50001:60000,]
df7 = mod_calib_cvd_df[60001:70000,]
df8 = mod_calib_cvd_df[70001:80000,]
df9 = mod_calib_cvd_df[80001:90000,]
df10 = mod_calib_cvd_df[90001:100000,]
df11 = mod_calib_cvd_df[100001:110000,]
df12 = mod_calib_cvd_df[110001:112262,]

#MI outcomes
df1_mi = mod_calib_mi_df[1:10000,]
df2_mi = mod_calib_mi_df[10001:20000,]
df3_mi = mod_calib_mi_df[20001:30000,]
df4_mi = mod_calib_mi_df[30001:40000,]
df5_mi = mod_calib_mi_df[40001:50000,]
df6_mi = mod_calib_mi_df[50001:60000,]
df7_mi = mod_calib_mi_df[60001:70000,]
df8_mi = mod_calib_mi_df[70001:80000,]
df9_mi = mod_calib_mi_df[80001:90000,]
df10_mi = mod_calib_mi_df[90001:100000,]
df11_mi = mod_calib_mi_df[100001:110000,]
df12_mi = mod_calib_mi_df[110001:112262,]

#Stroke outcomes
df1_str = mod_calib_str_df[1:10000,]
df2_str = mod_calib_str_df[10001:20000,]
df3_str = mod_calib_str_df[20001:30000,]
df4_str = mod_calib_str_df[30001:40000,]
df5_str = mod_calib_str_df[40001:50000,]
df6_str = mod_calib_str_df[50001:60000,]
df7_str = mod_calib_str_df[60001:70000,]
df8_str = mod_calib_str_df[70001:80000,]
df9_str = mod_calib_str_df[80001:90000,]
df10_str = mod_calib_str_df[90001:100000,]
df11_str = mod_calib_str_df[100001:110000,]
df12_str = mod_calib_str_df[110001:112262,]

####        12.2 Model fitting #
vars_cvd <- list("log_min_gr_risk_fat_new", "log_min_gr_risk_lab_new", "log_min_gr_risk_off_new",
                 "log_min_gr_lac_lab_new", "log_min_gr_lac_off_new", "log_min_fram_risk_lab_new", 
                 "log_min_fram_risk_off_new", "log_min_score_risk_new")
vars_mi <- list("log_min_who_risk_mi_lab_new", "log_min_who_risk_mi_off_new")
vars_str <- list("log_min_who_risk_str_lab_new", "log_min_who_risk_str_off_new")

dd <- datadist(mod_calib_cvd_df)
options(datadist="dd")

calib_models_cvd <- vars_cvd %>% 
  map(function(x) {
    formula <- as.formula(paste0("Surv(tstop, cvd_fatal) ~ rcs(", x, ",3)"))
    model <- cph(formula, x = TRUE, y = TRUE, surv = TRUE, data = mod_calib_cvd_df)
  })

dd <- datadist(mod_calib_mi_df)
options(datadist="dd")

calib_models_mi <- vars_mi %>% 
  map(function(x) {
    formula <- as.formula(paste0("Surv(tstop, mi_fatal) ~ rcs(", x, ",3)"))
    model <- cph(formula, x = TRUE, y = TRUE, surv = TRUE, data = mod_calib_mi_df)
  })

dd <- datadist(mod_calib_str_df)
options(datadist="dd")

calib_models_str <- vars_str %>% 
  map(function(x) {
    formula <- as.formula(paste0("Surv(tstop, str_fatal) ~ rcs(", x, ",3)"))
    model <- cph(formula, x = TRUE, y = TRUE, surv = TRUE, data = mod_calib_str_df)
  })

####        12.3 Globorisk fatal (This section takes forever...) #
observed1 <- survest(calib_models_cvd[[1]], times = 10, newdata = df1)
observed2 <- survest(calib_models_cvd[[1]], times = 10, newdata = df2)
observed3 <- survest(calib_models_cvd[[1]], times = 10, newdata = df3)
observed4 <- survest(calib_models_cvd[[1]], times = 10, newdata = df4)
observed5 <- survest(calib_models_cvd[[1]], times = 10, newdata = df5)
observed6 <- survest(calib_models_cvd[[1]], times = 10, newdata = df6)
observed7 <- survest(calib_models_cvd[[1]], times = 10, newdata = df7)
observed8 <- survest(calib_models_cvd[[1]], times = 10, newdata = df8)
observed9 <- survest(calib_models_cvd[[1]], times = 10, newdata = df9)
observed10 <- survest(calib_models_cvd[[1]], times = 10, newdata = df10)
observed11 <- survest(calib_models_cvd[[1]], times = 10, newdata = df11)
observed12 <- survest(calib_models_cvd[[1]], times = 10, newdata = df12)

obs_gr_fat <- data.frame(obs = 1 - c(observed1$surv, observed2$surv, observed3$surv, 
                                     observed4$surv, observed5$surv, observed6$surv,
                                     observed7$surv, observed8$surv, observed9$surv, 
                                     observed10$surv, observed11$surv, observed12$surv),
                         upper = 1 - c(observed1$lower, observed2$lower, observed3$lower, 
                                       observed4$lower, observed5$lower, observed6$lower,
                                       observed7$lower, observed8$lower, observed9$lower, 
                                       observed10$lower, observed11$lower, observed12$lower),
                         lower = 1 - c(observed1$upper, observed2$upper, observed3$upper, 
                                       observed4$upper, observed5$upper, observed6$upper,
                                       observed7$upper, observed8$upper, observed9$upper, 
                                       observed10$upper, observed11$upper, observed12$upper),
                         pred = mod_calib_cvd_df$gr_risk_fat_new)


obs_gr_fat <- obs_gr_fat[order(obs_gr_fat$pred), ]

####        12.4 Globorisk laboratory-based#
observed1 <- survest(calib_models_cvd[[2]], times = 10, newdata = df1)
observed2 <- survest(calib_models_cvd[[2]], times = 10, newdata = df2)
observed3 <- survest(calib_models_cvd[[2]], times = 10, newdata = df3)
observed4 <- survest(calib_models_cvd[[2]], times = 10, newdata = df4)
observed5 <- survest(calib_models_cvd[[2]], times = 10, newdata = df5)
observed6 <- survest(calib_models_cvd[[2]], times = 10, newdata = df6)
observed7 <- survest(calib_models_cvd[[2]], times = 10, newdata = df7)
observed8 <- survest(calib_models_cvd[[2]], times = 10, newdata = df8)
observed9 <- survest(calib_models_cvd[[2]], times = 10, newdata = df9)
observed10 <- survest(calib_models_cvd[[2]], times = 10, newdata = df10)
observed11 <- survest(calib_models_cvd[[2]], times = 10, newdata = df11)
observed12 <- survest(calib_models_cvd[[2]], times = 10, newdata = df12)

obs_gr_lab <- data.frame(obs = 1 - c(observed1$surv, observed2$surv, observed3$surv, 
                                     observed4$surv, observed5$surv, observed6$surv,
                                     observed7$surv, observed8$surv, observed9$surv, 
                                     observed10$surv, observed11$surv, observed12$surv),
                         upper = 1 - c(observed1$lower, observed2$lower, observed3$lower, 
                                       observed4$lower, observed5$lower, observed6$lower,
                                       observed7$lower, observed8$lower, observed9$lower, 
                                       observed10$lower, observed11$lower, observed12$lower),
                         lower = 1 - c(observed1$upper, observed2$upper, observed3$upper, 
                                       observed4$upper, observed5$upper, observed6$upper,
                                       observed7$upper, observed8$upper, observed9$upper, 
                                       observed10$upper, observed11$upper, observed12$upper),
                         pred = mod_calib_cvd_df$gr_risk_lab_new)


obs_gr_lab <- obs_gr_lab[order(obs_gr_lab$pred), ]

####        12.5 Globorisk office-based#
observed1 <- survest(calib_models_cvd[[3]], times = 10, newdata = df1)
observed2 <- survest(calib_models_cvd[[3]], times = 10, newdata = df2)
observed3 <- survest(calib_models_cvd[[3]], times = 10, newdata = df3)
observed4 <- survest(calib_models_cvd[[3]], times = 10, newdata = df4)
observed5 <- survest(calib_models_cvd[[3]], times = 10, newdata = df5)
observed6 <- survest(calib_models_cvd[[3]], times = 10, newdata = df6)
observed7 <- survest(calib_models_cvd[[3]], times = 10, newdata = df7)
observed8 <- survest(calib_models_cvd[[3]], times = 10, newdata = df8)
observed9 <- survest(calib_models_cvd[[3]], times = 10, newdata = df9)
observed10 <- survest(calib_models_cvd[[3]], times = 10, newdata = df10)
observed11 <- survest(calib_models_cvd[[3]], times = 10, newdata = df11)
observed12 <- survest(calib_models_cvd[[3]], times = 10, newdata = df12)

obs_gr_off <- data.frame(obs = 1 - c(observed1$surv, observed2$surv, observed3$surv, 
                                     observed4$surv, observed5$surv, observed6$surv,
                                     observed7$surv, observed8$surv, observed9$surv, 
                                     observed10$surv, observed11$surv, observed12$surv),
                         upper = 1 - c(observed1$lower, observed2$lower, observed3$lower, 
                                       observed4$lower, observed5$lower, observed6$lower,
                                       observed7$lower, observed8$lower, observed9$lower, 
                                       observed10$lower, observed11$lower, observed12$lower),
                         lower = 1 - c(observed1$upper, observed2$upper, observed3$upper, 
                                       observed4$upper, observed5$upper, observed6$upper,
                                       observed7$upper, observed8$upper, observed9$upper, 
                                       observed10$upper, observed11$upper, observed12$upper),
                         pred = mod_calib_cvd_df$gr_risk_off_new)


obs_gr_off <- obs_gr_off[order(obs_gr_off$pred), ]

####        12.6 Globorisk-LAC laboratory-based#
observed1 <- survest(calib_models_cvd[[4]], times = 10, newdata = df1)
observed2 <- survest(calib_models_cvd[[4]], times = 10, newdata = df2)
observed3 <- survest(calib_models_cvd[[4]], times = 10, newdata = df3)
observed4 <- survest(calib_models_cvd[[4]], times = 10, newdata = df4)
observed5 <- survest(calib_models_cvd[[4]], times = 10, newdata = df5)
observed6 <- survest(calib_models_cvd[[4]], times = 10, newdata = df6)
observed7 <- survest(calib_models_cvd[[4]], times = 10, newdata = df7)
observed8 <- survest(calib_models_cvd[[4]], times = 10, newdata = df8)
observed9 <- survest(calib_models_cvd[[4]], times = 10, newdata = df9)
observed10 <- survest(calib_models_cvd[[4]], times = 10, newdata = df10)
observed11 <- survest(calib_models_cvd[[4]], times = 10, newdata = df11)
observed12 <- survest(calib_models_cvd[[4]], times = 10, newdata = df12)

obs_lac_lab <- data.frame(obs = 1 - c(observed1$surv, observed2$surv, observed3$surv, 
                                      observed4$surv, observed5$surv, observed6$surv,
                                      observed7$surv, observed8$surv, observed9$surv, 
                                      observed10$surv, observed11$surv, observed12$surv),
                          upper = 1 - c(observed1$lower, observed2$lower, observed3$lower, 
                                        observed4$lower, observed5$lower, observed6$lower,
                                        observed7$lower, observed8$lower, observed9$lower, 
                                        observed10$lower, observed11$lower, observed12$lower),
                          lower = 1 - c(observed1$upper, observed2$upper, observed3$upper, 
                                        observed4$upper, observed5$upper, observed6$upper,
                                        observed7$upper, observed8$upper, observed9$upper, 
                                        observed10$upper, observed11$upper, observed12$upper),
                          pred = mod_calib_cvd_df$gr_lac_lab_new)


obs_lac_lab <- obs_lac_lab[order(obs_lac_lab$pred), ]

####        12.7 Globorisk-LAC office-based#
observed1 <- survest(calib_models_cvd[[5]], times = 10, newdata = df1)
observed2 <- survest(calib_models_cvd[[5]], times = 10, newdata = df2)
observed3 <- survest(calib_models_cvd[[5]], times = 10, newdata = df3)
observed4 <- survest(calib_models_cvd[[5]], times = 10, newdata = df4)
observed5 <- survest(calib_models_cvd[[5]], times = 10, newdata = df5)
observed6 <- survest(calib_models_cvd[[5]], times = 10, newdata = df6)
observed7 <- survest(calib_models_cvd[[5]], times = 10, newdata = df7)
observed8 <- survest(calib_models_cvd[[5]], times = 10, newdata = df8)
observed9 <- survest(calib_models_cvd[[5]], times = 10, newdata = df9)
observed10 <- survest(calib_models_cvd[[5]], times = 10, newdata = df10)
observed11 <- survest(calib_models_cvd[[5]], times = 10, newdata = df11)
observed12 <- survest(calib_models_cvd[[5]], times = 10, newdata = df12)

obs_lac_off <- data.frame(obs = 1 - c(observed1$surv, observed2$surv, observed3$surv, 
                                      observed4$surv, observed5$surv, observed6$surv,
                                      observed7$surv, observed8$surv, observed9$surv, 
                                      observed10$surv, observed11$surv, observed12$surv),
                          upper = 1 - c(observed1$lower, observed2$lower, observed3$lower, 
                                        observed4$lower, observed5$lower, observed6$lower,
                                        observed7$lower, observed8$lower, observed9$lower, 
                                        observed10$lower, observed11$lower, observed12$lower),
                          lower = 1 - c(observed1$upper, observed2$upper, observed3$upper, 
                                        observed4$upper, observed5$upper, observed6$upper,
                                        observed7$upper, observed8$upper, observed9$upper, 
                                        observed10$upper, observed11$upper, observed12$upper),
                          pred = mod_calib_cvd_df$gr_lac_off_new)


obs_lac_off <- obs_lac_off[order(obs_lac_off$pred), ]

####        12.8 Framingham laboratory-based#
observed1 <- survest(calib_models_cvd[[6]], times = 10, newdata = df1)
observed2 <- survest(calib_models_cvd[[6]], times = 10, newdata = df2)
observed3 <- survest(calib_models_cvd[[6]], times = 10, newdata = df3)
observed4 <- survest(calib_models_cvd[[6]], times = 10, newdata = df4)
observed5 <- survest(calib_models_cvd[[6]], times = 10, newdata = df5)
observed6 <- survest(calib_models_cvd[[6]], times = 10, newdata = df6)
observed7 <- survest(calib_models_cvd[[6]], times = 10, newdata = df7)
observed8 <- survest(calib_models_cvd[[6]], times = 10, newdata = df8)
observed9 <- survest(calib_models_cvd[[6]], times = 10, newdata = df9)
observed10 <- survest(calib_models_cvd[[6]], times = 10, newdata = df10)
observed11 <- survest(calib_models_cvd[[6]], times = 10, newdata = df11)
observed12 <- survest(calib_models_cvd[[6]], times = 10, newdata = df12)

obs_fram_lab <- data.frame(obs = 1 - c(observed1$surv, observed2$surv, observed3$surv, 
                                       observed4$surv, observed5$surv, observed6$surv,
                                       observed7$surv, observed8$surv, observed9$surv, 
                                       observed10$surv, observed11$surv, observed12$surv),
                           upper = 1 - c(observed1$lower, observed2$lower, observed3$lower, 
                                         observed4$lower, observed5$lower, observed6$lower,
                                         observed7$lower, observed8$lower, observed9$lower, 
                                         observed10$lower, observed11$lower, observed12$lower),
                           lower = 1 - c(observed1$upper, observed2$upper, observed3$upper, 
                                         observed4$upper, observed5$upper, observed6$upper,
                                         observed7$upper, observed8$upper, observed9$upper, 
                                         observed10$upper, observed11$upper, observed12$upper),
                           pred = mod_calib_cvd_df$fram_risk_lab_new)


obs_fram_lab <- obs_fram_lab[order(obs_fram_lab$pred), ]

####        12.9 Framingham office-based#
observed1 <- survest(calib_models_cvd[[7]], times = 10, newdata = df1)
observed2 <- survest(calib_models_cvd[[7]], times = 10, newdata = df2)
observed3 <- survest(calib_models_cvd[[7]], times = 10, newdata = df3)
observed4 <- survest(calib_models_cvd[[7]], times = 10, newdata = df4)
observed5 <- survest(calib_models_cvd[[7]], times = 10, newdata = df5)
observed6 <- survest(calib_models_cvd[[7]], times = 10, newdata = df6)
observed7 <- survest(calib_models_cvd[[7]], times = 10, newdata = df7)
observed8 <- survest(calib_models_cvd[[7]], times = 10, newdata = df8)
observed9 <- survest(calib_models_cvd[[7]], times = 10, newdata = df9)
observed10 <- survest(calib_models_cvd[[7]], times = 10, newdata = df10)
observed11 <- survest(calib_models_cvd[[7]], times = 10, newdata = df11)
observed12 <- survest(calib_models_cvd[[7]], times = 10, newdata = df12)

obs_fram_off <- data.frame(obs = 1 - c(observed1$surv, observed2$surv, observed3$surv, 
                                       observed4$surv, observed5$surv, observed6$surv,
                                       observed7$surv, observed8$surv, observed9$surv, 
                                       observed10$surv, observed11$surv, observed12$surv),
                           upper = 1 - c(observed1$lower, observed2$lower, observed3$lower, 
                                         observed4$lower, observed5$lower, observed6$lower,
                                         observed7$lower, observed8$lower, observed9$lower, 
                                         observed10$lower, observed11$lower, observed12$lower),
                           lower = 1 - c(observed1$upper, observed2$upper, observed3$upper, 
                                         observed4$upper, observed5$upper, observed6$upper,
                                         observed7$upper, observed8$upper, observed9$upper, 
                                         observed10$upper, observed11$upper, observed12$upper),
                           pred = mod_calib_cvd_df$fram_risk_off_new)

obs_fram_off <- obs_fram_off[order(obs_fram_off$pred), ]

####        12.10 SCORE2#
observed1 <- survest(calib_models_cvd[[8]], times = 10, newdata = df1)
observed2 <- survest(calib_models_cvd[[8]], times = 10, newdata = df2)
observed3 <- survest(calib_models_cvd[[8]], times = 10, newdata = df3)
observed4 <- survest(calib_models_cvd[[8]], times = 10, newdata = df4)
observed5 <- survest(calib_models_cvd[[8]], times = 10, newdata = df5)
observed6 <- survest(calib_models_cvd[[8]], times = 10, newdata = df6)
observed7 <- survest(calib_models_cvd[[8]], times = 10, newdata = df7)
observed8 <- survest(calib_models_cvd[[8]], times = 10, newdata = df8)
observed9 <- survest(calib_models_cvd[[8]], times = 10, newdata = df9)
observed10 <- survest(calib_models_cvd[[8]], times = 10, newdata = df10)
observed11 <- survest(calib_models_cvd[[8]], times = 10, newdata = df11)
observed12 <- survest(calib_models_cvd[[8]], times = 10, newdata = df12)

obs_score <- data.frame(obs = 1 - c(observed1$surv, observed2$surv, observed3$surv, 
                                    observed4$surv, observed5$surv, observed6$surv,
                                    observed7$surv, observed8$surv, observed9$surv, 
                                    observed10$surv, observed11$surv, observed12$surv),
                        upper = 1 - c(observed1$lower, observed2$lower, observed3$lower, 
                                      observed4$lower, observed5$lower, observed6$lower,
                                      observed7$lower, observed8$lower, observed9$lower, 
                                      observed10$lower, observed11$lower, observed12$lower),
                        lower = 1 - c(observed1$upper, observed2$upper, observed3$upper, 
                                      observed4$upper, observed5$upper, observed6$upper,
                                      observed7$upper, observed8$upper, observed9$upper, 
                                      observed10$upper, observed11$upper, observed12$upper),
                        pred = mod_calib_cvd_df$score_risk_new)


obs_score <- obs_score[order(obs_score$pred), ]

####        12.11 WHO MI laboratory-based#
observed1 <- survest(calib_models_mi[[1]], times = 10, newdata = df1_mi)
observed2 <- survest(calib_models_mi[[1]], times = 10, newdata = df2_mi)
observed3 <- survest(calib_models_mi[[1]], times = 10, newdata = df3_mi)
observed4 <- survest(calib_models_mi[[1]], times = 10, newdata = df4_mi)
observed5 <- survest(calib_models_mi[[1]], times = 10, newdata = df5_mi)
observed6 <- survest(calib_models_mi[[1]], times = 10, newdata = df6_mi)
observed7 <- survest(calib_models_mi[[1]], times = 10, newdata = df7_mi)
observed8 <- survest(calib_models_mi[[1]], times = 10, newdata = df8_mi)
observed9 <- survest(calib_models_mi[[1]], times = 10, newdata = df9_mi)
observed10 <- survest(calib_models_mi[[1]], times = 10, newdata = df10_mi)
observed11 <- survest(calib_models_mi[[1]], times = 10, newdata = df11_mi)
observed12 <- survest(calib_models_mi[[1]], times = 10, newdata = df12_mi)

obs_who_mi_lab <- data.frame(obs = 1 - c(observed1$surv, observed2$surv, observed3$surv, 
                                         observed4$surv, observed5$surv, observed6$surv,
                                         observed7$surv, observed8$surv, observed9$surv, 
                                         observed10$surv, observed11$surv, observed12$surv),
                             upper = 1 - c(observed1$lower, observed2$lower, observed3$lower, 
                                           observed4$lower, observed5$lower, observed6$lower,
                                           observed7$lower, observed8$lower, observed9$lower, 
                                           observed10$lower, observed11$lower, observed12$lower),
                             lower = 1 - c(observed1$upper, observed2$upper, observed3$upper, 
                                           observed4$upper, observed5$upper, observed6$upper,
                                           observed7$upper, observed8$upper, observed9$upper, 
                                           observed10$upper, observed11$upper, observed12$upper),
                             pred = mod_calib_mi_df$who_risk_mi_lab_new)


obs_who_mi_lab <- obs_who_mi_lab[order(obs_who_mi_lab$pred), ]

####        12.12 WHO MI office-based#
observed1 <- survest(calib_models_mi[[2]], times = 10, newdata = df1_mi)
observed2 <- survest(calib_models_mi[[2]], times = 10, newdata = df2_mi)
observed3 <- survest(calib_models_mi[[2]], times = 10, newdata = df3_mi)
observed4 <- survest(calib_models_mi[[2]], times = 10, newdata = df4_mi)
observed5 <- survest(calib_models_mi[[2]], times = 10, newdata = df5_mi)
observed6 <- survest(calib_models_mi[[2]], times = 10, newdata = df6_mi)
observed7 <- survest(calib_models_mi[[2]], times = 10, newdata = df7_mi)
observed8 <- survest(calib_models_mi[[2]], times = 10, newdata = df8_mi)
observed9 <- survest(calib_models_mi[[2]], times = 10, newdata = df9_mi)
observed10 <- survest(calib_models_mi[[2]], times = 10, newdata = df10_mi)
observed11 <- survest(calib_models_mi[[2]], times = 10, newdata = df11_mi)
observed12 <- survest(calib_models_mi[[2]], times = 10, newdata = df12_mi)

obs_who_mi_off <- data.frame(obs = 1 - c(observed1$surv, observed2$surv, observed3$surv, 
                                         observed4$surv, observed5$surv, observed6$surv,
                                         observed7$surv, observed8$surv, observed9$surv, 
                                         observed10$surv, observed11$surv, observed12$surv),
                             upper = 1 - c(observed1$lower, observed2$lower, observed3$lower, 
                                           observed4$lower, observed5$lower, observed6$lower,
                                           observed7$lower, observed8$lower, observed9$lower, 
                                           observed10$lower, observed11$lower, observed12$lower),
                             lower = 1 - c(observed1$upper, observed2$upper, observed3$upper, 
                                           observed4$upper, observed5$upper, observed6$upper,
                                           observed7$upper, observed8$upper, observed9$upper, 
                                           observed10$upper, observed11$upper, observed12$upper),
                             pred = mod_calib_mi_df$who_risk_mi_off_new)


obs_who_mi_off <- obs_who_mi_off[order(obs_who_mi_off$pred), ]

####        12.13 WHO stroke laboratory-based#
observed1 <- survest(calib_models_str[[1]], times = 10, newdata = df1_str)
observed2 <- survest(calib_models_str[[1]], times = 10, newdata = df2_str)
observed3 <- survest(calib_models_str[[1]], times = 10, newdata = df3_str)
observed4 <- survest(calib_models_str[[1]], times = 10, newdata = df4_str)
observed5 <- survest(calib_models_str[[1]], times = 10, newdata = df5_str)
observed6 <- survest(calib_models_str[[1]], times = 10, newdata = df6_str)
observed7 <- survest(calib_models_str[[1]], times = 10, newdata = df7_str)
observed8 <- survest(calib_models_str[[1]], times = 10, newdata = df8_str)
observed9 <- survest(calib_models_str[[1]], times = 10, newdata = df9_str)
observed10 <- survest(calib_models_str[[1]], times = 10, newdata = df10_str)
observed11 <- survest(calib_models_str[[1]], times = 10, newdata = df11_str)
observed12 <- survest(calib_models_str[[1]], times = 10, newdata = df12_str)

obs_who_str_lab <- data.frame(obs = 1 - c(observed1$surv, observed2$surv, observed3$surv, 
                                          observed4$surv, observed5$surv, observed6$surv,
                                          observed7$surv, observed8$surv, observed9$surv, 
                                          observed10$surv, observed11$surv, observed12$surv),
                              upper = 1 - c(observed1$lower, observed2$lower, observed3$lower, 
                                            observed4$lower, observed5$lower, observed6$lower,
                                            observed7$lower, observed8$lower, observed9$lower, 
                                            observed10$lower, observed11$lower, observed12$lower),
                              lower = 1 - c(observed1$upper, observed2$upper, observed3$upper, 
                                            observed4$upper, observed5$upper, observed6$upper,
                                            observed7$upper, observed8$upper, observed9$upper, 
                                            observed10$upper, observed11$upper, observed12$upper),
                              pred = mod_calib_str_df$who_risk_str_lab_new)


obs_who_str_lab <- obs_who_str_lab[order(obs_who_str_lab$pred), ]

####        12.14 WHO stroke office-based#
observed1 <- survest(calib_models_str[[2]], times = 10, newdata = df1_str)
observed2 <- survest(calib_models_str[[2]], times = 10, newdata = df2_str)
observed3 <- survest(calib_models_str[[2]], times = 10, newdata = df3_str)
observed4 <- survest(calib_models_str[[2]], times = 10, newdata = df4_str)
observed5 <- survest(calib_models_str[[2]], times = 10, newdata = df5_str)
observed6 <- survest(calib_models_str[[2]], times = 10, newdata = df6_str)
observed7 <- survest(calib_models_str[[2]], times = 10, newdata = df7_str)
observed8 <- survest(calib_models_str[[2]], times = 10, newdata = df8_str)
observed9 <- survest(calib_models_str[[2]], times = 10, newdata = df9_str)
observed10 <- survest(calib_models_str[[2]], times = 10, newdata = df10_str)
observed11 <- survest(calib_models_str[[2]], times = 10, newdata = df11_str)
observed12 <- survest(calib_models_str[[2]], times = 10, newdata = df12_str)

obs_who_str_off <- data.frame(obs = 1 - c(observed1$surv, observed2$surv, observed3$surv, 
                                          observed4$surv, observed5$surv, observed6$surv,
                                          observed7$surv, observed8$surv, observed9$surv, 
                                          observed10$surv, observed11$surv, observed12$surv),
                              upper = 1 - c(observed1$lower, observed2$lower, observed3$lower, 
                                            observed4$lower, observed5$lower, observed6$lower,
                                            observed7$lower, observed8$lower, observed9$lower, 
                                            observed10$lower, observed11$lower, observed12$lower),
                              lower = 1 - c(observed1$upper, observed2$upper, observed3$upper, 
                                            observed4$upper, observed5$upper, observed6$upper,
                                            observed7$upper, observed8$upper, observed9$upper, 
                                            observed10$upper, observed11$upper, observed12$upper),
                              pred = mod_calib_str_df$who_risk_str_off_new)


obs_who_str_off <- obs_who_str_off[order(obs_who_str_off$pred), ]

####        12.15 CSV export #
#Model label in each df
obs_gr_fat$type <- c("Globorisk Fatal")
obs_gr_lab$type <- c("Globorisk laboratory-based")
obs_gr_off$type <- c("Globorisk office-based")
obs_lac_lab$type <- c("Globorisk-LAC laboratory-based")
obs_lac_off$type <- c("Globorisk-LAC office-based")
obs_fram_lab$type <- c("Framingham laboratory-based")
obs_fram_off$type <- c("Framingham office-based")
obs_score$type <- c("SCORE2")
obs_who_mi_lab$type <- c("WHO MI laboratory-based")
obs_who_mi_off$type <- c("WHO MI office-based")
obs_who_str_lab$type <- c("WHO stroke laboratory-based")
obs_who_str_off$type <- c("WHO stroke office-based")

#All df together
list_calib_df <- list(obs_gr_fat, obs_gr_lab, obs_gr_off, obs_lac_lab, obs_lac_off,
                      obs_fram_lab, obs_fram_off, obs_score, obs_who_mi_lab, obs_who_mi_off,
                      obs_who_str_lab, obs_who_str_off)

names(list_calib_df) <- c("obs_gr_fat", "obs_gr_lab", "obs_gr_off", "obs_lac_lab", "obs_lac_off",
                          "obs_fram_lab", "obs_fram_off", "obs_score", "obs_who_mi_lab", "obs_who_mi_off",
                          "obs_who_str_lab", "obs_who_str_off")

obs_total <- do.call(rbind, list_calib_df)

#CSV files
walk2(list_calib_df, names(list_calib_df), 
      ~ write.csv(.x, paste0("~/Desktop/", .y, ".csv"), row.names = FALSE))
readr::write_csv(obs_total, "~/Desktop/obs_total.csv")

#------- Prior code ----
#### 10.1 DCA FLB ####
DfMod_FLB_GR <- broom::augment(coxFLB_GR, newdata = FLB_mcps %>% mutate(etime = 10), type.predict = "expected" ) %>% mutate(pr_globorisk_10 = 1 - exp(-.fitted)) %>% select(-.fitted, -.se.fit)
DfMod_FLB_Age <- broom::augment(coxFLB_A, newdata = FLB_mcps %>% mutate(etime = 10), type.predict = "expected" ) %>% mutate(pr_A_10 = 1 - exp(-.fitted) ) %>% select(PATID, pr_A_10)
DfModFLB = DfMod_FLB_GR %>% 
  full_join(DfMod_FLB_Age, by = "PATID") 
color_palette = c(
 "Treat None" = "black",
 "Treat All" = "#80796BFF",
 "Framingham" = "#374E55FF",
 "Globorisk" = "#DF8F44FF",
 "Globorisk-LAC" = "#00A1D5FF",
 "WHO" = "#B24745FF",
 "SCORE2" = "#79AF97FF",
 "Age" = "#6A6599FF"
)

dcaFLB = dca(Surv(etime,event) ~ pr_globorisk_10 + pr_A_10,
             data = DfModFLB,
             time = 10,
             thresholds = seq(0, 0.20, by = 0.01),
             label = list(pr_globorisk_10 = "Globorisk",
                          pr_A_10 = "Age")) %>% plot(smooth = T) +
             scale_color_manual(values = color_palette) +
             ggtitle("FLB (n = 113,545)") +
             theme_classic()
                           
netbenefit_FLB_GR = dcaFLB$data %>% as_tibble() %>%
 filter(threshold %in% seq(0, 0.2, by = 0.05)) %>%
 select(variable, threshold, net_benefit) %>%
 pivot_wider(id_cols = threshold, 
             names_from = variable,
             values_from = net_benefit)
Tabla_FLB_DCA= flextable(netbenefit_FLB_GR, theme_fun = theme_vanilla)
delta_FLB_GR = (dcaFLB$data[64:84,c(4,9)]) %>% rename(nb_A = net_benefit) %>%
               mutate(nb_GR = as.numeric(dcaFLB$data[43:63,9]$net_benefit)) %>% 
               mutate(delta_nb = as.numeric(nb_GR - nb_A)) %>% 
               mutate(Model = "Globorisk") %>%
               ggplot(mapping = aes(x = threshold, y = delta_nb)) + 
               geom_line(aes(colour = Model),size = 1) +
               geom_hline(yintercept = 0,linetype="dashed",color = "grey") + 
               theme_classic() + 
               scale_color_manual(values = color_palette) +
               labs(x = "Threshold", y = "Delta Net Benefit", title = "FLB (n = 113,545)") +
               scale_x_continuous(labels = scales::percent)

#### 10.2 DCA NFOB ####
DfMod_NFOB_FR <- broom::augment(coxNFOB_F, newdata = NFOB_mcps %>% mutate(etime = 10), type.predict = "expected" ) %>% mutate(pr_fr_10 = 1 - exp(-.fitted) ) %>% select(-.fitted, -.se.fit)
DfMod_NFOB_GR <- broom::augment(coxNFOB_GR, newdata = NFOB_mcps %>% mutate(etime = 10), type.predict = "expected" ) %>% mutate(pr_globorisk_10 = 1 - exp(-.fitted) ) %>% select(PATID, pr_globorisk_10)
DfMod_NFOB_GL <- broom::augment(coxNFOB_GL, newdata = NFOB_mcps %>% mutate(etime = 10), type.predict = "expected" ) %>% mutate(pr_globolac_10 = 1 - exp(-.fitted) ) %>% select(PATID, pr_globolac_10)
DfMod_NFOB_W <- broom::augment(coxNFOB_OMS, newdata = NFOB_mcps %>% mutate(etime = 10), type.predict = "expected" ) %>% mutate(pr_W_10 = 1 - exp(-.fitted) ) %>% select(PATID, pr_W_10)
DfMod_NFOB_Age <- broom::augment(coxNFOB_A, newdata = NFOB_mcps %>% mutate(etime = 10), type.predict = "expected" ) %>% mutate(pr_A_10 = 1 - exp(-.fitted) ) %>% select(PATID, pr_A_10)
DfModNFOB = DfMod_NFOB_FR %>% 
  full_join(DfMod_NFOB_GR, by = "PATID") %>%
  full_join(DfMod_NFOB_GL, by = "PATID") %>% 
  full_join(DfMod_NFOB_W, by = "PATID") %>% 
  full_join(DfMod_NFOB_Age, by = "PATID") 

dcaNFOB = dca(Surv(etime,event) ~ pr_fr_10 + pr_globorisk_10 + pr_globolac_10 + pr_W_10  + pr_A_10,
              data = DfModNFOB, 
              time = 10,
              thresholds = seq(0, 0.20, by = 0.01),
              label = list(pr_fr_10 = "Framingham",pr_globorisk_10 = "Globorisk",pr_globolac_10 = "Globorisk-LAC",pr_W_10 = "WHO", pr_A_10 = "Age")) %>% 
              plot(smooth=T) +
              scale_color_manual(values = color_palette) +
              ggtitle("NFOB (n = 8,061)") + 
              theme_classic()

netbenefit_NFOB = dcaNFOB$data %>% as_tibble() %>%
 filter(threshold %in% seq(0, 0.2, by = 0.05)) %>%
 select(variable, threshold, net_benefit) %>%
 pivot_wider(id_cols = threshold, 
             names_from = variable,
             values_from = net_benefit)

Tabla_NFOB= flextable(netbenefit_NFOB, theme_fun = theme_vanilla)
df_delta_NFOB = as.data.frame(dcaNFOB$data[c(43:63,64:84,85:105,106:126),c(1,4,9)])
df_delta_NFOB$delta_nb = NA
df_delta_NFOB$delta_nb[1:21] = df_delta_NFOB$net_benefit[1:21] - dcaNFOB$data$net_benefit[127:147]
df_delta_NFOB$delta_nb[22:42] = df_delta_NFOB$net_benefit[22:42] - dcaNFOB$data$net_benefit[127:147]
df_delta_NFOB$delta_nb[43:63] = df_delta_NFOB$net_benefit[43:63] - dcaNFOB$data$net_benefit[127:147]
df_delta_NFOB$delta_nb[64:84] = df_delta_NFOB$net_benefit[64:84] - dcaNFOB$data$net_benefit[127:147]
colnames(df_delta_NFOB)[1] = "Model"
df_delta_NFOB$Model[1:21] = "Framingham"
df_delta_NFOB$Model[22:42] = "Globorisk"
df_delta_NFOB$Model[43:63] = "Globorisk-LAC"
df_delta_NFOB$Model[64:84] = "WHO"

delta_NFOB =  ggplot(df_delta_NFOB, mapping = aes(x = threshold)) +
 geom_line(aes(y = delta_nb, colour = Model)) + 
 geom_hline(yintercept = 0,linetype="dashed",color = "grey") + 
 labs(x = "Threshold", y = "Delta Net Benefit", title = "NFOB (n = 8,061)") + 
 theme_classic() +
 scale_color_manual(values = color_palette) +
 scale_x_continuous(labels = scales::percent)

#### 10.3 DCA NFLB ####
DfMod_NFLB_FR <- broom::augment(coxNFLB_F, newdata = NFLB_mcps %>% mutate(etime = 10), type.predict = "expected" ) %>% mutate(pr_fr_10 = 1 - exp(-.fitted) ) %>% select(-.fitted, -.se.fit)
DfMod_NFLB_GR <- broom::augment(coxNFLB_GR, newdata = NFLB_mcps %>% mutate(etime = 10), type.predict = "expected" ) %>% mutate(pr_globorisk_10 = 1 - exp(-.fitted) ) %>% select(PATID, pr_globorisk_10)
DfMod_NFLB_GL <- broom::augment(coxNFLB_GL, newdata = NFLB_mcps %>% mutate(etime = 10), type.predict = "expected" ) %>% mutate(pr_globolac_10 = 1 - exp(-.fitted) ) %>% select(PATID, pr_globolac_10)
DfMod_NFLB_W <- broom::augment(coxNFLB_OMS, newdata = NFLB_mcps %>% mutate(etime = 10), type.predict = "expected" ) %>% mutate(pr_W_10 = 1 - exp(-.fitted) ) %>% select(PATID, pr_W_10)
DfMod_NFLB_Sc2 <- broom::augment(coxNFLB_Sc2, newdata = NFLB_mcps %>% mutate(etime = 10), type.predict = "expected" ) %>% mutate(pr_Sc2_10 = 1 - exp(-.fitted) ) %>% select(PATID, pr_Sc2_10)
DfMod_NFLB_Age <- broom::augment(coxNFLB_A, newdata = NFLB_mcps %>% mutate(etime = 10), type.predict = "expected" ) %>% mutate(pr_A_10 = 1 - exp(-.fitted) ) %>% select(PATID, pr_A_10)
DfModNFLB = DfMod_NFLB_FR %>% 
  full_join(DfMod_NFLB_GR, by = "PATID") %>% 
  full_join(DfMod_NFLB_GL, by = "PATID") %>% 
  full_join(DfMod_NFLB_W, by = "PATID") %>% 
  full_join(DfMod_NFLB_Sc2, by = "PATID") %>% 
  full_join(DfMod_NFLB_Age, by = "PATID") 

dcaNFLB = dca(Surv(etime,event) ~ pr_fr_10 + pr_globorisk_10+ pr_globolac_10 + pr_W_10 + pr_Sc2_10 + pr_A_10,
              data = DfModNFLB,
              time = 10,
              thresholds = seq(0, 0.20, by = 0.01),
              label = list(pr_fr_10 = "Framingham", pr_globorisk_10 = "Globorisk",pr_globolac_10 = "Globorisk-LAC",pr_W_10 = "WHO",pr_Sc2_10 = "SCORE2", pr_A_10 = "Age")) %>% 
              plot(smooth=T) + 
              scale_color_manual(values = color_palette) +
              ggtitle("NFLB (n = 3,936)") +
              theme_classic()

netbenefit_NFLB = dcaNFLB$data %>% as_tibble() %>%
 filter(threshold %in% seq(0, 0.2, by = 0.05)) %>%
 select(variable, threshold, net_benefit) %>%
 pivot_wider(id_cols = threshold, 
             names_from = variable,
             values_from = net_benefit)

Tabla_NFLB= flextable(netbenefit_NFLB, theme_fun = theme_vanilla)
df_delta_NFLB = as.data.frame(dcaNFLB$data[c(43:63,64:84,85:105,106:126,127:147),c(1,4,9)])
df_delta_NFLB$delta_nb = NA
df_delta_NFLB$delta_nb[1:21] = df_delta_NFLB$net_benefit[1:21] - dcaNFLB$data$net_benefit[127:147]
df_delta_NFLB$delta_nb[22:42] = df_delta_NFLB$net_benefit[22:42] - dcaNFLB$data$net_benefit[127:147]
df_delta_NFLB$delta_nb[43:63] = df_delta_NFLB$net_benefit[43:63] - dcaNFLB$data$net_benefit[127:147]
df_delta_NFLB$delta_nb[64:84] = df_delta_NFLB$net_benefit[64:84] - dcaNFLB$data$net_benefit[127:147]
df_delta_NFLB$delta_nb[85:105] = df_delta_NFLB$net_benefit[64:84] - dcaNFLB$data$net_benefit[127:147]
colnames(df_delta_NFLB)[1] = "Model"
df_delta_NFLB$Model[1:21] = "Framingham"
df_delta_NFLB$Model[22:42] = "Globorisk"
df_delta_NFLB$Model[43:63] = "Globorisk-LAC"
df_delta_NFLB$Model[64:84] = "WHO"
df_delta_NFLB$Model[85:105] = "SCORE2"

delta_NFLB =  ggplot(df_delta_NFLB, mapping = aes(x = threshold)) +
 geom_line(aes(y = delta_nb, colour = Model)) + 
 geom_hline(yintercept = 0,linetype="dashed",color = "grey") + 
 labs(x = "Threshold", y = "Delta Net Benefit", title = "NFLB (n = 3,936)") + 
 scale_color_manual(values = color_palette) + 
 theme_classic() +
 scale_x_continuous(labels = scales::percent)
#### 10.4 DCA NFOB_F ####
DfMod_NFOBF_FR <- broom::augment(coxNFOBF_F, newdata = NFOB_F_mcps %>% mutate(etime = 10), type.predict = "expected" ) %>% mutate(pr_fr_10 = 1 - exp(-.fitted) ) %>% select(-.fitted, -.se.fit)
DfMod_NFOBF_GR <- broom::augment(coxNFOBF_GR, newdata = NFOB_F_mcps %>% mutate(etime = 10), type.predict = "expected" ) %>% mutate(pr_globorisk_10 = 1 - exp(-.fitted) ) %>% select(PATID, pr_globorisk_10)
DfMod_NFOBF_GL <- broom::augment(coxNFOBF_GL, newdata = NFOB_F_mcps %>% mutate(etime = 10), type.predict = "expected" ) %>% mutate(pr_globolac_10 = 1 - exp(-.fitted) ) %>% select(PATID, pr_globolac_10)
DfMod_NFOBF_W <- broom::augment(coxNFOBF_OMS, newdata = NFOB_F_mcps %>% mutate(etime = 10), type.predict = "expected" ) %>% mutate(pr_W_10 = 1 - exp(-.fitted) ) %>% select(PATID, pr_W_10)
DfMod_NFOBF_Age <- broom::augment(coxNFOBF_A, newdata = NFOB_F_mcps %>% mutate(etime = 10), type.predict = "expected" ) %>% mutate(pr_A_10 = 1 - exp(-.fitted) ) %>% select(PATID, pr_A_10)
DfModNFOB_F = DfMod_NFOBF_FR %>% 
 full_join(DfMod_NFOBF_GR, by = "PATID") %>%
 full_join(DfMod_NFOBF_GL, by = "PATID") %>% 
 full_join(DfMod_NFOBF_W, by = "PATID") %>% 
 full_join(DfMod_NFOBF_Age, by = "PATID") 

dcaNFOB_F = dca(Surv(etime,event) ~ pr_fr_10 + pr_globorisk_10 + pr_globolac_10 + pr_W_10  + pr_A_10, 
            data = DfModNFOB_F,
            time = 10,thresholds = seq(0, 0.20, by = 0.01),
            label = list(pr_fr_10 = "Framingham",pr_globorisk_10 = "Globorisk",pr_globolac_10 = "Globorisk-LAC",pr_W_10 = "WHO", pr_A_10 = "Age")) %>% 
            plot(smooth=T) + 
            scale_color_manual(values = color_palette) + 
            ggtitle("NFOB_F (n = 118,564)") + 
            theme_classic()

netbenefit_NFOB_F = dcaNFOB_F$data %>% as_tibble() %>%
 filter(threshold %in% seq(0, 0.2, by = 0.05)) %>%
 select(variable, threshold, net_benefit) %>%
 pivot_wider(id_cols = threshold, 
             names_from = variable,
             values_from = net_benefit)

Tabla_NFOB_F= flextable(netbenefit_NFOB_F, theme_fun = theme_vanilla)
df_delta_NFOB_F = as.data.frame(dcaNFOB_F$data[c(43:63,64:84,85:105,106:126),c(1,4,9)])
df_delta_NFOB_F$delta_nb = NA
df_delta_NFOB_F$delta_nb[1:21] = df_delta_NFOB_F$net_benefit[1:21] - dcaNFOB_F$data$net_benefit[127:147]
df_delta_NFOB_F$delta_nb[22:42] = df_delta_NFOB_F$net_benefit[22:42] - dcaNFOB_F$data$net_benefit[127:147]
df_delta_NFOB_F$delta_nb[43:63] = df_delta_NFOB_F$net_benefit[43:63] - dcaNFOB_F$data$net_benefit[127:147]
df_delta_NFOB_F$delta_nb[64:84] = df_delta_NFOB_F$net_benefit[64:84] - dcaNFOB_F$data$net_benefit[127:147]
colnames(df_delta_NFOB_F)[1] = "Model"
df_delta_NFOB_F$Model[1:21] = "Framingham"
df_delta_NFOB_F$Model[22:42] = "Globorisk"
df_delta_NFOB_F$Model[43:63] = "Globorisk-LAC"
df_delta_NFOB_F$Model[64:84] = "WHO"

delta_NFOB_F =  ggplot(df_delta_NFOB_F, mapping = aes(x = threshold)) +
 geom_line(aes(y = delta_nb, colour = Model)) + 
 geom_hline(yintercept = 0,linetype="dashed",color = "grey") + 
 labs(x = "Threshold", y = "Delta Net Benefit", title = "NFOB_F (n = 118,564)") +
 scale_color_manual(values = color_palette) +
 theme_classic() +
 scale_x_continuous(labels = scales::percent)

#### 10.5 DCA NFLB_F ####
DfMod_NFLBF_FR <- broom::augment(coxNFLBF_F, newdata = NFLB_F_mcps %>% mutate(etime = 10), type.predict = "expected" ) %>% mutate(pr_fr_10 = 1 - exp(-.fitted) ) %>% select(-.fitted, -.se.fit)
DfMod_NFLBF_GR <- broom::augment(coxNFLBF_GR, newdata = NFLB_F_mcps %>% mutate(etime = 10), type.predict = "expected" ) %>% mutate(pr_globorisk_10 = 1 - exp(-.fitted) ) %>% select(PATID, pr_globorisk_10)
DfMod_NFLBF_GL <- broom::augment(coxNFLBF_GL, newdata = NFLB_F_mcps %>% mutate(etime = 10), type.predict = "expected" ) %>% mutate(pr_globolac_10 = 1 - exp(-.fitted) ) %>% select(PATID, pr_globolac_10)
DfMod_NFLBF_W <- broom::augment(coxNFLBF_OMS, newdata = NFLB_F_mcps %>% mutate(etime = 10), type.predict = "expected" ) %>% mutate(pr_W_10 = 1 - exp(-.fitted) ) %>% select(PATID, pr_W_10)
DfMod_NFLBF_Sc2 <- broom::augment(coxNFLBF_Sc2, newdata = NFLB_F_mcps %>% mutate(etime = 10), type.predict = "expected" ) %>% mutate(pr_Sc2_10 = 1 - exp(-.fitted) ) %>% select(PATID, pr_Sc2_10)
DfMod_NFLBF_Age <- broom::augment(coxNFLBF_A, newdata = NFLB_F_mcps %>% mutate(etime = 10), type.predict = "expected" ) %>% mutate(pr_A_10 = 1 - exp(-.fitted) ) %>% select(PATID, pr_A_10)
DfModNFLB_F = DfMod_NFLBF_FR %>% 
 full_join(DfMod_NFLBF_GR, by = "PATID") %>% 
 full_join(DfMod_NFLBF_GL, by = "PATID") %>% 
 full_join(DfMod_NFLBF_W, by = "PATID") %>% 
 full_join(DfMod_NFLBF_Sc2, by = "PATID") %>% 
 full_join(DfMod_NFLBF_Age, by = "PATID") 

dcaNFLB_F = dca(Surv(etime,event) ~ pr_fr_10 + pr_globorisk_10+ pr_globolac_10 + pr_W_10 + pr_Sc2_10 + pr_A_10,data = DfModNFLB_F,
                time = 10,
                thresholds = seq(0, 0.20, by = 0.01),
                label = list(pr_fr_10 = "Framingham", pr_globorisk_10 = "Globorisk",pr_globolac_10 = "Globorisk-LAC",pr_W_10 = "WHO",pr_Sc2_10 = "SCORE2", pr_A_10 = "Age")) %>% 
                plot(smooth=T) + 
                ggtitle("NFLB_F (n = 113,545)") + 
                scale_color_manual(values = color_palette) +
                theme_classic()

netbenefit_NFLB_F = dcaNFLB_F$data %>% as_tibble() %>%
 filter(threshold %in% seq(0, 0.2, by = 0.05)) %>%
 select(variable, threshold, net_benefit) %>%
 pivot_wider(id_cols = threshold, 
             names_from = variable,
             values_from = net_benefit)

Tabla_NFLB_F= flextable(netbenefit_NFLB_F, theme_fun = theme_vanilla)
df_delta_NFLB_F = as.data.frame(dcaNFLB_F$data[c(43:63,64:84,85:105,106:126,127:147),c(1,4,9)])
df_delta_NFLB_F$delta_nb = NA
df_delta_NFLB_F$delta_nb[1:21] = df_delta_NFLB_F$net_benefit[1:21] - dcaNFLB_F$data$net_benefit[127:147]
df_delta_NFLB_F$delta_nb[22:42] = df_delta_NFLB_F$net_benefit[22:42] - dcaNFLB_F$data$net_benefit[127:147]
df_delta_NFLB_F$delta_nb[43:63] = df_delta_NFLB_F$net_benefit[43:63] - dcaNFLB_F$data$net_benefit[127:147]
df_delta_NFLB_F$delta_nb[64:84] = df_delta_NFLB_F$net_benefit[64:84] - dcaNFLB_F$data$net_benefit[127:147]
df_delta_NFLB_F$delta_nb[85:105] = df_delta_NFLB_F$net_benefit[64:84] - dcaNFLB_F$data$net_benefit[127:147]
colnames(df_delta_NFLB_F)[1] = "Model"
df_delta_NFLB_F$Model[1:21] = "Framingham"
df_delta_NFLB_F$Model[22:42] = "Globorisk"
df_delta_NFLB_F$Model[43:63] = "Globorisk-LAC"
df_delta_NFLB_F$Model[64:84] = "WHO"
df_delta_NFLB_F$Model[85:105] = "SCORE2"

delta_NFLB_F =  ggplot(df_delta_NFLB_F, mapping = aes(x = threshold)) +
 geom_line(aes(y = delta_nb, colour = Model)) + 
 geom_hline(yintercept = 0,linetype="dashed",color = "grey") + 
 labs(x = "Threshold", y = "Delta Net Benefit", title = "NFLB_F (n = 113,545)") + 
 scale_color_manual(values = color_palette) + 
 theme_classic() +
 scale_x_continuous(labels = scales::percent)

#### Figura 1 y Suplementaria 1 (AUC) #### 
f1<-FigureNFLBF_AUC+theme(legend.position = "top")
leg<-get_legend(f1)
fig1a<-ggarrange(FigureNFOBF_AUC, FigureNFLBF_AUC, FigureFLB_AUC, labels=c("A", "B", "C"), ncol=3, nrow=1, legend.grob = leg)
#fig1b<-ggarrange(NULL,FigureNFOB_AUC,FigureNFLB_AUC,NULL, labels=c("", "D", "E", ""), ncol=4, nrow=1, widths=c(0.16, 0.33, 0.33, 0.16))
#figure_AUC<-ggarrange(fig1a, fig1b, ncol=1, nrow=2)
figure_AUC = annotate_figure(fig1a, top = text_grob("Figure 1. Area under the curve", face = "bold", size = 14),
                            bottom = text_grob("FLB: Fatal Laboratory-Based; NFOB-F: Non-Fatal Office-Based with Fatal Events; NFLB-F: Non-Fatal Laboratory-Based with Fatal Events", size = 6))
ggsave(fig1a,filename = "Figure1.jpg", 
       width = 30, 
       height = 13,
       units=c("cm"),
       dpi = 300,
       limitsize = FALSE)

f2<-FigureNFLB_AUC+theme(legend.position = "top")
leg2<-get_legend(f2)
fig1b<-ggarrange(FigureNFOB_AUC,FigureNFLB_AUC, labels=c("A", "B"), ncol=2, nrow=1, legend.grob = leg2)
figure_AUC2 = annotate_figure(fig1b, top = text_grob("Supplementary Figure 1. Area under the curve", face = "bold", size = 14),
                             bottom = text_grob("NFOB: Non-Fatal Office-Based with Non-Fatal Events; NFLB: Non-Fatal Laboratory-Based with Non-Fatal Events", size = 6))

ggsave(fig1b,filename = "FigureS1.jpg", 
       width = 20, 
       height = 11,
       units=c("cm"),
       dpi = 300,
       limitsize = FALSE)

#### Figura 2 y Suplementaria 2 (Calibración tiempo fijo) #### 
fig2a = ggarrange(cal_NFOBF_FR_FT, cal_NFOBF_GR_FT, cal_NFOBF_GRLAC_FT, cal_NFOBF_OMS_FT,cal_FLB_GR_FT, labels = c("Framingham", "Globorisk", "Globorisk-LAC", "WHO", "Globorisk-Fatal"), ncol=5, nrow=1)  
fig2a = annotate_figure(fig2a, top = text_grob("A. NFOB-F (n = 118,565) and FLB (n = 113,545)", face = "bold", size = 20))
fig2b = ggarrange(cal_NFLBF_FR_FT, cal_NFLBF_GR_FT, cal_NFLBF_GRLAC_FT, cal_NFLBF_OMS_FT, cal_NFLBF_SC2_FT, labels = c("Framingham", "Globorisk", "Globorisk-LAC", "WHO", "SCORE2"),ncol=5, nrow=1) 
fig2b = annotate_figure(fig2b, top = text_grob("B. NFLB-F (n = 113,545)", face = "bold", size = 20))

figure_cal_FT = ggarrange(fig2a,fig2b,ncol=1,nrow=2)

ggsave(figure_cal_FT, filename="Figure2.jpg",
       width = 65,
       height = 25,
       units = c("cm"),
       dpi = 300,
       limitsize = FALSE)

fig2d = ggarrange(NULL,cal_NFOB_FR_FT, cal_NFOB_GR_FT, cal_NFOB_GRLAC_FT, cal_NFOB_OMS_FT,NULL,labels=c("","Framingham","Globorisk","Globorisk-LAC","WHO",""),ncol=6,nrow=1, widths = c(0.1,0.2,0.2,0.2,0.2,0.1)) 
fig2d = annotate_figure(fig2d, top = text_grob("A. NFOB (n = 8,061)", face = "bold", size = 20))
fig2e = ggarrange(cal_NFLB_FR_FT, cal_NFLB_GR_FT, cal_NFLB_GRLAC_FT, cal_NFLB_OMS_FT, cal_NFLB_SC2_FT,labels = c("Framingham", "Globorisk","Globorisk-LAC","WHO","SCORE2"),ncol=5,nrow=1) 
fig2e = annotate_figure(fig2e, top = text_grob("E. NFLB (n = 7,801)", face = "bold", size = 20))
figure_cal_FT = ggarrange(fig2d,fig2e,ncol=1,nrow=2)
figure_cal_FT2 = annotate_figure(figure_cal_FT2, top = text_grob("Supplementary Figure 2. Fixed time moderate calibration", face = "bold", size = 30),
                                bottom = text_grob("NFOB: Non-Fatal Office-Based; NFLB: Non-Fatal Laboratory-Based", size = 15))

ggsave(figure_cal_FT, filename="FigureS2.jpg",
       width = 65,
       height = 25,
       units = c("cm"),
       dpi = 300,
       limitsize = FALSE)

#### Figura 3 y Suplementaria 3 (Calibración rango de tiempo) #### 
fig3a = ggarrange(NFOBF_FR_CAL_TR, NFOBF_GR_CAL_TR, NFOBF_GRLAC_CAL_TR, NFOBF_WHO_CAL_TR,FLB_GR_CAL_TR, labels = c("Framingham", "Globorisk", "Globorisk-LAC", "WHO", "Globorisk-Fatal"), ncol=5, nrow=1)
fig3a = annotate_figure(fig3a, top = text_grob("A. NFOB_F (n = 118,565) and FLB (n = 113,545)", face = "bold", size = 20))
fig3b = ggarrange(NFLBF_FR_CAL_TR, NFLBF_GR_CAL_TR, NFLBF_GRLAC_CAL_TR, NFLBF_WHO_CAL_TR, NFLBF_SC2_CAL_TR, labels = c("Framingham", "Globorisk", "Globorisk-LAC", "WHO", "SCORE2"),ncol=5, nrow=1)
fig3b = annotate_figure(fig3b, top = text_grob("B. NFLB_F (n = 113,545)", face = "bold", size = 20))
figure_cal_T = ggarrange(fig3a,NULL,fig3b,ncol=1,nrow=3, heights = c(0.475,0.05, 0.475))
figure_cal_TR = annotate_figure(figure_cal_TR, top = text_grob("Figure 3. Time Range Moderate Calibration", face = "bold", size = 30),
                                bottom = text_grob("FLB: Fatal Laboratory-Based; NFOB_F: Non-Fatal Office-Based with Fatal Events; NFLB_F: Non-Fatal Laboratory-Based with Fatal Events", size = 15))

ggsave(figure_cal_T, filename="Figure3.jpg",
       width = 50,
       height = 20,
       units = c("cm"),
       dpi = 300,
       limitsize = FALSE)

fig3d = ggarrange(NFOB_FR_CAL_TR, NFOB_GR_CAL_TR, NFOB_GRLAC_CAL_TR, NFOB_OMS_CAL_TR,NULL,labels=c("Framingham","Globorisk","Globorisk-LAC","WHO",""),ncol=5,nrow=1)
fig3d = annotate_figure(fig3d, top = text_grob("D. NFOB (n = 8,061)", face = "bold", size = 20))
fig3e = ggarrange(NFLB_FR_CAL_TR, NFLB_GR_CAL_TR, NFLB_GRLAC_CAL_TR, NFLB_WHO_CAL_TR, NFLB_SC2_CAL_TR,labels = c("Framingham", "Globorisk","Globorisk-LAC","WHO","SCORE2"),ncol=5,nrow=1)
fig3e = annotate_figure(fig3e, top = text_grob("E. NFLB (3,936)", face = "bold", size = 20))
figure_cal_T = ggarrange(fig3d,fig3e,
                          ncol=1,nrow=2)
figure_cal_TR = annotate_figure(figure_cal_TR, top = text_grob("Figure S3. Time Range Moderate Calibration", face = "bold", size = 30),
                                bottom = text_grob("FLB: Fatal Laboratory-Based; NFOB: Non-Fatal Office-Based; NFLB: Non-Fatal Laboratory-Based; NFOB_F: Non-Fatal Office-Based with Fatal Events; NFLB_F: Non-Fatal Laboratory-Based with Fatal Events", size = 15))
ggsave(figure_cal_T, filename="FigureS3.jpg",
       width = 50,
       height = 20,
       units = c("cm"),
       dpi = 300,
       limitsize = FALSE)

#### Figure 4. DCA and Delta Net Benefit ####
fig4a<-ggarrange(dcaNFOB_F, dcaNFLB_F, dcaFLB, labels=c("A", "B", "C"), ncol=3, nrow=1)
fig4b<-ggarrange(delta_NFOB_F, delta_NFLB_F, delta_FLB_GR, labels=c("D", "E", "F"), ncol=3, nrow=1)
figure_DCA0<-ggarrange(fig4a, fig4b, ncol=1, nrow=2)
figure_DCA = annotate_figure(figure_DCA, top = text_grob("Figure 4. Decision Curve Analysis and Delta Net Benefit", face = "bold", size = 14),
                             bottom = text_grob("FLB: Fatal Laboratory-Based; NFOB: Non-Fatal Office-Based; NFLB: Non-Fatal Laboratory-Based; NFOB_F: Non-Fatal Office-Based with Fatal Events; NFLB_F: Non-Fatal Laboratory-Based with Fatal Events", size = 6))
ggsave(figure_DCA0,filename = "Figure4.jpg", 
       width = 40, 
       height = 20,
       units=c("cm"),
       dpi = 300,
       limitsize = FALSE)

## 5.Delta Net Benefit
fig5a<-ggarrange(dcaNFOB,dcaNFLB, labels=c("A", "B"), ncol=2, nrow=1)
fig5b<-ggarrange(delta_NFOB,delta_NFLB, labels=c("C", "D"), ncol=2, nrow=1)
figure_DNB<-ggarrange(fig5a, fig5b, ncol=1, nrow=2)
figure_DNB = annotate_figure(figure_DNB, top = text_grob("Figure 5. Delta Net Benefit", face = "bold", size = 14),
                             bottom = text_grob("FLB: Fatal Laboratory-Based; NFOB: Non-Fatal Office-Based; NFLB: Non-Fatal Laboratory-Based; NFOB_F: Non-Fatal Office-Based with Fatal Events; NFLB_F: Non-Fatal Laboratory-Based with Fatal Events", size = 6))
ggsave(figure_DNB,filename = "FigureS4.jpg", 
       width = 40, 
       height = 20,
       units=c("cm"),
       dpi = 300,
       limitsize = FALSE)


#### B.0 Figuras: Distribución de predictores en población general####
ageGPlot = ggplot(desc_mcps_df, aes(x=AGE))+ geom_histogram(color = "black", fill = "#FF5733", alpha = 0.6)+xlab("Age at cohort entry (years)")+theme_pubclean()
SBPGplot = ggplot(desc_mcps_df, aes(x=SBPpromediada))+ geom_histogram(color = "black", fill = "#FF5733", alpha = 0.6) + xlab("SBP (mmHg)")+theme_pubclean()
BMIGplot = ggplot(desc_mcps_df, aes(x=imc))+ geom_histogram(color = "black", fill = "#FF5733", alpha = 0.6)+ xlab("BMI (kg/m2)")+theme_pubclean()
TCGplot = ggplot(desc_mcps_df, aes(x=Total_C))+ geom_histogram(color = "black", fill = "#FF5733", alpha = 0.6) + xlab("Total cholesterol(mmol/l)")+theme_pubclean()
HDLGplot = ggplot(desc_mcps_df, aes(x=HDL_C))+ geom_histogram(color = "black", fill = "#FF5733", alpha = 0.6) + xlab("HDL-C(mmol/l)")+theme_pubclean()
AMIGplot = ggplot(desc_mcps_df, aes(x=INCOME))+ geom_histogram(color = "black", fill = "#FF5733", alpha = 0.6)+ xlab("AMI (mmol/l)")+theme_pubclean()
predic_distr= ggarrange(ageGPlot,SBPGplot,
                        BMIGplot, TCGplot,
                        HDLGplot,AMIGplot)

ggsave(predic_distr,filename = "FigureS5.jpg", 
       width = 30, 
       height = 20,
       units=c("cm"),
       dpi = 300,
       limitsize = FALSE)

#### B.1 Figuras: Gráfica de distribución de riesgos ####
#A.Tabla de riesgo: Grupos (<5%,5-<10%, 10-<20%, 20-<30% y >=30%)
{FLB_mcps = FLB_mcps %>% mutate (
  GpoGR= case_when(riesgocvfatalgloborisk<5~1, 
                   (riesgocvfatalgloborisk>=5 & riesgocvfatalgloborisk <10)~2,
                   (riesgocvfatalgloborisk>=10 & riesgocvfatalgloborisk <20)~3,
                   riesgocvfatalgloborisk>=20~4))
NFOB_F_mcps = NFOB_F_mcps %>%  mutate (
  GpoGL = case_when(riskGRLAC<5~1, 
                    (riskGRLAC>=5 & riskGRLAC <10)~2, 
                    (riskGRLAC>=10 & riskGRLAC <20)~3,
                    riskGRLAC>=20~4),
  GpoGR= case_when(riskGR<5~1, 
                   (riskGR>=5 & riskGR <10)~2,
                   (riskGR>=10 & riskGR <20)~3,
                   riskGR>=20~4),
  GpoOMS= case_when(riskWHO<5~1, 
                    (riskWHO>=5 & riskWHO <10)~2,
                    (riskWHO>=10 & riskWHO <20)~3,
                    riskWHO>=20~4))
NFLB_F_mcps = NFLB_F_mcps %>% mutate (
  GpoFR = case_when(riskFR<5~1, 
                    (riskFR>=5 & riskFR <10)~2, 
                    (riskFR>=10 & riskFR <20)~3,
                    riskFR>=20~4),
  GpoGL = case_when(riskGRLAC<5~1, 
                    (riskGRLAC>=5 & riskGRLAC <10)~2, 
                    (riskGRLAC>=10 & riskGRLAC <20)~3,
                    riskGRLAC>=20~4),
  GpoGR= case_when(riskGR<5~1, 
                   (riskGR>=5 & riskGR <10)~2,
                   (riskGR>=10 & riskGR <20)~3,
                   riskGR>=20~4),
  GpoOMS= case_when(riskWHO<5~1, 
                    (riskWHO>=5 & riskWHO <10)~2,
                    (riskWHO>=10 & riskWHO <20)~3,
                    riskWHO>=20~4),
  GpoSc2 = case_when(riskSC<5~1, 
                     (riskSC>=5 & riskSC <10)~2,
                     (riskSC>=10 & riskSC <20)~3,
                     riskSC>=20~4))}
#B1.Porcentajes de hombres
{H_FLB = FLB_mcps %>% filter(MALE ==1)
  H_NFOB = NFOB_F_mcps %>%  filter(MALE ==1)
  H_NFLB = NFLB_F_mcps %>% filter(MALE ==1)
  
  H_porcFLBGR = round((prop.table(table(factor(H_FLB$GpoGR, levels = 1:4))))*100,3)

  H_porcNFOBGR = round((prop.table(table(factor(H_NFOB$GpoGR, levels = 1:4))))*100,3)
  H_porcNFOBGL = round((prop.table(table(factor(H_NFOB$GpoGL, levels = 1:4))))*100,3)
  H_porcNFOBOMS = round((prop.table(table(factor(H_NFOB$GpoOMS, levels = 1:4))))*100,3)
  
  H_porcNFLBFR = round((prop.table(table(factor(H_NFLB$GpoFR, levels = 1:4))))*100,3)
  H_porcNFLBGR = round((prop.table(table(factor(H_NFLB$GpoGR, levels = 1:4))))*100,3)
  H_porcNFLBGL = round((prop.table(table(factor(H_NFLB$GpoGL, levels = 1:4))))*100,3)
  H_porcNFLBOMS = round((prop.table(table(factor(H_NFLB$GpoOMS, levels = 1:4))))*100,3)
  H_porcNFLBSc2 = round((prop.table(table(factor(H_NFLB$GpoSc2, levels = 1:4))))*100,3)
}
#B2.Porcentajes de mujeres
{M_FLB = FLB_mcps %>% filter(MALE ==0)
  M_NFOB = NFOB_mcps %>%  filter(MALE ==0)
  M_NFLB = NFLB_mcps %>% filter(MALE ==0)

  M_porcFLBGR = round((prop.table(table(factor(M_FLB$GpoGR, levels = 1:4))))*100,3)

  M_porcNFOBGR = round((prop.table(table(factor(M_NFOB$GpoGR, levels = 1:4))))*100,3)
  M_porcNFOBGL = round((prop.table(table(factor(M_NFOB$GpoGL, levels = 1:4))))*100,3)
  M_porcNFOBOMS = round((prop.table(table(factor(M_NFOB$GpoOMS, levels = 1:4))))*100,3)
  
  M_porcNFLBFR = round((prop.table(table(factor(M_NFLB$GpoFR, levels = 1:4))))*100,3)
  M_porcNFLBGR = round((prop.table(table(factor(M_NFLB$GpoGR, levels = 1:4))))*100,3)
  M_porcNFLBGL = round((prop.table(table(factor(M_NFLB$GpoGL, levels = 1:4))))*100,3)
  M_porcNFLBOMS = round((prop.table(table(factor(M_NFLB$GpoOMS, levels = 1:4))))*100,3)
  M_porcNFLBSc2 = round((prop.table(table(factor(M_NFLB$GpoSc2, levels = 1:4))))*100,3)
}
#C1.Df de de porcentajes en cada grupo en hombres
{FLBRisk_H = data.frame(
    "Model" = c(rep("Globorisk",4)),
    "Grupo" = factor(rep(1:4,1), labels = c("<5%", "5% to <10%", "10% to <20%", "≥20%")), 
    "Porc" = c(H_porcFLBGR))
  NFOBRisk_H= data.frame(
    "Model" = c(rep("Globorisk",4), 
                rep("Globorisk-LAC",4),
                rep("WHO",4)),
    "Grupo" = factor(rep(1:4,3), labels = c("<5%", "5% to <10%", "10% to <20%", "≥20%")), 
    "Porc" = c(H_porcNFOBGR,
               H_porcNFOBGL,
               H_porcNFOBOMS))
  NFLBRisk_H = data.frame(
    "Model" = c(rep("Framingham",4),
                rep("Globorisk",4), 
                rep("Globorisk-LAC",4),
                rep("WHO",4),
                rep("SCORE-2",4)),
    "Grupo" = factor(rep(1:4,5), labels = c("<5%", "5% to <10%", "10% to <20%", "≥20%")), 
    "Porc" = c(H_porcNFLBFR,
               H_porcNFLBGR,
               H_porcNFLBGL,
               H_porcNFLBOMS,
               H_porcNFLBSc2))
  
  men<-rbind(FLBRisk_H, NFOBRisk_H, NFLBRisk_H)
  men$population<-c(rep("FLB (n=113,545)",4),rep("NFOB (n=118,564)",12),rep("NFLB (n=113,545)",20))
  men$sex<-"Men"
}
#C2.Df de de porcentajes en cada grupo en mujeres
{FLBRisk_M = data.frame(
    "Model" = c(rep("Globorisk",4)),
    "Grupo" = factor(rep(1:4,1), labels = c("<5%", "5% to <10%", "10% to <20%", "≥20%")), 
    "Porc" = c(M_porcFLBGR))
  NFOBRisk_M= data.frame(
    "Model" = c(rep("Globorisk",4), 
                rep("Globorisk-LAC",4),
                rep("WHO",4)),
    "Grupo" = factor(rep(1:4,3), labels = c("<5%", "5% to <10%", "10% to <20%", "≥20%")), 
    "Porc" = c(M_porcNFOBGR,
               M_porcNFOBGL,
               M_porcNFOBOMS))
  NFLBRisk_M = data.frame(
    "Model" = c(rep("Framingham",4),
                rep("Globorisk",4), 
                rep("Globorisk-LAC",4),
                rep("WHO",4),
                rep("SCORE-2",4)),
    "Grupo" = factor(rep(1:4,5), labels = c("<5%", "5% to <10%", "10% to <20%", "≥20%")), 
    "Porc" = c(M_porcNFLBFR,
               M_porcNFLBGR,
               M_porcNFLBGL,
               M_porcNFLBOMS,
               M_porcNFLBSc2))
  
  women<-rbind(FLBRisk_M, NFOBRisk_M, NFLBRisk_M)
  women$population<-c(rep("FLB (n=113,545)",4),rep("NFOB (n=118,564)",12),rep("NFLB (n=113,545)",20))
  women$sex<-"Women"
}
#D.Plots
{risk_graph_1 = men %>% 
    ggplot(aes(y=as.factor(Model), x =Porc, fill= Grupo))+
    ggtitle("Men")+
    geom_bar(stat="identity",width = 0.5,position = "stack")+
    scale_fill_manual(values= c("chartreuse4", "Yellow2", "orange", "red"))+
    ggforce::facet_col(~population, scales = "free_y", space = "free")+
    theme_classic()+
    xlab("Participants ≥40 years (%)")+
    theme(legend.position = "top",
          axis.title.y = element_blank(),
          axis.line.y = element_blank(),
          axis.ticks = element_blank())+
    theme(plot.title = element_text(hjust = 0.5))+
    labs(fill="CV risk")
  
  risk_graph_2 = women %>% 
    ggplot(aes(y=as.factor(Model), x =Porc, fill= Grupo))+
    ggtitle("Women")+
    geom_bar(stat="identity",width = 0.5,position = "stack")+
    scale_fill_manual(values= c("chartreuse4", "Yellow2", "orange", "red"))+
    ggforce::facet_col(~population, scales = "free_y", space = "free")+
    theme_classic()+
    xlab("Participants ≥40 years (%)")+
    theme(legend.position = "top", 
          axis.title.y = element_blank(),
          axis.line.y = element_blank(),
          axis.ticks = element_blank())+
    theme(plot.title = element_text(hjust = 0.5))+
    labs(fill="CV risk")
  
  
  riesgos<-ggarrange(risk_graph_1, risk_graph_2, common.legend = T)
  
  ggsave(riesgos,
         filename = "Figure0.jpg", 
         width = 30, 
         height = 15,
         units=c("cm"),
         dpi = 300,
         limitsize = FALSE)
  
}

#### B.2 Figuras: Distribución de LP y riesgos por modelo ####
####------------------------#Distribución de riesgos  FLB
FLBGR =ggplot(FLB_mcps,aes(x=riesgocvfatalgloborisk)) + geom_histogram(aes(y = ..density..), color = "black", fill = "cornflowerblue", alpha = 0.6)+xlab("FLB:Globorisk CV risk")+ylab("Density")+theme_bw()
#####------------------------#Distribución de riesgos  NFOB
NFOBGR = ggplot(NFOB_F_mcps,aes(x=riskGR)) + geom_histogram(aes(y = ..density..), color = "black", fill = "chocolate2", alpha = 0.6)+ylab("Count")+xlab("NFOB: Globorisk CV risk")+theme_bw()
NFOBGL = ggplot(NFOB_F_mcps,aes(x=riskGRLAC)) + geom_histogram(aes(y = ..density..), color = "black", fill = "chocolate2", alpha = 0.6) + ylab("Count")+xlab("NFOB: GloboLac CV risk")+theme_bw()
NFOBOMS= ggplot(NFOB_F_mcps,aes(x=riskWHO)) + geom_histogram(color = "black", fill = "chocolate2", alpha = 0.6)+xlab("NFOB: CV risk WHO")+ylab("Count")+theme_bw()
#####------------------------#Distribución de riesgos  NFLB
NFLBFR= ggplot(NFLB_F_mcps,aes(x=riskFR)) + geom_histogram(aes(y = ..density..), color = "black", fill = "chartreuse4", alpha = 0.6)+ylab("Count")+xlab("NFLB: Framingham CV risk")+theme_bw()
NFLBGR= ggplot(NFLB_F_mcps,aes(x=riskGR)) + geom_histogram(aes(y = ..density..), color = "black", fill = "chartreuse4", alpha = 0.6)+ylab("Count")+xlab("NFLB: Globorisk CV risk")+theme_bw()
NFLBGL = ggplot(NFLB_F_mcps,aes(x=riskGRLAC)) + geom_histogram(aes(y = ..density..), color = "black", fill = "chartreuse4", alpha = 0.6)+ylab("Count")+xlab("NFLB: GloboLac CV risk")+theme_bw()
NFLBOMS = ggplot(NFLB_F_mcps,aes(x=riskWHO)) + geom_histogram(color = "black", fill = "chartreuse4", alpha = 0.6)+ylab("Count")+xlab("NFLB: OMS CV risk")+theme_bw()
NFLBSc2 = ggplot(NFLB_F_mcps,aes(x=riskSC)) + geom_histogram(color = "black", fill = "chartreuse4", alpha = 0.6)+ylab("Count")+xlab("NFLB: SCORE-2 CV risk")+theme_bw()
#####------------------------#Distribución de riesgos  por modelo
Distribuciónriesgos = ggarrange(FLBGR,
                                NFOBGL, NFOBGR, NFOBOMS,NFLBFR,
                                NFLBGL, NFLBGR, NFLBOMS, NFLBSc2)

ggsave(Distribuciónriesgos,
       filename = "FigureS6.jpg", 
       width = 20, 
       height = 15,
       units=c("cm"),
       dpi = 300,
       limitsize = FALSE)

#### C.Analisis de datos perdidos ####
mcps_unidos_miss = mcps_unidos_gral %>% 
  mutate(SBPpromediada = ifelse(isNASBP==1,NA,SBPpromediada)) %>% 
  mutate(HEIGHT = ifelse(isNAheight==1,NA,HEIGHT)) %>% 
  mutate(WEIGHT = ifelse(isNAweight==1,NA,WEIGHT)) 
#0.Convertir en factor y definir expl y dep
mcps_unidos_miss= mcps_unidos_miss %>% 
  mutate(CVDfatalfactor= ifelse(CVDfatal==1,"Evento Fatal", "Evento no fatal")) %>% mutate(CVDfatalfactor = as.factor(CVDfatalfactor)) %>% 
  mutate(CVDnonfatalfactor= ifelse(CVDnonfatal==1,"Evento Fatal", "Evento no fatal")) %>% mutate(CVDnonfatalfactor = as.factor(CVDnonfatalfactor)) %>% 
  mutate(MALEfactor= ifelse(MALE==1,"Hombre", "Mujer")) %>% mutate(MALEfactor = as.factor(MALEfactor)) %>% 
  mutate(currentsmokerfactor = ifelse(currentsmoker==1, "Fuma", "No fuma")) %>% mutate(currentsmokerfactor = as.factor(currentsmoker)) %>% 
  mutate(diabeticostotalesfactor = ifelse(diabeticostotales==1, "DM", "No DM")) %>%  mutate(diabeticostotalesfactor= as.factor(diabeticostotales)) %>% 
  mutate(anihtatxfactor = ifelse(anihtatx==1, "DM", "No DM")) %>%  mutate(anihtatxfactor= as.factor(diabeticostotales)) 
explanatory = c("AGE","MALEfactor","SBPpromediada","HEIGHT", "WEIGHT", "Total_C", "HDL_C", "anihtatxfactor", "currentsmokerfactor", "diabeticostotalesfactor")  
dependent= c("CVDfatalfactor")
#1.Identificación de datos perdidos
glimplse_mcps= mcps_unidos_miss %>% ff_glimpse(dependent, explanatory) #Solo SBP. peso y talla son imputables
glimplse_mcpsCont= as.data.frame(glimplse_mcps$Continuous) %>% dplyr::select(label, n,missing_n,missing_percent, mean, sd)
glimplse_mcpsCat= as.data.frame(glimplse_mcps$Categorical) %>% dplyr::select(label, n,missing_percent, levels, levels_percent)

missContTable = flextable(glimplse_mcpsCont) #Hay pérddida en SBP, peso, talla, colesterol y HDL  
missCatTable = flextable(glimplse_mcpsCat)



#2. Visualización de datos perdidos: Solo peso y talla pueden serimputables
miss1= mcps_unidos_miss %>% missing_pattern(dependent, explanatory) 
miss2= mcps_unidos_miss %>% missing_pairs(dependent, explanatory, position = "fill") 

#3.Asociación de datso perdidos y osbervados
#Peso: 
expl_W = c("AGE","MALEfactor","SBPpromediada","Total_C", "HDL_C", "anihtatxfactor", "currentsmokerfactor", "diabeticostotalesfactor")  
depe_W = "WEIGHT"
missW= mcps_unidos_miss %>% missing_compare(depe_W,expl_W, na_include = F)
missWTable=flextable(missW)

#Talla: 
expl_H = c("AGE","MALEfactor","SBPpromediada","Total_C", "HDL_C", "anihtatxfactor", "currentsmokerfactor", "diabeticostotalesfactor")  
depe_H = "HEIGHT"
missH= mcps_unidos_miss %>% missing_compare(depe_H,expl_H, na_include = F)
missHTable=flextable(missH)

#SBP
expl_S = c("AGE","MALEfactor","WEIGHT","HEIGHT",  "Total_C", "HDL_C", "anihtatxfactor", "currentsmokerfactor", "diabeticostotalesfactor")  
depe_S = "SBPpromediada"
missS= mcps_unidos_miss %>% missing_compare(depe_S,expl_S, na_include = F)
missSTable=flextable(missS)


#HDL
expl_HDL = c("AGE","MALEfactor","WEIGHT", "HEIGHT", "anihtatxfactor", "currentsmokerfactor", "diabeticostotalesfactor")  
depe_HDL = "HDL_C"
missHDL= mcps_unidos_miss %>% missing_compare(depe_HDL,expl_HDL, na_include = F)
missHDLTable=flextable(missHDL)

#### D. Imputacion ####
#1.Determinar variables:
#Predictores necesarios:"AGE","MALE","SBPpromediada","HEIGHT", "WEIGHT", "Total_C", "HDL_C", "anihtatx", "currentsmoker", "diabeticostotales"
#Outcomes de interés: CVDfatal, CVDnonfatal
#Otras variables sugeridas para la imputación: "EDU_LEVEL", "ALCGP", "PHYSGP"
#Otras variables necesarias para el análisis: PERSON_YEARS, IDNumeric y R_COYOACAN, YEAR_RECRUITED2

#2.Seleccion de variables y codificación de tipo de variables:
mcps_unidos_gral_select= mcps_unidos_gral %>% dplyr::select(
  "AGE","MALE","HEIGHT","WEIGHT","imc","SBPpromediada", "Total_C", "HDL_C",
  "anihtatx", "currentsmoker", "diabeticostotales","CVDfatal","CVDnonfatal", 
  "EDU_LEVEL", "ALCGP", "PHYSGP",
  "PERSON_YEARS","R_COYOACAN", "YEAR_RECRUITED2", "IDNumeric", "isNASBP", "isNAheight", "isNAweight")
mcps_unidos_gral_select= mcps_unidos_gral_select %>%  
  mutate(MALE_F = as.factor(MALE)) %>% 
  mutate(anihtatx_F = as.factor(anihtatx)) %>% 
  mutate(currentsmoker_F= as.factor(currentsmoker)) %>% 
  mutate(diabeticostotales_F= as.factor(diabeticostotales)) %>% 
  mutate(CVDfatal_F= as.factor(CVDfatal)) %>% 
  mutate(CVDnonfatal_F= as.factor (CVDnonfatal)) %>% 
  mutate(EDU_LEVEL_F= as.factor(EDU_LEVEL)) %>% 
  mutate(ALCGP_F = as.factor(ALCGP)) %>% 
  mutate(R_COYOACAN_F = as.factor(R_COYOACAN)) %>%
  mutate(PHYSGP_F = as.factor(PHYSGP))

#3. Formacióon de poblaciones
#FOB
FOB_mcps_s = mcps_unidos_gral_select %>% 
  filter(AGE <= 80 & AGE >= 40) %>%
  filter(!((SBPpromediada > 250) | (SBPpromediada < 90))) %>% 
  filter(!((imc > 80) | (imc < 10))) %>% 
  mutate(SBPpromediada = ifelse(isNASBP==1,NA,SBPpromediada)) %>% 
  mutate(HEIGHT = ifelse(isNAheight==1,NA,HEIGHT)) %>% 
  mutate(WEIGHT = ifelse(isNAweight==1,NA,WEIGHT)) 
#FLB
FLB_mcps_s = mcps_unidos_gral_select %>% 
  filter(!is.na(Total_C|HDL_C)) %>% 
  filter(AGE <= 80 & AGE >= 40) %>%
  filter(!((SBPpromediada > 250) | (SBPpromediada < 90))) %>% 
  filter(!((Total_C >10) | (Total_C<1.75))) %>% 
  mutate(SBPpromediada = ifelse(isNASBP==1,NA,SBPpromediada)) %>% 
  mutate(HEIGHT = ifelse(isNAheight==1,NA,HEIGHT)) %>% 
  mutate(WEIGHT = ifelse(isNAweight==1,NA,WEIGHT)) 
#NFOB
NFOB_mcps_s = mcps_unidos_gral_select %>% 
  filter(!is.na(R_COYOACAN)) %>% 
  filter(AGE <= 80 & AGE >= 40) %>%
  filter(!((SBPpromediada > 250) | (SBPpromediada < 90))) %>% 
  filter(!((imc > 80) | (imc < 10)))  %>% 
  mutate(SBPpromediada = ifelse(isNASBP==1,NA,SBPpromediada)) %>% 
  mutate(HEIGHT = ifelse(isNAheight==1,NA,HEIGHT)) %>% 
  mutate(WEIGHT = ifelse(isNAweight==1,NA,WEIGHT)) 
#NFLB
NFLB_mcps_s = mcps_unidos_gral_select %>% 
  filter(!is.na(R_COYOACAN)) %>%
  filter(!is.na(Total_C|HDL_C)) %>% 
  filter(AGE <= 80 & AGE >= 40) %>%
  filter(!((SBPpromediada > 250) | (SBPpromediada < 90))) %>% 
  filter(!((Total_C >10) | (Total_C<1.75)))  %>% 
  mutate(SBPpromediada = ifelse(isNASBP==1,NA,SBPpromediada)) %>% 
  mutate(HEIGHT = ifelse(isNAheight==1,NA,HEIGHT)) %>% 
  mutate(WEIGHT = ifelse(isNAweight==1,NA,WEIGHT)) 

#3. Matriz de predictores:
pm= mcps_unidos_gral_select %>% 
  dplyr::select("AGE","HEIGHT","WEIGHT", "SBPpromediada","MALE_F", "anihtatx_F","currentsmoker_F", "diabeticostotales_F", "EDU_LEVEL_F", "ALCGP_F", "PHYSGP_F","CVDfatal_F", "CVDnonfatal_F") %>% 
  missing_predictorMatrix(drop_from_imputer = c("CVDfatal_F", "CVDnonfatal_F"))

#4.Imputacion:
#FOB: HEIGHT, WEIGHT and SBPpromediada
mcpsMIDS_FOB= FOB_mcps_s %>% mice(m=10, maxit = 10, seed= 7, predictorMatrix = pm,print=T)
mcpsCOM_FOB = complete(mcpsMIDS_FOB,"long", include = T)
#FLB: SBPpromediada
mcpsMIDS_FLB= FLB_mcps_s %>% mice(m=10, maxit = 10, seed= 7, predictorMatrix = pm,print=T)
mcpsCOM_FLB = complete(mcpsMIDS_FLB,"long", include = T)
#NFOB: HEIGHT, WEIGHT and SBPpromediada
mcpsMIDS_NFOB= NFOB_mcps_s %>% mice(m=10, maxit = 10, seed= 7, predictorMatrix = pm,print=T)
mcpsCOM_NFOB = complete(mcpsMIDS_NFOB,"long", include = T)
#NFLB: SBPpromediada
mcpsMIDS_NFLB= NFLB_mcps_s %>% mice(m=10, maxit = 10, seed= 7, predictorMatrix = pm,print=T)
mcpsCOM_NFLB = complete(mcpsMIDS_NFLB,"long", include = T)


?mice()
#### Pendientes: ####
#8.1-8.4 -Hacerle un gráfico de barras a las calibraciones
#D La imputación aún no sale porque MICE detecta colinearidad. Hacer el analisis y definir que variables meters
#Intentar ver el performance por ingeso económico y comorbilidad