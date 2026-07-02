#This code will re-compute the analysis of SR-Psychosis Manuscript with less stringint motion criteria
#install.packages("dplyr")
#install.packages("tidyverse")
#install.packages("lmerTest")
#install.packages("patchwork")
#install.packages("interactions")
#install.packages("ggplot2")
#install.packages("ggsignif")
#install.packages("piecewiseSEM")
#install.packages("multcompView")
#install.packages("ggpubr")


library(dplyr)
library(tidyverse)
library(lmerTest)
library(patchwork)
library(interactions)
library(ggplot2)
library(ggsignif)
library(piecewiseSEM)
library(multcompView)
library(ggpubr)

df_fin<- read.csv("BAIS_HW_TMS_SR_2MIN_CLEAN_QA_6_26_26_NOTES_CENSORED.csv")
bais_beh<-read.csv("BAISStudy-CognitiveClinicalAnd_DATA_2025-11-05_1544.csv")

#table(df_fin$final_QA)
#total data HC=45, SSD=108, PC=65

df_fin<-df_fin %>% filter(final_QA2 %in% c("good", "pass", "censored"))

#df_fin<-df_fin %>% filter(final_QA %in% c("good","censored"))

df_unique <- df_fin[!duplicated(df_fin$sub_ID), ]

#df_unique<-df_unique %>% filter(dataset %in% c("HW_TMS"))

# Create table
group_gender <- table(df_unique$group, df_unique$gender)

print(group_gender)

gender_chi_test<-chisq.test(group_gender)
print(gender_chi_test)

#Race
group_race<-table(df_unique$race,df_unique$group)

print(group_race)

race_fisher_test<-fisher.test(group_race)

print(race_fisher_test)

#Age

tapply(df_unique$age, df_unique$group, mean, na.rm = TRUE)
tapply(df_unique$age, df_unique$group, sd, na.rm = TRUE)

df_unique$group <- as.factor(df_unique$group)
age_model <- aov(age ~ group, data = df_unique)
summary(age_model)
TukeyHSD(age_model)

#CPZ

df_no_hc <- df_unique %>%
  filter(group != "HC")

tapply(df_unique$cpz_total, df_unique$group, mean, na.rm = TRUE)
tapply(df_unique$cpz_total, df_unique$group, sd, na.rm = TRUE)

cpz_model <- t.test(cpz_total ~ group, data = df_no_hc)
print(cpz_model)


#Nicotine Usage

group_nu <- table(df_unique$group, df_unique$nicotine_usage)

print(group_nu)

nu_fisher_test<-fisher.test(group_nu)

print(nu_fisher_test)

#BPRS

df_unique$bprs_total<-as.numeric(df_unique$bprs_total)

table(df_unique$group,df_unique$bprs_total)

tapply(df_unique$bprs_total, df_unique$group, mean, na.rm = TRUE)
tapply(df_unique$bprs_total, df_unique$group, sd, na.rm = TRUE)

#Compute Positive and Negative Symptoms with BRPS and PNASS

bais_pnss<-read.csv("BAISStudy-CognitiveClinicalAnd_DATA_2025-11-05_1544.csv")

bais_pnss_subset<-select(bais_pnss, c("ppg_id","panss_pos","panss_neg"))

bais_pnss_subset<-bais_pnss_subset %>% rename(sub_ID=ppg_id)


hw_tms_BRPS<-read.csv("BPRS Export K23.csv")

hw_tms_BRPS$bprs
  
  #pos = 8+9+10+11+15+21

  #neg=16+17
hw_tms_BRPS <- hw_tms_BRPS %>%
  mutate(
    bprs_pos = rowMeans(
      select(., bprs_8:bprs_11, bprs_15, bprs_21),
      na.rm = TRUE
    )
  )

hw_tms_BRPS <- hw_tms_BRPS %>%
  mutate(bprs_neg = rowMeans(across(bprs_16:bprs_17)), na.rm = TRUE)

hw_tms_brps_subset<- select(hw_tms_BRPS,c("subid","bprs_pos","bprs_neg"))
hw_tms_brps_subset<-drop_na(hw_tms_brps_subset)
hw_tms_brps_subset<-hw_tms_brps_subset%>% rename(sub_ID=subid)


#combine with df_fin

class(df_unique$sub_ID)
class(bais_pnss_subset$sub_ID)

df_unique<-left_join(df_unique,bais_pnss_subset,by="sub_ID")

df_unique<-left_join(df_unique,hw_tms_brps_subset,by="sub_ID")

#Find mean and SD positive scales

tapply(df_unique$bprs_pos, df_unique$group, mean, na.rm = TRUE)
tapply(df_unique$bprs_pos, df_unique$group, sd, na.rm = TRUE)

tapply(df_unique$panss_pos, df_unique$group, mean, na.rm = TRUE)
tapply(df_unique$panss_pos, df_unique$group, sd, na.rm = TRUE)

tapply(df_unique$bprs_neg, df_unique$group, mean, na.rm = TRUE)
tapply(df_unique$bprs_neg, df_unique$group, sd, na.rm = TRUE)

tapply(df_unique$panss_neg, df_unique$group, mean, na.rm = TRUE)
tapply(df_unique$panss_neg, df_unique$group, sd, na.rm = TRUE)

df_fin$hrv_rmssd_log<-log(df_fin$hrv_rmssd)
df_fin$hrv_sdnn_log<-log(df_fin$hrv_sdnn)
df_fin$hr_log<-log(df_fin$hr_win)

#COMPUTE GROUP DIFF in HR Measures
df_fin$hrv_rmssd_log<-log(df_fin$hrv_rmssd)
df_fin$hrv_sdnn_log<-log(df_fin$hrv_sdnn)
df_fin$hr_log<-log(df_fin$hr_win)

hrv_vars <- c("hr_win", "hrv_rmssd_log", "hrv_sdnn_log")



# Function to run ANOVA + Tukey and extract results
run_anova <- function(var) {
  
  formula <- as.formula(paste(var, "~ group"))
  model <- aov(formula, data = df_fin)
  
  aov_summary <- summary(model)[[1]]
  
  anova_df <- data.frame(
    variable = var,
    df_between = aov_summary$Df[1],
    df_within = aov_summary$Df[2],
    F_value = aov_summary$`F value`[1],
    p_value = aov_summary$`Pr(>F)`[1]
  )
  
  list(
    variable = var,
    model = model,      # return model
    anova = anova_df
  )
}


# Run for all HRV variables

hr_results <- lapply(hrv_vars, run_anova)

# Combine ANOVA results
hr_anova_results <- do.call(rbind, lapply(hr_results, `[[`, "anova"))

#write.csv(hr_anova_results,"/results_6_29_26/hr_hrv_anova_results.csv")

run_tukey <- function(anova_output) {
  
  model <- anova_output$model
  var <- anova_output$variable
  
  tukey_res <- TukeyHSD(model)$group
  
  tukey_df <- data.frame(
    variable = var,
    comparison = rownames(tukey_res),
    diff = tukey_res[, "diff"],
    lower_CI = tukey_res[, "lwr"],
    upper_CI = tukey_res[, "upr"],
    p_adj = tukey_res[, "p adj"]
  )
  
  return(tukey_df)
}

# Run Tukey using the stored models
hr_tukey_list <- lapply(hr_results, run_tukey)

# Combine Tukey results
hr_tukey_results <- do.call(rbind, hr_tukey_list)

#write.csv(hr_tukey_results, "/results_6_29_26/hr_hrv_tukey_results.csv")

p1a<-ggplot(df_fin,aes(x=group, y=hr_win, color=group))+geom_boxplot()+
  geom_jitter(width=0.2, size=3, alpha=0.8)+
  scale_color_manual(values =c("HC"="grey40","SSD"="red3","PC"="blue3"))+
  labs(x="Group", y="HR (beats per min)")+theme_bw(base_size=20)+
  geom_signif(comparisons = list(c("HC","SSD")),
              annotations = "*", 
              y_position = 105, tip_length = 0.03,
              textsize = 10) +
  coord_cartesian(ylim = c(40, 120))

p1b<-ggplot(df_fin,aes(x=group, y=hrv_rmssd_log, color=group))+geom_boxplot()+
  geom_jitter(width=0.2, size=3, alpha=0.8)+
  scale_color_manual(values =c("HC"="grey40","SSD"="red3","PC"="blue3"))+
  labs(x="Group", y="ln(HRV RMSSD) ")+theme_bw(base_size=20)

p1c<-ggplot(df_fin,aes(x=group, y=hrv_sdnn_log, color=group))+geom_boxplot()+
  geom_jitter(width=0.2, size=3, alpha=0.8)+
  scale_color_manual(values =c("HC"="grey40","SSD"="red3","PC"="blue3"))+
  labs(x="Group", y="ln(HRV SDNN)")+theme_bw(base_size=20)

p1a <- p1a + theme(legend.position = "none")
p1b <- p1b + theme(legend.position = "none")

(p1a | p1b | p1c) +
  plot_annotation(tag_levels = "a")

#compare sr of ddmn, asal, vdmn across group



df_fin <- df_fin %>%
  mutate(across(
    c(asal, psal, ddmn, vdmn, lcen, rcen, aud, basg,
      hvis, lang, prec, pvis, sens, vis_s),
    as.numeric
  ))

df_fin$global_sr <- rowMeans(df_fin[, c("asal", "psal", "ddmn","vdmn","lcen","rcen","aud","basg","hvis","lang","prec","pvis","sens","vis_s")], na.rm = TRUE)


vars<-c("ddmn","vdmn","asal","global_sr")

# Run ANOVAs
sr_anova_list <- lapply(vars, run_anova)

# Combine ANOVA results
sr_anova_results <- do.call(rbind, lapply(sr_anova_list, `[[`, "anova"))

sr_anova_results$q_value<- p.adjust(sr_anova_results$p_value, method = "fdr")

#write.csv(sr_anova_results,"/results_6_29_26/sr_anova_results_2min_nobad_fmri.csv")


run_tukey <- function(anova_output) {
  
  model <- anova_output$model
  var <- anova_output$variable
  
  tukey_res <- TukeyHSD(model)$group
  
  tukey_df <- data.frame(
    variable = var,
    comparison = rownames(tukey_res),
    diff = tukey_res[, "diff"],
    lower_CI = tukey_res[, "lwr"],
    upper_CI = tukey_res[, "upr"],
    p_adj = tukey_res[, "p adj"]
  )
  
  return(tukey_df)
}

# Run Tukey using the stored models
sr_tukey_list <- lapply(sr_anova_list, run_tukey)

# Combine Tukey results
sr_tukey_results <- do.call(rbind, sr_tukey_list)

#write.csv(sr_tukey_results,"/results_6_29_26/sr_tukey_results_2min_nobadfmri.csv")


#write.csv(sr_tukey_results,"/results_6_29_26/sr_tukey_results_1min.csv")

# DDMN
p2a <- ggplot(df_fin, aes(x=group, y=ddmn, color=group)) +
  geom_boxplot() +
  geom_jitter(width=0.2, size=3, alpha=0.8) +
  scale_color_manual(values = c("HC"="grey40","SSD"="red3","PC"="blue3")) +
  labs(x="Group", y="DDMN Switching Rate") +
  theme_bw(base_size=20) +
  geom_signif(comparisons = list(c("PC","SSD")),
              annotations = "*", 
              y_position = 0.045, tip_length = 0.03,
              textsize = 10) +
  coord_cartesian(ylim = c(-0.01, 0.055))

# VDMN (no significant differences)
p2b <- ggplot(df_fin, aes(x=group, y=vdmn, color=group)) +
  geom_boxplot() +
  geom_jitter(width=0.2, size=3, alpha=0.8) +
  scale_color_manual(values = c("HC"="grey40","SSD"="red3","PC"="blue3")) +
  labs(x="Group", y="VDMN Switching Rate") +
  theme_bw(base_size=20) +
  coord_cartesian(ylim = c(-0.01, 0.055))

# ASAL
p2c <- ggplot(df_fin, aes(x=group, y=asal, color=group)) +
  geom_boxplot() +
  geom_jitter(width=0.2, size=3, alpha=0.8) +
  scale_color_manual(values = c("HC"="grey40","SSD"="red3","PC"="blue3")) +
  labs(x="Group", y="ASAL Switching Rate") +
  theme_bw(base_size=20) +
  geom_signif(comparisons = list( c("PC","SSD")),
              annotations = c("**"), 
              y_position = c(0.045, 0.047), # slightly stagger to avoid overlap
              tip_length = 0.03,
              textsize = 10) +
  coord_cartesian(ylim = c(-0.01, 0.055))

# Global Switching
p2d <- ggplot(df_fin, aes(x=group, y=global_sr, color=group)) +
  geom_boxplot() +
  geom_jitter(width=0.2, size=3, alpha=0.8) +
  scale_color_manual(values = c("HC"="grey40","SSD"="red3","PC"="blue3")) +
  labs(x="Group", y="Global Switching Rate") +
  theme_bw(base_size=20) +
  geom_signif(comparisons = list(c("SSD","HC"), c("PC","SSD")),
              annotations = c("*","*"), 
              y_position = c(0.026, 0.022), # stagger bars, SSD-HC highest
              tip_length = 0.03,
              textsize = 10) +
  coord_cartesian(ylim = c(0, 0.03))

p2a <- p2a + theme(legend.position = "none")
p2b <- p2b + theme(legend.position = "none")
p2c <- p2c + theme(legend.position = "none")

(p2a | p2b | p2c | p2d ) +
  plot_annotation(tag_levels = "a")

#Does differences in HR explain SR differences in global switching rate
df_fin <- df_fin %>% filter(nicotine_usage != "unknown")

df_fin$nicotine_usage <- factor(df_fin$nicotine_usage, levels = c("user","non_user"))

# Fit models

ddmn_hr   <- lmer(ddmn ~ hr_win * group + age + gender + cpz_total + nicotine_usage + mean_fd + dataset + (1 | sub_ID), data = df_fin)
vdmn_hr   <- lmer(vdmn ~ hr_win * group + age + gender + cpz_total + nicotine_usage + mean_fd + dataset +(1 | sub_ID), data = df_fin)
asal_hr   <- lmer(asal ~ hr_win * group + age + gender + cpz_total + nicotine_usage + mean_fd + dataset +(1 | sub_ID), data = df_fin)
global_hr <- lmer(global_sr ~ hr_win * group + age + gender + cpz_total + nicotine_usage + mean_fd + dataset + (1 | sub_ID), data = df_fin)

#supplementary material for hrv_rmssd and hrv_ssd

ddmn_hr   <- lmer(ddmn ~ hrv_rmssd_log * group + age + gender + cpz_total + nicotine_usage + mean_fd + dataset + (1 | sub_ID), data = df_fin)
vdmn_hr   <- lmer(vdmn ~ hrv_rmssd_log * group + age + gender + cpz_total + nicotine_usage + mean_fd + dataset +(1 | sub_ID), data = df_fin)
asal_hr   <- lmer(asal ~ hrv_rmssd_log * group + age + gender + cpz_total + nicotine_usage + mean_fd + dataset +(1 | sub_ID), data = df_fin)
global_hr <- lmer(global_sr ~ hrv_rmssd_log * group + age + gender + cpz_total + nicotine_usage + mean_fd + dataset + (1 | sub_ID), data = df_fin)


ddmn_hr   <- lmer(ddmn ~ hrv_sdnn_log * group + age + gender + cpz_total + nicotine_usage + mean_fd + dataset + (1 | sub_ID), data = df_fin)
vdmn_hr   <- lmer(vdmn ~ hrv_sdnn_log * group + age + gender + cpz_total + nicotine_usage + mean_fd + dataset +(1 | sub_ID), data = df_fin)
asal_hr   <- lmer(asal ~ hrv_sdnn_log * group + age + gender + cpz_total + nicotine_usage + mean_fd + dataset +(1 | sub_ID), data = df_fin)
global_hr <- lmer(global_sr ~ hrv_sdnn_log * group + age + gender + cpz_total + nicotine_usage + mean_fd + dataset + (1 | sub_ID), data = df_fin)

summary(ddmn_hr)
# Function to extract interaction row

extract_interaction <- function(model, model_name) {
  coef_table <- summary(model)$coefficients
  coef_table %>%
    as.data.frame() %>%
    tibble::rownames_to_column("term") %>%
    filter(grepl("hrv_rmssd_log:group", term)) %>%
    mutate(model = model_name)
}

  extract_interaction <- function(model, model_name) {
    coef_table <- summary(model)$coefficients
    
    coef_table %>%
      as.data.frame() %>%
      tibble::rownames_to_column("term") %>%
      filter(grepl("hrv_sdnn_log:group", term)) %>%
      mutate(model = model_name)
}
extract_interaction <- function(model, model_name) {
  coef_table <- summary(model)$coefficients
  
  coef_table %>%
    as.data.frame() %>%
    tibble::rownames_to_column("term") %>%
    filter(grepl("hr_win:group", term)) %>%
    mutate(model = model_name)
}


# Combine interaction outputs
interaction_results <- bind_rows(
  extract_interaction(ddmn_hr,   "DDMN"),
  extract_interaction(vdmn_hr,   "VDMN"),
  extract_interaction(asal_hr,   "ASAL"),
  extract_interaction(global_hr, "Global")
)

# Statistical results of the interaction test after fdr corrections, analysis 4
interaction_results

#write.csv(interaction_results,"/results_6_29_26/hr_sr_interaction.csv")
#write.csv(interaction_results,"/results_6_29_26/hrv_rmssd_log_sr_interaction.csv")
#write.csv(interaction_results,"/results_6_29_26/hrv_sdnn_log_sr_interaction.csv")
#write.csv(interaction_results,"/results_6_29_26/hr_log_sr_interaction_2MIN_nobadfMRI.csv")

# Fit models
ddmn_nu   <- lmer(ddmn ~ nicotine_usage * group + age + gender + cpz_total  + mean_fd + dataset + (1 | sub_ID), data = df_fin)
vdmn_nu   <- lmer(vdmn ~ nicotine_usage * group + age + gender + cpz_total  + mean_fd + dataset +(1 | sub_ID), data = df_fin)
asal_nu   <- lmer(asal ~ nicotine_usage * group + age + gender + cpz_total  + mean_fd + dataset +  (1 | sub_ID), data = df_fin)
global_nu <- lmer(global_sr ~ nicotine_usage * group + age + gender + cpz_total  + (1 | sub_ID), data = df_fin)


# Function to extract interaction row
extract_nicotine_effects <- function(model, model_name) {
  coef_table <- summary(model)$coefficients
  
  coef_table %>%
    as.data.frame() %>%
    tibble::rownames_to_column("term") %>%
    # Keep either main effect of nicotine_usagenon_user or interactions with group
    filter(grepl("nicotine_usagenon_user", term)) %>%
    mutate(model = model_name)
}

# Combine interaction outputs
interaction_results <- bind_rows(
  extract_nicotine_effects(ddmn_nu,   "DDMN"),
  extract_nicotine_effects(vdmn_nu,   "VDMN"),
  extract_nicotine_effects(asal_nu,   "ASAL"),
  extract_nicotine_effects(global_nu, "Global")
)

# Statistical results of the interaction test after fdr corrections, analysis 4

interaction_results$q_value<-p.adjust(interaction_results$`Pr(>|t|)`)

#write.csv(interaction_results,"/results_6_29_26/nicotine_sr_interactions.csv")
#write.csv(interaction_results,"/results_6_29_26/nicotine_sr_interactions_no_bad_fmri.csv")

#summary(vdmn_nu)

#levels(df_fin$group)

p2c2<-ggplot(df_fin, aes(x=hr_win, y=asal, color=group))+geom_point(size=3, alpha=0.8)+
  geom_smooth( method ="lm", se=FALSE)+labs(x="Mean HR (beats per min)", y="ASAL Switching Rate")+
  scale_color_manual(values = c("SSD" = "red3", "HC" = "grey40","PC"="blue3")) +
  theme_bw(base_size = 20)

p2b2<-ggplot(df_fin, aes(x=hr_win, y=vdmn, color=group))+geom_point(size=3, alpha=0.8)+
  geom_smooth( method ="lm", se=FALSE)+labs(x="Mean HR (beats per min)", y="VDMN Switching Rate")+
  scale_color_manual(values = c("SSD" = "red3", "HC" = "grey40","PC"="blue3")) +
  theme_bw(base_size = 20)

p2d2<-ggplot(df_fin, aes(x=hr_win, y=global_sr, color=group))+geom_point(size=3, alpha=0.8)+
  geom_smooth( method ="lm", se=FALSE)+labs(x="Mean HR (beats per min)", y="Global Switching Rate")+
  scale_color_manual(values = c("SSD" = "red3", "HC" = "grey40","PC"="blue3")) +
  theme_bw(base_size = 20)

p2a2<-ggplot(df_fin, aes(x=hr_win, y=ddmn, color=group))+geom_point(size=3, alpha=0.8)+
  geom_smooth( method ="lm", se=FALSE)+labs(x="Mean HR (beats per min)", y="DDMN Switching Rate")+
  scale_color_manual(values = c("SSD" = "red3", "HC" = "grey40","PC"="blue3")) +
  theme_bw(base_size = 20)

#Figure 2 in manuscript
p2a2 <- p2a2 + theme(legend.position = "none")
p2b2 <- p2b2 + theme(legend.position = "none")
p2c2 <- p2c2 + theme(legend.position = "none")

((p2a | p2b | p2c | p2d ) /
    (p2a2 | p2b2 | p2c2 | p2d2 )) +
  plot_annotation(tag_levels = "a")

#Supplementary Figure 1.

df_sup<-subset(df_fin, group==c("SSD","HC"))

sup1 <- ggplot(df_sup, aes(x=nicotine_usage, y=vdmn, color=group)) +
  geom_boxplot() +
  geom_jitter(width=0.2, size=3, alpha=0.8) +
  scale_color_manual(values = c("HC"="grey40","SSD"="red3")) +
  labs(x="Nicotine Usage", y="VDMN Switching Rate") +
  theme_bw(base_size=20) +
  geom_signif(comparisons = list(c("user","non_user")),
              annotations = c("*"), 
              y_position = c(0.038), # slightly stagger to avoid overlap
              tip_length = 0.03,
              textsize = 10) +
  coord_cartesian(ylim = c(-0.01, 0.045))

sup1

#Now we test SR across positive or negative symptoms.



bais_pnss<-read.csv("BAISStudy-CognitiveClinicalAnd_DATA_2025-11-05_1544.csv")

bais_pnss_subset<-select(bais_pnss, c("ppg_id","panss_pos","panss_neg"))

bais_pnss_subset<-bais_pnss_subset %>% rename(sub_ID=ppg_id, pos=panss_pos, neg=panss_neg)

bais_pnss_subset$scale<-rep("PANSS",95)


hw_tms_BRPS<-read.csv("BPRS Export K23.csv")

hw_tms_BRPS$bprs

#pos = 8+9+10+11+15+21

#neg=16+17
hw_tms_BRPS <- hw_tms_BRPS %>%
  mutate(
    bprs_pos = rowMeans(
      select(., bprs_8:bprs_11, bprs_15, bprs_21),
      na.rm = TRUE
    )
  )

hw_tms_BRPS <- hw_tms_BRPS %>%
  mutate(bprs_neg = rowMeans(across(bprs_16:bprs_17)), na.rm = TRUE)

hw_tms_brps_subset<- select(hw_tms_BRPS,c("subid","bprs_pos","bprs_neg"))
hw_tms_brps_subset<-drop_na(hw_tms_brps_subset)
hw_tms_brps_subset<-hw_tms_brps_subset%>% rename(sub_ID=subid, pos=bprs_pos, neg=bprs_neg)

hw_tms_brps_subset$scale<-rep("BPRS",62)

df_symptoms_cobined<-rbind(bais_pnss_subset,hw_tms_brps_subset)

df_fin<-left_join(df_fin,df_symptoms_cobined,"sub_ID")

df_fin <- df_fin %>%
  mutate(
    pos_z = case_when(
      scale == "PANSS" ~ scale(pos)[,1],
      scale == "BPRS"  ~ scale(pos)[,1]
    ),
    neg_z = case_when(
      scale == "PANSS" ~ scale(neg)[,1],
      scale == "BPRS"  ~ scale(neg)[,1]
    )
  )

df_fin_SSD<-subset(df_fin, df_fin$group=="SSD")

#Positive Symptoms
ddmn_pos   <- lmer(ddmn ~ pos_z  + age + gender + cpz_total  + mean_fd + dataset + (1 | sub_ID), data = df_fin_SSD)
vdmn_pos   <- lmer(vdmn ~ pos_z  + age + gender + cpz_total  + mean_fd + dataset +(1 | sub_ID), data = df_fin_SSD)
asal_pos   <- lmer(asal ~ pos_z  + age + gender + cpz_total  + mean_fd + dataset +  (1 | sub_ID), data = df_fin_SSD)
global_pos <- lmer(global_sr ~ pos_z  + age + gender + cpz_total + mean_fd + dataset + (1 | sub_ID), data = df_fin_SSD)


# Function to extract interaction row
extract_pos <- function(model, model_name) {
  coef_table <- summary(model)$coefficients
  
  coef_table %>%
    as.data.frame() %>%
    tibble::rownames_to_column("term") %>%
    filter(term == "pos_z") %>%
    mutate(model = model_name)
}

models_pos <- list(
  DDMN   = ddmn_pos,
  VDMN   = vdmn_pos,
  ASAL   = asal_pos,
  Global = global_pos
)

results_pos <- purrr::imap_dfr(models_pos, extract_pos)

results_pos

#write.csv(results_pos,"/results_6_29_26/pos_sr_effects.csv")


#Negative Symptoms

ddmn_neg   <- lmer(ddmn ~ neg_z  + age + gender + cpz_total  + mean_fd + dataset + (1 | sub_ID), data = df_fin)
vdmn_neg   <- lmer(vdmn ~ neg_z  + age + gender + cpz_total  + mean_fd + dataset +(1 | sub_ID), data = df_fin)
asal_neg   <- lmer(asal ~ neg_z  + age + gender + cpz_total  + mean_fd + dataset +  (1 | sub_ID), data = df_fin)
global_neg <- lmer(global_sr ~ neg_z + age + gender + cpz_total + mean_fd + dataset + (1 | sub_ID), data = df_fin)

extract_neg <- function(model, model_name) {
  coef_table <- summary(model)$coefficients
  
  coef_table %>%
    as.data.frame() %>%
    tibble::rownames_to_column("term") %>%
    filter(term == "neg_z") %>%
    mutate(model = model_name)
}

models_neg <- list(
  DDMN   = ddmn_neg,
  VDMN   = vdmn_neg,
  ASAL   = asal_neg,
  Global = global_neg
)

results_neg <- purrr::imap_dfr(models_neg, extract_neg)

results_neg

#write.csv(results_neg, "/results_6_29_26/neg_sr_effects.csv")
#write.csv(results_neg, "/results_6_29_26/neg_sr_effects_no_bad_fMRI.csv")

#Now we do the cognitive test

bais_beh_selected<-select(bais_beh,c("ppg_id","cpt_2digit_dprime","cpt_3digit_dprime","cpt_4digit_dprime"))

colnames(bais_beh_selected)<-c("sub_ID","CPT_2","CPT_3","CPT_4")

bais_df<-subset(df_fin, df_fin$dataset =="BAIS")

df_bais_sr_cog_fin <- left_join(bais_beh_selected,df_fin, by="sub_ID")


df_bais_sr_cog_fin <- df_bais_sr_cog_fin%>%
  drop_na(
    global_sr, group, hr_win, age, gender, dataset,
    cpz_total, nicotine_usage, mean_fd
  )


df_bais_sr_cog_fin$CPT_3<-as.numeric(df_bais_sr_cog_fin$CPT_3)

df_bais_sr_cog_fin <- df_bais_sr_cog_fin %>%
  filter(final_QA2 %in% c("good", "pass","censored"))

table(df_bais_sr_cog_fin$group)

#Gender
group_gender<-table(df_bais_sr_cog_fin$group, df_bais_sr_cog_fin$gender)
print(group_gender)

gender_chi_test<-chisq.test(group_gender)
print(gender_chi_test)

#Race
group_race<-table(df_bais_sr_cog_fin$race,df_bais_sr_cog_fin$group)
print(group_race)

race_fisher_test<-fisher.test(group_race)

print(race_fisher_test)

#Nicotine Usage
group_nu<-table(df_bais_sr_cog_fin$nicotine_usage,df_bais_sr_cog_fin$group)
print(group_nu)

nu_fisher_test<-fisher.test(group_nu)

print(race_fisher_test)

#Age

tapply(df_bais_sr_cog_fin$age, df_bais_sr_cog_fin$group, mean, na.rm = TRUE)
tapply(df_bais_sr_cog_fin$age, df_bais_sr_cog_fin$group, sd, na.rm = TRUE)

t.test(age~group,df_bais_sr_cog_fin)


#CPZ equivlants
tapply(df_bais_sr_cog_fin$cpz_total, df_bais_sr_cog_fin$group, mean, na.rm = TRUE)
tapply(df_bais_sr_cog_fin$cpz_total, df_bais_sr_cog_fin$group, sd, na.rm = TRUE)


#Statistical test of behavior measure across group
t.test(CPT_3 ~group, data=df_bais_sr_cog_fin)


#pos 
tapply(df_bais_sr_cog_fin$pos, df_bais_sr_cog_fin$group, mean, na.rm = TRUE)
tapply(df_bais_sr_cog_fin$pos, df_bais_sr_cog_fin$group, sd, na.rm = TRUE)


#Statistical test of behavior measure across group
t.test(CPT_3 ~group, data=df_bais_sr_cog_fin)


p3a<-ggplot(df_bais_sr_cog_fin, aes(x = group, y = CPT_3, color = group)) +
  geom_boxplot() +
  geom_jitter(width = 0.2) +
  geom_smooth(method = "lm", se = TRUE) +
  stat_compare_means(
    comparisons = list(c("HC", "SSD")),
    method = "t.test",
    label = "p.signif",
    label.y = 6.8,
    size=9
  ) +
  scale_color_manual(values = c("SSD" = "red3", "HC" = "grey40")) +
  labs(x = "Group", y = "CPT 3 Score") +
  coord_cartesian(ylim = c(0, 8)) +
  theme_bw(base_size = 20) +
  theme(legend.position = "none")


#Group comparison of cognitive behavior and switching

df_bais_sr_cog_fin$hr_log<-log(df_bais_sr_cog_fin$hr_win)


df_hc<-subset(df_bais_sr_cog_fin,df_bais_sr_cog_fin$group=="HC")

df_ssd<-subset(df_bais_sr_cog_fin,df_bais_sr_cog_fin$group=="SSD")

library(dplyr)
library(purrr)
library(broom)

# HC
models_hc <- list(
  global_sr = lm(CPT_3 ~ global_sr + age + gender + cpz_total + nicotine_usage + mean_fd, data = df_hc),
  asal      = lm(CPT_3 ~ asal + age + gender + cpz_total + nicotine_usage + mean_fd, data = df_hc)
)

# SSD
models_ssd <- list(
  global_sr = lm(CPT_3 ~ global_sr + age + gender + cpz_total + nicotine_usage + mean_fd, data = df_ssd),
  asal      = lm(CPT_3 ~ asal + age + gender + cpz_total + nicotine_usage + mean_fd, data = df_ssd)
)

# Interaction
models_int <- list(
  global_sr = lm(CPT_3 ~ global_sr * group + age + gender + cpz_total + nicotine_usage + mean_fd,
                 data = df_bais_sr_cog_fin),
  asal      = lm(CPT_3 ~ asal * group + age + gender + cpz_total + nicotine_usage + mean_fd,
                 data = df_bais_sr_cog_fin)
)

extract_sr <- function(model, sr_name) {
  broom::tidy(model) %>%
    filter(term == sr_name) %>%
    mutate(measure = sr_name)
}

hc_results <- imap_dfr(models_hc, extract_sr)
ssd_results <- imap_dfr(models_ssd, extract_sr)

sr_results <- bind_rows(
  hc_results %>% mutate(group = "HC"),
  ssd_results %>% mutate(group = "SSD")
)

sr_results

#write.csv(sr_results,"/results_6_29_26/sr_cog_effects.csv")

extract_interaction <- function(model, sr_name) {
  broom::tidy(model) %>%
    filter(grepl(paste0("^", sr_name, ":group|^group:", sr_name), term)) %>%
    mutate(measure = sr_name)
}

interaction_results <- imap_dfr(models_int, extract_interaction)

interaction_results

#write.csv(interaction_results,"/results_6_29_26/cog_sr_group_interaction.csv")

#Making the plots
p3b<-ggplot(df_bais_sr_cog_fin, aes(x=asal, y=CPT_3, color=group))+geom_point(size=3, alpha=0.8)+
  geom_smooth( method ="lm", se=TRUE)+labs(x="ASAL Switching", y="CPT 3 Score")+
  scale_color_manual(values = c("SSD" = "red3", "HC" = "grey40")) +
  theme_bw(base_size = 20)

p3b

p3c<-ggplot(df_bais_sr_cog_fin, aes(x=global_sr, y=CPT_3, color=group))+geom_point(size=3, alpha=0.8)+
  geom_smooth( method ="lm", se=TRUE)+labs(x="Global Switching", y="CPT 3 Score")+
  scale_color_manual(values = c("SSD" = "red3", "HC" = "grey40")) +
  theme_bw(base_size = 20)


p3c
#Figure 3
p3a <- p3a + theme(legend.position = "none")
p3b <- p3b + theme(legend.position = "none")

(p3a | p3b | p3c ) +
  plot_annotation(tag_levels = "a")

#Testing for group interaction
library(dplyr)

moderation_model_1 <- lm(CPT_3 ~ asal * hr_log + age + gender +
                           nicotine_usage + mean_fd,
                         data = df_hc)

moderation_model_2 <- lm(CPT_3 ~ global_sr * hr_log + age + gender +
                           nicotine_usage + mean_fd,
                         data = df_hc)

#TEST WITH HRV MEASURES
#moderation_model_1 <- lm(CPT_3 ~ asal * hrv_rmssd_log + age + gender +
#                           nicotine_usage + mean_fd,
#                         data = df_hc)

#moderation_model_2 <- lm(CPT_3 ~ global_sr * hrv_rmssd_log + age + gender +
  #                         nicotine_usage + mean_fd,
 #                        data = df_hc)

#moderation_model_1 <- lm(CPT_3 ~ asal * hrv_sdnn_log + age + gender +
#                           nicotine_usage + mean_fd,
 #                        data = df_hc)

#moderation_model_2 <- lm(CPT_3 ~ global_sr * hrv_sdnn_log + age + gender +
#                        nicotine_usage + mean_fd,
 #                        data = df_hc)

moderation_models <- list(
  ASAL = moderation_model_1,
  Global_SR = moderation_model_2
)

extract_moderation <- function(model, model_name){
  
  sm <- summary(model)
  
  # Interaction coefficient
  coef_table <- as.data.frame(sm$coefficients)
  coef_table$term <- rownames(coef_table)
  
  interaction <- coef_table %>%
    filter(grepl(":", term))
  
  # 95% CI
  ci <- confint(model)
  ci <- as.data.frame(ci)
  ci$term <- rownames(ci)
  
  interaction <- interaction %>%
    left_join(ci, by = "term") %>%
    transmute(
      Model = model_name,
      Interaction = term,
      B = Estimate,
      SE = `Std. Error`,
      t = `t value`,
      p = `Pr(>|t|)`,
      CI_lower = `2.5 %`,
      CI_upper = `97.5 %`,
      R2 = sm$r.squared,
      Adj_R2 = sm$adj.r.squared
    )
  
  interaction
}

results_HC <- bind_rows(
  extract_moderation(moderation_model_1, "ASAL"),
  extract_moderation(moderation_model_2, "Global_SR")
)

# FDR correction
results_HC$p_FDR <- p.adjust(results_HC$p, method = "fdr")

results_HC

#write.csv(results_HC,"hr_cog_sr_hc_moderation.csv")
#write.csv(results_HC,"hrv_rmssd_log_cog_sr_hc_moderation.csv")
#write.csv(results_HC,"hrv_sdnn_log_cog_sr_hc_moderation.csv")
#write.csv(results_HC,"hrv_sdnn_log_cog_sr_hc_moderation_no_bad_fmri.csv")

moderation_model_1_p <- lm(
  CPT_3 ~ asal * hr_log + age + gender + cpz_total +
    nicotine_usage + mean_fd,
  data = df_ssd
)

moderation_model_2_p <- lm(
  CPT_3 ~ global_sr * hr_log + age + gender + cpz_total +
    nicotine_usage + mean_fd,
  data = df_ssd
)

#CHECK WITH HRV measures
#moderation_model_1_p <- lm(
 # CPT_3 ~ asal * hrv_rmssd_log + age + gender + cpz_total +
  #  nicotine_usage + mean_fd,
 # data = df_ssd
#)

#moderation_model_2_p <- lm(
 # CPT_3 ~ global_sr * hrv_rmssd_log + age + gender + cpz_total +
 #   nicotine_usage + mean_fd,
#  data = df_ssd
#)

#moderation_model_1_p <- lm(
#  CPT_3 ~ asal * hrv_sdnn_log + age + gender + cpz_total +
#    nicotine_usage + mean_fd,
# data = df_ssd
#)

#moderation_model_2_p <- lm(
 # CPT_3 ~ global_sr * hrv_sdnn_log + age + gender + cpz_total +
 #   nicotine_usage + mean_fd,
#  data = df_ssd
#)


moderation_models_p <- list(
  ASAL = moderation_model_1_p,
  Global_SR = moderation_model_2_p
)

results_SSD <- bind_rows(
  extract_moderation(moderation_model_1_p, "ASAL"),
  extract_moderation(moderation_model_2_p, "Global_SR")
)

# FDR correction
results_SSD$p_FDR <- p.adjust(results_SSD$p, method = "fdr")

results_SSD

#write.csv(results_SSD,"/results_6_29_26/hr_cog_sr_hc_moderation_SSD.csv")
#write.csv(results_SSD,"/results_6_29_26/hrv_rmssd_log_cog_sr_hc_moderation_SSD.csv")
#write.csv(results_SSD,"/results_6_29_26/hrv_sdnn_log_cog_sr_hc_moderation_SSD.csv")
#write.csv(results_SSD,"/results_6_29_26/hrv_sdnn_log_cog_sr_hc_moderation_SSD_no_bad_fMRI.csv")


p4a<-interact_plot(
  moderation_model_1,
  pred = asal,
  modx = hrv_sdnn_log,
  plot.points = TRUE,
  interval = TRUE,
  modx.values = "plus-minus",  # plots at -1 SD, mean, +1 SD of HRV
  colors = "Set1",             # cleaner color palette
  x.label = "ASAL Switching",
  y.label = "CPT-3 (Performance)",
  legend.main = "HRV-SDNN (High / Low)"
)

p4c<-interact_plot(
  moderation_model_2,
  pred = global_sr,
  modx = hrv_sdnn_log,
  plot.points = TRUE,
  interval = TRUE,
  modx.values = "plus-minus",  # plots at -1 SD, mean, +1 SD of HRV
  colors = "Set1",             # cleaner color palette
  x.label = "Global Switching",
  y.label = "CPT-3 (Performance)",
  legend.main = "HRV-SDNN (High / Low)"
)

p4b<-interact_plot(
  moderation_model_1_p,
  pred = asal,
  modx = hrv_sdnn_log,
  plot.points = TRUE,
  interval = TRUE,
  modx.values = "plus-minus",  # plots at -1 SD, mean, +1 SD of HRV
  colors = "Set1",             # cleaner color palette
  x.label = "ASAL Switching",
  y.label = "CPT-3 (Performance)",
  legend.main = "HRV-SDNN (High/ Low)"
)


p4d<-interact_plot(
  moderation_model_2_p,
  pred = global_sr,
  modx = hrv_sdnn_log,
  plot.points = TRUE,
  interval = TRUE,
  modx.values = "plus-minus",  # plots at -1 SD, mean, +1 SD of HRV
  colors = "Set1",             # cleaner color palette
  x.label = "Global Switching",
  y.label = "CPT-3 (Performance)",
  legend.main = "HRV-SDNN (High /Low)"
)

# Figure 4
((p4c | p4d ) /
    ( p4a | p4b )) +
  plot_annotation(tag_levels = "a")

##Three way interaction test

threeway_inter_asal <- lm(CPT_3 ~ group * asal * hr_log + age + gender+cpz_total+ nicotine_usage+mean_fd, data = df_bais_sr_cog_fin)
summary(threeway_inter_asal)

threeway_inter_global <- lm(CPT_3 ~ group * global_sr * hr_log + age + gender+cpz_total+nicotine_usage+mean_fd, data = df_bais_sr_cog_fin)
summary(threeway_inter_global)

#Exploratory check with HRV

#threeway_inter_asal <- lm(CPT_3 ~ group * asal * hrv_rmssd_log + age + gender+cpz_total+ nicotine_usage+mean_fd, data = df_bais_sr_cog_fin)
#summary(threeway_inter_asal)

#hreeway_inter_global <- lm(CPT_3 ~ group * global_sr * hrv_rmssd_log + age + gender+cpz_total+nicotine_usage+mean_fd, data = df_bais_sr_cog_fin)
#summary(threeway_inter_global)

#threeway_inter_asal <- lm(CPT_3 ~ group * asal * hrv_sdnn_log + age + gender+cpz_total+ nicotine_usage+mean_fd, data = df_bais_sr_cog_fin)
#summary(threeway_inter_asal)

#threeway_inter_global <- lm(CPT_3 ~ group * global_sr * hrv_sdnn_log + age + gender+cpz_total+nicotine_usage+mean_fd, data = df_bais_sr_cog_fin)
#summary(threeway_inter_global)


get_interactions <- function(model, model_name) {
  coef_df <- summary(model)$coefficients |> as.data.frame()
  coef_df$term <- rownames(coef_df)
  
  coef_df |>
    dplyr::filter(grepl(":", term)) |>
    dplyr::mutate(model = model_name) |>
    dplyr::select(model, term, Estimate, `Std. Error`, `t value`, `Pr(>|t|)`)
}

asal_interactions   <- get_interactions(threeway_inter_asal, "Salience")
global_interactions <- get_interactions(threeway_inter_global, "Global")

interaction_df <- dplyr::bind_rows(
  asal_interactions,
  global_interactions
)

interaction_df <- interaction_df |>
  dplyr::mutate(
    p_fdr = p.adjust(`Pr(>|t|)`, method = "fdr"),
    signif_fdr = case_when(
      p_fdr < .001 ~ "***",
      p_fdr < .01  ~ "**",
      p_fdr < .05  ~ "*",
      TRUE         ~ "ns"
    )
  )

#three-way interaction statistical test outputs, final analysis
interaction_df

#write.csv(interaction_df,"/results_6_29_26/hr_cog_sr_3way_interactions.csv")
#write.csv(interaction_df,"/results_6_29_26/hrv_rmssd_cog_sr_3way_interactions.csv")
#write.csv(interaction_df,"/results_6_29_26/hrv_sdnn_cog_sr_3way_interactions.csv")
#write.csv(interaction_df,"/results_6_29_26/hrv_sdnn_cog_sr_3way_interactions_no_bad_fMRI.csv")
