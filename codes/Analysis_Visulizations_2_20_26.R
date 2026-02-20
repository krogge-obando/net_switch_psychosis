#This code will compute the entire analysis for sr-psychosis manuscript

#Author : Kim Kundert-Obando

library(dplyr)
library(tidyverse)
library(lmerTest)
library(dplyr)
library(patchwork)
library(FDRestimation)
library(interactions)

#add paths to datasets to BAIS and HW_TMS datasets
df_bais<-read.csv("/Users/roggeokk/Desktop/Projects/sr-psychosis/data/BAIS_check_qa_fin_11_18_25_recheck.csv")
df_bais_sr<-read.csv("/Users/roggeokk/Desktop/Projects/sr-psychosis/data/BAIS_net_sr_results.csv")
df_age<-read.csv("/Users/roggeokk/Desktop/Projects/sr-psychosis/data/BAISStudy-Inclusionenrollmentr_DATA_2025-11-11_2048_FIN.csv")
df_bais_demo<-read.csv("/Users/roggeokk/Desktop/Projects/sr-psychosis/data/BAISStudy-DemographicImagingSu_DATA_fin.csv")
bais_beh<-read.csv("/Users/roggeokk/Desktop/Projects/sr-psychosis/data/BAISStudy-CognitiveClinicalAnd_DATA_2025-11-05_1544.csv")

hw_tms_beh<-read.csv("/Users/roggeokk/Desktop/Projects/sr-psychosis/data/K23_Behavioral_Kim.csv")
df_hw_tms_fin<-read.csv("/Users/roggeokk/Desktop/Projects/sr-psychosis/data/HW_TMS_net_sr_hrv_qa_master_11_18_25.csv")

# Prepare both datasets
df_bais_fin<-left_join(df_bais,df_bais_sr,by="scan_ID")

df_bais_fin <- df_bais_fin %>% filter(final_QA=="good")

table(df_bais_fin$group)

df_bais_fin$group <- factor(df_bais_fin$group, levels=c(3,2), labels = c("HC","SSD"))

df_bais_demo<- df_bais_demo %>% filter(participant_id !=1)

df_bais_demo$sex_at_birth___0

df_bais_demo <- df_bais_demo %>%
  mutate(
    gender = case_when(
      sex_at_birth___0 == 1 ~ "Male",
      sex_at_birth___1 == 1 ~ "Female",
      TRUE ~ NA_character_  # if neither male nor female
    )
  )

df_bais_demo <- df_bais_demo %>%
  mutate(
    gender_num = case_when(
      gender == "Male" ~ 1,
      gender == "Female" ~ 2,
      TRUE ~ NA_real_
    )
  )

df_bais_demo$nicotine_usage <- with(df_bais_demo,
                                ifelse(
                                  is.na(used_tobacco) & is.na(patch),
                                  "unknown",
                                  ifelse(
                                    (!is.na(used_tobacco) & used_tobacco == 0) |
                                      (!is.na(patch) & patch == 1),
                                    "user",
                                    "non_user"
                                  )
                                ))

df_bais_demo <- df_bais_demo %>%
  mutate(
    gender_num = case_when(
      gender == "Male" ~ 1,
      gender == "Female" ~ 2,
      TRUE ~ NA_real_
    )
  )

df_age <- df_age %>%
  mutate(
    race = case_when(
      race___0 == 1 ~ "Unknown",
      race___1 == 1 ~ "American Indian or Alaskan Native",
      race___2 == 1 ~ "Asian",
      race___3 == 1 ~ "Black or African American",
      race___4 == 1 ~ "Native Hawaiian or Pacific Islander",
      race___5 == 1 ~ "White",
      race___6 == 1 ~ "Middle Eastern/ Northern African",
      race___1 == 1 ~ "Multiracial or More than one race",
      race___1 == 1 ~ "Other",
      TRUE ~ NA_character_  # if neither male nor female
    )
  )

df_bais_demo$cpz_total

bais_demo_select<-select(df_bais_demo,c("id","gender_num","cpz_total","nicotine_usage"))

colnames(bais_demo_select)<-c("sub_ID","gender","cpz_total","nicotine_usage")

df_age<-select(df_age,c("sub_ID","age","race"))

bais_demo_fin<-left_join(bais_demo_select,df_age,by="sub_ID")

bais_demo_fin<- bais_demo_fin %>%
  mutate(cpz_total = ifelse(is.na(cpz_total) | cpz_total == "", 0, cpz_total))

df_hw_tms_fin$group <- factor(df_hw_tms_fin$group, levels=c(1,2), labels = c("PC","SSD"))

hw_tms_demo_selected<-select(hw_tms_beh,c("subid","demog_age","demog_gender","demog_race","cpz_equivalent"))


hw_tms_demo_selected <- hw_tms_demo_selected %>%
  filter(!is.na(demog_age) & demog_age != "")

hw_tms_demo_selected <- hw_tms_demo_selected %>%
  mutate(cpz_equivalent = ifelse(is.na(cpz_equivalent) | cpz_equivalent == "", 0, cpz_equivalent))

colnames(hw_tms_demo_selected)<-c("sub_ID","age","gender","demog_race","cpz_total")

hw_tms_demo_selected$race <- factor(hw_tms_demo_selected$demog_race, levels=c(1,2,3,4,5,6,7), labels = c("Black or African American","Native Hawaiian or Pacific Islander","American Indian or Alaskan Native","White","Asian","Multiracial or More than one race","Other"))

hw_tms_demo_selected<-select(hw_tms_demo_selected,c("sub_ID","age","gender","race","cpz_total"))

hw_tms_demo_selected$nicotine_usage<-rep("user",84)

df_demo_fin<-rbind(bais_demo_fin,hw_tms_demo_selected)

##Merge datasets

df_bais_fin_select<-select(df_bais_fin, c("sub_ID","scan_ID","scan","dataset","group","final_QA","hrv_win","hrv_rmssd","hrv_sdnn","hrv_hf","hrv_lf","asal", "psal", "ddmn","vdmn","lcen","rcen","aud","basg","hvis","lang","prec","pvis","sens","vis_s"))
df_hw_fin_select<-select(df_hw_tms_fin, c("sub_ID","scan_ID","scan","dataset","group","final_QA","hrv_win","hrv_rmssd","hrv_sdnn","hrv_hf","hrv_lf","asal", "psal", "ddmn","vdmn","lcen","rcen","aud","basg","hvis","lang","prec","pvis","sens","vis_s"))

df_bais_fin_select<-left_join(df_bais_fin_select,bais_demo_fin, by = "sub_ID")
df_hw_fin_select<-left_join(df_hw_fin_select,hw_tms_demo_selected)

df_hw_fin_select %>%
  filter(group %in% c("SSD", "PC")) %>%
  distinct(sub_ID, group) %>%
  count(group)

df_fin<-rbind(df_bais_fin_select,df_hw_fin_select)
df_fin<-drop_na(df_fin)

df_fin <- df_fin %>%
  filter(final_QA == "good")

df_fin %>%
  filter(group %in% c("SSD", "HC","PC")) %>%
  distinct(sub_ID, group) %>%
  count(group)

table(df_fin$group)

#Compute Group Differences for Table 1

#Gender

# Keep one row per subject
df_unique <- df_fin[!duplicated(df_fin$sub_ID), ]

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

tapply(df_unique$cpz_total, df_unique$group, mean, na.rm = TRUE)
tapply(df_unique$cpz_total, df_unique$group, sd, na.rm = TRUE)

cpz_model <- aov(cpz_total ~ group, data = df_unique)
summary(cpz_model)
TukeyHSD(cpz_model)

#Nicotine Usage

group_nu <- table(df_unique$group, df_unique$nicotine_usage)

print(group_nu)

nu_fisher_test<-fisher.test(group_nu)


#Compare HRV

#derive log hrv_rmssd and log hrv_sdnn but we only do hr_log for the mediation tests

df_fin$hrv_rmssd_log<-log(df_fin$hrv_rmssd)
df_fin$hrv_sdnn_log<-log(df_fin$hrv_sdnn)
df_fin$hr_log<-log(df_fin$hrv_win)

hrv_vars <- c("hrv_win", "hrv_rmssd_log", "hrv_sdnn_log")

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

hr_anova_results$q_value <- p.adjust(hr_anova_results$p_value, method = "fdr")


#Figure 1 in manuscript

p1a<-ggplot(df_fin,aes(x=group, y=hrv_win, color=group))+geom_boxplot()+
  geom_jitter(width=0.2, size=3, alpha=0.8)+
  scale_color_manual(values =c("HC"="grey40","SSD"="red3","PC"="blue3"))+
  labs(x="Group", y="HR (beats per min)")+theme_bw(base_size=20)

p1b<-ggplot(df_fin,aes(x=group, y=hrv_rmssd_log, color=group))+geom_boxplot()+
  geom_jitter(width=0.2, size=3, alpha=0.8)+
  scale_color_manual(values =c("HC"="grey40","SSD"="red3","PC"="blue3"))+
  labs(x="Group", y="ln(HRV RMSSD) ")+theme_bw(base_size=20)

p1c<-ggplot(df_fin,aes(x=group, y=hrv_sdnn_log, color=group))+geom_boxplot()+
  geom_jitter(width=0.2, size=3, alpha=0.8)+
  scale_color_manual(values =c("HC"="grey40","SSD"="red3","PC"="blue3"))+
  labs(x="Group", y="ln(HRV SDNN")+theme_bw(base_size=20)

p1a <- p1a + theme(legend.position = "none")
p1b <- p1b + theme(legend.position = "none")

(p1a | p1b | p1c) +
  plot_annotation(tag_levels = "a")


#compare sr of ddmn, asal, vdmn across group

df_fin$global_sr <- rowMeans(df_fin[, c("asal", "psal", "ddmn","vdmn","lcen","rcen","aud","basg","hvis","lang","prec","pvis","sens","vis_s")], na.rm = TRUE)


vars<-c("ddmn","vdmn","asal","global_sr")

# Run ANOVAs
sr_anova_list <- lapply(vars, run_anova)

# Combine ANOVA results
sr_anova_results <- do.call(rbind, lapply(sr_anova_list, `[[`, "anova"))

sr_anova_results$q_value<- p.adjust(sr_anova_results$p_value, method = "fdr")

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


#Make Figure2

library(ggplot2)
library(ggsignif)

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
  geom_signif(comparisons = list(c("PC","HC"), c("PC","SSD")),
              annotations = c("*","**"), 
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
  geom_signif(comparisons = list(c("SSD","HC"), c("PC","HC"), c("PC","SSD")),
              annotations = c("*","**","*"), 
              y_position = c(0.026, 0.021, 0.022), # stagger bars, SSD-HC highest
              tip_length = 0.03,
              textsize = 10) +
  coord_cartesian(ylim = c(0, 0.03))

p2a <- p2a + theme(legend.position = "none")
p2b <- p2b + theme(legend.position = "none")
p2c <- p2c + theme(legend.position = "none")

(p2a | p2b | p2c | p2d ) +
  plot_annotation(tag_levels = "a")


df_fin$hr_log<-log(df_fin$hrv_win)

df_fin$group <- factor(df_fin$group, levels = c("HC","PC","SSD"))

df_fin <- df_fin %>% filter(nicotine_usage != "unknown")

df_fin$nicotine_usage <- factor(df_fin$nicotine_usage, levels = c("user","non_user"))

# Fit models
ddmn_hr   <- lmer(ddmn ~ hrv_win * group + age + gender + cpz_total + nicotine_usage + (1 | sub_ID), data = df_fin)
vdmn_hr   <- lmer(vdmn ~ hrv_win * group + age + gender + cpz_total + nicotine_usage + (1 | sub_ID), data = df_fin)
asal_hr   <- lmer(asal ~ hrv_win * group + age + gender + cpz_total + nicotine_usage + (1 | sub_ID), data = df_fin)
global_hr <- lmer(global_sr ~ hrv_win * group + age + gender + cpz_total + nicotine_usage + (1 | sub_ID), data = df_fin)

# Function to extract interaction row
extract_interaction <- function(model, model_name) {
  coef_table <- summary(model)$coefficients
  
  coef_table %>%
    as.data.frame() %>%
    tibble::rownames_to_column("term") %>%
    filter(grepl("hrv_win:group", term)) %>%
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


# Fit models
ddmn_nu   <- lmer(ddmn ~ nicotine_usage * group + age + gender + cpz_total  + (1 | sub_ID), data = df_fin)
vdmn_nu   <- lmer(vdmn ~ nicotine_usage * group + age + gender + cpz_total  + (1 | sub_ID), data = df_fin)
asal_nu   <- lmer(asal ~ nicotine_usage * group + age + gender + cpz_total  + (1 | sub_ID), data = df_fin)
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

interaction_results

summary(vdmn_nu)

levels(df_fin$group)

p2c2<-ggplot(df_fin, aes(x=hrv_win, y=asal, color=group))+geom_point(size=3, alpha=0.8)+
  geom_smooth( method ="lm", se=FALSE)+labs(x="Mean HR (beats per min)", y="ASAL Switching Rate")+
  scale_color_manual(values = c("SSD" = "red3", "HC" = "grey40","PC"="blue3")) +
  theme_bw(base_size = 20)

p2b2<-ggplot(df_fin, aes(x=hrv_win, y=vdmn, color=group))+geom_point(size=3, alpha=0.8)+
  geom_smooth( method ="lm", se=FALSE)+labs(x="Mean HR (beats per min)", y="VDMN Switching Rate")+
  scale_color_manual(values = c("SSD" = "red3", "HC" = "grey40","PC"="blue3")) +
  theme_bw(base_size = 20)

p2d2<-ggplot(df_fin, aes(x=hrv_win, y=global_sr, color=group))+geom_point(size=3, alpha=0.8)+
  geom_smooth( method ="lm", se=FALSE)+labs(x="Mean HR (beats per min)", y="Global Switching Rate")+
  scale_color_manual(values = c("SSD" = "red3", "HC" = "grey40","PC"="blue3")) +
  theme_bw(base_size = 20)

p2a2<-ggplot(df_fin, aes(x=hrv_win, y=ddmn, color=group))+geom_point(size=3, alpha=0.8)+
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

#Group difference in cognitive performance

#Prep the dataframes

bais_beh_selected<-select(bais_beh,c("ppg_id","cpt_2digit_dprime","cpt_3digit_dprime","cpt_4digit_dprime"))

colnames(bais_beh_selected)<-c("sub_ID","CPT_2","CPT_3","CPT_4")

df_bais_sr_cog_fin <- left_join(df_bais_fin_select,bais_beh_selected, by="sub_ID")

df_bais_sr_cog_fin$global_sr <- rowMeans(df_bais_sr_cog_fin[, c("asal", "psal", "ddmn","vdmn","lcen","rcen","aud","basg","hvis","lang","prec","pvis","sens","vis_s")], na.rm = TRUE)

df_bais_sr_cog_fin$CPT_3<-as.numeric(df_bais_sr_cog_fin$CPT_3)

df_bais_sr_cog_fin<-df_bais_sr_cog_fin %>% filter(final_QA == "good")

#Gender
group_gender<-table(df_bais_sr_cog_fin$group, df_bais_sr_cog_fin$gender)
print(group_gender)

gender_chi_test<-chisq.test(group_gender)
print(gender_chi_test)

#Race
group_race<-table(df_bais_sr_cog_fin$race,df_bais_sr_cog_fin$group)
#print(group_race)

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

library(ggpubr)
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


df_bais_sr_cog_fin$hr_log<-log(df_bais_sr_cog_fin$hrv_win)


df_hc<-subset(df_bais_sr_cog_fin,df_bais_sr_cog_fin$group=="HC")

df_ssd<-subset(df_bais_sr_cog_fin,df_bais_sr_cog_fin$group=="SSD")

#Separate linear model testing HC

CPT_GSR<-lm(CPT_3 ~global_sr+age+gender+cpz_total+nicotine_usage,data=df_hc)
summary(CPT_GSR)

CPT_ASAL<-lm(CPT_3 ~asal+age+gender+cpz_total+nicotine_usage,data=df_hc)
summary(CPT_ASAL)

#Separate linear model testing PSY

CPT_GSR<-lm(CPT_3 ~global_sr+age+gender+cpz_total+nicotine_usage,data=df_ssd)
summary(CPT_GSR)

CPT_ASAL<-lm(CPT_3 ~asal+age+gender+cpz_total+nicotine_usage,data=df_ssd)
summary(CPT_ASAL)

#Testing for group interaction

CPT_GSR<-lm(CPT_3 ~global_sr*group+age+gender+cpz_total+nicotine_usage,data=df_bais_sr_cog_fin)
summary(CPT_GSR)

CPT_ASAL<-lm(CPT_3 ~asal*group+age+gender+cpz_total+nicotine_usage,data=df_bais_sr_cog_fin)
summary(CPT_ASAL)

#Making the plots
p3b<-ggplot(df_bais_sr_cog_fin, aes(x=asal, y=CPT_3, color=group))+geom_point(size=3, alpha=0.8)+
  geom_smooth( method ="lm", se=TRUE)+labs(x="ASAL Switching", y="CPT 3 Score")+
  scale_color_manual(values = c("SSD" = "red3", "HC" = "grey40")) +
  theme_bw(base_size = 20)

p3c<-ggplot(df_bais_sr_cog_fin, aes(x=global_sr, y=CPT_3, color=group))+geom_point(size=3, alpha=0.8)+
  geom_smooth( method ="lm", se=TRUE)+labs(x="Global Switching", y="CPT 3 Score")+
  scale_color_manual(values = c("SSD" = "red3", "HC" = "grey40")) +
  theme_bw(base_size = 20)

#Figure 3
p3a <- p3a + theme(legend.position = "none")
p3b <- p3b + theme(legend.position = "none")

(p3a | p3b | p3c ) +
  plot_annotation(tag_levels = "a")

##Moderation HC vs PSY


moderation_model_1 <- lm(CPT_3 ~ asal * hr_log + age + gender + nicotine_usage, data = df_hc)
summary(moderation_model_1)

moderation_model_2 <- lm(CPT_3 ~ global_sr * hr_log + age + gender + nicotine_usage, data = df_hc)
summary(moderation_model_2)

moderation_models <- list(moderation_model_1, moderation_model_2)

interaction_pvals <- sapply(moderation_models, function(m) {
  coefs <- summary(m)$coefficients
  term_name <- grep(":", rownames(coefs), value = TRUE)
  if(length(term_name) == 1) {
    coefs[term_name, "Pr(>|t|)"]
  } else {
    NA  # in case interaction is missing
  }
})

interaction_pvals_fdr <- p.adjust(interaction_pvals, method = "fdr")

results_HC <- data.frame(
  model = paste0("moderation_model_", 1:2),
  interaction_pval = interaction_pvals,
  interaction_pval_fdr = interaction_pvals_fdr
)

moderation_model_1_p <- lm(CPT_3 ~ asal * hr_log + age + gender + cpz_total + nicotine_usage, data = df_ssd)
summary(moderation_model_1_p)

moderation_model_2_p <- lm(CPT_3 ~ global_sr * hr_log + age + gender + nicotine_usage, data = df_ssd)
summary(moderation_model_2_p)

moderation_models <- list(moderation_model_1_p, moderation_model_2_p)

interaction_pvals <- sapply(moderation_models, function(m) {
  coefs <- summary(m)$coefficients
  term_name <- grep(":", rownames(coefs), value = TRUE)
  if(length(term_name) == 1) {
    coefs[term_name, "Pr(>|t|)"]
  } else {
    NA  # in case interaction is missing
  }
})

interaction_pvals_fdr <- p.adjust(interaction_pvals, method = "fdr")

results_PSY <- data.frame(
  model = paste0("moderation_model_", 1:2,"_p"),
  interaction_pval = interaction_pvals,
  interaction_pval_fdr = interaction_pvals_fdr
)

p4a<-interact_plot(
  moderation_model_1,
  pred = asal,
  modx = hr_log,
  plot.points = TRUE,
  interval = TRUE,
  modx.values = "plus-minus",  # plots at -1 SD, mean, +1 SD of HRV
  colors = "Set1",             # cleaner color palette
  x.label = "ASAL Switching",
  y.label = "CPT-3 (Performance)",
  legend.main = "HR (Low / High)"
)
p4c<-interact_plot(
  moderation_model_2,
  pred = global_sr,
  modx = hr_log,
  plot.points = TRUE,
  interval = TRUE,
  modx.values = "plus-minus",  # plots at -1 SD, mean, +1 SD of HRV
  colors = "Set1",             # cleaner color palette
  x.label = "Global Switching",
  y.label = "CPT-3 (Performance)",
  legend.main = "HR (Low / High)"
)

p4b<-interact_plot(
  moderation_model_1_p,
  pred = asal,
  modx = hr_log,
  plot.points = TRUE,
  interval = TRUE,
  modx.values = "plus-minus",  # plots at -1 SD, mean, +1 SD of HRV
  colors = "Set1",             # cleaner color palette
  x.label = "ASAL Switching",
  y.label = "CPT-3 (Performance)",
  legend.main = "HR (Low / High)"
)


p4d<-interact_plot(
  moderation_model_2_p,
  pred = global_sr,
  modx = hr_log,
  plot.points = TRUE,
  interval = TRUE,
  modx.values = "plus-minus",  # plots at -1 SD, mean, +1 SD of HRV
  colors = "Set1",             # cleaner color palette
  x.label = "Global Switching",
  y.label = "CPT-3 (Performance)",
  legend.main = "HR (Low / Medium / High)"
)

# Figure 4
((p4c | p4d ) /
    ( p4a | p4b )) +
  plot_annotation(tag_levels = "a")

##Three way interaction test

threeway_inter_asal <- lm(CPT_3 ~ group * asal * hr_log + age + gender+cpz_total+nicotine_usage, data = df_bais_sr_cog_fin)
summary(threeway_inter_asal)

threeway_inter_global <- lm(CPT_3 ~ group * global_sr * hr_log + age + gender+cpz_total+nicotine_usage, data = df_bais_sr_cog_fin)
summary(threeway_inter_global)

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




