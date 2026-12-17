### Set libraries --------------------------------------
library(tidyverse)
library(dplyr)
library(tidyr)
library(lubridate)
library(stringr)
library(lme4)
library(lmerTest)
library(ggplot2)
library(multcomp)
library(parallel)
library(doParallel)
library(MuMIn)

### Source functions
source("/Users/XX/diagnostic_fcns.r")
source("/Users/XX/boot_glmm.r")
source("/Users/XX/detect_sequences_Mac.R")
source("/Users/XX/aic_c_fac.r")

### Import dataset
gest.data.hr <- read.csv(file = "/Users/XX/Gest_dataset_hr_anonym_updated.csv", header = T, sep = ",")


########### INFERENCE #############
###PAU_model

## Transform variables
#Ga_duration
gest.data.hr$log.Ga_duration <- log(gest.data.hr$Ga_duration)

#z.center Age
gest.data.hr$z.Sgn_age=as.vector(scale(gest.data.hr$Sgn_age))
gest.data.hr$z.Rcp_age=as.vector(scale(gest.data.hr$Rcp_age))

## Create full model 
full_PAUmodel= lmer(
  log.Ga_duration~z.Sgn_age+ Sgn_sex + Rcp_age_cat + Rcp_sex + Kinship + Social_unit+	
    (1|Signaller)+ 
    (1|Recipient)+
    (1|Goal_lumped),
  data=gest.data.hr,  			  
  REML=F) 

## Check Colinearity 
xx=lm(
  log.Ga_duration~z.Sgn_age+ Sgn_sex + Rcp_age_cat + Rcp_sex + Kinship + Social_unit,
  data=gest.data) 			              
vif(xx)  

## Check distribution of residuals
diagnostics.plot(full_PAUmodel)


## Extract coefficients 
coef_PAUmodel <- round(summary(full_PAUmodel)$coefficients,3)
coef_PAUmodel

# Get more reliable p-values using drop1
testsPAUmodel=as.data.frame(drop1(full_PAUmodel,test="Chisq"))
testsPAUmodel=round(testsPAUmodel,3)

# Get posthoc comparisons
ph_PAUmodel_rcpage <- summary(glht(full_PAUmodel,linfct=mcp(Rcp_age_cat="Tukey")),
                        test=adjusted("holm"))
ph_PAUmodel_rcpage <- as.data.frame(ph_PAUmodel_rcpage$test[c("coefficients", "sigma", "tstat", "pvalues")])
colnames(ph_PAUmodel_rcpage) <- c("Estimate", "Std.Error", "z value", "p value")
ph_PAUmodel_rcpage$Contrast <- rownames(ph_PAUmodel_rcpage)
rownames(ph_PAUmodel_rcpage) <- NULL

ph_PAUmodel_rcpage

# Export coefficients
write.table(x=coef_PAUmodel, file="/Users/XX/Coef_PAUmodel.csv", row.names=T,
            col.names=T, sep="\t")
write.table(x=testsPAUmodel, file="/Users/XX/Coef_PAUmodel_drop.csv", row.names=T,
            col.names=T, sep="\t")
write.table(x=ph_PAUmodel_rcpage, file="/Users/XX/PH_PAUModel.csv", row.names=T,
            col.names=T, sep="\t")

## Full-null model comparison
# Create null model 
null_PAUmodel= lmer(
  log.Ga_duration~z.Sgn_age+ Sgn_sex + Rcp_sex + Kinship + Social_unit+	
    (1|Signaller)+ 
    (1|Recipient)+
    (1|Goal_lumped),
  data=gest.data,  			  
  REML=F) 

# Comparing full and null model
as.data.frame(anova(null_PAUmodel, full_PAUmodel, test="Chisq")) 


## Confidence intervals
# source("boot_glmm.r") - 
boot.bin_PAUmodel=boot.glmm.pred(model.res=full_PAUmodel, excl.warnings=F,
                           para=F)
# extract CI values
ci_PAUmodel <- round(boot.bin_PAUmodel$ci.estimates,3)


# plot confidence intervals 
m.stab.plot(boot.bin_m1$ci.estimates)
write.table(x=ci_PAUmodel, file="/Users/XX/CI_PAUmodel.csv", row.names=T,
            col.names=T, sep="\t")

names(gest.data)

### Plot
# zoomed in 95% of the data
threshold_Ga <- quantile(gest.data$Ga_duration, 0.95) #7.35

# reorder rcp age
gest.data$Rcp_age_cat <- factor(gest.data$Rcp_age_cat, levels=c('Infant', 'Juvenile', 'Subadult', 'Adult'))

# Violin plot
ggplot(gest.data, aes(x = Rcp_age_cat, y = Ga_duration)) +
  geom_violin(trim=FALSE)+
  geom_jitter(color="grey", size=0.4, alpha=0.8) +
  geom_boxplot(width=0.1, fill=NA) +
  labs(x = "Recipient age category", y = "Performed Action Unit duration") +
  theme_classic()+
  theme(text = element_text(size=16))+
  coord_cartesian(
    xlim = c(1, 4), ylim = c(0, 7.5)) 


### HR Model 

## Transform variables
gest.data.hr$log.Hr_duration <- log(gest.data.hr$Hr_duration)

hr.data <- gest.data.hr %>%
  filter(Hr_type == 1)

## Create full model 
full_HRmodel= lmer(
  log.Hr_duration~z.Sgn_age+ Sgn_sex + Rcp_age_cat + Rcp_sex + Kinship + Social_unit+	
    (1|Signaller)+ 
    (1|Recipient)+
    (1|Goal_lumped),
  data=hr.data,  			  
  REML=F) 
# Check Colinearity 
xx=lm(
  log.Hr_duration~z.Sgn_age+ Sgn_sex + Rcp_age_cat + Rcp_sex + Kinship + Social_unit,
  data=hr.data) 			              
vif(xx)  

# Check distribution of residuals
diagnostics.plot(full_HRmodel) 


## Extract coefficients 
coef_HRmodel <- round(summary(full_HRmodel)$coefficients,3)
coef_HRmodel

# Get more reliable p-values using drop1
testsHRmodel =as.data.frame(drop1(full_HRmodel,test="Chisq"))
testsHRmodel=round(testsHRmodel,3)

# Get posthoc comparisons
ph_HRmodel_rcpage <- summary(glht(full_HRmodel,linfct=mcp(Rcp_age_cat="Tukey")),
                        test=adjusted("holm"))

ph_HRmodel_rcpage <- as.data.frame(ph_HRmodel_rcpage$test[c("coefficients", "sigma", "tstat", "pvalues")])
colnames(ph_HRmodel_rcpage) <- c("Estimate", "Std.Error", "z value", "p value")
ph_HRmodel_rcpage$Contrast <- rownames(ph_HRmodel_rcpage)
rownames(ph_HRmodel_rcpage) <- NULL

ph_HRmodel_rcpage          

# Export coefficients
write.table(x=coef_HRmodel, file="/Users/XX/Coef_HRmodel.csv", row.names=T,
            col.names=T, sep="\t")
write.table(x=testsHRmodel, file="/Users/XX/Coef_HRmodel_drop.csv", row.names=T,
            col.names=T, sep="\t")
write.table(x=ph_HRmodel_rcpage, file="/Users/XX/PH_HRmodel.csv", row.names=T,
            col.names=T, sep="\t")

## Full-null model comparison
# Create null model 
null_HRmodel= lmer(
  log.Hr_duration~z.Sgn_age+ Sgn_sex + Rcp_sex + Kinship + Social_unit+	
    (1|Signaller)+ 
    (1|Recipient)+
    (1|Goal_lumped),
  data=hr.data,  			  
  REML=F) 

# Comparing full and null model 
as.data.frame(anova(null_HRmodel, full_HRmodel, test="Chisq")) 

## Confidence intervals 
# source("boot_glmm.r") - 
boot.bin_HRmodel=boot.glmm.pred(model.res=full_HRmodel, excl.warnings=F,
                           para=F)
# extract CI values
ci_HRmodel <- round(boot.bin_HRmodel$ci.estimates,3)

# plot confidence intervals - 
m.stab.plot(boot.bin_HRmodel$ci.estimates)
write.table(x=ci_HRmodel, file="/Users/XX/CI_HRmodel.csv", row.names=T,
            col.names=T, sep="\t")

## plot HR

#zoomed in 95% of the data
threshold_Hr <- quantile(hr.data$Hr_duration, 0.95) 

hr.data$Rcp_age_cat <- factor(
  hr.data$Rcp_age_cat,
  levels = c("Infant", "Juvenile", "Subadult", "Adult")
)

ggplot(hr.data, aes(x = Rcp_age_cat, y = Hr_duration)) +
  geom_violin(trim=FALSE)+
  geom_jitter(color="grey", size=0.4, alpha=0.8) +
  geom_boxplot(width=0.1,fill=NA) +
  labs(x = "Recipient age category", y = "Hold/Repetition duration") +
  theme_classic()+
  theme(text = element_text(size=16))+
  coord_cartesian(
    xlim = c(1, 4), ylim = c(0, 7))


### Rate Model
## Import dataset 
seq.data <- read.csv(file = "/Users/XX/Seq_dataset2.csv", header=T, sep=",")

## Transform variables
#z.center Age
seq.data$z.Sgn_age=as.vector(scale(seq.data$Sgn_age))
seq.data$z.Rcp_age=as.vector(scale(seq.data$Rcp_age))

## Create full model
full_RateModel=glmer(Rate~z.Sgn_age+ Sgn_sex + Rcp_age_cat+ Rcp_sex+ Kinship+ Social_unit+  
                (1|Signaller)+
                (1|Recipient)+
                (1|Goal_lumped),
              data=seq.data,
              family = Gamma(link = "log"))


## Model checks
# Check for overdispersion
overdisp.test(full_RateModel) 


# Check Colinearity 
xx=lm(Rate~z.Sgn_age+ Sgn_sex+ Rcp_age_cat+ Rcp_sex+ Kinship+ Social_unit,
      data=seq.data)
vif(xx)  

# Check BLUPS
ranef.diagn.plot(full_RateModel)

## Full-null model comparison #  
## Create null model
null_RateModel=glmer(Rate~z.Sgn_age+ Sgn_sex + Rcp_sex+ Kinship+ Social_unit+  
                (1|Signaller)+
                (1|Recipient)+
                (1|Goal_lumped),
              data=seq.data,
              family = Gamma(link = "log"))


# Comparing full and null model:
as.data.frame(anova(null_RateModel, full_RateModel, test="Chisq")) 

# extract coefficients 
coefRateModel <- round(summary(full_RateModel)$coefficients,3)

# Get more reliable p-values using drop1
testsRateModel =as.data.frame(drop1(full_RateModel,test="Chisq"))
testsRateModel=round(testsRateModel,3)
testsRateModel


write.table(x=coefRateModel, file="/Users/XX/Coef_RateModel.csv", row.names=T,
            col.names=T, sep="\t")
write.table(x=testsRateModel, file="/Users/XX/Coef_RateModel_drop.csv", row.names=T,
            col.names=T, sep="\t")

# Get confidence intervals
boot.binRateModel=boot.glmm.pred(model.res=full_RateModel, excl.warnings=F,
                         para=F)

# plot confidence intervals - a bit wide
m.stab.plot(boot.binRateModel$ci.estimates)
ciRateModel <- round(boot.binRateModel$ci.estimates,3)
write.table(x=ciRateModel, file="/Users/XX/ci_RateModel.csv", row.names=T,
            col.names=T, sep="\t")


#### Extra Analyses ####

### PAU_model_GT (controlling for Gesture type)

contr = lmerControl(optimizer = "bobyqa",
                    optCtrl = list(maxfun = 2e5))


## Create full model 
full_PAUmodel_GT= lmer(
  log.Ga_duration~z.Sgn_age+ Sgn_sex + Rcp_age_cat + Rcp_sex + Kinship + Social_unit+	
    (1|Signaller)+ 
    (1|Recipient)+
    (1|Goal_lumped)+
    (1|Gesture_record),
  data=gest.data.hr,  			  
  REML=F) 

## Extract coefficients 
coef_PAUmodel_GT <- round(summary(full_PAUmodel_GT)$coefficients,3)
coef_PAUmodel_GT

# Get more reliable p-values using drop1
testsPAUmodel_GT=as.data.frame(drop1(full_PAUmodel_GT,test="Chisq"))
testsPAUmodel_GT=round(testsPAUmodel_GT,3)

# Export coefficients
write.table(x=coef_PAUmodel_GT, file="/Users/XX/Coef_PAUmodelGT.csv", row.names=T,
            col.names=T, sep="\t")
write.table(x=testsPAUmodel_GT, file="/Users/XX/Coef_PAUmodelGT_drop.csv", row.names=T,
            col.names=T, sep="\t")


## Full-null model comparison
# Create null model 
null_PAUmodel_GT= lmer(
  log.Ga_duration~z.Sgn_age+ Sgn_sex + Rcp_sex + Kinship + Social_unit+	
    (1|Signaller)+ 
    (1|Recipient)+
    (1|Goal_lumped)+
    (1|Gesture_record),
  data=gest.data.hr,  			  
  REML=F) 

# Comparing full and null model
as.data.frame(anova(null_PAUmodel_GT, full_PAUmodel_GT, test="Chisq")) 


## Confidence intervals
# source("boot_glmm.r") - 
boot.bin_PAUmodel_GT=boot.glmm.pred(model.res=full_PAUmodel_GT, excl.warnings=F,
                                 para=F)
# extract CI values
ci_PAUmodel_GT <- round(boot.bin_PAUmodel$ci.estimates,3)


write.table(x=ci_PAUmodel_GT, file="/Users/XX/ConfInt_ModelGT.csv", row.names=T,
            col.names=T, sep="\t")

# plot confidence intervals 
m.stab.plot(boot.bin_m1$ci.estimates)
write.table(x=ci_PAUmodel_GT, file="/Users/XX/CI_ModelGT.csv", row.names=T,
            col.names=T, sep="\t")

### HR_Model_GT (controlling for Gesture Type)

## Create full model 
full_HRmodel= lmer(
  log.Hr_duration~z.Sgn_age+ Sgn_sex + Rcp_age_cat + Rcp_sex + Kinship + Social_unit+	
    (1|Signaller)+ 
    (1|Recipient)+
    (1|Goal_lumped)+
    (1|Gesture_record),
  data=hr.data,  			  
  REML=F) 

## Extract coefficients 
coef_HRmodel_GT <- round(summary(full_HRmodel_GT)$coefficients,3)
coef_HRmodel_GT

# Get more reliable p-values using drop1
testsHRmodel_GT =as.data.frame(drop1(full_HRmodel_GT,test="Chisq"))
testsHRmodel_GT=round(testsHRmodel_GT,3)
      

# Export coefficients
write.table(x=coef_HRmodel_GT, file="/Users/XX/Coef_HRmodelGT.csv", row.names=T,
            col.names=T, sep="\t")
write.table(x=testsHRmodel_GT, file="/Users/XX/Coef_HRmodelGT_drop.csv", row.names=T,
            col.names=T, sep="\t")


## Full-null model comparison
# Create null model 
null_HRmodel_GT= lmer(
  log.Hr_duration~z.Sgn_age+ Sgn_sex + Rcp_sex + Kinship + Social_unit+	
    (1|Signaller)+ 
    (1|Recipient)+
    (1|Goal_lumped)+
    (1|Gesture_record),
  data=hr.data,  			  
  REML=F) 

# Comparing full and null model 
as.data.frame(anova(null_HRmodel_GT, full_HRmodel_GT, test="Chisq")) 

## Confidence intervals 
# source("boot_glmm.r") - 
boot.bin_HRmodel_GT=boot.glmm.pred(model.res=full_HRmodel_GT, excl.warnings=F,
                                para=F)
# extract CI values
ci_HRmodel_GT <- round(boot.bin_HRmodel_GT$ci.estimates,3)

# plot confidence intervals - 
m.stab.plot(boot.bin_HRmodel_GT$ci.estimates)
write.table(x=ci_HRmodel_GT, file="/Users/XX/CI_HRmodelGT.csv", row.names=T,
            col.names=T, sep="\t")

### MAU model ###
# Full model 
full_MAUmodel= lmer(
  log.Mau_duration~z.Sgn_age+ Sgn_sex + Rcp_age_cat + Rcp_sex + Kinship + Social_unit+	
    (1|Signaller)+ 
    (1|Recipient)+
    (1|Goal_lumped),
  data=gest.data.hr,  			  
  REML=F) 

coef_MAUmodel <- round(summary(full_MAUmodel)$coefficients,3)
coef_MAU

write.table(x=coef_MAU, file="/Users/XX/Coef_MAUmodel.csv", row.names=T,
            col.names=T, sep="\t")

null_MAUmodel= lmer(
  log.Mau_duration~z.Sgn_age+ Sgn_sex + Rcp_sex + Kinship + Social_unit+	
    (1|Signaller)+ 
    (1|Recipient)+
    (1|Goal_lumped),
  data=gest.data.hr,  			  
  REML=F) 

## Comparing full and null model 
as.data.frame(anova(null_MAUmodel, full_MAUmodel, test="Chisq")) 

## Confidence intervals 
# source("boot_glmm.r") - 
boot.bin_MAUmodel=boot.glmm.pred(model.res=full_MAUmodel, excl.warnings=F,
                            para=F)
# extract CI values
ci_MAUmodel <- round(boot.bin_MAUmodel$ci.estimates,3)

# plot confidence intervals - it's ok
m.stab.plot(boot.bin_MAU$ci.estimates)
write.table(x=ci_MAU, file="/Users/XX/CI_MAUmodel.csv", row.names=T,
            col.names=T, sep="\t")
