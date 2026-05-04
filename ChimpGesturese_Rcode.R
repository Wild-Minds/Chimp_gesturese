##OLD CODE IGNORE and use updated file-name: ChimpGesturese_Rcode_anonym.R

### Set libraries --------------------------------------
library(tidyverse)
library(dplyr)
library(tidyr)
library(lubridate)
library(stringr)
library(lme4)
library(lmerTest)
library(ggplot2)
library(car)
library(multcomp)
library(parallel)
library(doParallel)
library(MuMIn)

### Source functions
source("/Users/XX/diagnostic_fcns.r")
source("/Users/XX/boot_glmm.r")
source("/Users/XX/detect_sequences_Mac.R")
source("/Users/XX/diagnostic_fcns.r")
source("/Users/XX/aic_c_fac.r")

### Import dataset
gest.data.hr <- read.csv(file = "/Users/XX/Gest_dataset_hr.csv", header = T, sep = ",")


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
write.table(x=tests1, file="/Users/XX/Coef_PAUmodel_drop.csv", row.names=T,
            col.names=T, sep="\t")
write.table(x=ph_M1_rcpage, file="/Users/XX/PH_PAUModel.csv", row.names=T,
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


write.table(x=ci_PAUmodel, file="/Users/XX/ConfInt_Model1.csv", row.names=T,
            col.names=T, sep="\t")

# plot confidence intervals 
m.stab.plot(boot.bin_m1$ci.estimates)
write.table(x=ci_M1, file="/Users/XX/CI_Model1.csv", row.names=T,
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
boot.bin_HRmodel=boot.glmm.pred(model.res=full_M2, excl.warnings=F,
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

