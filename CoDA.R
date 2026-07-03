###########################################################################################
###########################CoDA############################################################
###########################################################################################
#data_clean

#Removing the data with the sleeping hour 0 and >960 mons.
#data1_removed <- data1 |> dplyr::filter(Sleeping_min < 540 | Sleeping_min > 960)
data_coda   <- data1_clean |> dplyr::filter(Sleeping_min >= 540 & Sleeping_min <= 960)

#call in the time-use variables 
Sleep=data_coda$Sleeping_min 
Sedentary=data_coda$Sedentary_min 
LightPA=data_coda$Light_min 
MVPA=data_coda$MVPA_min 

#the time-use composition 
comp=cbind(Sleep, Sedentary, LightPA, MVPA) 
comp=acomp(comp) ##designate it as a compositional variable 

#define sequential binary partition (SBP) 
sbp1 = matrix(c( 1, 1, -1,-1, 
                 1, -1, 0, 0, 
                 0, 0, 1, -1), 
              ncol=4, byrow=TRUE) 
psi1 = gsi.buildilrBase(t(sbp1)) ## The orthonormal matrix 

#create isometric log ratios (ilr.1) using the above SBP and orthonormal basis V=psi1. Put ilrs into a data.frame, (X).To adjust the predictions 
#for non-compositional covariates such as sex and age, also include these covariates as columns in the dataframe (X).  
colnames(data_coda)

ilr.1=ilr(comp, V=psi1) 
X<-data.frame(ilr.1,
              age = data_coda$Age_Corrected,
              sex = factor(data_coda$Q11_SEX),
              obesity = factor(data_coda$Gen_obesity),
              psu = data_coda$PSU_CODE,
              strata = data_coda$STATE_CD,
              weight = data_coda$WT_2011_NEW_full,
              dm = data_coda$Diabetes_YN) 


# First need to creating the survey design
#library(survey)

design <- svydesign(
  id = ~psu,
  strata = ~strata,
  weights = ~weight,
  data = X,
  nest = TRUE
)

#create logistic model (glm1.bmi), where data.frame =X contains the explanatory variables.
glm1.dm <- svyglm(dm ~ V1 + V2 + V3 + age + sex + obesity,
                  design = design,
                  family = quasibinomial())


summary(glm1.dm)

colnames(model.matrix(glm1.dm))

exp(coef(glm1.dm))



#find the mean composition 
(m=mean(comp)) #comp has been designated as acomp, therefore R knows it’s a composition and returns the compositional mean. 


clo(m, total=1440) ##to look at the mean in minutes/day. 


#predict for the reallocation of 30 minutes 
delta<-30/1440  #30 minutes in proportions. 


# IF ALSO INCLUDING NON-COMPOSITONAL COVARIATES (e.g., sex and age) these the median (create strings to mimic the model coefs) 
#(mod_factor_names<-paste0(c(""))) 
mod_factor_names <- c("age", "sexFemale", "obesityGen Obesity")


# these are the means in the transformed space 
mean_ilr<-ilr(m,V=psi1) 
# get the design matrix from the LM 
X<-model.matrix(glm1.dm) 

#########################

# get the names of the design matrix cols (coincide with beta hat values) 
names_X<-colnames(X) 
# this is a boolean vector denoting the cols of X that have to with the ilr vars 
ilr_cols<-1:ncol(X) %in% grep("V",names_X) 
# this is a boolean vector denoting the cols of X that are either: 
# the intercept 
# the factor levels @ the median 
factor_cols<-names_X %in% mod_factor_names 
# beta estimates 
(beta_hat<-matrix(coefficients(glm1.dm),ncol=1)) 


# this is our vector of new variable values 
# just get the design matrix structure to start with 
(x0<-t(X[1,,drop=FALSE])) 
rownames(x0)

# make ilr columns the means in the transformed space 
x0[ilr_cols,]<-c(mean_ilr) 
# make non-ilr vars ==0 (for time being) 
x0[!ilr_cols,]<-0 
# now make intercept 1 
x0["(Intercept)",]<-1 
# now make factor levels @ the median = 1 (i.e., switch on)  
x0[factor_cols,]<-1 
###########################################
# Set age to a typical value
x0["age", ] <- median(data_coda$Age_Corrected, na.rm = TRUE)

# Choose sex for prediction
x0["sexFemale", ] <- 2   # Female
#x0["sexMale", ] <- 1 # Male

x0["obesityGen Obesity", ] <- 1   # obesity

####################################################

# predict changes between all possible pairwise component combinations 
poss_vals<-c(1,-1,0,0) 
nc<-length(poss_vals) 
# number of combinations is 
# K = total permutations / number of double ups 
(K<-factorial(nc)/(nc-length(unique(poss_vals))+1)) 


poss_comps<-matrix(0,nrow=K,ncol=nc,dimnames=list(NULL,names(m))) 

k<-0  

for(i in 1:nc) for(j in 1:nc) if(i!=j) 
{  
  k<-k+1 
  poss_comps[k,c(i,j)]<-c(1,-1) 
} 

poss_comps 



delta_mat<-delta*poss_comps 

m_delta<-matrix(rep(m,k),nrow=k,byrow=TRUE) 
m_delta<-m_delta+delta_mat 
m_delta 



mean_delta<-t(as.data.frame(ilr(m_delta,V=psi1))) 

(x0<-t(X[1:12,,drop=FALSE])) 

x0[ilr_cols,]<-c(mean_ilr) 
x0[!ilr_cols,]<-0 

x0_star<-x0 
x0_star[ilr_cols,]<-mean_delta-x0[ilr_cols,] 

y0_star<-c(t(x0_star) %*% beta_hat) 
#######################################################
#V_beta <- vcov(glm1.dm)
#se_y0_star <- sqrt(diag(t(x0_star) %*% V_beta %*% x0_star))
#crit_val <- qnorm(0.975)
#########################################################

re_alloc_nms<-rep("",k) #make labels for reallocations 
comps<-colnames(poss_comps) 
for(i in 1:k) re_alloc_nms[i]<- 
  paste0("+ ",format(comps[poss_comps[i,]==1],width=4,justify="right") 
         ," - ",format(comps[poss_comps[i,]==-1],width=4,justify="right")) 

bound_fac<-c(0,-1,1) 
preds<-crit_val * matrix(bound_fac,nrow=k,ncol=3,byrow=TRUE) 
rownames(preds)<-re_alloc_nms 
colnames(preds)<-c("pred","ci_95_lo","ci_95_up") 
for(j in 1:3) preds[,j]<-y0_star+preds[,j]*se_y0_star 

# Converting to Odds Ratio
preds_OR <- exp(preds)



##Here the predicted change in zBMI for 30 min reallocations, and the 95% CI 

(round(preds_OR, 3)) 



# Creating the table format

# Convert matrix to data frame
results <- as.data.frame(preds_OR)

# Extract "From" and "To" activities
results$Comparison <- rownames(results)

results$To <- sub("\\+\\s*(.*?)\\s*-.*", "\\1", results$Comparison)
results$From <- sub(".*-\\s*(.*)", "\\1", results$Comparison)

# Create OR (95% CI) column
results$`OR (95% CI)` <- sprintf(
  "%.3f (%.3f–%.3f)",
  results$pred,
  results$ci_95_lo,
  results$ci_95_up
)

# Final table
final_table <- results[, c("From", "To", "OR (95% CI)")]

final_table

#Other table format
final_table2 <- data.frame(
  Reallocation = paste(results$From, "\u2192", results$To),
  `OR (95% CI)` = results$`OR (95% CI)`
)

final_table2

