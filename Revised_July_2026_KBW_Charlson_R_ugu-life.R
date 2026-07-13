library(readr)

library(dplyr)
library(stringr)
library (tidyverse)

#some symbols for me {}

#the data from Andreas Nov25th 2025 has 24 vars, ending with "slutrapporterad"
patientregister_slutenvard <-read.csv ("/safe/data/RAW_DATA/SOCIALSTYRELSEN/patientregister_slutenvard.csv")
#patientregister_oppenvard <- read_csv("patientregister_oppenvard.csv")
#patientregister_slutenvard <- read_csv("patientregister_slutenvard.csv")

#library (summarytools)

#names(patientregister_oppenvard)
#names(patientregister_slutenvard)
#options(max.print = 100000)
#use table instead of frequency?
#freq(patientregister_slutenvard$AR, plot=F) 
#indatum is a chr
#str(patientregister_slutenvard$INDATUM)
#table (format(patientregister_slutenvard$INDATUM,1,4))


#freq(patientregister_slutenvard$INDATUM, plot=F) 
#freq(patientregister_slutenvard$UTDATUM, plot=F) 

#patientregister_slutenvard$DIAGNOS
#patientregister_slutenvard$UTDATUM
#patientregister_slutenvard$OUTDATE <- format(patientregister_slutenvard$UTDATUM,"%Y%d%d")
#patientregister_slutenvard$OUTDATE
#patients <- subset(patientregister_slutenvard, select=c(ID,DIAGNOS,OUTDATE))

#check if missings on UTDATUM
sum(is.na(patientregister_slutenvard$UTDATUM))
sum(patientregister_slutenvard$UTDATUM =="")


#I will fix datum, since it seems their script is using a numeric version?

patients <- patientregister_slutenvard %>%
  transmute(
    group = ID,
    datum = as.numeric(gsub("-","", UTDATUM)),
    diagnos=as.character(DIAGNOS)
  )
#check
patients$datum
sum(is.na(patients$datum))
summary(patients$datum)

#########################################################################################################
# This script was based on the publication:
#  
#  Adaptation of the Charlson comorbidity index for register-based research in Sweden. 
#  Jonas F. Ludvigsson, Peter Appelros, Johan Askling, Liisa Byberg, Juan-Jesus Carrero, Anna Mia Ekström, Magnus Ekström, Karin Ekström Smedby, 
#  Hannes Hagström, Stefan James, Bengt Järvholm, Karl Michaelsson, Nancy L. Pedersen, Helene Sundelin, Kristina Sundquist, Johan Sundström. Clinical Epidemiology, 2021:13.
#
# The actual scripts (available in R, STATA and SAS) were created by Bjorn Roelstraete and Jonas Söderling. Data management: Mariam Lashkariani
##########################################################################################################

## version 4

## Help

# Import patient file in long format. The patient file should contain three columns:
# One column with patient/ID numbers,
# one column with ICD codes, 
# and one column with dates. As of version 4 of the script, it is recommended to use the OUTDATE to look for ICD codes, and the INDATE to define disease onset. 
# The codes should be a string variable with different ICD codes separated by a whitespace. 
# ICD7 and ICD8 codes can have a comma, ICD9 and ICD10 codes should not have a dot.
# The date column should be formatted as yyyymmdd.

# Required packages
#library(dplyr)


# Import patient file and call it "patients"
#patients <- read.csv("/safe/data/RAW_DATA/SOCIALSTYRELSEN/patientregister_slutenvard.csv")
# Rename the date column to "datum", the ICD codes column to "diagnos" and the patient/id column to "group" 
# and drop the other columns

###BUt i have already done that with transmute above, so I skip their first line

#patients <- rename(patients, group=ID ,datum=UTDATUM , diagnos=DIAGNOS) %>% select(group, datum, diagnos)
#try with CDR
#patients <- read.csv ("/safe/data/RAW_DATA/SOCIALSTYRELSEN/dors.csv")
#in principle, we only need ULORSAK (main cause of death)

#patients <- rename(patients, group=ID ,datum=DODSDAT , diagnos=ULORSAK) %>% select(group, datum, diagnos)
# Create object to store the Charlson score with one line per patient/ID.
Matrix <- distinct(patients,group)
###################################################################################################################################################################
## CCI

# Myocardial_infarction
icd7  <- "\\<420,1"
icd8  <- "\\<410|\\<411|\\<412,01|\\<412,91"
icd9  <- "\\<410|\\<412"
icd10 <- "\\<I21|\\<I22|\\<I252"

ICD7  <- patients[patients$datum<19690000,][grep(icd7,patients[patients$datum<19690000,]$diagnos),]
ICD8  <- patients[patients$datum >= 19690000 & patients$datum < 19870000,][grep(icd8,patients[patients$datum >= 19690000 & patients$datum < 19870000,]$diagnos),]
ICD9  <- patients[patients$datum >= 19870000 & patients$datum < 19980000,][grep(icd9,patients[patients$datum >= 19870000 & patients$datum < 19980000,]$diagnos),]
ICD10 <- patients[patients$datum >= 19970000,][grep(icd10,patients[patients$datum >= 19970000,]$diagnos),]
ptnts <- bind_rows(ICD7,ICD8,ICD9,ICD10) %>% group_by(group) %>% filter(row_number(datum)==1) %>% ungroup %>% rename(date.Myocardial_infarction=datum,diagnos.Myocardial_infarction=diagnos) 
Matrix <- left_join(Matrix,ptnts,by=c("group"="group"),copy=T)
Matrix <- Matrix %>% mutate(Myocardial_infarction=if_else(!is.na(date.Myocardial_infarction),1,0,missing=0))
rm(icd7, icd8, icd9, icd10, ICD7, ICD8, ICD9, ICD10, ptnts)

# Congestive_heart_failure
icd7  <- "\\<422,21|\\<422,22|\\<434,1|\\<434,2"
icd8  <- "\\<425,08|\\<425,09|\\<427,0|\\<427,1|\\<428"
icd9  <- paste(c("\\<402A", "402B", "402X", "404A","404B","404X","425E","425F","425H","425W","425X","428"),collapse="|\\<")
icd10 <- "\\<I110|\\<I130|\\<I132|\\<I255|\\<I420|\\<I426|\\<I427|\\<I428|\\<I429|\\<I43|\\<I50"

ICD7  <- patients[patients$datum<19690000,][grep(icd7,patients[patients$datum<19690000,]$diagnos),]
ICD8  <- patients[patients$datum >= 19690000 & patients$datum < 19870000,][grep(icd8,patients[patients$datum >= 19690000 & patients$datum < 19870000,]$diagnos),]
ICD9 <- patients[patients$datum >= 19870000 & patients$datum < 19980000,][grep(icd9,patients[patients$datum >= 19870000 & patients$datum < 19980000,]$diagnos),]
ICD10 <- patients[patients$datum >= 19970000,][grep(icd10,patients[patients$datum >= 19970000,]$diagnos),]
ptnts <- bind_rows(ICD7,ICD8,ICD9,ICD10) %>% group_by(group) %>% filter(row_number(datum)==1) %>% ungroup %>% rename(date.Congestive_heart_failure=datum,diagnos.Congestive_heart_failure=diagnos) 
Matrix <- left_join(Matrix,ptnts,by=c("group"="group"),copy=T)
Matrix <- Matrix %>% mutate(Congestive_heart_failure=if_else(!is.na(date.Congestive_heart_failure),1,0,missing=0))
rm(icd7, icd8, icd9, icd10, ICD7, ICD8, ICD9, ICD10, ptnts)

# Peripheral_vascular_disease
icd7  <- "\\<450,1|\\<451|\\<453"
icd8  <- "\\<440|\\<441|\\<443,1|\\<443,9"
icd9  <- "\\<440|\\<441|\\<443B|\\<443X|\\<447B|\\<557"
icd10 <- "\\<I70|\\<I71|\\<I731|\\<I738|\\<I739|\\<I771|\\<I790|\\<I792|\\<K55"

ICD7  <- patients[patients$datum<19690000,][grep(icd7,patients[patients$datum<19690000,]$diagnos),]
ICD8  <- patients[patients$datum >= 19690000 & patients$datum < 19870000,][grep(icd8,patients[patients$datum >= 19690000 & patients$datum < 19870000,]$diagnos),]
ICD9 <- patients[patients$datum >= 19870000 & patients$datum < 19980000,][grep(icd9,patients[patients$datum >= 19870000 & patients$datum < 19980000,]$diagnos),]
ICD10  <- patients[patients$datum >= 19970000,][grep(icd10,patients[patients$datum >= 19970000,]$diagnos),]
ptnts <- bind_rows(ICD7,ICD8,ICD9,ICD10) %>% group_by(group) %>% filter(row_number(datum)==1) %>% ungroup %>% rename(date.Peripheral_vascular_disease=datum,diagnos.Peripheral_vascular_disease=diagnos) 
Matrix <- left_join(Matrix,ptnts,by=c("group"="group"),copy=T)
Matrix <- Matrix %>% mutate(Peripheral_vascular_disease=if_else(!is.na(date.Peripheral_vascular_disease),1,0,missing=0))
rm(icd7, icd8, icd9, icd10, ICD7, ICD8, ICD9, ICD10, ptnts)

# Cerebrovascular_disease
icd7  <- paste(c("\\<330",331:334),collapse="|\\<")
icd8  <- "\\<430|\\<431|\\<432|\\<433|\\<434|\\<435|\\<436|\\<437|\\<438"
icd9  <- "\\<430|\\<431|\\<432|\\<433|\\<434|\\<435|\\<436|\\<437|\\<438"
icd10 <- "\\<G45|\\<I60|\\<I61|\\<I62|\\<I63|\\<I64|\\<I67|\\<I69"

ICD7  <- patients[patients$datum<19690000,][grep(icd7,patients[patients$datum<19690000,]$diagnos),]
ICD8  <- patients[patients$datum >= 19690000 & patients$datum < 19870000,][grep(icd8,patients[patients$datum >= 19690000 & patients$datum < 19870000,]$diagnos),]
ICD9 <- patients[patients$datum >= 19870000 & patients$datum < 19980000,][grep(icd9,patients[patients$datum >= 19870000 & patients$datum < 19980000,]$diagnos),]
ICD10  <- patients[patients$datum >= 19970000,][grep(icd10,patients[patients$datum >= 19970000,]$diagnos),]
ptnts <- bind_rows(ICD7,ICD8,ICD9,ICD10) %>% group_by(group) %>% filter(row_number(datum)==1) %>% ungroup %>% rename(date.Cerebrovascular_disease=datum,diagnos.Cerebrovascular_disease=diagnos) 
Matrix <- left_join(Matrix,ptnts,by=c("group"="group"),copy=T)
Matrix <- Matrix %>% mutate(Cerebrovascular_disease=if_else(!is.na(date.Cerebrovascular_disease),1,0,missing=0))
rm(icd7, icd8, icd9, icd10, ICD7, ICD8, ICD9, ICD10, ptnts)

# Chronic_obstructive_pulmonary_disease
icd7  <- "\\<502|\\<527,1"
icd8  <- "\\<491|\\<492"
icd9  <- "\\<491|\\<492|\\<496"
icd10 <- "\\<J43|\\<J44"

ICD7  <- patients[patients$datum<19690000,][grep(icd7,patients[patients$datum<19690000,]$diagnos),]
ICD8  <- patients[patients$datum >= 19690000 & patients$datum < 19870000,][grep(icd8,patients[patients$datum >= 19690000 & patients$datum < 19870000,]$diagnos),]
ICD9 <- patients[patients$datum >= 19870000 & patients$datum < 19980000,][grep(icd9,patients[patients$datum >= 19870000 & patients$datum < 19980000,]$diagnos),]
ICD10  <- patients[patients$datum >= 19970000,][grep(icd10,patients[patients$datum >= 19970000,]$diagnos),]
ptnts <- bind_rows(ICD7,ICD8,ICD9,ICD10) %>% group_by(group) %>% filter(row_number(datum)==1) %>% ungroup %>% rename(date.Chronic_obstructive_pulmonary_disease=datum,diagnos.Chronic_obstructive_pulmonary_disease=diagnos) 
Matrix <- left_join(Matrix,ptnts,by=c("group"="group"),copy=T)
Matrix <- Matrix %>% mutate(Chronic_obstructive_pulmonary_disease=if_else(!is.na(date.Chronic_obstructive_pulmonary_disease),1,0,missing=0))
rm(icd7, icd8, icd9, icd10, ICD7, ICD8, ICD9, ICD10, ptnts)

# Chronic_other_pulmonary_disease
icd7  <- paste(c("\\<241",501,523:526),collapse="|\\<")
icd8  <- paste(c("\\<490",493,515:518),collapse="|\\<")
icd9  <- paste(c("\\<490",493:495,500:508,516,517),collapse="|\\<")
icd10 <- paste(c("\\<J45",41,42,46,47,60:70),collapse="|\\<J")

ICD7  <- patients[patients$datum<19690000,][grep(icd7,patients[patients$datum<19690000,]$diagnos),]
ICD8  <- patients[patients$datum >= 19690000 & patients$datum < 19870000,][grep(icd8,patients[patients$datum >= 19690000 & patients$datum < 19870000,]$diagnos),]
ICD9 <- patients[patients$datum >= 19870000 & patients$datum < 19980000,][grep(icd9,patients[patients$datum >= 19870000 & patients$datum < 19980000,]$diagnos),]
ICD10  <- patients[patients$datum >= 19970000,][grep(icd10,patients[patients$datum >= 19970000,]$diagnos),]
ptnts <- bind_rows(ICD7,ICD8,ICD9,ICD10) %>% group_by(group) %>% filter(row_number(datum)==1) %>% ungroup %>% rename(date.Chronic_other_pulmonary_disease=datum,diagnos.Chronic_other_pulmonary_disease=diagnos) 
Matrix <- left_join(Matrix,ptnts,by=c("group"="group"),copy=T)
Matrix <- Matrix %>% mutate(Chronic_other_pulmonary_disease=if_else(!is.na(date.Chronic_other_pulmonary_disease),1,0,missing=0))
rm(icd7, icd8, icd9, icd10, ICD7, ICD8, ICD9, ICD10, ptnts)

# Rheumatic_disease
icd7  <- paste(c("\\<722,00","722,01","722,10","722,20","722,23","456,0","456,1","456,2","456,3"),collapse="|\\<")
icd8  <- paste(c("\\<446",696,"712,0","712,1","712,2","712,3","712,5", 716, "734,0", "734,1", "734,9"),collapse="|\\<")
icd9  <- paste(c("\\<446","696A","710A","710B","710C","710D","710E",714,"719D",720,725),collapse="|\\<")
icd10 <- paste(c("\\<M05","06",123,"070","071","072","073","08",13,30,313:316,32:34,350:351,353,45:46),collapse="|\\<M")

ICD7  <- patients[patients$datum<19690000,][grep(icd7,patients[patients$datum<19690000,]$diagnos),]
ICD8  <- patients[patients$datum >= 19690000 & patients$datum < 19870000,][grep(icd8,patients[patients$datum >= 19690000 & patients$datum < 19870000,]$diagnos),]
ICD9 <- patients[patients$datum >= 19870000 & patients$datum < 19980000,][grep(icd9,patients[patients$datum >= 19870000 & patients$datum < 19980000,]$diagnos),]
ICD10  <- patients[patients$datum >= 19970000,][grep(icd10,patients[patients$datum >= 19970000,]$diagnos),]
ptnts <- bind_rows(ICD7,ICD8,ICD9,ICD10) %>% group_by(group) %>% filter(row_number(datum)==1) %>% ungroup %>% rename(date.Rheumatic_disease=datum,diagnos.Rheumatic_disease=diagnos) 
Matrix <- left_join(Matrix,ptnts,by=c("group"="group"),copy=T)
Matrix <- Matrix %>% mutate(Rheumatic_disease=if_else(!is.na(date.Rheumatic_disease),1,0,missing=0))
rm(icd7, icd8, icd9, icd10, ICD7, ICD8, ICD9, ICD10, ptnts)

# Dementia
icd7  <- "\\<304|\\<305"
icd8  <- "\\<290"
icd9  <- "\\<290|\\<294B|\\<331A|\\<331B|\\<331C|\\<331X"
icd10 <- "\\<F00|\\<F01|\\<F02|\\<F03|\\<F051|\\<G30|\\<G311|\\<G319"

ICD7  <- patients[patients$datum<19690000,][grep(icd7,patients[patients$datum<19690000,]$diagnos),]
ICD8  <- patients[patients$datum >= 19690000 & patients$datum < 19870000,][grep(icd8,patients[patients$datum >= 19690000 & patients$datum < 19870000,]$diagnos),]
ICD9 <- patients[patients$datum >= 19870000 & patients$datum < 19980000,][grep(icd9,patients[patients$datum >= 19870000 & patients$datum < 19980000,]$diagnos),]
ICD10  <- patients[patients$datum >= 19970000,][grep(icd10,patients[patients$datum >= 19970000,]$diagnos),]
ptnts <- bind_rows(ICD7,ICD8,ICD9,ICD10) %>% group_by(group) %>% filter(row_number(datum)==1) %>% ungroup %>% rename(date.Dementia=datum,diagnos.Dementia=diagnos) 
Matrix <- left_join(Matrix,ptnts,by=c("group"="group"),copy=T)
Matrix <- Matrix %>% mutate(Dementia=if_else(!is.na(date.Dementia),1,0,missing=0))
rm(icd7, icd8, icd9, icd10, ICD7, ICD8, ICD9, ICD10, ptnts)

# Hemiplegia
icd7 <- "\\<351|\\<352|\\<357,00"
icd8 <- "\\<343|\\<344"
icd9 <- "\\<342|\\<343|\\<344A|\\<344B|\\<344C|\\<344D|\\<344E|\\<344F"
icd10 <- "\\<G114|\\<G80|\\<G81|\\<G82|\\<G830|\\<G831|\\<G832|\\<G833|\\<G838"

ICD7  <- patients[patients$datum<19690000,][grep(icd7,patients[patients$datum<19690000,]$diagnos),]
ICD8  <- patients[patients$datum >= 19690000 & patients$datum < 19870000,][grep(icd8,patients[patients$datum >= 19690000 & patients$datum < 19870000,]$diagnos),]
ICD9 <- patients[patients$datum >= 19870000 & patients$datum < 19980000,][grep(icd9,patients[patients$datum >= 19870000 & patients$datum < 19980000,]$diagnos),]
ICD10  <- patients[patients$datum >= 19970000,][grep(icd10,patients[patients$datum >= 19970000,]$diagnos),]
ptnts <- bind_rows(ICD7,ICD8,ICD9,ICD10) %>% group_by(group) %>% filter(row_number(datum)==1) %>% ungroup %>% rename(date.Hemiplegia=datum,diagnos.Hemiplegia=diagnos) 
Matrix <- left_join(Matrix,ptnts,by=c("group"="group"),copy=T)
Matrix <- Matrix %>% mutate(Hemiplegia=if_else(!is.na(date.Hemiplegia),1,0,missing=0))
rm(icd7, icd8, icd9, icd10, ICD7, ICD8, ICD9, ICD10, ptnts)

# Diabetes_without_chronic_complication
icd7 <- "\\<260,09"
icd8 <-  "\\<250,00|\\<250,07|\\<250,08"
icd9 <- "\\<250A|\\<250B|\\<250C"
# Diabetes_without_chronic_complication  (ICD-10, corrected to match official)
icd10 <- "\\<E100|\\<E101|\\<E106|\\<E108|\\<E109|\\<E110|\\<E111|\\<E118|\\<E119|\\<E120|\\<E121|\\<E129|\\<E130|\\<E131|\\<E139|\\<E140|\\<E141|\\<E149"

ICD7  <- patients[patients$datum<19690000,][grep(icd7,patients[patients$datum<19690000,]$diagnos),]
ICD8  <- patients[patients$datum >= 19690000 & patients$datum < 19870000,][grep(icd8,patients[patients$datum >= 19690000 & patients$datum < 19870000,]$diagnos),]
ICD9 <- patients[patients$datum >= 19870000 & patients$datum < 19980000,][grep(icd9,patients[patients$datum >= 19870000 & patients$datum < 19980000,]$diagnos),]
ICD10  <- patients[patients$datum >= 19970000,][grep(icd10,patients[patients$datum >= 19970000,]$diagnos),]
ptnts <- bind_rows(ICD7,ICD8,ICD9,ICD10) %>% group_by(group) %>% filter(row_number(datum)==1) %>% ungroup %>% rename(date.Diabetes_without_chronic_complication=datum,diagnos.Diabetes_without_chronic_complication=diagnos) 
Matrix <- left_join(Matrix,ptnts,by=c("group"="group"),copy=T)
Matrix <- Matrix %>% mutate(Diabetes_without_chronic_complication=if_else(!is.na(date.Diabetes_without_chronic_complication),1,0,missing=0))
rm(icd7, icd8, icd9, icd10, ICD7, ICD8, ICD9, ICD10, ptnts)

# Diabetes_with_chronic_complication
icd7 <- "\\<260,2|\\<260,21|\\<260,29|\\<260,3|\\<260,4|\\<260,49|\\<260,99"
icd8 <- "\\<250,01|\\<250,02|\\<250,03|\\<250,04|\\<250,05"
icd9 <- "\\<250D|\\<250E|\\<250F|\\<250G"
icd10 <- "\\<E102|\\<E103|\\<E104|\\<E105|\\<E107|\\<E112|\\<E113|\\<E114|\\<E115|\\<E116|\\<E117|\\<E122|\\<E123|\\<E124|\\<E125|\\<E126|\\<E127|\\<E132|\\<E133|\\<E134|\\<E135|\\<E136|\\<E137|\\<E142|\\<E143|\\<E144|\\<E145|\\<E146|\\<E147"

ICD7  <- patients[patients$datum<19690000,][grep(icd7,patients[patients$datum<19690000,]$diagnos),]
ICD8  <- patients[patients$datum >= 19690000 & patients$datum < 19870000,][grep(icd8,patients[patients$datum >= 19690000 & patients$datum < 19870000,]$diagnos),]
ICD9 <- patients[patients$datum >= 19870000 & patients$datum < 19980000,][grep(icd9,patients[patients$datum >= 19870000 & patients$datum < 19980000,]$diagnos),]
ICD10  <- patients[patients$datum >= 19970000,][grep(icd10,patients[patients$datum >= 19970000,]$diagnos),]
ptnts <- bind_rows(ICD7,ICD8,ICD9,ICD10) %>% group_by(group) %>% filter(row_number(datum)==1) %>% ungroup %>% rename(date.Diabetes_with_chronic_complication=datum,diagnos.Diabetes_with_chronic_complication=diagnos) 
Matrix <- left_join(Matrix,ptnts,by=c("group"="group"),copy=T)
Matrix <- Matrix %>% mutate(Diabetes_with_chronic_complication=if_else(!is.na(date.Diabetes_with_chronic_complication),1,0,missing=0))
Matrix <- Matrix %>% mutate(Diabetes_without_chronic_complication=if_else(Diabetes_with_chronic_complication==1,0,Diabetes_without_chronic_complication))
rm(icd7, icd8, icd9, icd10, ICD7, ICD8, ICD9, ICD10, ptnts)

# Renal_disease
icd7 <- "\\<592|\\<593|\\<792"
icd8 <- "\\<582|\\<583|\\<584|\\<792|\\<593|\\<403,99|\\<404,99|\\<792,99|\\<Y29,01"
icd9 <- "\\<403A|\\<403B|\\<403X|\\<582|\\<583|\\<585|\\<586|\\<588A|\\<V42A|\\<V45B|\\<V56"
icd10 <- "\\<I120|\\<I131|\\<N032|\\<N033|\\<N034|\\<N035|\\<N036|\\<N037|\\<N052|\\<N053|\\<N054|\\<N055|\\<N056|\\<N057|\\<N11|\\<N18|\\<N19|\\<N250|\\<Q611|\\<Q612|\\<Q613|\\<Q614|\\<Z49|\\<Z940|\\<Z992"

ICD7  <- patients[patients$datum<19690000,][grep(icd7,patients[patients$datum<19690000,]$diagnos),]
ICD8  <- patients[patients$datum >= 19690000 & patients$datum < 19870000,][grep(icd8,patients[patients$datum >= 19690000 & patients$datum < 19870000,]$diagnos),]
ICD9 <- patients[patients$datum >= 19870000 & patients$datum < 19980000,][grep(icd9,patients[patients$datum >= 19870000 & patients$datum < 19980000,]$diagnos),]
ICD10  <- patients[patients$datum >= 19970000,][grep(icd10,patients[patients$datum >= 19970000,]$diagnos),]
ptnts <- bind_rows(ICD7,ICD8,ICD9,ICD10) %>% group_by(group) %>% filter(row_number(datum)==1) %>% ungroup %>% rename(date.Renal_disease=datum,diagnos.Renal_disease=diagnos) 
Matrix <- left_join(Matrix,ptnts,by=c("group"="group"),copy=T)
Matrix <- Matrix %>% mutate(Renal_disease=if_else(!is.na(date.Renal_disease),1,0,missing=0))
rm(icd7, icd8, icd9, icd10, ICD7, ICD8, ICD9, ICD10, ptnts)

# Mild_liver_disease
icd7  <- "\\<581"
icd8  <- "\\<070|\\<571|\\<573"
icd9 <-  "\\<070|\\<571C|\\<571E|\\<571F|\\<573"
icd10 <- "\\<B15|\\<B16|\\<B17|\\<B18|\\<B19|\\<K703|\\<K709|\\<K73|\\<K746|\\<K754"

ICD7  <- patients[patients$datum<19690000,][grep(icd7,patients[patients$datum<19690000,]$diagnos),]
ICD8  <- patients[patients$datum >= 19690000 & patients$datum < 19870000,][grep(icd8,patients[patients$datum >= 19690000 & patients$datum < 19870000,]$diagnos),]
ICD9 <- patients[patients$datum >= 19870000 & patients$datum < 19980000,][grep(icd9,patients[patients$datum >= 19870000 & patients$datum < 19980000,]$diagnos),]
ICD10  <- patients[patients$datum >= 19970000,][grep(icd10,patients[patients$datum >= 19970000,]$diagnos),]
ptnts <- bind_rows(ICD7,ICD8,ICD9,ICD10) %>% group_by(group) %>% filter(row_number(datum)==1) %>% ungroup %>% rename(date.Mild_liver_disease=datum,diagnos.Mild_liver_disease=diagnos) 
Matrix <- left_join(Matrix,ptnts,by=c("group"="group"),copy=T)
Matrix <- Matrix %>% mutate(Mild_liver_disease=if_else(!is.na(date.Mild_liver_disease),1,0,missing=0))
rm(icd7, icd8, icd9, icd10, ICD7, ICD8, ICD9, ICD10, ptnts)

# liver special
icd8  <- "\\<785,3"
icd9 <- "\\<789F"
icd10 <- "\\<R18"

ICD8  <- patients[patients$datum >= 19690000 & patients$datum < 19870000,][grep(icd8,patients[patients$datum >= 19690000 & patients$datum < 19870000,]$diagnos),]
ICD9 <- patients[patients$datum >= 19870000 & patients$datum < 19980000,][grep(icd9,patients[patients$datum >= 19870000 & patients$datum < 19980000,]$diagnos),]
ICD10  <- patients[patients$datum >= 19970000,][grep(icd10,patients[patients$datum >= 19970000,]$diagnos),]
ptnts <- bind_rows(ICD8,ICD9,ICD10) %>% group_by(group) %>% filter(row_number(datum)==1) %>% ungroup %>% rename(date.liver_special=datum,diagnos.liver_special=diagnos) 
Matrix <- left_join(Matrix,ptnts,by=c("group"="group"),copy=T)
Matrix <- Matrix %>% mutate(Liver_special=if_else(!is.na(date.liver_special),1,0,missing=0))
rm(icd8, icd9, icd10, ICD8, ICD9, ICD10, ptnts)

# moderate severe liver disease
icd7 <- "\\<462,1"
icd8 <- "\\<456,0|\\<571,9|\\<573,02"
icd9 <- "\\<456A|\\<456B|\\<456C|\\<572C|\\<572D|\\<572E"
icd10 <-  "\\<I850|\\<I859|\\<I982|\\<I983"

ICD7  <- patients[patients$datum<19690000,][grep(icd7,patients[patients$datum<19690000,]$diagnos),]
ICD8  <- patients[patients$datum >= 19690000 & patients$datum < 19870000,][grep(icd8,patients[patients$datum >= 19690000 & patients$datum < 19870000,]$diagnos),]
ICD9 <- patients[patients$datum >= 19870000 & patients$datum < 19980000,][grep(icd9,patients[patients$datum >= 19870000 & patients$datum < 19980000,]$diagnos),]
ICD10  <- patients[patients$datum >= 19970000,][grep(icd10,patients[patients$datum >= 19970000,]$diagnos),]
ptnts <- bind_rows(ICD7,ICD8,ICD9,ICD10) %>% group_by(group) %>% filter(row_number(datum)==1) %>% ungroup %>% rename(date.Severe_liver_disease=datum,diagnos.Severe_liver_disease=diagnos) 
Matrix <- left_join(Matrix,ptnts,by=c("group"="group"),copy=T)
Matrix <- Matrix %>% mutate(Severe_liver_disease=if_else(!is.na(date.Severe_liver_disease),1,0,missing=0))
Matrix <- Matrix %>% mutate(Severe_liver_disease=if_else(Mild_liver_disease==1 & Liver_special==1,1,Severe_liver_disease))
Matrix <- Matrix %>% mutate(Mild_liver_disease=if_else(Severe_liver_disease==1,0,Mild_liver_disease))
rm(icd7, icd8, icd9, icd10, ICD7, ICD8, ICD9, ICD10, ptnts)

# Peptic_ulcer_disease
icd7  <- "\\<540|\\<541|\\<542"
icd8  <- "\\<531|\\<532|\\<533|\\<534"
icd9 <- "\\<531|\\<532|\\<533|\\<534"
icd10 <-"\\<K25|\\<K26|\\<K27|\\<K28"

ICD7  <- patients[patients$datum<19690000,][grep(icd7,patients[patients$datum<19690000,]$diagnos),]
ICD8  <- patients[patients$datum >= 19690000 & patients$datum < 19870000,][grep(icd8,patients[patients$datum >= 19690000 & patients$datum < 19870000,]$diagnos),]
ICD9 <- patients[patients$datum >= 19870000 & patients$datum < 19980000,][grep(icd9,patients[patients$datum >= 19870000 & patients$datum < 19980000,]$diagnos),]
ICD10  <- patients[patients$datum >= 19970000,][grep(icd10,patients[patients$datum >= 19970000,]$diagnos),]
ptnts <- bind_rows(ICD7,ICD8,ICD9,ICD10) %>% group_by(group) %>% filter(row_number(datum)==1) %>% ungroup %>% rename(date.Peptic_ulcer_disease=datum,diagnos.Peptic_ulcer_disease=diagnos) 
Matrix <- left_join(Matrix,ptnts,by=c("group"="group"),copy=T)
Matrix <- Matrix %>% mutate(Peptic_ulcer_disease=if_else(!is.na(date.Peptic_ulcer_disease),1,0,missing=0))
rm(icd7, icd8, icd9, icd10, ICD7, ICD8, ICD9, ICD10, ptnts)

# Malignancy
icd7   <- paste(paste("\\<",paste(140:190,collapse = "|\\<"),sep=""), paste("|\\<",paste(192:197,collapse = "|\\<"),sep=""), paste("|\\<",paste(200:204,collapse = "|\\<"),sep=""),sep="")
icd8   <- paste(paste("\\<",paste(c(140:172,174),collapse = "|\\<"),sep=""), paste("|\\<",paste(c(180:207,209),collapse = "|\\<"),sep=""),sep="")
icd9   <- paste(paste("\\<",paste(140:172,collapse = "|\\<"),sep=""), paste("|\\<",paste(174:208,collapse = "|\\<"),sep=""),sep="")
icd10  <- paste("\\<C00|\\<C0",paste(1:9,collapse = "|\\<C0",sep=""),paste("|\\<C",paste(c(10:41,43,45:58,60:76,81:86,88:97),collapse = "|\\<C"),sep=""),sep="")

ICD7  <- patients[patients$datum<19690000,][grep(icd7,patients[patients$datum<19690000,]$diagnos),]
ICD8  <- patients[patients$datum >= 19690000 & patients$datum < 19870000,][grep(icd8,patients[patients$datum >= 19690000 & patients$datum < 19870000,]$diagnos),]
ICD9 <- patients[patients$datum >= 19870000 & patients$datum < 19980000,][grep(icd9,patients[patients$datum >= 19870000 & patients$datum < 19980000,]$diagnos),]
ICD10  <- patients[patients$datum >= 19970000,][grep(icd10,patients[patients$datum >= 19970000,]$diagnos),]
ptnts <- bind_rows(ICD7,ICD8,ICD9,ICD10) %>% group_by(group) %>% filter(row_number(datum)==1) %>% ungroup %>% rename(date.malignancy=datum,diagnos.malignancy=diagnos) 
Matrix <- left_join(Matrix,ptnts,by=c("group"="group"),copy=T)
Matrix <- Matrix %>% mutate(Malignancy=if_else(!is.na(date.malignancy),1,0,missing=0))
rm(icd7, icd8, icd9, icd10, ICD7, ICD8, ICD9, ICD10, ptnts)

# Metastatic_cancer
icd7 <- "\\<156,91|\\<198|\\<199"
icd8 <- "\\<196|\\<197|\\<198|\\<199"
icd9 <- "\\<196|\\<197|\\<198|\\<199A|\\<199B"
icd10 <- "\\<C77|\\<C78|\\<C79|\\<C80"

ICD7  <- patients[patients$datum<19690000,][grep(icd7,patients[patients$datum<19690000,]$diagnos),]
ICD8  <- patients[patients$datum >= 19690000 & patients$datum < 19870000,][grep(icd8,patients[patients$datum >= 19690000 & patients$datum < 19870000,]$diagnos),]
ICD9 <- patients[patients$datum >= 19870000 & patients$datum < 19980000,][grep(icd9,patients[patients$datum >= 19870000 & patients$datum < 19980000,]$diagnos),]
ICD10  <- patients[patients$datum >= 19970000,][grep(icd10,patients[patients$datum >= 19970000,]$diagnos),]
ptnts <- bind_rows(ICD7,ICD8,ICD9,ICD10) %>% group_by(group) %>% filter(row_number(datum)==1) %>% ungroup %>% rename(date.Metastatic_solid_tumor=datum,diagnos.Metastatic_solid_tumor=diagnos) 
Matrix <- left_join(Matrix,ptnts,by=c("group"="group"),copy=T)
Matrix <- Matrix %>% mutate(Metastatic_solid_tumor=if_else(!is.na(date.Metastatic_solid_tumor),1,0,missing=0))
Matrix <- Matrix %>% mutate(Malignancy=if_else(Metastatic_solid_tumor==1,0,Malignancy))
rm(icd7, icd8, icd9, icd10, ICD7, ICD8, ICD9, ICD10, ptnts)

# Aids
icd9  <- "\\<079J|\\<279K"
icd10 <- "\\<B20|\\<B21|\\<B22|\\<B23|\\<B24|\\<F024|\\<O987|\\<R75|\\<Z219|\\<Z717"

ICD9 <- patients[patients$datum >= 19870000 & patients$datum < 19980000,][grep(icd9,patients[patients$datum >= 19870000 & patients$datum < 19980000,]$diagnos),]
ICD10  <- patients[patients$datum >= 19970000,][grep(icd10,patients[patients$datum >= 19970000,]$diagnos),]
ptnts <- bind_rows(ICD9,ICD10) %>% group_by(group) %>% filter(row_number(datum)==1) %>% ungroup %>% rename(date.Aids=datum,diagnos.Aids=diagnos) 
Matrix <- left_join(Matrix,ptnts,by=c("group"="group"),copy=T)
Matrix <- Matrix %>% mutate(Aids=if_else(!is.na(date.Aids),1,0,missing=0))
rm(icd9, icd10, ICD9, ICD10, ptnts)


# Calculate the unweighted comorbidity index
Matrix$CCIunw <- Matrix$Myocardial_infarction + Matrix$Congestive_heart_failure + Matrix$Peripheral_vascular_disease + 
  Matrix$Cerebrovascular_disease + Matrix$Chronic_obstructive_pulmonary_disease + Matrix$Chronic_other_pulmonary_disease + 
  Matrix$Rheumatic_disease + Matrix$Dementia + Matrix$Hemiplegia + Matrix$Diabetes_without_chronic_complication + 
  Matrix$Diabetes_with_chronic_complication + Matrix$Renal_disease + Matrix$Mild_liver_disease + Matrix$Severe_liver_disease + 
  Matrix$Peptic_ulcer_disease + Matrix$Malignancy + Matrix$Metastatic_solid_tumor + Matrix$Aids 

# Calculate the weighted comorbidity index
Matrix$CCIw <- Matrix$Myocardial_infarction + Matrix$Congestive_heart_failure + Matrix$Peripheral_vascular_disease + 
  Matrix$Cerebrovascular_disease + Matrix$Chronic_obstructive_pulmonary_disease + Matrix$Chronic_other_pulmonary_disease + 
  Matrix$Rheumatic_disease + Matrix$Dementia + 2*Matrix$Hemiplegia + Matrix$Diabetes_without_chronic_complication + 
  2*Matrix$Diabetes_with_chronic_complication + 2*Matrix$Renal_disease + Matrix$Mild_liver_disease + 3*Matrix$Severe_liver_disease + 
  Matrix$Peptic_ulcer_disease + 2*Matrix$Malignancy + 6*Matrix$Metastatic_solid_tumor + 6*Matrix$Aids 

# Calculate index by 1990 
library(dplyr)
Matrix <- Matrix %>% 
  mutate(
    #Hjärtinfarkt
    Myocardial_infarction90 = case_when(
      date.Myocardial_infarction < 19910000 ~ Myocardial_infarction,
#      date.Myocardial_infarction >= 19910000 ~ 0,
      is.na(date.Myocardial_infarction) ~ Myocardial_infarction),
    #Hjärtsvikt
    Congestive_heart_failure90 = case_when(
      date.Congestive_heart_failure < 19910000 ~ Congestive_heart_failure,
#      date.Congestive_heart_failure >= 19910000 ~ 0,
      is.na(date.Congestive_heart_failure) ~ Congestive_heart_failure),
    #Perifer kärsjukdom
    Peripheral_vascular_disease90 = case_when(
      date.Peripheral_vascular_disease < 19910000 ~ Peripheral_vascular_disease,
#      date.Peripheral_vascular_disease >= 19910000 ~ 0,
      is.na(date.Peripheral_vascular_disease) ~ Peripheral_vascular_disease),
    #Cerebrovaskulär sjukdom
    Cerebrovascular_disease90 = case_when(
      date.Cerebrovascular_disease < 19910000 ~ Cerebrovascular_disease,
#      date.Cerebrovascular_disease >= 19910000 ~ 0,
      is.na(date.Cerebrovascular_disease) ~ Cerebrovascular_disease),
    #Kroniskt obsruktiv lungsjukdom (KOL)
    Chronic_obstructive_pulmonary_disease90 = case_when(
      date.Chronic_obstructive_pulmonary_disease < 19910000 ~ Chronic_obstructive_pulmonary_disease,
#      date.Chronic_obstructive_pulmonary_disease >= 19910000 ~ 0,
      is.na(date.Chronic_obstructive_pulmonary_disease) ~ Chronic_obstructive_pulmonary_disease),
    #Annan kronisk lungsjukdom
    Chronic_other_pulmonary_disease90 = case_when(
      date.Chronic_other_pulmonary_disease < 19910000 ~ Chronic_other_pulmonary_disease,
#      date.Chronic_other_pulmonary_disease >= 19910000 ~ 0,
      is.na(date.Chronic_other_pulmonary_disease) ~ Chronic_other_pulmonary_disease),
    #Reumatisk sjukdom
    Rheumatic_disease90 = case_when(
      date.Rheumatic_disease < 19910000 ~ Rheumatic_disease,
#      date.Rheumatic_disease >= 19910000 ~ 0,
      is.na(date.Rheumatic_disease) ~ Rheumatic_disease),
    #Demens
    Dementia90 = case_when(
      date.Dementia < 19910000 ~ Dementia,
#      date.Dementia >= 19910000 ~ 0,
      is.na(date.Dementia) ~ Dementia),
    #Hemiplegi (ensidig förlamning)
    Hemiplegia90 = case_when(
      date.Hemiplegia < 19910000 ~ Hemiplegia,
#      date.Hemiplegia >= 19910000 ~ 0,
      is.na(date.Hemiplegia) ~ Hemiplegia),
    #Diabetes utan kroniska komplikationer
    Diabetes_without_chronic_complication90 = case_when(
      date.Diabetes_without_chronic_complication < 19910000 ~ Diabetes_without_chronic_complication,
#      date.Diabetes_without_chronic_complication >= 19910000 ~ 0,
      is.na(date.Diabetes_without_chronic_complication) ~ Diabetes_without_chronic_complication),
    #Diabetes med kroniska komplikationer
    Diabetes_with_chronic_complication90 = case_when(
      date.Diabetes_with_chronic_complication < 19910000 ~ Diabetes_with_chronic_complication,
#      date.Diabetes_with_chronic_complication >= 19910000 ~ 0,
      is.na(date.Diabetes_with_chronic_complication) ~ Diabetes_with_chronic_complication),
    #Njursjukdom
    Renal_disease90 = case_when(
      date.Renal_disease < 19910000 ~ Renal_disease,
#      date.Renal_disease >= 19910000 ~ 0,
      is.na(date.Renal_disease) ~ Renal_disease),
    #mild leversjukdom
    Mild_liver_disease90 = case_when(
      date.Mild_liver_disease < 19910000 ~ Mild_liver_disease,
#      date.Mild_liver_disease >= 19910000 ~ 0,
      is.na(date.Mild_liver_disease) ~ Mild_liver_disease),
    #Svår leversjukdom
    Severe_liver_disease90 = case_when(
      date.Severe_liver_disease < 19910000 ~ Severe_liver_disease,
#      date.Severe_liver_disease >= 19910000 ~ 0,
      is.na(date.Severe_liver_disease) ~ Severe_liver_disease),
    #Peptisk ulcussjukdom (magsår)
    Peptic_ulcer_disease90 = case_when(
      date.Peptic_ulcer_disease < 19910000 ~ Peptic_ulcer_disease,
#      date.Peptic_ulcer_disease >= 19910000 ~ 0,
      is.na(date.Peptic_ulcer_disease) ~ Peptic_ulcer_disease),
    #Malign tumör (cancer)
    Malignancy90 = case_when(
      date.malignancy < 19910000 ~ Malignancy,
#      date.malignancy >= 19910000 ~ 0,
      is.na(date.malignancy) ~ Malignancy),
    #Metastaserande solid tumör
    Metastatic_solid_tumor90 = case_when(
      date.Metastatic_solid_tumor < 19910000 ~ Metastatic_solid_tumor,
#      date.Metastatic_solid_tumor >= 19910000 ~ 0,
      is.na(date.Metastatic_solid_tumor) ~ Metastatic_solid_tumor),
    #Aids
    Aids90 = case_when(
      date.Aids < 19910000 ~ Aids,
#      date.Aids >= 19910000 ~ 0,
      is.na(date.Aids) ~ Aids)
  )

#freq(Matrix$Myocardial_infarction90, plot=F) 
#freq(Matrix$Congestive_heart_failure90, plot=F) 
#freq(Matrix$Peripheral_vascular_disease90, plot=F) 
#freq(Matrix$Cerebrovascular_disease90, plot=F) 
#freq(Matrix$Chronic_obstructive_pulmonary_disease90, plot=F) 
#freq(Matrix$Chronic_other_pulmonary_disease90, plot=F) 
#freq(Matrix$Rheumatic_disease90, plot=F) 
#freq(Matrix$Dementia90, plot=F) 
#freq(Matrix$Hemiplegia90, plot=F) 
#freq(Matrix$Diabetes_without_chronic_complication90, plot=F) 
#freq(Matrix$Diabetes_with_chronic_complication90, plot=F) 
#freq(Matrix$Renal_disease90, plot=F) 
#freq(Matrix$Mild_liver_disease90, plot=F) 
#freq(Matrix$Severe_liver_disease90, plot=F) 
#freq(Matrix$Peptic_ulcer_disease90, plot=F) 
#freq(Matrix$Malignancy90, plot=F) 
#freq(Matrix$Metastatic_solid_tumor90, plot=F) 
#freq(Matrix$Aids90, plot=F) 

# Calculate the unweighted comorbidity index
Matrix$CCIunw90 <- Matrix$Myocardial_infarction90 + Matrix$Congestive_heart_failure90 + Matrix$Peripheral_vascular_disease90 + 
  Matrix$Cerebrovascular_disease90 + Matrix$Chronic_obstructive_pulmonary_disease90 + Matrix$Chronic_other_pulmonary_disease90 + 
  Matrix$Rheumatic_disease90 + Matrix$Dementia90 + Matrix$Hemiplegia90 + Matrix$Diabetes_without_chronic_complication90 + 
  Matrix$Diabetes_with_chronic_complication90 + Matrix$Renal_disease90 + Matrix$Mild_liver_disease90 + Matrix$Severe_liver_disease90 + 
  Matrix$Peptic_ulcer_disease90 + Matrix$Malignancy90 + Matrix$Metastatic_solid_tumor90 + Matrix$Aids90 

# Calculate the weighted comorbidity index
Matrix$CCIw90 <- Matrix$Myocardial_infarction90 + Matrix$Congestive_heart_failure90 + Matrix$Peripheral_vascular_disease90 + 
  Matrix$Cerebrovascular_disease90 + Matrix$Chronic_obstructive_pulmonary_disease90 + Matrix$Chronic_other_pulmonary_disease90 + 
  Matrix$Rheumatic_disease90 + Matrix$Dementia90 + 2*Matrix$Hemiplegia90 + Matrix$Diabetes_without_chronic_complication90 + 
  2*Matrix$Diabetes_with_chronic_complication90 + 2*Matrix$Renal_disease90 + Matrix$Mild_liver_disease90 + 3*Matrix$Severe_liver_disease90 + 
  Matrix$Peptic_ulcer_disease90 + 2*Matrix$Malignancy90 + 6*Matrix$Metastatic_solid_tumor90 + 6*Matrix$Aids90 

#freq(Matrix$CCIunw, plot=F) 
#freq(Matrix$CCIunw90, plot=F) 

#describe(Matrix$CCIunw)
#describe(Matrix$CCIunw90)

#freq(Matrix$CCIw, plot=F) 
#freq(Matrix$CCIw90, plot=F) 

#describe(Matrix$CCIw)
#describe(Matrix$CCIw90)

#dates of recorded data
#freq(Matrix$date.Myocardial_infarction, plot=F) 
#freq(Matrix$date.Congestive_heart_failure, plot=F) 
#freq(Matrix$date.Peripheral_vascular_disease, plot=F) 
#freq(Matrix$date.Cerebrovascular_disease, plot=F) 
#freq(Matrix$date.Chronic_obstructive_pulmonary_disease, plot=F) 
#freq(Matrix$date.Chronic_other_pulmonary_disease, plot=F) 
#freq(Matrix$date.Rheumatic_disease, plot=F) 
#freq(Matrix$date.Dementia, plot=F) 
#freq(Matrix$date.Hemiplegia, plot=F) 
#freq(Matrix$date.Diabetes_without_chronic_complication, plot=F) 
#freq(Matrix$date.Diabetes_with_chronic_complication, plot=F) 
#freq(Matrix$date.Renal_disease, plot=F) 
#freq(Matrix$date.Mild_liver_disease, plot=F) 
#freq(Matrix$date.Severe_liver_disease, plot=F) 
#freq(Matrix$date.Peptic_ulcer_disease, plot=F) 
#freq(Matrix$date.Malignancy, plot=F) 
#freq(Matrix$date.Metastatic_solid_tumor, plot=F) 
#freq(Matrix$date.Aids, plot=F) 

# Delete date and diagnos information in case not needed 
#Matrix <- select(Matrix, -contains("."))


# save data #####
Matrix$ID <- Matrix$group 
write.csv(Matrix, "/safe/data/KBW/revised_charlsondata.csv")

names(Matrix)

#2025
#describe(Matrix$CCIunw)
#freq(Matrix$CCIunw, plot=F)
#describe(Matrix$CCIw)
#freq(Matrix$CCIw, plot=F)

#1990
#describe(Matrix$CCIunw90)
#freq(Matrix$CCIunw90, plot=F)
#describe(Matrix$CCIw90)
#freq(Matrix$CCIw90, plot=F)
