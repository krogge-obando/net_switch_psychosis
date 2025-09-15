#This code will open the physlog scripts and rename them 

#Author Kim Kundert-Obando
#Updated 09/09/2025

library(stringr)
library(zip)

folder_path<- "/Users/roggeokk/Desktop/Projects/Net-flex-psychosis/raw/BAIS/physio_raw"

out_folder<- "/Users/roggeokk/Desktop/Projects/Net-flex-psychosis/raw/BAIS/physio_renamed"

#making out_folder if it does not exist
if(!dir.exists(out_folder)) dir.create(out_folder)

zf_files <- list.files(folder_path, full.names=TRUE)

subject_ID_csv <- data.frame(SubID= character(),
                            scan= character(),
                            stringsAsFactors=FALSE)

for (zf in zf_files) {
  
  #Getting the scan ID and rest scan number from downloaded zip file
  basename <- tools::file_path_sans_ext(basename(zf))
  
  subj_id <- str_match(basename, "Kittleson_(\\d+)")[,2]
  
  scan_num<- str_match(basename, "(rest[0-9])")[,2]
  
  
  #Making a new name that will work to proccess the phisio data
  new_name <-paste0(out_folder,"/","sub",subj_id,"-",scan_num,"-physio." )
  
  #unziping the physio folder
  
  zip::unzip(zf, exdir=out_folder) 
  
  extracted <-list.files(out_folder, full.names=TRUE)
  
  latest<-extracted[which.max(file.info(extracted)$ctime)]
  
  new_path <-file.path(paste0(new_name, tools::file_ext(latest)))

  file.rename(latest,new_path) 
  
  SubID<-paste0('sub',subj_id)

  
  subject_ID_csv <- rbind(subject_ID_csv, 
                         data.frame(SubID,
                                    scan=scan_num,
                                    stringsAsFactors = FALSE))
  
}

write.csv(subject_ID_csv, file=file.path("/Users/roggeokk/Desktop/Projects/Net-flex-psychosis/raw/BAIS/","BAIS_subject_ID_list.csv"))

df<-read.csv("/Users/roggeokk/Desktop/Projects/Net-flex-psychosis/raw/BAIS/BAIS_subject_ID_list.csv")

df_rest1<-subset(df,df$scan =="rest1")

write.csv(df_rest1, file=file.path("/Users/roggeokk/Desktop/Projects/Net-flex-psychosis/raw/BAIS/","BAIS_subject_ID_rest1_list.csv"))


