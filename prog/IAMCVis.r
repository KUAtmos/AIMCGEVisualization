# This program intends to visualize AIMHub results
#----------------------package installation and load ----------------------*
insflag <- 0
if(insflag==1){
  options(CRAN="http://cran.md.tsukuba.ac.jp/")
  install.packages("devtools", dependencies = TRUE)
  library(devtools)
  devtools::install_github("tomwenseleers/export")
  install.packages('RDCOMClient', repos = 'http://www.omegahat.net/R/')
  liblist <- c("reshape2","cowplot","ggplot2","RColorBrewer","dplyr","sp","maptools","maps","ggradar","fmsb","tidyr","stringr","rJava","Rcpp","ReporteRsjars","ReporteRs","xlsx","officer","furrr","purrr","progressr","tidyverse")
  for(j in liblist){
    install.packages(j, dependencies = TRUE)
  }
  #install.packages("gdxrrw", dependencies = TRUE)
}

libloadlist <- c("gdxrrw","ggplot2","dplyr","reshape2","tidyr","maps","grid","RColorBrewer","cowplot","hms","purrr","furrr","progressr","readr","forcats","stringr")
for(j in libloadlist){
  eval(parse(text=paste0("library(",j,")")))
}
args <- commandArgs(trailingOnly = TRUE)
#arguments are: 1:gams sys,2:number of CPU, 3:visualizaton scenario name specification auto or not, 4:file location, 5:submodule switch, 6:enduse iteration switch, 7: GDX file name, 8: region code/global, 9: AR6 consideration, 10: IntTool project name
default_args <- c("/opt/gams/gams37.1_linux_x64_64_sfx", min(floor(availableCores()/2),24), "on", "global/global_17","1","off","global_17_IAMC","global","on","non","off")   # Default value but gams path should be modified if GUI based R is used
#default_args <- c("/opt/gams/gams37.1_linux_x64_64_sfx", min(floor(availableCores()/2),24),"off","global/global_17","2","on","IAMCTemplate_Iteoff_global","global","on","scenarioMIP")
default_args <- c("/home/sfujimori/opt/gams/gams46.5_linux_x64_64_sfx","32","off","global/global_17","2","off","IAMCTemplate_Iteon_global","global","on","BTC2_def2","BTC2") # Default value for sfujimori
#default_args <- c("/home/sfujimori/opt/gams/gams46.5_linux_x64_64_sfx","32","on","country/JPN","2","off","IAMCTemplate_Iteon_JPN","JPN","on","scenarioMIP","jstlcs")
 
default_flg <- is.na(args[1:11])
args[default_flg] <- default_args[default_flg]
gams_sys_dir <- as.character(args[1])
AscenarionameAuto <- as.character(args[3])
igdx(gams_sys_dir)
Iterationflag <- as.character(args[6])   # If you would like to display model iteration outputs, make this parameter 1 otherwise 0.
decompositionflag <- 0  #if you would like to run decomposition analysis turn on 1, otherwise 0.
threadsnum <-  as.numeric(args[2])
AR6option <-  as.character(args[9])
Figureproj <-  as.character(args[10])
IntToolproj <-  as.character(args[11])
sizememory <- 5*1000*1024^2 
options(future.globals.maxSize= sizememory)
options(bitmapType = 'cairo')

#---------------switches to specify the run condition -----
svgout <- "off" #SVG output of all figures: "on" writes an SVG next to every PNG. "off" (default) writes only the SVGs that r2ppt.r puts into the pptx (data/pptlist.txt)
submodule <- as.numeric(args[5]) #1: AIMHub, 2: IntTool
if(submodule==1){
	maindirloc <- "../../"
	outdir <- paste0("../../../../output/fig_",args[8],Figureproj,"/") #Output directory 
	AIMHubdir <- "../../../" 
	VarListPath <- paste0(outdir,"../include_code/IAMCTemp/all_list.txt")
}else if(submodule==2){
  maindirloc <- "../../"
  if(Iterationflag=="off"){
    Itename <- "Iteoff"
    ParaGDXName <- "mergedIAMC4AIM"
    outdir <- paste0("../../../../../../output/fig_Iteoff",args[8],Figureproj,"/") #Output directory 
  }else{
    Itename <- "Iteon"
    ParaGDXName <- "mergedIAMC"
    outdir <- paste0("../../../../../../output/fig_Iteon",args[8],Figureproj,"/") #Output directory 
  }
  AIMHubdir <- "../../../" 
	VarListPath <- paste0(outdir,"../include_code/IAMCTemp/VariableFullList.txt")
}
outdirmd <- paste0(outdir,"modeloutput/") #output direcotry to save temporary GDX file
filename <- args[7] # filename should be "global_17","CHN","JPN"....
CGEgdxcopy <- 0 # if you would like to copy and store the CGE IAMC template file make this parameter 1, otherwise 0.
parallelmode <- 1 #Switch for parallel process. Set 1 for multi-processors, 0 for single-process (more stable).
print(threadsnum) 
mergecolnum <- 6 #merge figure facet number of columns
RegSpec <- 0 #Regional specification if turned into 1, the regional list is loaded for the regional plot
#---------------End of switches to specify the run condition -----

#SVG files needed for the pptx (r2ppt.r) are written also when svgout is off
svgneed <- character(0)
if(svgout!="on" && file.exists("../data/pptlist.txt")){
  pptlist0 <- read.table("../data/pptlist.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  svgneed <- ifelse(pptlist0$regionflag=="Multi",
                    paste0(outdir,"multiReg",pptlist0$region,"/svg/",pptlist0$name,"_",pptlist0$region,".svg"),
                    paste0(outdir,"byRegion/",pptlist0$region,"/svg/",pptlist0$name,"_",pptlist0$region,".svg"))
}
ggsave_svg <- function(plot, file, ...){
  if(svgout=="on" || file %in% svgneed){ggsave(plot, file = file, ...)}
}

#Color specification and other figure settings
OrRdPal <- brewer.pal(9, "OrRd")
YlGnBupal <- brewer.pal(9, "YlGnBu")
Redspal <- brewer.pal(9, "Reds")
pastelpal <- c(brewer.pal(9, "Set1"),brewer.pal(8, "Set2"),brewer.pal(12, "Set3"),brewer.pal(8, "Dark2"),brewer.pal(8, "Accent"),brewer.pal(9, "Pastel1"))
pastelpal <- pastelpal[!pastelpal %in% c("#FFFF33", "#FFD92F", "#FFFFB3", "#FFED6F", "#FFFF99", "#FFFFCC")] #To avoid yellowish color
linepalette <- pastelpal

MyThemeLine <- theme_bw() +
  theme(
    text = element_text(size = 16),
    panel.border=element_rect(fill=NA),
    panel.grid.minor = element_line(color = NA), 
    axis.line=element_line(colour="black"),
    panel.background=element_rect(fill = "white"),
    panel.grid.major=element_blank(),
    strip.background=element_rect(fill="white", colour="white"),
    plot.background = element_rect(fill = "white", color = "white"),
    plot.title = element_text(size=18, face="bold"),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 15),
    strip.text.x = element_text(size=16, colour = "black", angle = 0,face="bold"),
    axis.text.x=element_text(size = 14, angle=45, vjust=0.9, hjust=1, margin = unit(c(t = 0.3, r = 0, b = 0, l = 0), "cm")),
    axis.text.y=element_text(size = 14, margin = unit(c(t = 0, r = 0.3, b = 0, l = 0), "cm")),
    axis.title = element_text(size = 16),
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 10),
    legend.key.size = unit(0.4, "cm"),
    legend.spacing.x = unit(0.2, "cm"),
    legend.spacing.y = unit(0.1, "cm"),
    legend.margin = margin(t = 2, r = 2, b = 2, l = 2),
    legend.box.margin = margin(t = 0, r = 0, b = 0, l = 0),
    axis.ticks.length=unit(-0.15,"cm")
  )

#-- data load
dirlist <- c(outdir,paste0(outdir,"data"),paste0(outdir,"byRegion"),paste0(outdirmd),paste0(outdir,"misc"))
for(dd in dirlist){
  if(file.exists(dd)){}else{dir.create(dd,recursive = TRUE)}
}
for(i in c("multiReg","multiRegR10","multiRegR5","multiRegR2")){
  for(j in c("png","svg")){
    for(k in c("line","bar","merge")){
      dd <- paste0(outdir,i,"/",j,"/",k)
      if(file.exists(dd)){}else{dir.create(dd,recursive = TRUE)}
    }
  }
}


#File loading and parameter configuration
varalllist <- read.table(VarListPath, sep="\t",header=F, stringsAsFactors=F)
varlist_load <- read.table('../data/variable/varlist.txt',sep='\t',header=T)
varbarlist_load <- read.table('../data/variable/varbarlist.txt',sep='\t',header=T)
areamap <- read.table('../data/variable/Areafigureorder.txt',sep='\t',header=T)
areamappara <- read.table('../data/variable/area.map',sep='\t',header=T)
Multilinemap <- read.table('../data/variable/MultiVar.txt',sep='\t',header=T)
barmap <- read.table('../data/variable/Barfigureorder.txt',sep='\t',header=T)
barmappara <- read.table('../data/variable/bar.map',sep='\t',header=T)

for(i in c("R5","R17","R10","R2")){
  eval(parse(text=paste0(i,"R_load <- read.table('../data/region/region",i,".txt',sep='\t',header=F)")))
  eval(parse(text=paste0(i,"R <- as.vector(",i,"R_load$V1)")))
}
region_load <- as.vector(read.table("../data/region/region.txt", sep="\t",header=F, stringsAsFactors=F)$V1)
region <- region_load
R17pR5pR2 <- c(R5R,R10R[-11],R17R[-18],R2R[-3])
varlist <- left_join(varlist_load,varalllist,by=c("V1"))
varbarlist <- left_join(varbarlist_load,varalllist,by=c("V1"))
Ylist <- seq(2010,2100,by=5)

areapaletteload <- select(areamap,Class,Ind,color) %>% rename(V0=Class,V1=Ind,V2=color) 
barpaletteload <- select(barmap,Class,Ind,color) %>% rename(V0=Class,V1=Ind,V2=color) 

#---IAMC tempalte loading and data merge
dirCGEoutput <- paste0(maindirloc,"../../output/iiasa_database/gdx/")  # directory where the CGE output is located 
if(submodule!=2){
  if(AscenarionameAuto=="on"){  #scenario mapping specification
    scenariomap_load <- read.table(paste0(dirCGEoutput,'../../',args[4],'/txt/scenario_list.txt'), header=F,stringsAsFactors=F)
    scenariomap <- cbind(scenariomap_load,scenariomap_load,"AIMHub")
    names(scenariomap) <- c("SCENARIO","Name","ModName")
  }else{
    scenariomap <- read.table('../data/scenariomap.map',sep='\t',header=T)
  }
  if(CGEgdxcopy==1){ # Data file loading
    file.copy(paste0(dirCGEoutput,filename,".gdx"), paste0(outdirmd,filename,".gdx"),overwrite = TRUE)
    CGEload0 <- rgdx.param(paste0(outdirmd ,filename,".gdx"),'IAMC_Template') 
  }else{  
    CGEload0 <- rgdx.param(paste0(dirCGEoutput,filename,".gdx"),'IAMC_Template') 
  }
  CGEload1 <- CGEload0 %>% rename("Value"=IAMC_Template,"Var"=VEMF) %>% 
    left_join(scenariomap,by="SCENARIO") %>% filter(SCENARIO %in% as.vector(scenariomap[,1])) %>% 
    select(-SCENARIO) %>% rename(Region="REMF",SCENARIO="Name",Y="YEMF")
}else{
  if(AscenarionameAuto=="on"){  #scenario mapping specification
    scenariomap_load <- rgdx.set(paste0(outdir,'/../iamc/',filename,'.gdx'),'SCENARIO') 
    scenariomap <- cbind(scenariomap_load,scenariomap_load)
    names(scenariomap) <- c("SCENARIO","Name")
  }else{
    scenariomap <- read.table(paste0(outdir,'/../data/ScenarioSet/',IntToolproj,'/',Figureproj,'_VisualizationScenariomap.map'),sep='\t',header=T)
  }

  CGEload0 <- rgdx.param(paste0(outdir,'/../iamc/',filename,'.gdx'),ParaGDXName) %>% rename("mergedIAMC"=ParaGDXName)
  scenariomap <- filter(scenariomap,SCENARIO %in% as.vector(unique(CGEload0$SCENARIO)))
  CGEload1 <- CGEload0 %>% rename("Value"=mergedIAMC,"Var"=VIAMC,Region="RIAMC",ModName="Modelset") %>% inner_join(scenariomap,by="SCENARIO") %>% select(Region,Var,Y,Value,SCENARIO,ModName)
}
Getregion <- as.vector(unique(CGEload1$Region))
if(length(Getregion)==1){region <- Getregion}else{region <- R17pR5pR2}
CGEload1$Y <- as.numeric(levels(CGEload1$Y))[CGEload1$Y]
CGEload0 <- 0
allmodel0 <- CGEload1


#IEA energy balance information
file.copy(paste0(AIMHubdir,"data/AIMHubData/main/IEAEBIAMCTemplate.gdx"), paste0("../data/IEAEBIAMCTemplate.gdx"),overwrite = TRUE)
if(args[8]=="global"){
  IEAparaname <- c("IAMCtemp17","Sr17","VEMF")  
  EDGARparaname <- c("EDGAR_GAMS_Format_R17","R17","VEMF")  
  CEDSparaname <- c("EmisCEDSIAMC","RIAMC","VIAMC")  
  FAOparaname <- c("IAMC_Template","IAMC_REGION","IAMC_VAR")  
}else{
  IEAparaname <- c("IAMCtemp106","Sr106","VEMF")  
  EDGARparaname <- c("EDGAR_GAMS_Format_R106","R106","VEMF")  
  CEDSparaname <- c("EmisCEDSIAMC106","R","VIAMC")  
  FAOparaname <- c("IAMC_Template_ISO","IAMC_ISO","IAMC_VAR")  
}
eval(parse(text=paste0("IEAEB0 <- rgdx.param('../data/IEAEBIAMCTemplate.gdx','",IEAparaname[1],"') %>% rename('Value'=",IEAparaname[1],",'Var'=",IEAparaname[3],",'Y'=St,'Region'=",IEAparaname[2],",'SCENARIO'=SceEneMod) %>%
  select(Region,Var,Y,Value,SCENARIO) %>% mutate(ModName='Reference')")))
IEAEB0$Y <- as.numeric(levels(IEAEB0$Y))[IEAEB0$Y]
IEAEB1 <- filter(IEAEB0,Y<=2022 & Y>=1990)

#EDGAR emissions
file.copy(paste0(AIMHubdir,"data/AIMHubData/EDGAR/output/gdx/aggregation/EDGARv8_0_summary.gdx"), paste0("../data/EDGARv8_0_summary.gdx"),overwrite = TRUE)
eval(parse(text=paste0("EDGAR0 <- rgdx.param('../data/EDGARv8_0_summary.gdx','",EDGARparaname[1],"') %>% rename('Value'=",EDGARparaname[1],",'Var'=",EDGARparaname[3],",'Region'=",EDGARparaname[2],") %>%
  select(Region,Var,Y,Value) %>% mutate(ModName='Reference',SCENARIO='EDGAR8.0')")))
EDGAR0$Y <- as.numeric(levels(EDGAR0$Y))[EDGAR0$Y]
EDGAR1 <- filter(EDGAR0,Y<=2023 & Y>=1990)

#CEDS emissions
file.copy(paste0(AIMHubdir,"data/AIMHubData/main/CEDS_2025.gdx"), paste0("../data/CEDS2025.gdx"),overwrite = TRUE)
eval(parse(text=paste0("CEDS0 <- rgdx.param('../data/CEDS2025.gdx','",CEDSparaname[1],"') %>% rename('Value'=",CEDSparaname[1],",'Var'=",CEDSparaname[3],",'Region'=",CEDSparaname[2],") %>%
  select(Region,Var,Y,Value) %>% mutate(ModName='Reference',SCENARIO='CEDS2025')")))
CEDS0$Y <- as.numeric(levels(CEDS0$Y))[CEDS0$Y]
CEDS1 <- filter(CEDS0,Y<=2023 & Y>=1990)

#FAOSTAT
eval(parse(text=paste0("FAOSTAT0 <- rgdx.param('../data/IAMC_AgLU_historical.gdx','",FAOparaname[1],"') %>% rename('Value'=",FAOparaname[1],",'Var'=",FAOparaname[3],",'Region'=",FAOparaname[2],",'Y'='yr'",") %>%
  select(Region,Var,Y,Value) %>% mutate(ModName='Reference',SCENARIO='FAOSTAT')")))
FAOSTAT0$Y <- as.numeric(levels(FAOSTAT0$Y))[FAOSTAT0$Y]
FAOSTAT1 <- filter(FAOSTAT0,Y<=2023 & Y>=1990)

if(args[8]=="global"){
  EDGAR1 <- filter(EDGAR1,Region %in% c(R5R,R10R,R17R,R2R))
  IEAEB1 <- filter(IEAEB1,Region %in% c(R5R,R10R,R17R,R2R))
  CEDS1 <- filter(CEDS1,Region %in% c(R5R,R10R,R17R,R2R))
  FAOSTAT1 <- filter(FAOSTAT1,Region %in% c(R5R,R10R,R17R,R2R))
}

IEAEB1 <- IEAEB1 %>% mutate(Source = "IEAEB")
EDGAR1 <- EDGAR1 %>% mutate(Source = "EDGAR")
CEDS1  <- CEDS1  %>% mutate(Source = "CEDS")
FAOSTAT1 <- FAOSTAT1 %>% mutate(Source = "FAOSTAT")

priority <- c("IEAEB","EDGAR","CEDS","FAOSTAT")

ref_collapsed <- bind_rows(IEAEB1, EDGAR1, CEDS1, FAOSTAT1) %>%
  mutate(Source = factor(Source, levels = priority)) %>%
  arrange(Region, Var, Y, Source) %>%
  group_by(Region, Var, Y) %>%
  slice_head(n = 1) %>%   # prioritize by source and keep the first entry for each Region-Var-Y combination
  ungroup() %>%
  select(ModName, Region, Var, SCENARIO, Y, Value)  # allmodel column order

# Merging model results and statistics
allmodel <- bind_rows(allmodel0, ref_collapsed) %>%
  select(ModName, Region, Var, SCENARIO, Y, Value)
maxy <- max(allmodel$Y)
#maxy <- 2050
#The line colours are keyed by the scenario labels of the data: the display names (scenariomap Name) for AIMHub output,
#the scenario codes for IntTool output (submodule 2). With the codes for AIMHub output all lines were grey when Name differs.
if(submodule!=2){scenariokey <- as.vector(scenariomap$Name)}else{scenariokey <- as.vector(scenariomap$SCENARIO)}
scenariolistext <- unique(scenariokey[scenariokey %in% unique(allmodel$SCENARIO)])
allmodel <- filter(allmodel,Y <= maxy)
allmodelline <- filter(allmodel,Var %in% varlist$V1)
allmodel_area <- filter(allmodel, Var %in% c(as.vector(areamap$Var),as.vector(areamappara$lineVar))) 
allmodel_multiline <- filter(allmodel,Var %in% Multilinemap$Var)
allmodel_bar <- filter(allmodel,Var %in% varbarlist$V1)
allmodel_barstack <- filter(allmodel,Var %in% c(as.vector(barmap$Var),as.vector(barmappara$lineVar)))
target_mn <- unique(as.vector(allmodelline$ModName))[1]  # first element in col5 (can also hardcode e.g. "C1")
#Extract data
#Unloading Data4Plot which can be used for data availability in papers
timestamp <- format(Sys.time(), "%Y-%m-%d-%H-%M")
ExtData <- filter(allmodel0,Var %in% varlist$V1) %>% left_join(unique(varlist %>% rename(Var=V1,Variable=V2.y,Unit=V3) %>% select(Var,Variable,Unit))) %>% 
  select(-Var) %>% rename(Model=ModName,Year=Y) %>% mutate(
    run_id =  timestamp  ) %>%
    filter(Region %in% R17R) %>%
  select(run_id,Model,SCENARIO,Region,Variable,Unit,Year,Value) %>%
  filter(Year != 2005)

#Saving combined GDX file
symDim <- 6
attr(allmodel, "symName") <- "allmodel"
lst3 <- wgdx.reshape(allmodel,symDim)
wgdx.lst(gdxName = paste0(outdir,"/data/allcombine.gdx"),lst3)

#Exporting data for validation
ExtData2 <- ExtData %>% 
  spread(value=Value,key=Year)
write.csv(x = ExtData, row.names = FALSE,file = paste0(outdir,"/data/validation_", format(Sys.time(), "%Y-%m-%d-%H-%M"), ".csv"))
ExtData2_no_year <- ExtData %>%  select(-Year,-Value,-Unit) %>%  distinct()
header_df <- setNames(data.frame(matrix(ncol=13, nrow=0)), c("run_id","model","scenario","region","variable","flag","issue_type","severity","reason_text","reviewer","reviewed_at","evidence_ref","notes_private"))
csvfile2 <- paste0(outdir,"/data/validation_woheader_", timestamp, ".csv")
write.table(x = header_df,row.names = FALSE,file = csvfile2,sep=",")
write.table(x = ExtData2_no_year, col.names = FALSE,row.names = FALSE,file = csvfile2, append = TRUE,sep=",")
ExtData2 <- 0
ExtData <- 0
#---End of IAMC template loading and data merge

#---AR6 database load
#If Ar6 database needs to be updated uncomment the following source program. THis procedure needs AR6 data preparation for 
#source("AR6.r")
AR6col <- c("C1"="#87CEEB","C2"="#87CEEB","C3"="#6B76BC","C4"="#6B76BC","C6"="#F9DA93","C7"="#F9DA93","C8"="#F9DA93","C1-C2"="#87CEEB","C3-C4"="#6B76BC","C5-C6"="#F9DA93","C7-C8"="#F9DA93")
CategorySub <- c("C1-C2","C3-C4","C7-C8")
if(AR6option=="on"){
  AR6excl <- as.vector(read.table('../data/AR6exclusionList.txt',sep='\t',header=F))$V1
  AR6DBIndload <- read_csv(file="../data/AR6Slected.csv") %>% mutate(Y=as.numeric(Y)) %>% filter(Category %in% CategorySub) %>% filter(!Var %in% AR6excl) 
}else{
  AR6DBIndload <- 0
}
#---End of AR6 database load


#---functions
#function for default line plot
funclinedef <- function(ii,plot.inp,Data4Plot){
  linepalettewName1 <- linepalette[seq_along(scenariolistext)]
  names(linepalettewName1) <- scenariolistext
  miny <- min(Data4Plot$Y,2010) 
  plot.X <- plot.inp + 
    geom_line(data=filter(Data4Plot, ModName!="Reference" & Y<=maxy),aes(x=Y, y = Value , color=SCENARIO,group=interaction(SCENARIO,ModName)),stat="identity") +
    geom_point(data=filter(Data4Plot, ModName!="Reference" & Y<=maxy),aes(x=Y, y = Value , color=SCENARIO,shape=ModName),size=1.5,fill="white") +
    MyThemeLine + scale_color_manual(values=linepalettewName1) + scale_x_continuous(breaks=seq(miny,maxy,10)) +
    scale_shape_manual(values = 1:length(unique(allmodelline$ModName))) +
    xlab("year") + ylab(str_wrap(paste0(varlist$V2.y[varlist$V1==ii]," (",varlist$V3[varlist$V1==ii],")"), width=40))  +  ggtitle(str_wrap(varlist$V2.y[varlist$V1==ii], width=50)) +
    theme(legend.title=element_blank())
      #Reference of statistics plot 
  if(length(scenariomap$SCENARIO)<70){
    plot.X <- plot.X +  geom_point(data=filter(Data4Plot,ModName=="Reference"),aes(x=Y, y = Value) , color="black",shape=0,size=1.5,fill="grey") 
  }
  if(as.vector(varlist$HolAx[varlist$V1==ii])==1){
#    print(ii,varlist$HolAx[varlist$V1==ii])
    plot.X <- plot.X +  annotate("segment",x=miny,xend=maxy,y=0,yend=0,linetype="dashed",color="grey") 
  }
  
  return(plot.X)
} 

#Function for multi-variable line plot
funcMultiVarLinePlotGen <- function(rr,progr){
  for(MultiLineItem in as.vector(unique(Multilinemap$Class))){
    MultiVarList <- Multilinemap[Multilinemap$Class==MultiLineItem,]
    linepalettewName1 <- linepalette[1:length(MultiVarList$Var)]
    names(linepalettewName1) <- MultiVarList$Ind
    Data4Plot <- allmodel_multiline %>% filter(Region==rr & Var %in% MultiVarList$Var & Y<=maxy) %>% left_join(MultiVarList,by="Var") %>% ungroup() %>% 
      filter(Class==MultiLineItem & ModName!="Reference") %>% select(ModName,SCENARIO,Ind,Var,Y,Value,order)  %>% arrange(order)
    miny <- min(Data4Plot$Y,2010) 
    if(nrow(Data4Plot)>0){
      numitem1 <- length(as.vector(unique(Data4Plot$ModName))) * length(as.vector(unique(Data4Plot$SCENARIO))) #Get total number of items
      numcol <- ceiling(sqrt(numitem1))
      numrow <- ceiling(numitem1/numcol)      
      plot1 <- ggplot() + 
        geom_line(data=Data4Plot,aes(x=Y, y = Value , color=Ind),stat="identity") +
        geom_point(data=Data4Plot,aes(x=Y, y = Value , color=Ind,shape=Ind),size=1.5,fill="white") +
        MyThemeLine + scale_color_manual(values=linepalettewName1) + scale_x_continuous(breaks=seq(miny,maxy,10)) +
        xlab("year") + ylab("")  + ggtitle(paste(rr,MultiLineItem,sep=" "))+facet_wrap(ModName ~ SCENARIO,scales="free_y") +
      annotate("segment",x=miny,xend=maxy,y=0,yend=0,linetype="dashed",color="grey")+theme(legend.title=element_blank())
      allplot[[MultiLineItem]] <- plot1 
      ggsave(plot1, file=paste0(outdir,"byRegion/",rr,"/png/merge/",MultiLineItem,"_",rr,".png"), device = "png", dpi = 150, width=numcol*3+2, height=numrow*3,limitsize=FALSE)
      ggsave_svg(plot1, file=paste0(outdir,"byRegion/",rr,"/svg/merge/",MultiLineItem,"_",rr,".svg"), width=numcol*3+2, height=numrow*3,device = "svg",limitsize = FALSE, units = "in")
    }
  }
}  


#function for regional figure generation
funcplotgen <- function(rr,progr){
  progr(message='region figures')
  #Fill missing information
  Data4Plot0 <- allmodelline %>% filter(Region==rr) %>% mutate(across(where(is.factor), fct_drop)) %>% 
    group_by(ModName,Y,Region) %>%
    complete(Var,SCENARIO=scenariolistext) %>%            #create missing Y × Var with NA
    ungroup() %>%
    mutate(Value = if_else(Y %in% c("2020") & ModName %in% target_mn & Region==rr  & is.na(Value),0, Value))  %>%
    filter(                               # keep 0-completed rows only for target groups
      (Y %in% c("2020") & ModName==target_mn & Region==rr) |
        !is.na(Value)                     # outside target, drop rows created by complete()
    )
  
  #---Line figures
#  for (rr in region_spe){ Data4Plot0 <- filter(allmodel,Region==rr) #For debug
  for (i in 1:nrow(varlist)){
    Data4Plot <- filter(Data4Plot0,Var==varlist$V1[i])
    Data4PlotAR6 <- filter(AR6DBIndload,Var==varlist$V1[i],Region==rr)
    if(nrow(filter(Data4Plot,ModName!="Reference"))>0){
      numitem <- nrow(unique(select(Data4Plot,c(SCENARIO,ModName)))) #Get number of items
      #AR6 data insert
      if(nrow(Data4PlotAR6)>0){
        plot.00 <- ggplot() +
          geom_ribbon(data=Data4PlotAR6, mapping=aes(x=Y, ymin=`10p`,ymax=`90p`,fill=Category,group=Category),stat="identity",alpha=0.2)  + scale_fill_manual(values=AR6col,name="AR6 10-90%")
      }else{
        plot.00 <- ggplot()
      }
      #Main plot 
      plot.0 <- funclinedef(varlist$V1[i],plot.00,Data4Plot)
      allplot[[nalist[i]]] <- plot.0
      allplot_nonleg[[nalist[i]]] <- plot.0+ theme(legend.position="none")
      if(varlist$V2.x[i]<=2){
        ggsave(plot.0, file=paste0(outdir,"byRegion/",rr,"/png/line/",varlist$V1[i],"_",rr,".png"), device = "png", dpi = 72, width=max(7,5+numitem*0.3), height=max(5,numitem*0.2),limitsize=FALSE)
        ggsave_svg(plot.0, file=paste0(outdir,"byRegion/",rr,"/svg/line/",varlist$V1[i],"_",rr,".svg"), width=max(7,numitem*0.25), height=max(5,numitem*0.15),limitsize=FALSE,device = "svg", units = "in")
      }
    }
    plotflag[[nalist[i]]] <- nrow(filter(Data4Plot,ModName!="Reference"))
  }
  #---merged figures
  # Utility function to extract legend and save plot grid
  save_plot_grid <- function(plot_keys, legend_key, filename_base, nrow, ncol = NULL, width, height, rel_widths = NULL) {
    # Extract legend from specified key
    p_legend <- gtable::gtable_filter(ggplotGrob(allplot[[legend_key]]), pattern = "guide-box")
    # Get list of ggplot objects
    plots <- lapply(plot_keys, function(k) allplot_nonleg[[k]])
    # Append legend
    plots <- c(plots, list(p_legend))
    # Create plot grid
    g <- plot_grid(plotlist = plots, nrow = nrow, ncol = ncol, align = "hv", rel_widths = rel_widths)
    # Save PNG and SVG
        ggsave(g, file = paste0(outdir, "byRegion/", rr, "/png/merge/", filename_base, "_", rr, ".png"),
          device = "png", dpi = 72, width = width, height = height, limitsize = FALSE)
    ggsave_svg(g, file = paste0(outdir, "byRegion/", rr, "/svg/merge/", filename_base, "_", rr, ".svg"),
           device = "svg", width = width, height = height, units = "in", limitsize = FALSE)
  }
  
  #Final energy consumption by sectors and fuels
  tfcind_keys <- c(
    "Fin_Ene", "Fin_Ene_Ele_Heat", "Fin_Ene_Liq_and_Gas", "Fin_Ene_Gas", "Fin_Ene_Liq",
    "Fin_Ene_SolidsCoa", "Fin_Ene_SolidsBio", "Fin_Ene_Hyd",
    "Fin_Ene_Ind", "Fin_Ene_Ind_Ele_Heat", "Fin_Ene_Ind_Liq_and_Gas", "Fin_Ene_Ind_Gas", "Fin_Ene_Ind_Liq",
    "Fin_Ene_Ind_SolidsCoa", "Fin_Ene_Ind_SolidsBio", "Fin_Ene_Ind_Hyd",
    "Fin_Ene_Com", "Fin_Ene_Com_Ele_Heat", "Fin_Ene_Com_Liq_and_Gas", "Fin_Ene_Com_Gas", "Fin_Ene_Com_Liq",
    "Fin_Ene_Com_SolidsCoa", "Fin_Ene_Com_SolidsBio", "Fin_Ene_Com_Hyd",
    "Fin_Ene_Res", "Fin_Ene_Res_Ele_Heat", "Fin_Ene_Res_Liq_and_Gas", "Fin_Ene_Res_Gas", "Fin_Ene_Res_Liq",
    "Fin_Ene_Res_SolidsCoa", "Fin_Ene_Res_SolidsBio", "Fin_Ene_Res_Hyd",
    "Fin_Ene_Tra", "Fin_Ene_Tra_Ele", "Fin_Ene_Tra_Liq_and_Gas", "Fin_Ene_Tra_Gas", "Fin_Ene_Tra_Liq_Bio",
    "Fin_Ene_Tra_Liq_Oil", "Fin_Ene_Tra_Hyd"
  )
  save_plot_grid(tfcind_keys, "Fin_Ene", "tfcind", nrow = 5, ncol = 8, width = 30, height = 20, rel_widths = rep(1, 8))
  #Main indicators
  main_keys <- c(
    "GDP_MER", "Pop", "Emi_CO2_Ene_and_Ind_Pro","Emi_CO2", "Emi_Kyo_Gas", "Prm_Ene",
    "Pop_Ris_of_Hun", "Prc_Prm_Ene_Oil", "Prc_Sec_Ene_Ele", "Prc_Agr_NonEneCro_Ind", 
    "Pol_Cos_GDP_Los_rat", "Pol_Cos_Cns_Los_rat", "Prc_Car","Tem_Glo_Mea", "Frc"
  )
  save_plot_grid(main_keys, "GDP_MER", "main", nrow = 4, ncol = 5, width = 20, height = 15, rel_widths = rep(1, 5))

#Emissions
  emissions_keys <- c(
    "Emi_CO2", "Emi_CH4", "Emi_N2O", "Emi_F_G", "Emi_Sul", "Emi_NOx", "Emi_BC", "Emi_OC",
    "Emi_VOC", "Emi_NH3", "Emi_CO", "Emi_Kyo_Gas", "Tem_Glo_Mea", "Frc"
  )
  save_plot_grid(emissions_keys, "Emi_CO2", "Emissions", nrow = 4, width = 18, height = 15, rel_widths = rep(1, 4))

  emissions_keys <- c(
"Emi_BC_CEDS_Nat_Agr","Emi_BC_CEDS_Nat_Avi","Emi_BC_CEDS_Nat_Ene","Emi_BC_CEDS_Nat_Ind","Emi_BC_CEDS_Nat_Int_Shi","Emi_BC_CEDS_Nat_Res_and_Com","Emi_BC_CEDS_Nat_Sol","Emi_BC_CEDS_Nat_Tra","Emi_BC_CEDS_Nat_Was",
"Emi_CH4_CEDS_Nat_Agr","Emi_CH4_CEDS_Nat_Avi","Emi_CH4_CEDS_Nat_Ene","Emi_CH4_CEDS_Nat_Ind","Emi_CH4_CEDS_Nat_Int_Shi","Emi_CH4_CEDS_Nat_Res_and_Com","Emi_CH4_CEDS_Nat_Sol","Emi_CH4_CEDS_Nat_Tra","Emi_CH4_CEDS_Nat_Was",
"Emi_CO_CEDS_Nat_Agr","Emi_CO_CEDS_Nat_Avi","Emi_CO_CEDS_Nat_Ene","Emi_CO_CEDS_Nat_Ind","Emi_CO_CEDS_Nat_Int_Shi","Emi_CO_CEDS_Nat_Res_and_Com","Emi_CO_CEDS_Nat_Sol","Emi_CO_CEDS_Nat_Tra","Emi_CO_CEDS_Nat_Was",
"Emi_CO2_CEDS_Nat_Agr","Emi_CO2_CEDS_Nat_Avi","Emi_CO2_CEDS_Nat_Ene","Emi_CO2_CEDS_Nat_Ind","Emi_CO2_CEDS_Nat_Int_Shi","Emi_CO2_CEDS_Nat_Res_and_Com","Emi_CO2_CEDS_Nat_Sol","Emi_CO2_CEDS_Nat_Tra","Emi_CO2_CEDS_Nat_Was",
"Emi_N2O_CEDS_Nat_Agr","Emi_N2O_CEDS_Nat_Avi","Emi_N2O_CEDS_Nat_Ene","Emi_N2O_CEDS_Nat_Ind","Emi_N2O_CEDS_Nat_Int_Shi","Emi_N2O_CEDS_Nat_Res_and_Com","Emi_N2O_CEDS_Nat_Sol","Emi_N2O_CEDS_Nat_Tra","Emi_N2O_CEDS_Nat_Was"
)
  save_plot_grid(emissions_keys, "Emi_CO2", "CEDSComparison_1", nrow = 6, ncol = 9, width = 40, height = 30, rel_widths = rep(1, 9))

  emissions_keys <- c(
"Emi_NH3_CEDS_Nat_Agr","Emi_NH3_CEDS_Nat_Avi","Emi_NH3_CEDS_Nat_Ene","Emi_NH3_CEDS_Nat_Ind","Emi_NH3_CEDS_Nat_Int_Shi","Emi_NH3_CEDS_Nat_Res_and_Com","Emi_NH3_CEDS_Nat_Sol","Emi_NH3_CEDS_Nat_Tra","Emi_NH3_CEDS_Nat_Was",
"Emi_NOx_CEDS_Nat_Agr","Emi_NOx_CEDS_Nat_Avi","Emi_NOx_CEDS_Nat_Ene","Emi_NOx_CEDS_Nat_Ind","Emi_NOx_CEDS_Nat_Int_Shi","Emi_NOx_CEDS_Nat_Res_and_Com","Emi_NOx_CEDS_Nat_Sol","Emi_NOx_CEDS_Nat_Tra","Emi_NOx_CEDS_Nat_Was",
"Emi_OC_CEDS_Nat_Agr","Emi_OC_CEDS_Nat_Avi","Emi_OC_CEDS_Nat_Ene","Emi_OC_CEDS_Nat_Ind","Emi_OC_CEDS_Nat_Int_Shi","Emi_OC_CEDS_Nat_Res_and_Com","Emi_OC_CEDS_Nat_Sol","Emi_OC_CEDS_Nat_Tra","Emi_OC_CEDS_Nat_Was",
"Emi_Sul_CEDS_Nat_Agr","Emi_Sul_CEDS_Nat_Avi","Emi_Sul_CEDS_Nat_Ene","Emi_Sul_CEDS_Nat_Ind","Emi_Sul_CEDS_Nat_Int_Shi","Emi_Sul_CEDS_Nat_Res_and_Com","Emi_Sul_CEDS_Nat_Sol","Emi_Sul_CEDS_Nat_Tra","Emi_Sul_CEDS_Nat_Was",
"Emi_VOC_CEDS_Nat_Agr","Emi_VOC_CEDS_Nat_Avi","Emi_VOC_CEDS_Nat_Ene","Emi_VOC_CEDS_Nat_Ind","Emi_VOC_CEDS_Nat_Int_Shi","Emi_VOC_CEDS_Nat_Res_and_Com","Emi_VOC_CEDS_Nat_Sol","Emi_VOC_CEDS_Nat_Tra","Emi_VOC_CEDS_Nat_Was"
)
  save_plot_grid(emissions_keys, "Emi_CO2", "CEDSComparison_2", nrow = 6, ncol = 9, width = 40, height = 30, rel_widths = rep(1, 9))

#Land use
  landuse_keys <- c(
    "Lan_Cov_Cro", "Lan_Cov_Pst", "Lan_Cov_Cro_Ene_Cro", "Lan_Cov_Frs_Aff_and_Ref",
    "Lan_Cov_Cro_Non_Ene_Cro", "Lan_Cov_Frs", "Lan_Cov_Frs_Nat_Frs",
    "Lan_Cov_Oth_Nat_Lan", "Lan_Cov_Oth_Lan", "Lan_Cov_Bui_Are"
  )
  save_plot_grid(landuse_keys, "Lan_Cov_Pst", "LanduseLine", nrow = 3, width = 15, height = 15, rel_widths = rep(1, 4))

#Price
  price_keys <- c(
    "Prc_Prm_Ene_Oil", "Prc_Prm_Ene_Gas", "Prc_Prm_Ene_Bio", "Prc_Sec_Ene_Liq_Bio",
    "Prc_Sec_Ene_Ele_MWh", "Prc_Sec_Ene_Hyd", "Prc_Fin_Ene_Res_and_Com_Res",
    "Prc_Fin_Ene_Res_and_Com_Res_Ele", "Prc_Fin_Ene_Res_and_Com_Res_wo_car_pri",
    "Prc_Agr_NonEneCro_Ind", "Prc_Agr_Liv_Ind"
  )
  save_plot_grid(price_keys, "Prc_Prm_Ene_Oil", "Price", nrow = 4, width = 15, height = 15, rel_widths = rep(1, 3))

  #Primary energy and final energy consumption by sectors and fuels mainly for comparison with statistics
  PrmTfc_keys <- c(
    "Prm_Ene", "Prm_Ene_Coa", "Prm_Ene_Oil", "Prm_Ene_Gas", "Prm_Ene_Nuc",
    "Prm_Ene_Bio","Prm_Ene_Hyp", "Prm_Ene_Win", "Prm_Ene_Solar", "Prm_Ene_Geo",  
    "Fin_Ene", "Fin_Ene_Ele_Heat", "Fin_Ene_Liq_and_Gas", "Fin_Ene_SolidsCoa", "Fin_Ene_SolidsBio", 
    "Fin_Ene_Ind", "Fin_Ene_Com","Fin_Ene_Res","Fin_Ene_Tra","Emi_CO2_Ene_and_Ind_Pro"
  )
  save_plot_grid(PrmTfc_keys, "Fin_Ene", "PrmFin", nrow = 4, ncol = 5, width = 30, height = 20, rel_widths = rep(1, 5))
}

#function for regional area figure generation (ZZ: data for figure, AreaReference: Reference data, AreaTotalLine: data for total line)
funcAreaPlotSpe <- function(ZZ,AreaReference,AreaTotalLine,AreaItem){
  miny <- min(ZZ$Y,AreaReference$Y) 
  na.omit(ZZ$Value)
  ylab1 <- str_wrap(paste0(areamappara$Var[areamappara$Class==AreaItem], " (", areamappara$Unit[areamappara$Class==AreaItem], ")"), width=40)
  xlab1 <- areamappara$Var[areamappara$Class==AreaItem]

  areapaletteArea <- filter(areapaletteload,V0==AreaItem & V1 %in% unique(ZZ$Ind))$V2
  names(areapaletteArea) <- filter(areapaletteload,V0==AreaItem & V1 %in% unique(ZZ$Ind))$V1
  colorpal <- areapaletteArea 
  
  plotX <- ggplot() + 
    geom_area(data=filter(ZZ,Y<=maxy),aes(x=Y, y = Value , fill=reorder(Ind,-order)), stat="identity") + 
    ylab(ylab1) + xlab(xlab1) +labs(fill="")+ guides(fill=guide_legend(reverse=TRUE)) + MyThemeLine +
    theme(legend.position="bottom", text=element_text(size=12),  
          axis.text.x=element_text(angle=45, vjust=0.9, hjust=1, size = 12)) +
    guides(fill=guide_legend(ncol=5)) + scale_x_continuous(breaks=seq(miny,maxy,10)) + scale_fill_manual(values=colorpal) +
    annotate("segment",x=miny,xend=maxy,y=0,yend=0,linetype="solid",color="grey") + theme(legend.position='bottom')+
    geom_line(data=filter(AreaTotalLine,Y<=maxy),aes(x=Y, y = Value ), color="black",linetype="dashed",size=1.2)
  if(nrow(AreaReference)>=1){
    plotY <- plotX +    geom_area(data=AreaReference,aes(x=Y, y = Value , fill=reorder(Ind,-order)), stat="identity", alpha=0.7)
  }else{
    plotY <- plotX
  }
  
  return(plotY)
}

funcAreaPlotGen <- function(rr,progr){
  Data4Plot <- filter(allmodel_area,Region==rr)
#  for( rr in as.vector(region_load)){
  for(AreaItem in as.vector(areamappara$Class)){
    XX <- Data4Plot %>% filter(Var %in% as.vector(areamap$Var)) %>% left_join(areamap,by="Var") %>% ungroup() %>% 
      filter(Class==AreaItem & ModName!="Reference") %>% select(ModName,SCENARIO,Ind,Y,Value,order)  %>% arrange(order)
    if(nrow(XX)>0){
      XX2 <- Data4Plot %>% filter(Var %in% as.vector(areamap$Var)) %>% left_join(areamap,by="Var") %>% ungroup() %>% 
        filter(Class==AreaItem & ModName=="Reference") %>% select(-SCENARIO,-ModName,Ind,Y,Value,order)  %>% arrange(order)%>%
        filter(Y<=2015)
      XX3 <- Data4Plot %>% filter(Var==areamappara$lineVar[areamappara$Class==AreaItem] & ModName!="Reference") %>% select(ModName,SCENARIO,Var,Y,Value)
      numitem1 <- length(as.vector(unique(Data4Plot$ModName))) * length(as.vector(unique(Data4Plot$SCENARIO))) #Get total number of items
      numcol <- ceiling(sqrt(numitem1)) + 1
      numrow <- ceiling(numitem1/numcol)      
      plot1 <- funcAreaPlotSpe(XX,XX2,XX3,AreaItem)
      plot3 <- plot1 + ggtitle(str_wrap(paste(rr,AreaItem,sep=" "), width=50))+facet_wrap(ModName ~ SCENARIO)
      allplot[[AreaItem]] <- plot3 
      ggsave(plot3, file=paste0(outdir,"byRegion/",rr,"/png/merge/",AreaItem,"_",rr,".png"), device = "png", dpi = 72, width=numcol*2, height=numrow*2+2,limitsize=FALSE)
      ggsave_svg(plot3, file=paste0(outdir,"byRegion/",rr,"/svg/merge/",AreaItem,"_",rr,".svg"), width=numcol*2, height=numrow*2+2,device = "svg",limitsize = FALSE, units = "in")
      plotflag[[AreaItem]] <- nrow(XX)  
    }
  }
}

funcBarStackPlotGen <- function(rr,progr){
  Data4Plot <- filter(allmodel_barstack,Region==rr)
  #  for( rr in as.vector(region_load)){
  for(barItem in as.vector(barmappara$Class)){
    XX <- Data4Plot %>% filter(Var %in% as.vector(barmap$Var)) %>% left_join(barmap,by="Var") %>% ungroup() %>% 
      filter(Class==barItem & ModName!="Reference") %>% select(ModName,SCENARIO,Ind,Y,Value,order)  %>% arrange(order)
    if(nrow(XX)>0){
      numitem1 <- length(as.vector(unique(XX$ModName))) #Get number of items
      numitem2 <- length(as.vector(unique(XX$SCENARIO))) #Get number of items
      numcol <- floor(sqrt(numitem1*numitem2))
      XX3 <- Data4Plot %>% filter(Var==barmappara$lineVar[barmappara$Class==barItem] & ModName!="Reference") %>% select(ModName,SCENARIO,Var,Y,Value)
      
      miny <- min(XX$Y) 
      many <- max(XX$Y) 
      na.omit(XX$Value)
      ylab1 <- str_wrap(paste0(barmappara$Var[barmappara$Class==barItem], " (", barmappara$Unit[barmappara$Class==barItem], ")"), width=40)
      xlab1 <- barmappara$Var[barmappara$Class==barItem]
      barpaletteArea <- filter(barpaletteload,V0==barItem & V1 %in% unique(XX$Ind))$V2
      names(barpaletteArea) <- filter(barpaletteload,V0==barItem & V1 %in% unique(XX$Ind))$V1

      plotX <- ggplot() + 
        geom_bar(data=filter(XX,Y<=maxy),aes(x=Y, y = Value , fill=reorder(Ind,-order)), stat="identity") + 
        ylab(ylab1) + xlab(xlab1) +labs(fill="")+ guides(fill=guide_legend(reverse=TRUE)) + MyThemeLine +
        theme(legend.position="bottom", text=element_text(size=12),  
              axis.text.x=element_text(angle=45, vjust=0.9, hjust=1, size = 12)) +
        guides(fill=guide_legend(ncol=5)) + scale_x_continuous(breaks=seq(miny,maxy,10)) + scale_fill_manual(values=barpaletteArea) +
        annotate("segment",x=miny,xend=maxy,y=0,yend=0,linetype="solid",color="grey") + theme(legend.position='bottom')+
        geom_line(data=filter(XX3,Y<=maxy),aes(x=Y, y = Value ), color="black",linetype="dashed",size=1.2) +
        ggtitle(str_wrap(paste(rr,barItem,sep=" "), width=50))+facet_wrap(ModName ~ SCENARIO)
      allplot[[barItem]] <- plotX 
      ggsave(plotX, file=paste0(outdir,"byRegion/",rr,"/png/merge/",barItem,"_",rr,".png"), device = "png", dpi = 72, width=numcol*8, height=numcol*6,limitsize=FALSE)
      ggsave_svg(plotX, file=paste0(outdir,"byRegion/",rr,"/svg/merge/",barItem,"_",rr,".svg"), width=numcol*8, height=numcol*6,device = "svg",limitsize = FALSE, units = "in")
      plotflag[[barItem]] <- nrow(XX)  
    }
  }
}

funcBarPlotGen <- function(rr,progr){
  Data4Plot0 <- filter(allmodel_bar,Region==rr)
#  for( rr in as.vector(region_load)){
  for (i in 1:nrow(varbarlist)){
    Data4Plot <- filter(Data4Plot0,Var==varbarlist$V1[i])
#    Data4PlotAR6 <- filter(AR6DBIndload,Var==varbarlist$V1[i],Region==rr)
    miny <- min(Data4Plot$Y) 
    linepalettewName1 <- linepalette[1:length(unique(Data4Plot$SCENARIO))]
    names(linepalettewName1) <- unique(Data4Plot$SCENARIO)
    numitem <- nrow(unique(select(Data4Plot,c(SCENARIO,ModName)))) #Get number of items
      #AR6 data insert
#      if(nrow(Data4PlotAR6)>0){
#        plot.0 <- ggplot() +
#          geom_ribbon(data=Data4PlotAR6, mapping=aes(x=Y, ymin=`10p`,ymax=`90p`,fill=Category,group=Category),stat="identity",alpha=0.2)  + scale_fill_manual(values=AR6col,name="AR6 10-90%")
#      }else{
        plot.0 <- ggplot()
#      }
      #Main plot 
      plot.0 <- plot.0 + 
        geom_bar(data=filter(Data4Plot,Y %in% c(2030,2050,2100)),aes(x=interaction(SCENARIO,ModName), y = Value , color=SCENARIO, fill=SCENARIO,group=interaction(SCENARIO,ModName)),stat="identity") +
        MyThemeLine + scale_color_manual(values=linepalettewName1,name="SCENARIO")+scale_fill_manual(values=linepalettewName1,name="SCENARIO")+
        xlab("Scenario") + ylab(str_wrap(paste0(varbarlist$V2.y[i]," (",varbarlist$V3[i],")"), width=40) ) +  ggtitle(str_wrap(paste0(rr," ",varbarlist$V2.y[i]), width=50)) +
        theme(legend.title=element_blank()) +facet_wrap(~Y,scales="free")
      ggsave(plot.0, file=paste0(outdir,"byRegion/",rr,"/png/bar/",varbarlist$V1[i],"_",rr,".png"), device = "png", dpi = 72, width=max(7,numitem*1), height=max(7,numitem*0.3),limitsize=FALSE)
      ggsave_svg(plot.0, file=paste0(outdir,"byRegion/",rr,"/svg/bar/",varbarlist$V1[i],"_",rr,".svg"), width=max(7,numitem*1), height=max(7,numitem*0.3),device = "svg",limitsize = FALSE, units = "in")
  }
}


# making cross regional figure
plotXregion <-function(InputX0,ii,rr,InputAR6){
#  for(ii in lst$varlist){
  InputX <- filter(InputX0,Region %in% rr)
  Data4Plot <- filter(InputX,Var==ii)
  Data4Plot$Region <- factor(Data4Plot$Region,levels=rr)
  Data4PlotAR6 <- filter(InputAR6,Var==ii & Region %in% rr)
  #AR6 data insert
  if(nrow(Data4PlotAR6)>0){
    plot.00 <- ggplot() +
      geom_ribbon(data=Data4PlotAR6, mapping=aes(x=Y, ymin=`10p`,ymax=`90p`,fill=Category,group=Category),stat="identity",alpha=0.2)  + scale_fill_manual(values=AR6col,name="AR6 10-90%")
  }else{
    plot.00 <- ggplot()
  }
  plot.0 <- funclinedef(ii,plot.00,Data4Plot)
  plot.0 <- plot.0 +facet_wrap(~Region,scales="free")
  return(plot.0)
}
mergefigGen <- function(ii,progr){
  progr(message='merge figures')
  colwidth <- floor(length(as.vector(unique(allmodelline$SCENARIO)))/14)+1
#  for(ii in lst$varlist){
# Function to create and save regional plots
  save_region_plot <- function(region_code, region_vector, out_subdir, width, height) {
    data_filtered <- filter(allmodelline, Var == ii, Region %in% region_vector)
    if (nrow(data_filtered) > 0) {
      # Generate the regional plot
      plot.reg <- plotXregion(data_filtered, ii, region_vector,filter(AR6DBIndload, Region %in% region_vector))
      # Construct the output base path (PNG and SVG will use this)
      ggsave(plot.reg, file = paste0(outdir, out_subdir, "png/line/", ii, "_", region_code, ".png"), device = "png", dpi = 72,width = width, height = height, limitsize = FALSE)    
      ggsave_svg(plot.reg, file = paste0(outdir, out_subdir, "svg/line/", ii, "_", region_code, ".svg"), device = "svg",width = width, height = height, units = "in", limitsize = FALSE)
    }
  }
# Plot settings for each region group
  region_plot_settings <- list(
    list(code = "R17", vec = R17R, subdir = "multiReg/",   height = 15),
    list(code = "R5",  vec = R5R,  subdir = "multiRegR5/", height = 7.5),
    list(code = "R2",  vec = R2R,  subdir = "multiRegR2/", height = 5),
    list(code = "R10", vec = R10R, subdir = "multiRegR10/", height = 10)
  )
  for (setting in region_plot_settings) {
    save_region_plot(setting$code, setting$vec, setting$subdir, colwidth * 4 + 10, setting$height)
  }
}

#function for area figure cross region
funcAreaXregionPlotGen <- function(AreaItem,progr){
  Data4Plot <- allmodel_area.x %>% left_join(areamap,by="Var") %>% ungroup() %>% 
      filter(Class==AreaItem) %>% select(ModName,SCENARIO,Region,Ind,Y,Value,order)  %>% arrange(order)
  ModelList <- unique(as.vector(Data4Plot$ModName))
  ScenarioList <- unique(as.vector(scenariomap$Name))
  #scenario model loop
  for(SC in ScenarioList){
    for(MD in ModelList){
      XX <- Data4Plot %>% filter(ModName==MD & SCENARIO==SC) %>% select(Region,Ind,Y,Value,order)
      XX2 <- Data4Plot %>% filter(ModName=="Reference") %>% select(Region,Ind,Y,Value,order)  %>% arrange(order)%>% filter(Y<=2015)
      XX3 <- allmodel_area.x %>% filter(ModName==MD & SCENARIO==SC & Var %in% as.vector(areamappara$lineVar[areamappara$Class==AreaItem]) & ModName!="Reference") %>% select(Region,Var,Y,Value)
          if(nrow(XX)>0){      
        numitem <- length(as.vector(unique(Data4Plot$Region))) #Get number of items
        plot1 <- funcAreaPlotSpe(XX,XX2,XX3,AreaItem)
        plot3 <- plot1 + facet_wrap( ~ Region,scales="free_y",ncol=mergecolnum) + ggtitle(str_wrap(paste(AreaItem,SC,sep=" "), width=50))
        ggsave(plot3, file=paste0(outdir,"multiReg",RegC,"/png/merge/",SC,"_",MD,"_",AreaItem,".png"), device = "png", dpi = 72, width=mergecolnum*3, height=max(1,floor(numitem/mergecolnum))*5+2,limitsize=FALSE)
        ggsave_svg(plot3, file=paste0(outdir,"multiReg",RegC,"/svg/merge/",SC,"_",MD,"_",AreaItem,".svg"), width=mergecolnum*3, height=max(1,floor(numitem/mergecolnum))*5+2,device = "svg",limitsize=FALSE, units = "in")
      }
    }
  }
}

#execute making regional figures
exe_fig_make <- function(ListIte,Xfunc){
  print(Sys.time())
  if(parallelmode==1){
    on.exit(plan(oplan), add = TRUE)
    oplan <- plan(multisession,workers=threadsnum)
    oplan
    handlers('progress')
    with_progress({
      progr <- progressor(along=ListIte)
      wrapped_func <- function(x) {
        options(bitmapType = 'cairo')
        Xfunc(x, progr = progr)
      }
      ListIte %>% future_map(wrapped_func)
    })
  }else{
    progr <- progressor(along=ListIte)
    lapply(ListIte, function(x) {
        options(bitmapType = 'cairo')
        Xfunc(x, progr = progr)
    })
  }
  print(Sys.time())
}

#-----------------------
#Parameter configuration for iterations
nalist <- c(as.vector(varlist$V1),"TPES","POWER","Power_heat","Landuse","TFC_fuel","TFC_Sector","TFC_Ind","TFC_Tra","TFC_Res","TFC_Com","Investment")
allplot <- as.list(nalist)
allplot_nonleg <- as.list(nalist)
plotflag <- as.list(nalist)
names(allplot) <- nalist
names(allplot_nonleg) <- nalist
names(plotflag) <- nalist
allplotmerge <- as.list(nalist)
plotflagmerge <- as.list(nalist)
lst <- list()
if(args[8]=="global"){
  if(RegSpec==0){
    lst$region <- as.list(R17pR5pR2)
  }else{
    lst$region <- as.list(region_load)
  }
}else{
  lst$region <-as.list(args[8])
}
lst$varlist <- as.list(as.vector(varlist$V1))
lst$R10R <- as.list(R10R)
lst$R5R <- as.list(R5R)
lst$R2R <- as.list(R2R)
lst$Area <- as.list(as.vector(unique(areamappara$Class)))
lst$Bar <- as.list(as.vector(unique(barmappara$Class)))

#Creat directories
for(rr in lst$region){
  dirlist <- c(paste0(outdir,"byRegion/",rr,"/png/line"),paste0(outdir,"byRegion/",rr,"/png/bar"),paste0(outdir,"byRegion/",rr,"/png/merge"),
               paste0(outdir,"byRegion/",rr,"/svg/line"),paste0(outdir,"byRegion/",rr,"/svg/bar"),paste0(outdir,"byRegion/",rr,"/svg/merge"))
  for(dd in dirlist){
    if(file.exists(dd)){}else{dir.create(dd,recursive = TRUE)}
  }
}
ffff <- 1
if(ffff==1){
#regional figure generation execution
  print("generating regional line figures")
  exe_fig_make(lst$region,funcplotgen)
  
  print("generating regional line figures with multiple varabels")
  exe_fig_make(lst$region,funcMultiVarLinePlotGen)
  
#regional area figure generation execution
  print("generating regional area figures")
  exe_fig_make(lst$region,funcAreaPlotGen)

  print("generating regional stacked barfigures")
  exe_fig_make(lst$region,funcBarStackPlotGen)
#regional bar figure generation execution
  print("generating regional bar figures")
  exe_fig_make(lst$region,funcBarPlotGen)
  }

#cross-regional figure generation execution
if(ffff==1){
  if(length(Getregion)!=1){
    print("generating cross-regional line figures")
    exe_fig_make(lst$varlist,mergefigGen)

#X regional for area figure
    for(r in c("R10","R5","R2")){
      RegC <- r
      eval(parse(text=paste0("allmodel_area.x <- filter(allmodel_area,Region %in% ",r,"R)")))
      print(as.vector(scenariomap$SCENARIO))
      print(paste0("generating cross-regional area figures for ",r))
      exe_fig_make(lst$Area,funcAreaXregionPlotGen)
    }
  }
}

#----r2ppt
#The figure should be prearranged before going this ppt process.
if(args[8]=="global"){source("r2ppt.r")}

#regional Decomposition figure generation execution
#Decomposition analysis data load

if(Iterationflag=="off"){
  symDim <- 6
  attr(allmodel, "symName") <- "allmodel"
  lst3 <- wgdx.reshape(allmodel,symDim)
  wgdx.lst(gdxName = paste0(outdir,"data/allcombine.gdx"),lst3)
  write.csv(x = as.vector(unique(allmodel$SCENARIO)), row.names = FALSE,file = paste0(outdir,"/data/scenario.csv"))
  write.csv(x = as.vector(unique(allmodel$Region)), row.names = FALSE,file = paste0(outdir,"/data/region.csv"))

  system(paste0("gams analysis.gms --outdir=",outdir," --Region=",args[8]))
  source("Discrepancy.R")
}

decompositionflag <- 1
if(decompositionflag>0){
  Decom1 <- rgdx.param(paste0(dirCGEoutput,'../../',args[4],'/gdx/analysis.gdx'),'Loss_dcp_gdp' ) %>% rename("value"=Loss_dcp_gdp,"Sector"=SCO2_S,"Element"=decele) 
  scenariomap_load2 <- read.table(paste0(dirCGEoutput,'../../',args[4],'/txt/scenario_list.txt'), header=F,stringsAsFactors=F)
  scenariomap2 <- cbind(scenariomap_load2,scenariomap_load2,"CGE")
  names(scenariomap2) <- c("SCENARIO","Name","ModName")
  flabel <- c("change in % of GDP","sectors")
  #Function for Decomposition
  funcDecGen <- function(rr,progr){
    progr(message='region figures')
#  for(rr in as.vector(lst$region)){
    Decom2 <- Decom1 %>% filter(SCENARIO %in% scenariomap2$SCENARIO & Y %in% c(2030,2050,2100) & Sector %in% c("IND","SER","PWR","OEN","TRS","AGR") & R==rr) 
    if(nrow(filter(Decom2,Element %in% c("fd_output","output_va","va","residual1")))>0){

    plotdec <- ggplot() + geom_bar(data=filter(Decom2,Element %in% c("fd_output","output_va","va","residual1")),aes(x=Sector, y = value*100 , fill=Element), stat="identity") +
      geom_point(data=filter(Decom2,Element %in% c("fd")),aes(x=Sector, y = value*100 ),color="black", stat="identity") +
      ylab(flabel[1]) + xlab(flabel[2]) +labs(fill="") +
      guides(fill=guide_legend(reverse=TRUE)) + 
      MyThemeLine + theme(legend.position="bottom", text=element_text(size=12))+
      guides(fill=guide_legend(ncol=5))+ggtitle(str_wrap(paste0(rr," decomposition"), width=50))+
      facet_grid(Y~SCENARIO,scales="free_x") + annotate("segment",x=0,xend=6,y=0,yend=0,linetype="dashed",color="grey")
    outname <- paste0(outdir,"byRegion/",rr,"/png/merge/",rr,"_decomp.png")
    ggsave(plotdec, file=outname, device = "png", width=floor(length(unique(Decom2$SCENARIO))/2+1)*4, height=10,limitsize=FALSE)    
    }
  }
  exe_fig_make(lst$region,funcDecGen)
}

