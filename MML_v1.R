library(sf)
library(caret)
library(dplyr)
library(purrr)
library(ranger)

seed <- 2025
set.seed(seed = seed)

xdist <- 1000
ydist <- 1000

targetVar <- "Pb"
coList <- c("x","y")

trainData_sf#Spatial vector point format training data
testData_sf#Spatial vector point format test data
ws_sf#The sub-basin division results in the space vector surface format are used for the first step of large-scale modeling.

range <- read.csv("range.csv")#The scale division results of the auxiliary variables obtained through the semi-variation function and the method of calculating the radius of the circle
LauxList <- range %>% filter(Scale=="L") %>% dplyr::select(Variable) %>% pull()
MauxList <- range %>% filter(Scale=="M") %>% dplyr::select(Variable) %>% pull()
SauxList <- range %>% filter(Scale=="S") %>% dplyr::select(Variable) %>% pull()



#Large scale modeling

auxStack <- stack()

for (a in LauxList) {
  
  if(a==LauxList[1]){
    
    standardAuxRaster <- raster(paste0("auxRaster\\",a,".tif"))
    
    auxStack <- stack(auxStack,standardAuxRaster)
    
  }else{
    
    ras <- raster(paste0("auxRaster\\",a,".tif")) %>% 
      extend(., extent(standardAuxRaster))
    
    auxRaster <- resample(ras, standardAuxRaster, method="bilinear")
    
    auxStack <- stack(auxStack,auxRaster)
    
  }
  
  names(auxStack)[which(a==LauxList)] <- a
  
}



wsTrainInd <- st_within(trainData_sf,ws_sf) %>% sapply(function(x) if (length(x) == 0 || is.null(x)) NA else x)
wsTestInd <- st_within(testData_sf,ws_sf) %>% sapply(function(x) if (length(x) == 0 || is.null(x)) NA else x)

trainWSInd <- dimnames(table(wsTrainInd)) %>% unlist() %>% unname() %>% as.numeric()
testWSInd <- dplyr::setdiff(1:nrow(ws_sf),trainWSInd)

trainData_sf$ws <- wsTrainInd
trainData <- trainData_sf %>% st_drop_geometry()
testData_sf$ws <- wsTestInd
testData <- testData_sf %>% st_drop_geometry()

LxList <- extract(auxStack,ws_sf,method="bilinear")

Lx <- map_dfr(LxList, ~ as.data.frame(.x) %>%
                summarise(across(everything(), mean, na.rm = TRUE)))

ws <- ws_sf %>% st_drop_geometry()
ws <- cbind(ws,Lx)
ws$Ly <- NA
ws$Ly_pred <- NA

for (r in trainWSInd) {
  
  Ly <- colMeans(trainData[which(trainData$ws==r),targetVar],na.rm=TRUE)
  
  ws$Ly[r] <- Ly
  
}

LTrainData <- ws[trainWSInd,]
LTestData <- ws[testWSInd,]

Lfm <- as.formula(paste0("Ly","~",paste0(LauxList,collapse = "+")))
LModel <- train(Lfm, data = LTrainData, method = "lmStepAIC")
ws$Ly_pred[trainWSInd] <- predict(LModel,LTrainData)

if(nrow(LTrainData)!=nrow(ws_sf)){
  ws$Ly_pred[testWSInd] <- predict(LModel,LTestData)
}



#Medium scale modeling

kernel_function <- function(distance, bandwidth = 1000) {
  return(exp(-(distance^2) / (2 * bandwidth^2)))
}

My <- c()

for (r in 1:nrow(trainData_sf)) {
  
  distr2r <- st_distance(trainData_sf[r,],trainData_sf) %>% as.numeric()
  
  withinInd <- distr2r <= ydist
  
  if (any(withinInd)) {
    
    nearby_values <- st_drop_geometry(trainData_sf[withinInd, targetVar])
    
    weights <- kernel_function(distr2r[withinInd], ydist)
    
    gaumy <- colSums(nearby_values * weights, na.rm = TRUE) / sum(weights, na.rm = TRUE)
    
    My <- c(My,gaumy)
  }
  
}



MxTrain <- data.frame(matrix(NA, nrow = nrow(trainData_sf), ncol = length(MauxList)))
colnames(MxTrain) <- paste0("M",MauxList)

for (r in 1:nrow(trainData_sf)) {
  
  distr2e <- st_distance(trainData_sf[r,],testData_sf) %>% as.numeric()
  
  withinInd <- distr2e <= xdist
  
  if (any(withinInd)) {
    
    nearby_values <- st_drop_geometry(testData_sf[withinInd, MauxList])
    
    weights <- kernel_function(distr2e[withinInd], xdist)
    
    gaumxTrain <- colSums(nearby_values * weights, na.rm = TRUE) / sum(weights, na.rm = TRUE)
    
    MxTrain[r, ] <- gaumxTrain
  }
  
}



MxTest <- data.frame(matrix(NA, nrow = nrow(testData_sf), ncol = length(MauxList)))
colnames(MxTest) <- paste0("M",MauxList)

for (e in 1:nrow(testData_sf)) {
  
  diste2e <- st_distance(testData_sf[e,],testData_sf) %>% as.numeric()
  
  withinInd <- diste2e <= xdist
  
  if (any(withinInd)) {
    
    nearby_values <- st_drop_geometry(testData_sf[withinInd, MauxList])
    
    weights <- kernel_function(diste2e[withinInd], xdist)
    
    gaumxTest <- colSums(nearby_values * weights, na.rm = TRUE) / sum(weights, na.rm = TRUE)
    
    MxTest[e, ] <- gaumxTest
  }
  
}

MTrainData <- data.frame(Ly=ws$Ly_pred[wsTrainInd],My=My,trainData,MxTrain)
MTestData <- data.frame(Ly=ws$Ly_pred[wsTestInd],My=NA,testData,MxTest)

Mfm <- as.formula(paste0("My","~",paste0(c("Ly",paste0("M",MauxList)),collapse = "+")))
MModel <- ranger(Mfm,MTrainData,importance = "impurity")
trainData$My <- predict(MModel,MTrainData)$predictions
testData$My <- predict(MModel,MTestData)$predictions



#Small scale modeling

Sfm <- as.formula(paste0(targetVar,"~",paste0(c("My",SauxList),collapse = "+")))
SModel <- ranger(Sfm,trainData,importance = "impurity")
trainData$Sy <- predict(SModel,trainData)$predictions
testData$Sy <- predict(SModel,testData)$predictions

write.csv(testData,paste0("MMLMapping.csv"),row.names = FALSE)


