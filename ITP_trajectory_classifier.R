###########################################################################################################
rm(list=ls())

# Load libraries - when fail to import, please run: install.packages("library-name")

library(e1071)
library(xgboost)
library(survival)
library(survminer)
library(ggsurvfit)
library(Matrix)


# Define functions
colApply <- function(dat, cols = colnames(dat), func = as.factor) {
  dat[cols] <- lapply(dat[cols], func)
  return(dat)
}

mutual.information <- function(x, z) {
  p00 <- sum(x == 0 & z == 0)/length(z)
  p01 <- sum(x == 0 & z == 1)/length(z)
  p10 <- sum(x == 1 & z == 0)/length(z)
  p11 <- sum(x == 1 & z == 1)/length(z)
  p1. <- sum(x == 1)/length(z)
  p0. <- sum(x == 0)/length(z)
  p.1 <- sum(z == 1)/length(z)
  p.0 <- sum(z == 0)/length(z)
  out <- 0
  if (p00 > 0)
    out <- out + p00 * log(p00/p0./p.0)
  if (p01 > 0)
    out <- out + p01 * log(p01/p0./p.1)
  if (p10 > 0)
    out <- out + p10 * log(p10/p1./p.0)
  if (p11 > 0)
    out <- out + p11 * log(p11/p1./p.1)
  out
}

composite.xvalid <- function(keys, 
                             train, 
                             test, 
                             start.t=start.t, 
                             end.t=end.t,  
                             use.smoothing=TRUE, 
                             use.laplace=TRUE,
                             use.stationary=TRUE
) {
  
  if (FALSE) {
    "
      yy & y would be seen in pair in this fuction.
      yy stands for negative case 
      y stands for positive case
      "
  }
  
  
  ## Data manipulation
  all.ids <- ids
  all.patient.data <- complete.patient.data
  all.event.ids <- event.ids
  
  train.ids <- all.ids[train]
  event.ids.train <- intersect(all.event.ids, all.ids[train])
  
  if (!use.stationary) {
    ## Build Model - thresholds
    
    thresholds <- array(NA, dim = c(day, length(keys)))
    for (k in 1:length(keys)) {
      key <- keys[k]
      
      yy <- c()
      for (i in 1:length(train.ids)) {
        ID <- train.ids[i]
        if (!(ID %in% event.ids.train)) {
          m <- (1:length(all.ids))[all.ids == ID]
          patient.data <- all.patient.data[[m]]
          yy <- cbind(yy, patient.data[, key])
        }
      }
      
      y <- c()
      for (i in 1:length(event.ids.train)) {
        ID <- event.ids.train[i]
        m <- (1:length(all.ids))[all.ids == ID]
        patient.data <- all.patient.data[[m]]
        y <- cbind(y, patient.data[, key])
      }
      
      for (t in start.t:end.t + offset.t) {
        if (sum(!is.na(y[t, ])) > 1 & sum(!is.na(yy[t, ])) > 1) {
          min.val <- min(y[t, ], yy[t, ], na.rm = T)
          max.val <- max(y[t, ], yy[t, ], na.rm = T)
          
          vals <- seq(from = min.val, to = max.val, length.out = 100)
          shannon <- array(NA, length(vals))
          for (iiii in 1:length(vals)) {
            thres <- vals[iiii]
            x <- as.numeric(c(y[t, ], yy[t, ]) > thres)
            z <- c(array(1, ncol(y)), array(0, ncol(yy)))
            I <- !is.na(x)
            x <- x[I]
            z <- z[I]
            shannon[iiii] <- mutual.information(x, z)
          }
          
          best.iiii <- (1:length(shannon))[shannon == max(shannon)][1]
          
          thres <- vals[best.iiii]
          p.y.over <- sum(y[t, ] > thres, na.rm = T)/sum(!is.na(y[t, ]))
          p.yy.over <- sum(yy[t, ] > thres, na.rm = T)/sum(!is.na(yy[t, ]))
          
          thresholds[t, k] <- thres
        }
        
      }
    }
    
    
    thresholds.high <- array(NA, dim = c(day, length(keys)))
    thresholds.low <- array(NA, dim = c(day, length(keys)))
    for (k in 1:length(keys)) {
      thresholds.high[, k] <- quantile(thresholds[, k], 3/4, na.rm = T)
      thresholds.low[, k] <- quantile(thresholds[, k], 1/4, na.rm = T)
    }
    
    
    ## Build Model - odds ratio
    p.y.high <- array(NA, dim = c(day, length(keys)))
    p.y.low <- array(NA, dim = c(day, length(keys)))
    p.yy.high <- array(NA, dim = c(day, length(keys)))
    p.yy.low <- array(NA, dim = c(day, length(keys)))
    for (k in 1:length(keys)) {
      key <- keys[k]
      
      yy <- c()
      for (i in 1:length(train.ids)) {
        ID <- train.ids[i]
        if (!(ID %in% event.ids.train)) {
          m <- (1:length(all.ids))[all.ids == ID]
          patient.data <- all.patient.data[[m]]
          yy <- cbind(yy, patient.data[, key])
        }
      }
      
      y <- c()
      for (i in 1:length(event.ids.train)) {
        ID <- event.ids.train[i]
        m <- (1:length(all.ids))[all.ids == ID]
        patient.data <- all.patient.data[[m]]
        y <- cbind(y, patient.data[, key])
      }
      
      for (t in start.t:end.t + offset.t) {
        if (!is.na(thresholds.high[t, k]) & sum(!is.na(y[t, ])) > 1 & sum(!is.na(yy[t, ])) > 1) {
          thres <- thresholds.high[t, k]
          p.y.high[t, k] <- sum(y[t, ] > thres, na.rm = T)/sum(!is.na(y[t, ]))
          p.yy.high[t, k] <- sum(yy[t, ] > thres, na.rm = T)/sum(!is.na(yy[t, ]))
        }
        if (!is.na(thresholds.low[t, k]) & sum(!is.na(y[t, ])) > 1 & sum(!is.na(yy[t, ])) > 1) {
          thres <- thresholds.low[t, k]
          p.y.low[t, k] <- sum(y[t, ] < thres, na.rm = T)/sum(!is.na(y[t, ]))
          p.yy.low[t, k] <- sum(yy[t, ] < thres, na.rm = T)/sum(!is.na(yy[t, ]))
        }
      }
    }
    
    
    odds.ratio.high <- array(NA, dim = c(day, length(keys)))
    odds.ratio.medium <- array(NA, dim = c(day, length(keys)))
    odds.ratio.low <- array(NA, dim = c(day, length(keys)))
    for (k in 1:length(keys)) {
      
      if (use.smoothing) {
        x <- start.t:end.t + offset.t
        y <- p.y.high[start.t:end.t + offset.t, k]
        I <- !is.na(y)
        if (sum(I) > 4) {
          model <- smooth.spline(x[I], y[I], all.knots = T, df = 4)
          p.y.high[start.t:end.t + offset.t, k] <- predict(model, start.t:end.t + offset.t)$y
          p.y.high[start.t:end.t + offset.t, k][p.y.high[start.t:end.t + offset.t, k] < 0] <- 0
        } else {
          p.y.high[start.t:end.t + offset.t, k] <- 0
        }
        
        x <- start.t:end.t + offset.t
        y <- p.yy.high[start.t:end.t + offset.t, k]
        I <- !is.na(y)
        if (sum(I) > 4) {
          model <- smooth.spline(x[I], y[I], all.knots = T, df = 4)
          p.yy.high[start.t:end.t + offset.t, k] <- predict(model, start.t:end.t + offset.t)$y
          p.yy.high[start.t:end.t + offset.t, k][p.yy.high[start.t:end.t + offset.t, k] < 0] <- 0
        } else {
          p.yy.high[start.t:end.t + offset.t, k] <- 0
        }
        
        x <- start.t:end.t + offset.t
        y <- p.y.low[start.t:end.t + offset.t, k]
        I <- !is.na(y)
        if (sum(I) > 4) {
          model <- smooth.spline(x[I], y[I], all.knots = T, df = 4)
          p.y.low[start.t:end.t + offset.t, k] <- predict(model, start.t:end.t + offset.t)$y
          p.y.low[start.t:end.t + offset.t, k][p.y.low[start.t:end.t + offset.t, k] < 0] <- 0
        } else {
          p.y.low[start.t:end.t + offset.t, k] <- 0
        }
        
        x <- start.t:end.t + offset.t
        y <- p.yy.low[start.t:end.t + offset.t, k]
        I <- !is.na(y)
        if (sum(I) > 4) {
          model <- smooth.spline(x[I], y[I], all.knots = T, df = 4)
          p.yy.low[start.t:end.t + offset.t, k] <- predict(model, start.t:end.t + offset.t)$y
          p.yy.low[start.t:end.t + offset.t, k][p.yy.low[start.t:end.t + offset.t, k] < 0] <- 0
        } else {
          p.yy.low[start.t:end.t + offset.t, k] <- 0
        }
      }
      
      if (use.laplace) {
        odds.ratio.high[, k] <- (p.y.high[, k] + 0.1)/(p.yy.high[, k] + 0.1)
        odds.ratio.low[, k] <- (p.y.low[, k] + 0.1)/(p.yy.low[, k] + 0.1)
        
        y.high.and.low <- p.y.high[, k] + p.y.low[, k]
        y.high.and.low[y.high.and.low > 1] <- 1
        
        yy.high.and.low <- p.yy.high[, k] + p.yy.low[, k]
        yy.high.and.low[yy.high.and.low > 1] <- 1
        
        odds.ratio.medium[, k] <- (1 - y.high.and.low + 0.1)/(1 - yy.high.and.low + 0.1)
      } else {
        odds.ratio.high[, k] <- (p.y.high[, k] + 0)/(p.yy.high[, k] + 0)
        odds.ratio.low[, k] <- (p.y.low[, k] + 0)/(p.yy.low[, k] + 0)
        
        odds.ratio.medium[, k] <- (1 - p.y.high[, k] - p.y.low[, k] + 0)/(1 - p.yy.high[, k] - p.yy.low[, k] + 0)
      }
      
      
      odds.ratio.high[start.t:end.t + offset.t, ][is.na(odds.ratio.high[start.t:end.t + offset.t, ])] <- 1
      odds.ratio.low[start.t:end.t + offset.t, ][is.na(odds.ratio.low[start.t:end.t + offset.t, ])] <- 1
      odds.ratio.medium[start.t:end.t + offset.t, ][is.na(odds.ratio.medium[start.t:end.t + offset.t, ])] <- 1
      
    }
    
    
  }
  
  ## Test Model
  idx.test <- test
  
  out.odds <- array(NA, dim = c(day, length(idx.test)))
  
  if (!use.stationary) {
    for (i in 1:length(idx.test)) {
      
      idx <- idx.test[i]
      ID <- all.ids[idx]
      patient.data <- all.patient.data[[idx]]
      
      real.start.t <- start.t
      real.end.t <- end.t
      
      odds <- array(NA, day) 
      if (sum(!is.na(patient.data)) > 0) {
        
        for (t in real.start.t:real.end.t) {
          
          if(sum(!is.na(patient.data[t + offset.t, ])) > 0){
            odds[t + offset.t] <- 0   
            for (k in 1:length(keys)) {
              key <- keys[k]
              val <- patient.data[t + offset.t, key]
              if (!is.na(val) & !is.na(thresholds.high[t + offset.t, k])) {
                if (val > thresholds.high[t + offset.t, k]) {
                  odds[t + offset.t] <- odds[t + offset.t] + log(odds.ratio.high[t + offset.t, k])
                }
              }
              if (!is.na(val) & !is.na(thresholds.low[t + offset.t, k])) {
                if (val < thresholds.low[t + offset.t, k]) {
                  odds[t + offset.t] <- odds[t + offset.t] + log(odds.ratio.low[t + offset.t, k])
                }
              }
              if (!is.na(val) & !is.na(thresholds.low[t + offset.t, k]) & !is.na(thresholds.high[t + offset.t, k])) {
                if (val >= thresholds.low[t + offset.t, k] & val <= thresholds.high[t + offset.t, k]) {
                  odds[t + offset.t] <- odds[t + offset.t] + log(odds.ratio.medium[t + offset.t, k])
                }
              }
            }
          }
          
        }
        
        out.odds[, i] <- odds
        
      }
      
    }
  }
  
  ## Turn on use.stationary mode
  if (use.stationary) {
    
    for (t in start.t:end.t) {
      
      train.data <- subset(df, ID %in% all.ids[train])
      
      model.nb <- naiveBayes(x=train.data[, keys_stationary],   ####改c(6 : 7)
                             y=train.data$event, 
                             laplace=10)
      
      
      for (i in 1:length(idx.test)) {
        
        idx <- idx.test[i]
        patient.data <- df[idx, ]
        prob.nb <- predict(model.nb, patient.data[, keys_stationary], type = c("raw"),) 
        
        out.odds[t + offset.t, i] <- sum(c(0, log( (prob.nb[2] + 0.01) / (prob.nb[1] + 0.01) )), na.rm=T)
        
      }
      
    }
    
  }
  
  ## Output
  out <- list(out.odds)
  
  out
  
}


pre.window.size <- 2
offset.t <- 15
start.t <- 0
end.t <- 10
day <- end.t + offset.t
setwd('E:/work/project/ITP/data/result/mock_up_data')
data.root <- './'

encoded.name <- paste0("encoded.csv")

keys.name <- "keys.csv"
keys_stationary.name <- "keys_stationary.csv"

keys <- read.csv(paste(data.root, keys.name, sep = ""))$keys
keys_stationary <- read.csv(paste0(data.root, keys_stationary.name))$keys_stationary
encoded.data <- read.csv(paste(data.root, encoded.name, sep = ""))

result.root <- paste0(data.root, 'result/')
if(!dir.exists(result.root)) {
  dir.create(result.root)
}

daGOAT.root <- paste0(result.root, 'daGOAT_encoded/')
if(!dir.exists(daGOAT.root)) {
  dir.create(daGOAT.root)
}


daGOAT.CV.root <- paste0(daGOAT.root, "CV_odds_raw/")
if(!dir.exists(daGOAT.CV.root)) {
  dir.create(daGOAT.CV.root)
}

daGOAT.HO.root <- paste0(daGOAT.root, "HO_odds_raw/")
if(!dir.exists(daGOAT.HO.root)) {
  dir.create(daGOAT.HO.root)
}

# Load and wrangle data.
df <- encoded.data  ####

ids <- df$ID

df$event <- df$response 
df$onset.day <- df$response_time 
df$event[df$onset.day > 11] <- 0

df[df$event==0, "onset.day"] <- Inf

#odds###############################################################################
complete.patient.data <- list()
for (i in 1:length(ids)) {
  
  ID <- ids[i]
  file.name <- paste(data.root, "patients/P_", ID, ".csv", sep = "")
  # file.name <- paste(data.root, "patients/P_", ID, ".csv", sep = "")
  patient.data <- read.csv(file.name, check.names = FALSE)
  patient.data <- patient.data[1:day, keys]
  
  # time-limited sample-and-hold
  for (w in 1:3) {
    hasValue <- list()
    for (t in (offset.t - 2):day) {
      hasValue[[t]] <- !is.na(patient.data[t, ])
    }
    
    for (t in day:(offset.t - 2)) {
      patient.data[t, !hasValue[[t]]] <- patient.data[t - 1, !hasValue[[t]]]
    }
  }
  
  
  
  complete.patient.data[[i]] <- patient.data
  
}

event.ids <- df$ID[df$event == 1]
nonevent.ids <- df$ID[df$event == 0]

event.idx <- na.omit(match(event.ids, ids))
nonevent.idx <- setdiff(1:length(ids), event.idx)

test.idx <- (1:length(ids))[df$fold == 'Holdout2']
train.event.idx <- setdiff(event.idx, test.idx)
train.nonevent.idx <- setdiff(nonevent.idx, test.idx)
train.idx <- c(train.event.idx, train.nonevent.idx)
##CV#########################################
out_root <- daGOAT.CV.root

##Stationary
out <- composite.xvalid(keys = keys,
                        train = train.idx,
                        test = train.idx,
                        start.t = start.t,
                        end.t = end.t,
                        use.smoothing = TRUE,
                        use.laplace = TRUE,
                        use.stationary = TRUE)####

colnames(out[[1]]) <- ids[train.idx]
write.csv(out[[1]], paste(out_root,  'CV_Stationary.csv', sep = ""))

##Dynamic
out <- composite.xvalid(keys = keys,
                        train = train.idx,
                        test = train.idx,
                        start.t = start.t,
                        end.t = end.t,
                        use.smoothing = TRUE,
                        use.laplace = TRUE,
                        use.stationary = FALSE) ###

colnames(out[[1]]) <- ids[train.idx]
write.csv(out[[1]], paste(out_root, 'CV_Dynamic.csv', sep = ""))

##Holdout Validation########################
out_root <- daGOAT.HO.root
##Stationary
out <- composite.xvalid(keys = keys,
                        train = train.idx,
                        test = test.idx,
                        start.t = start.t,
                        end.t = end.t,
                        use.smoothing = TRUE,
                        use.laplace = TRUE,
                        use.stationary = TRUE) ####


colnames(out[[1]]) <- ids[test.idx]
write.csv(out[[1]], paste(out_root, 'HO_Stationary.csv', sep = ""))

##Dynamic
out <- composite.xvalid(keys = keys,  
                        train = train.idx,
                        test = test.idx,
                        start.t = start.t,
                        end.t = end.t,
                        use.smoothing = TRUE,
                        use.laplace = TRUE,
                        use.stationary = FALSE) ####


colnames(out[[1]]) <- ids[test.idx]
write.csv(out[[1]], paste(out_root, 'HO_Dynamic.csv', sep = ""))

#add odds##########################################################

add_elements <- function(x, y) {
  ifelse(is.na(x) & is.na(y), NA, ifelse(is.na(x), y, ifelse(is.na(y), x, x + y)))
}
##HO############################################################

stationary.odds <- read.csv(paste(daGOAT.HO.root, 'HO_Stationary.csv', sep=''), check.names = FALSE)
stationary.odds <- stationary.odds[,-1]
dynamic.odds <- read.csv(paste(daGOAT.HO.root, 'HO_Dynamic.csv', sep=''), check.names = FALSE)
dynamic.odds <- dynamic.odds[,-1] 

dynamic.odds.cum <- dynamic.odds
dynamic.odds.cum[,] <- NA

for (j in 1:ncol(dynamic.odds)) {
  for (t in start.t:end.t) {
    dynamic.odds.cum[t + offset.t, j] <- sum(dynamic.odds[(-min(pre.window.size, (t + offset.t)) : 0) + t + offset.t, j],
                                             na.rm = T)
  }
}

if(sum(!(colnames(stationary.odds) == colnames(dynamic.odds))) != 0){
  stop("Error!")
}

eva.odds <- as.data.frame(mapply(add_elements, stationary.odds, dynamic.odds.cum, SIMPLIFY = FALSE))
colnames(eva.odds) <- colnames(dynamic.odds.cum)

out_root <- paste(daGOAT.root, 'HO_odds/', sep='')
if(!dir.exists(out_root)) {
  dir.create(out_root)
}
write.csv(eva.odds, paste(out_root, 'HO_Pre', pre.window.size, '_Odds.csv', sep=""))

##CV############################################################
stationary.odds <- read.csv(paste(daGOAT.CV.root, 'CV_Stationary.csv', sep=''), check.names = FALSE)
stationary.odds <- stationary.odds[,-1]
dynamic.odds <- read.csv(paste(daGOAT.CV.root, 'CV_Dynamic.csv', sep=''), check.names = FALSE)
dynamic.odds <- dynamic.odds[,-1] 

dynamic.odds.cum <- dynamic.odds
dynamic.odds.cum[,] <- NA

for (j in 1:ncol(dynamic.odds)) {
  for (t in start.t:end.t) {
    dynamic.odds.cum[t + offset.t, j] <- sum(dynamic.odds[(-min(pre.window.size, (t + offset.t)) : 0) + t + offset.t, j],
                                             na.rm = T)
  }
}

eva.odds <- as.data.frame(mapply(add_elements, stationary.odds, dynamic.odds.cum, SIMPLIFY = FALSE))
colnames(eva.odds) <- colnames(dynamic.odds.cum)

out_root <- paste(daGOAT.root, 'CV_odds/', sep='')
if(!dir.exists(out_root)) {
  dir.create(out_root)
}
write.csv(eva.odds, paste(out_root, 'CV_Pre', pre.window.size, '_Odds.csv', sep=""))
#class#############################################################################

encoded.data[encoded.data$fold == 'Holdout2', 'fold'] <- 9

df.cv <- read.csv(paste0(daGOAT.root, "CV_odds/CV_Pre", pre.window.size, "_Odds.csv"), check.names = FALSE)
df.cv <- df.cv[, -1]
rownames(df.cv) <- paste("day", seq(-14, end.t), sep = "_")
df.cv <- as.data.frame(t(df.cv))
df.cv$ID <- rownames(df.cv)
df.cv <- df.cv[, c("ID", paste("day", seq(-14, end.t), sep = "_"))]

df.ho <- read.csv(paste0(daGOAT.root, "HO_odds/HO_Pre", pre.window.size, "_Odds.csv"), check.names = FALSE)
df.ho <- df.ho[, -1]
rownames(df.ho) <- paste("day", seq(-14, end.t), sep = "_")
df.ho <- as.data.frame(t(df.ho))
df.ho$ID <- rownames(df.ho)
df.ho <- df.ho[, c("ID", paste("day", seq(-14, end.t), sep = "_"))]


encoded.data$binary_indicator_early_platelet_count_rise <- NA
encoded.data$highest_platelet_count_by_day3 <- NA
for(k in 1 : nrow(encoded.data)){
  
  ID <- encoded.data$ID[k]
  patient_data <- read.csv(paste0("./patients/P_", ID, ".csv") )
  
  p_plt <- patient_data[1 : 3 + offset.t, "CBC_006"]
  encoded.data$highest_platelet_count_by_day3[k] <- max(c(encoded.data$CBC_006[k], p_plt), na.rm = TRUE) * 1.0
  
  encoded.data$binary_indicator_early_platelet_count_rise[k] <- as.numeric(encoded.data$highest_platelet_count_by_day3[k] >= 30 
                                                                           & encoded.data$highest_platelet_count_by_day3[k] >= 2 * encoded.data$CBC_006[k])
  
}

time.colname <- "response_time" 
status.colname <- "response"

dt_training_set <- merge(df.cv[, c('ID', paste0('day_', start.t : end.t))], 
                         encoded.data[, c('ID', 'fold',
                                          "binary_indicator_early_platelet_count_rise", "highest_platelet_count_by_day3",
                                          status.colname, time.colname)], by = 'ID')
dt_training_set <- dt_training_set[order(dt_training_set$ID), ] 


X <- model.matrix(~ day_3 + binary_indicator_early_platelet_count_rise + highest_platelet_count_by_day3 - 1, data = dt_training_set)

surv_label <- dt_training_set$response_time
surv_label[dt_training_set$response == 0] <- -surv_label[dt_training_set$response == 0]
dtrain <- xgb.DMatrix(X, label = surv_label)

params <- list(
  objective    = "survival:cox",
  eval_metric  = "cox-nloglik",
  eta          = 0.01,
  max_depth    = 2,
  subsample    = 0.5,
  colsample_bytree = 0.5
)

set.seed(123)
xgb_model <- xgb.train(
  params = params,
  data = dtrain,
  nrounds = 500,
  verbose = 0
)

dt_training_set$score <- predict(xgb_model, newdata = dtrain)

cut.off <- quantile(dt_training_set$score, c(0.30, 0.90))
dt_training_set$class <- "Slow"
dt_training_set[dt_training_set$score > cut.off[1], ]$class <- "Intermediate"
dt_training_set[dt_training_set$score > cut.off[2], ]$class <- "Fast"

dt_training_set$class <- factor(dt_training_set$class, levels = c("Slow", "Intermediate", "Fast"))
table(dt_training_set$class)

#############Training set###########################################################
ggsurvplot(survfit(Surv(response_time, response) ~ class, 
                   dt_training_set), 
           data = dt_training_set, 
           pval = FALSE, pval.coord = c(20, 1), 
           title = paste0("Training cohort"),
           ylab = "Cumulative incidence of response (× 100%)", xlab = "Days after admission",
           risk.table = TRUE, fun = "event", xlim = c(0, 30), break.time.by = 5, ylim = c(0, 1),
           censor =FALSE, palette = c("red", "cyan", "blue"),
           conf.int = FALSE,    cumcensor = FALSE)

summary(coxph(Surv(response_time, response) ~ score, 
              data = dt_training_set))

#############Training set early platelet-count increasers###########################################################
dt_training_set_early <- dt_training_set[dt_training_set$binary_indicator_early_platelet_count_rise == 1, ]

ggsurvplot(survfit(Surv(response_time, response) ~ class, 
                   dt_training_set_early), 
           data = dt_training_set_early, 
           pval = FALSE, pval.coord = c(20, 1), 
           title = paste0("Training cohort \nearly (day-3) platelet-count increasers"),
           ylab = "Cumulative incidence of response (× 100%)", xlab = "Days after admission",
           risk.table = TRUE, fun = "event", xlim = c(0, 30), break.time.by = 5, ylim = c(0, 1),
           censor =FALSE, palette = c('red', "cyan", "blue"),
           conf.int = FALSE,    cumcensor = FALSE)



#############Training set non-early platelet-count increasers###########################################################
dt_training_set_non_early <- dt_training_set[dt_training_set$binary_indicator_early_platelet_count_rise == 0, ]

dt_training_set_non_early$class <- as.character(dt_training_set_non_early$class)
dt_training_set_non_early[dt_training_set_non_early$class != "Slow", ]$class <- "Intermediate-or-above"
dt_training_set_non_early$class <- factor(dt_training_set_non_early$class,
                                          levels = c("Slow", "Intermediate-or-above"))


ggsurvplot(survfit(Surv(response_time, response) ~ class, 
                   dt_training_set_non_early), 
           data = dt_training_set_non_early, 
           pval = FALSE, pval.coord = c(20, 1), 
           title = paste0("Training cohort \nnon-early platelet-count increasers"),
           ylab = "Cumulative incidence of response (× 100%)", xlab = "Days after admission",
           risk.table = TRUE, fun = "event", xlim = c(0, 30), break.time.by = 5, ylim = c(0, 1),
           censor =FALSE, palette = c("red", "cyan", "blue"),
           conf.int = FALSE,    cumcensor = FALSE)


###validation#########################################################################
dt_validation_set <- merge(df.ho[, c('ID', paste0('day_', start.t : end.t))], 
                           encoded.data[, c('ID', 'fold',
                                            "binary_indicator_early_platelet_count_rise", "highest_platelet_count_by_day3",
                                            status.colname, time.colname)], by = 'ID', all.x = TRUE)


X <- model.matrix(~ day_3 + binary_indicator_early_platelet_count_rise + highest_platelet_count_by_day3 - 1, data = dt_validation_set)
dt_validation_set$score <- predict(xgb_model, newdata = X)

dt_validation_set$class <- "Slow"
dt_validation_set[dt_validation_set$score > cut.off[1], ]$class <- "Intermediate"
dt_validation_set[dt_validation_set$score > cut.off[2], ]$class <- "Fast"
dt_validation_set$class <- factor(dt_validation_set$class, levels = c("Slow", "Intermediate", "Fast"))
table(dt_validation_set$class)

#############Validation set########################################################


ggsurvplot(survfit(Surv(response_time, response) ~ class, 
                   dt_validation_set), 
           data = dt_validation_set, 
           pval = FALSE, pval.coord = c(20, 1), 
           title = paste0("Validation cohort"), 
           ylab = "Cumulative incidence of response (× 100%)", xlab = "Days after admission",
           risk.table = TRUE, fun = "event", xlim = c(0, 30), break.time.by = 5, ylim = c(0, 1),
           censor =FALSE, palette = c("red", "cyan", "blue"),
           conf.int = FALSE,    cumcensor = FALSE)

summary(coxph(Surv(response_time, response) ~  score, 
              data = dt_validation_set))

#############Validation set early (day-3) platelet-count increasers###########################################################

dt_validation_set_early <- dt_validation_set[dt_validation_set$binary_indicator_early_platelet_count_rise == 1, ]

ggsurvplot(survfit(Surv(response_time, response) ~ class, 
                   dt_validation_set_early), 
           data = dt_validation_set_early, 
           pval = FALSE, pval.coord = c(20, 1), 
           title = paste0("Validation cohort \nearly (day-3) platelet-count increasers"),
           ylab = "Cumulative incidence of response (× 100%)", xlab = "Days after admission",
           risk.table = TRUE, fun = "event", xlim = c(0, 30), break.time.by = 5, ylim = c(0, 1),
           censor =FALSE, palette = c('red', "cyan", "blue"),
           conf.int = FALSE,    cumcensor = FALSE)



#############Validation set non-early platelet-count increasers###########################################################
dt_validation_set_non_early <- dt_validation_set[dt_validation_set$binary_indicator_early_platelet_count_rise == 0, ]

dt_validation_set_non_early$class <- as.character(dt_validation_set_non_early$class)
dt_validation_set_non_early[dt_validation_set_non_early$class != "Slow", ]$class <- "Intermediate-or-above"
dt_validation_set_non_early$class <- factor(dt_validation_set_non_early$class,
                                            levels = c("Slow", "Intermediate-or-above"))

ggsurvplot(survfit(Surv(response_time, response) ~ class, 
                   dt_validation_set_non_early), 
           data = dt_validation_set_non_early, 
           pval = FALSE, pval.coord = c(20, 1), 
           title = paste0("Validation cohort \nnon-early platelet-count increasers"),
           ylab = "Cumulative incidence of response (× 100%)", xlab = "Days after admission",
           risk.table = TRUE, fun = "event", xlim = c(0, 30), break.time.by = 5, ylim = c(0, 1),
           censor =FALSE, palette = c("red", "cyan", "blue"),
           conf.int = FALSE,    cumcensor = FALSE)


