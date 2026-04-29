#################################
# Plot cumulative hazard function

#' @rdname estCumHaz
#' @param x Estimated cumulative hazard function \eqn{\Lambda}(t|x) (class "discSurvEstCumHaz").
#' @param ... Further arguments passed to \code{\link{plot}}.
# #' @author Thomas Welchowski
#' @seealso \code{\link{estCumHaz}}
#' @keywords internal
#' @method plot discSurvEstCumHaz
#' @examples
#' # Example unemployment data
#' library(Ecdat)
#' data(UnempDur)
#' 
#' # Select subsample
#' subUnempDur <- UnempDur [1:100, ]
#' 
#' # Convert to long format
#' UnempLong <- dataLong(dataShort = subUnempDur, timeColumn = "spell", eventColumn = "censor1")
#' head(UnempLong)
#' 
#' # Estimate binomial model with logit link
#' Fit <- glm(formula = y ~ timeInt + age + logwage, data = UnempLong, family = binomial())
#' 
#' # Estimate discrete survival function given age, logwage of first person
#' Tmax   <- max(subUnempDur$spell)
#' UnempEval <- dataLong(dataShort = UnempDur[1,], timeColumn = "spell", eventColumn = "censor1", 
#' aggTimeFormat = TRUE, lastTheoInt = Tmax)
#' hazard <- predict(Fit, newdata = UnempEval, type = "response")
#' estCumHaz1 <- estCumHaz(hazard)
#' plot(estCumHaz1)
#'
#'
#'@export
plot.discSurvEstCumHaz <- function(x, ...){
  # plot(0:(length(x) - 1), x, type = "s", 
  #      ylab = "Estimated cumulative hazard", xlab = "Time", las = 1, ...)
  plot(1:length(x), x, type = "s", 
       ylab = "Estimated cumulative hazard", xlab = "Time", las = 1, ...)
}

##################################
# Plot function cIndex
# Plots available time-dependent tpr, fpr and auc curves

#' @rdname cIndex
#' @param x Estimated discrete survival concordance index (class "discSurv_cIndex"). 
#' This is the output of function \code{\link{cIndex}}.
# #' @param ... Further arguments passed to \code{\link{plot}}.
# #' @author Thomas Welchowski
#' @seealso \code{\link{cIndex}}
#' @keywords internal
#' @method plot discSurv_cIndex
#' @export
plot.discSurv_cIndex <- function(x, selectPlot=c("tpr", "fpr", "auc", 
                                                 "margProb", "margSurv"), ...){
  
  saveDat <- attr(x, "addMeasures")
  if( any(selectPlot %in% "tpr") ){
    
    availInd <- which(sapply(1:length(saveDat$tprAllTime), 
                       function(u) !isNA(saveDat$tprAllTime[[u]]$Output)))
    
    for( j in availInd ){
      
      plot(saveDat$tprAllTime[[j]], ...)
      
    }

  }
  
  if( any(selectPlot %in% "fpr") ){

    availInd <- which(sapply(1:length(saveDat$fprAllTime), 
                       function(u) !isNA(saveDat$fprAllTime[[u]]$Output)))
    
    for( j in availInd ){
      
      plot(saveDat$fprAllTime[[j]], ...)
      
    }
    
  }
  
  if( any(selectPlot %in% "auc") ){

    availInd <- which(sapply(1:length(saveDat$aucAllTime), 
                       function(u) !isNA(saveDat$aucAllTime[[u]]$Output)))
    
    for( j in availInd ){
      
      plot(saveDat$aucAllTime[[j]], ...)
      
    }
  }
  
  if( any(selectPlot %in% "margProb") ){
    plot(saveDat$MargProb, ...)
    
  }
  
  if( any(selectPlot %in% "margSurv") ){
    plot(saveDat$MargSurv, ...)
  }

}



###################################
#' Plot Survival Function 
#'
#' @rdname estSurv
#' @param x Estimated discrete survival function S(T>t|x) (class "discSurvEstSurv").
#' @param ... Further arguments passed to \code{\link{plot}}.
# #' @author Moritz Berger \email{moritz.berger@@zi-mannheim.de}
#' @seealso \code{\link{estSurv}}
#' @keywords internal
#' @method plot discSurvEstSurv
#' @examples
#' # Example unemployment data
#' library(Ecdat)
#' data(UnempDur)
#' 
#' # Select subsample
#' subUnempDur <- UnempDur [1:100, ]
#' 
#' # Convert to long format
#' UnempLong <- dataLong(dataShort = subUnempDur, timeColumn = "spell", eventColumn = "censor1")
#' head(UnempLong)
#' 
#' # Estimate binomial model with logit link
#' Fit <- glm(formula = y ~ timeInt + age + logwage, data = UnempLong, family = binomial())
#' 
#' # Estimate discrete survival function given age, logwage of first person
#' Tmax   <- max(subUnempDur$spell)
#' UnempEval <- dataLong(dataShort = UnempDur[1,], timeColumn = "spell", eventColumn = "censor1", 
#' aggTimeFormat = TRUE, lastTheoInt = Tmax)
#' hazard <- predict(Fit, newdata = UnempEval, type = "response")
#' estSurv1 <- estSurv(hazard)
#' plot(estSurv1)
#'
#'
#'@export
plot.discSurvEstSurv <- function(x, ...){
  plot(1:length(x), x, type = "s", 
       ylab = "Estimated survival probability", xlab = "Time", las = 1, ...)
}

###############################################
#' Plot Cumulative Incidence Function
#'
#' @rdname estCumInc
#' @param x estimated cumulative incidence function P(T <= t, event=k | x) 
#' based on estimated hazards of a discrete competing risks model or 
#' a discrete subdistribution hazard model (class "discSurvEstCumInc").
#' @param ... Further arguments passed to \code{\link{plot}}.
# #' @author Moritz Berger \email{moritz.berger@@zi-mannheim.de}
#' @seealso \code{\link{estSurv}}, \code{\link{estCumInc}}, \code{\link{estCompRisksGEE}}
#' @keywords internal
#' @method plot discSurvEstCumInc
#' @examples
#' 
#' # Example with unemployment data
#' library(Ecdat)
#' data(UnempDur)
#' 
#' # Select subsample
#' SubUnempDur <- UnempDur [1:100, ]
#' 
#' ################################
#' # Competing risks model 
#' 
#' # Estimate GEE models for all events
#' estGEE <- estCompRisksGEE(dataShort = SubUnempDur, dataTransform = "dataLongCompRisks", 
#' corstr = "independence", formulaVariable =~ timeInt + age + ui + logwage * ui, 
#' eventColumns = c("censor1", "censor2", "censor3", "censor4"), timeColumn = "spell")
#' 
#' # Estimate hazards of all events given the covariates of third person
#' SubUnempDurLong <- dataLongCompRisks(dataShort = SubUnempDur, 
#' eventColumns = c("censor1", "censor2", "censor3", "censor4"), timeColumn = "spell") 
#' preds <- predict(estGEE, subset(SubUnempDurLong, obj == 3))
#' estCumInc1 <- estCumInc(preds, eventFocus = 3)
#' plot(estCumInc1)
#' 
#' ###############################
#' # Subdistribution hazards model
#' 
#' # Convert to long format
#' SubUnempDurLong <- dataLongSubDist(dataShort = SubUnempDur, timeColumn = "spell", 
#' eventColumns = c("censor1", "censor2", "censor3", "censor4"), eventFocus = "censor1")
#' 
#' # Estimate continuation ratio model with logit link
#' glmFit <- glm(formula = y ~ timeInt + age + ui + logwage * ui, data = SubUnempDurLong, 
#' family = binomial(), weights = SubUnempDurLong$subDistWeights)
#' 
#' # Estimated subdistribution hazard given the covariates of the third person
#' preds <- predict(glmFit, type = "response", newdata = subset(SubUnempDurLong, obj == 3))
#' cumInc1 <- estCumInc(preds)
#' plot(cumInc1)
#' 
#'@export
plot.discSurvEstCumInc <- function(x, ...){
  plot(1:length(x), x, type = "s", 
       ylab = "Estimated cumulative incidence", xlab = "Time", las = 1, ...)
}

##################################
# Calibration plot

#' Calibration Plot
#' 
#' Generates a plot to assess calibration of discrete survival models visually.
#' Estimated hazard rates are grouped based on empirical quantiles and compared to
#' observed hazard rates. For a well calibrated model the weighted mean of observed events should match 
#' the weighted mean of observed hazards.
#' 
#' @param estHazards Estimated hazards for all observations of data set 
#' in longe format (class "numeric"). In case of cause-specific competings risks each
#' column corresponds to the estimated hazards for one cause (class c("matrix" "array")).
#' @param testDataLong Test data in long format to asses calibration (class "data.frame").
#' @param nGroups Number of groups for partitioning of estimated hazards 
#' (class "character" or class "numeric"). Default value "auto" uses a heuristic 
#' to determine the number of groups.
#' @param weights Optional weights for each observation 
#' in long format (class "integer"). Default value corresponds to equal weights 
#' of one for each observation.
#' @param laplaceSmoothPrior Specifies the prior assumption to apply additive Laplace
#' smoothing or estimated hazards (class "numeric). It assumes a prior
#' Bernoulli distribution with probability 1/2 to smooth estimated hazards
#' in argument \emph{estHazards} and observed events \emph{obsEvents}. 
#' The smoothed hazard rates are between estimated and theoretical values. 
#' Default value of zero corresponds to no smoothing. 
#' Higher values give more weight to the prior distribution.
#' @param ... Specification of further arguments passed to function \code{\link[base]{plot}}.
#' @author Thomas Welchowski and Moritz Berger
#' @details The calibration plot can be calculated for training or test data. 
#' The number of groups of the compared hazard rates are determined by 
#' the heuristic Sturges rule, modified to include skewness,
#' based on theory of information coding.
#' @note The calibration plot assumes that the data was preprocessed to long data format.
#' In case of subdistribution models the mean is weighted by the supplied weights.
#' In case of cause-specific competing risks each event is plotted separately.
#' @seealso \code{\link{dataLong}}, \code{\link{dataLongSubDist}}, 
#' \code{\link{estReg}}, \code{\link{estRegSubDist}}
#' @references 
#' \insertRef{bergerAssessing}{discSurv} \cr\cr
#' \insertRef{calPlotHeuristic}{discSurv}
#' @keywords discrete survival
#' @examples
#' 
#' ###################################
#' # Data preprocessing
#' 
#' # Example with unemployment data
#' library(Ecdat)
#' data(UnempDur)
#' 
#' # Select subsample
#' SubUnempDurTrain <- UnempDur[1:250, ]
#' SubUnempDurTest <- UnempDur[251:500, ]
#' 
#' # Transformation to long format
#' SubUnempDurTest_Long_TimeFactor <- dataLong(
#'  dataShort=SubUnempDurTest, timeColumn="spell", 
#'  eventColumn="censor1", timeAsFactor=TRUE)
#' SubUnempDurTest_LongSubDist <- dataLongSubDist(
#'  dataShort=SubUnempDurTest, timeColumn="spell", 
#'  eventColumns=c("censor1", "censor4"), eventFocus="censor1",
#'  timeAsFactor=TRUE)
#' SubUnempDurTest_LongCompRisks <- dataLongCompRisks(
#'  dataShort=SubUnempDurTest, timeColumn="spell", 
#'  eventColumns=c("censor1", "censor2"))
#'
#' ###############################################
#' # Calibration of plot of basic regression model 
#'
#' # Estimate discrete survival continuation ratio model
#' estRegModel <- estReg(dataShort = SubUnempDurTrain, 
#'                      dataTransform = "dataLong", 
#'                      formulaVariable =~ timeInt + age + ui + logwage * ui, 
#'                      eventColumn = "censor1", timeColumn = "spell", timeAsFactor=TRUE)
#'
# Visualization of calibration with test data
#' preds <- predict(estRegModel, 
#'                 newdata = SubUnempDurTest_Long_TimeFactor, type="response")
#' calPlot(estHazards=preds, 
#'        testDataLong=SubUnempDurTest_Long_TimeFactor)
#'
#' ###################################################
#' # Calibration plot of subdistribution hazards model
#' 
#' # Estimation of subdistribution hazard model
#' estRegModel <- estRegSubDist(dataShort = SubUnempDurTrain, 
#'                             formulaVariable =~ timeInt + age + ui + logwage * ui, 
#'                             eventColumns = c("censor1", "censor2", "censor3", "censor4"), 
#'                             eventFocus="censor1", timeColumn = "spell", timeAsFactor=TRUE)
#'
#' # Visualization of calibration with test data
#' preds <- predict(estRegModel, 
#'                newdata = SubUnempDurTest_LongSubDist, type="response")
#' subDistWtest <- dataLongSubDist(dataShort=SubUnempDurTest, 
#'                                timeColumn="spell", eventColumns=c("censor1", "censor4"), 
#'                               eventFocus="censor1")$subDistWeights
#' calPlot(estHazards=preds, 
#'                testDataLong=SubUnempDurTest_LongSubDist, 
#'                weights=subDistWtest)
#'
#' #################################################
#' # Calibration plot cause-specific competing risks
#'
#' # Estimation
#' estRegModel <- estRegSmoothCompRisks(dataShort=SubUnempDurTrain, 
#'                                     dataTransform = "dataLongCompRisks",
#'                                     formulaVariable =~ s(timeInt) + age + ui + logwage * ui, 
#'                                     timeColumn="spell", eventColumns=c("censor1", "censor4"))
#'
#' # Visualization of calibration with test data
#' preds <- predict(estRegModel, 
#'                 newdata = SubUnempDurTest_LongCompRisks, type="response")
#' calPlot(estHazards=preds, 
#'        testDataLong=SubUnempDurTest_LongCompRisks)
#' 
#'@export calPlot
calPlot <- function(estHazards, testDataLong, nGroups="auto", 
                    weights=NULL, laplaceSmoothPrior=0, ...){

  maxObsTime <- max(as.numeric(testDataLong$timeInt))
  if( is.null(dim(estHazards)) ){
    
    obsEvents <- testDataLong$y
    
    if( nGroups=="auto" ){
      # Estimation of number of groups based on heuristic 
      nObs <- length(estHazards)
      N <- nObs * maxObsTime
      haz_skew <- moments::skewness(estHazards)
      sigma_K <- sqrt( 6 * ( N - 2) / ( N + 1) / ( N + 3) )
      nGroups <- floor( 1 + log(N, base=2) + log( 1 + abs( haz_skew ) / 
                                                    sigma_K , base=2) )
    }
    
    # Estimate weighted mean of estimated hazards 
    # based on groups defined with equidistant quantiles
    if( !is.null(weights) ){
      w1 <- weights
    } else{
      w1 <- rep(1, nObs)
    }
    estQuants <- quantile(x=estHazards, probs=seq(0, 1, length.out=nGroups+1))
    groupIdent <- cut(x=estHazards, breaks=estQuants, include.lowest = TRUE, 
                      right=FALSE, labels=FALSE)
    estGroupHazards <- sapply(1:nGroups, FUN=function(x){
      estHazardsSub <- estHazards[ groupIdent==x ]
      w1Sub <- w1[ groupIdent==x ]
      (sum(estHazardsSub * w1Sub)+laplaceSmoothPrior) / 
        (sum(w1Sub)+2*laplaceSmoothPrior) })
    
    # Estimate weighted mean of observed events
    estGroupEvents <- sapply(1:nGroups, FUN=function(x){
      obsEventsSub <- obsEvents[ groupIdent==x ]
      w1Sub <- w1[ groupIdent==x ]
      (sum(obsEventsSub * w1Sub)+laplaceSmoothPrior) / 
        (sum(w1Sub)+2*laplaceSmoothPrior) })
    
    # Graphics
    plot(x=estGroupHazards, y=estGroupEvents, type = "p", 
         ylab = "Mean of observed events", 
         xlab = "Mean of hazard rate", 
         las = 1, pch=19, 
         main="Calibration plot", ...)
    abline(a=0, b=1, lty=2)
    
    RMSE <- sqrt(mean((estGroupHazards - estGroupEvents)^2))
    names(RMSE) <- "RMSE"
    
  } else{
    
    obsEvents <- testDataLong[, grep("e[0-9]", names(testDataLong)) ]
    noEvents <- dim(estHazards)[2]
    RMSE <- vector("numeric", noEvents)
    for( k in 1:noEvents ){
      
      if( nGroups=="auto" ){
        # Estimation of number of groups based on heuristic 
        nObs <- length(estHazards[, k])
        N <- nObs * maxObsTime
        haz_skew <- moments::skewness(estHazards[, k])
        sigma_K <- sqrt( 6 * ( N - 2) / ( N + 1) / ( N + 3) )
        nGroups <- floor( 1 + log(N, base=2) + log( 1 + abs( haz_skew ) / 
                                                      sigma_K , base=2) )
      }
      
      # Estimate weighted mean of estimated hazards 
      # based on groups defined with equidistant quantiles
      if( !is.null(weights) ){
        w1 <- weights
      } else{
        w1 <- rep(1, nObs)
      }
      estQuants <- quantile(x=estHazards[, k], probs=seq(0, 1, length.out=nGroups+1))
      groupIdent <- cut(x=estHazards[, k], breaks=estQuants, include.lowest = TRUE, 
                        right=FALSE, labels=FALSE)
      estGroupHazards <- sapply(1:nGroups, FUN=function(x){
        estHazardsSub <- estHazards[ groupIdent==x, k ]
        w1Sub <- w1[ groupIdent==x ]
        (sum(estHazardsSub * w1Sub)+laplaceSmoothPrior) / 
          (sum(w1Sub)+2*laplaceSmoothPrior) })
      
      # Estimate weighted mean of observed events
      estGroupEvents <- sapply(1:nGroups, FUN=function(x){
        obsEventsSub <- obsEvents[ groupIdent==x, k ]
        w1Sub <- w1[ groupIdent==x ]
        (sum(obsEventsSub * w1Sub)+laplaceSmoothPrior) / 
          (sum(w1Sub)+2*laplaceSmoothPrior) })
      
      # Graphics
      plot(x=estGroupHazards, y=estGroupEvents, type = "p", 
           ylab = "Mean of observed events", 
           xlab = "Mean of hazard rate", 
           las = 1, pch=19, main=paste("Event", k), ...)
      abline(a=0, b=1, lty=2)
      
      RMSE[k] <- sqrt(mean((estGroupHazards - estGroupEvents)^2))
      names(RMSE)[k] <- paste("RMSE event", k)
    }

  }
  attr(RMSE, "nGroups") <- nGroups
  return(RMSE)
}

#' @rdname cIndex
#' @param x Object of class "discSurvTprUno"
#' @param \dots Specification of additional arguments in function \code{\link[base]{plot}}.
# #' @author Thomas Welchowski \email{t.welchowski@@psychologie.uzh.ch}
#' @keywords internal
#' @method plot discSurvTprUno
#' @export
plot.discSurvTprUno <- function (x, ...) {
  if(any(is.na(x$Output [, "tpr"]))) {
    return("No plot available, because there are missing values in tpr!")
  }
  plot(x = x$Output [, "cutoff"], y = x$Output [, "tpr"], xlab = "Cutoff", 
       ylab = "Tpr", las = 1, type = "l", 
       main = paste("Tpr(c, t=", x$Input$timepoint, ")", sep = ""), ...)
}

#' @rdname cIndex
#' @param x Object of class "discSurvFprUno"
#' @param \dots Specification of additional arguments in function \code{\link[base]{plot}}.
# #' @author Thomas Welchowski \email{t.welchowski@@psychologie.uzh.ch}
#' @keywords internal
#' @method plot discSurvFprUno
#' @export
plot.discSurvFprUno <- function(x, ...) {
  if(any(is.na(x$Output [, "fpr"]))) {
    return("No plot available, because there are missing values in tpr!")
  }
  plot(x = x$Output [, "cutoff"], y = x$Output [, "fpr"], xlab = "Cutoff", 
       ylab = "Fpr", las = 1, type = "l", 
       main = paste("Fpr(c, t=", x$Input$timepoint, ")", sep = ""), ...)
}

#' @rdname cIndex
#' @param x Object of class "discSurvAucUno"
#' @param \dots Specification of additional arguments in function \code{\link[base]{plot}}.
# #' @author Thomas Welchowski \email{t.welchowski@@psychologie.uzh.ch}
#' @keywords internal
#' @method plot discSurvAucUno
#' @export
plot.discSurvAucUno <- function(x, ...) {
  
  # In the short case exclude observations with test times not available
  # in training times
  tprVal <- x$Input$tprObj$Output [, "tpr"]
  if(x$Input$tprObj$Input$Short) {
    fprVal <- x$Input$fprObj$Output [ x$Input$tprObj$Input$selectInd[
      x$Input$tprObj$Input$orderMarker], "fpr"]
  } else{
    fprVal <- x$Input$fprObj$Output [, "fpr"]
  }
  
  if(any(is.na(tprVal)) | any(is.na(fprVal))) {
    return("No plot available, because either tprVal or fprVal contains missing values!")
  }
  plot(x = fprVal, y = tprVal, xlab = "Fpr", ylab = "Tpr", las = 1, type = "l", 
       main = paste("ROC(c, t=", x$Input$tprObj$Input$timepoint, ")", sep = ""), ...)
  lines(x = seq(0, 1, length.out = 500), y = seq(0, 1, length.out = 500), lty = 2)
}

#' @rdname predErrCurve
#' @param x Object of class "discSurvPredErrDisc"
#' @param \dots Specification of additional arguments in function \code{\link[base]{plot}}.
# #' @author Thomas Welchowski
#' @keywords internal
#' @method plot discSurvPredErrDisc
#' @export
plot.discSurvPredErrDisc <- function(x, ...) {
  plot(x = x$Input$timepoints, y = round(x$Output$predErr, 4), 
       xlab = "Time intervals", main = "Prediction error curve", ylab = "Value",
       type = "b", lty = 1, las = 1, 
       ylim = c(0, max(0.25, x$Output$predErr)), ...)
  abline(h = 0.25, lty = 2)
}

#' @rdname predErrCurveCompRisks
#' @param x Object of class "discSurvPredErrDiscCompRisks"
#' @param \dots Specification of additional arguments in function \code{\link[base]{plot}}.
# #' @author Thomas Welchowski
#' @keywords internal
#' @method plot discSurvPredErrDiscCompRisks
#' @export
plot.discSurvPredErrDiscCompRisks <- function(x, ...) {
  timePoints <- as.numeric(rownames(x))
  colNames <- colnames(x)
  for( k in 1:dim(x)[2] ){
    plot(x = timePoints, y = round(x[, k], 4), 
         xlab = "Time intervals", 
         main = paste("Prediction error curve of event", k), 
         ylab = "Value",
         type = "b", lty = 1, las = 1, 
         ylim = c(0, max(c(0.25, x[, k]))), ...)
    abline(h = 0.25, lty = 2)
  }
}

#' @rdname martingaleResid
#' @param x Object of class "discSurvMartingaleResid"
#' @param covariates Names of covariates to plot (class "character").
#' @param \dots Specification of additional arguments in function \code{\link[base]{plot}}.
# #' @author Thomas Welchowski
#' @details Gives a different plot of each marginal covariate against the martingale
#' residuals. Additionally a nonparametric \code{\link{loess}} estimation is
#' done.
#' @keywords internal
#' @method plot discSurvMartingaleResid
#' @export
plot.discSurvMartingaleResid <- function(x, covariates, ...) {
  
  dataLong <- attr(x, "augData")
  splitDataSetLong <- split(dataLong, dataLong$obj)
  tailSplitDataSetLong <- lapply(splitDataSetLong, function (j) tail(j, 1))
  tailSplitDataSetLong <- do.call(rbind, tailSplitDataSetLong)
  
  # Covariates of interest
  lengthCovariates <- length(covariates)
  
  # Create plots of covariates
  for( i in 1:lengthCovariates ) {
    tempData <- data.frame(x = tailSplitDataSetLong [, covariates [i] ], y = c(x))
    tempData <- tempData [order(tempData$x), ]
    plot(x = tempData$x, y = tempData$y, las = 1, xlab = covariates [i], 
         ylab = "Martingale Residuals", ...)
    if(is.numeric(tempData$x)) {
      loessPred <- predict(loess(formula = y ~ x, data = tempData))
      lines(x = tempData$x, y = loessPred)
    }
    abline(h = 0, lty = 2)
  }
}

#' @rdname adjDevResid
#' @param x Object of class "discSurvAdjDevResid"
# #' @author Thomas Welchowski \email{t.welchowski@@psychologie.uzh.ch}
#' @details Is called implicitly by using function \code{\link[stats]{qqnorm}} on an object of class
#' "discSurvAdjDevResid". It plots a qqplot against the normal distribution. If
#' the model fits the data well, it should be approximately normal distributed.
#' @keywords internal
#' @method plot discSurvAdjDevResid
#' @export
plot.discSurvAdjDevResid <- function(x, ...){
  qqnorm1 <- qqnorm(y = x$Output$AdjDevResid, ...)
  qqline(y = x$Output$AdjDevResid, ...)
  # abline(a=, b=1)
  # Fit linear model
  lm1 <- stats::lm(formula=y ~ x, data=qqnorm1)
  lht1 <- car::linearHypothesis(lm1, c("(Intercept) = 0", "x = 1"))
  RES <- list(lm=lm1, lht=lht1)
  return(RES)
}

#' @rdname estMargProb
#' @param x Object of class "discSurvEstMargProb"
#' @param \dots Specification of additional arguments in function \code{\link[base]{plot}}.
# #' @author Thomas Welchowski
#' @keywords internal
#' @method plot discSurvEstMargProb
#' @export
plot.discSurvEstMargProb <- function(x, ...) {
  
  barplot(height = c(x), 
       xlab = "Time interval", ylab = "Estimated marginal probability", las=1, ...)

}

#' @rdname minNodePruning
#' @param x Object of class "discSurvMinNodeSizePrune"
# #' @param \dots Specification of additional arguments in function \code{\link[base]{plot}}.
# #' @author Thomas Welchowski
#' @keywords internal
#' @method plot discSurvMinNodeSizePrune
#' @export
plot.discSurvMinNodeSizePrune <- function(x, ...){
  datOptimNodeSize <- attr(x$OptimNodeSize, "llh")
  plot(x=datOptimNodeSize[, 1], 
       y=datOptimNodeSize[, 2], type="b", lty=2, 
       xlab="Node size", ylab="Negative log-likelihood", ...)
  points(x=datOptimNodeSize[datOptimNodeSize[,1]==x$OptimNodeSize, 1], 
         y=datOptimNodeSize[datOptimNodeSize[,1]==x$OptimNodeSize, 2], 
         pch=19, col="black")
}
