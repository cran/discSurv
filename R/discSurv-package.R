#' Discrete Survival Analysis
#' 
#' Includes functions for data transformations, estimation, evaluation and
#' simulation of discrete survival analysis. Some important functions are 
#' listed below: \cr\cr 
#' \strong{Data preprocessing}
#' \itemize{
#' \item\code{\link{dataLong}}: Transform data from short format into long
#' format for discrete survival analysis and right censoring.
#' \item\code{\link{dataLongCompRisks}}: Transforms short data format to long
#' format for discrete survival modelling in the case of competing risks with
#' right censoring.
#' }
#' \strong{Model fitting}
#' \itemize{
#' \item\code{\link{estReg}}: Wrapper to estimate parametric discrete survival models.
#' \item\code{\link{estRegSmooth}}: Wrapper to estimate discrete 
#' semiparametric survival generalized additive models. 
#' \item\code{\link{estForestCompRisks}}: Wrapper to estimate discrete survival
#' random survival forests.
#' \item\code{\link{estRecal}}: Fits a logistic recalibration model to independent test data.
#' }
#' \strong{Model evaluation}
#' \itemize{
#' \item\code{\link{cIndex}}: Calculates the concordance index for discrete survival 
#' models, which is an aggregated discrimination measure that integrates out time.
#' \item\code{\link{intPredErr}}: Estimates the integrated prediction error of
#' discrete survival models.
#' }
#' \strong{Post-processing}
#' \itemize{
#' \item\code{\link{minNodePruning}}: Tunes the minimal node side of discrete 
#' survival trees by cross validation. 
#' \item\code{\link{survTreeLaplaceHazard}}: Laplace-smothing for discrete hazards,
#' that were estimated by a survival tree from class "rpart" or "ranger".
#' }
#'   
#' 
#' "DataShort" format is defined as data without repeated measurements. 
#' "DataSemiLong" format consists of repeated measurements, but there are gaps between 
#' the discrete time intervals. "DataLong" format is expanded to include all time 
#' intervals up to the last observation per individual.
#' 
#' \tabular{ll}{ Package: \tab discSurv \cr Type: \tab Package \cr Version:
#' \tab 2.5.1 \cr Date: \tab 2026-04-28 \cr License: \tab GPL-3 \cr }
#' 
#' @name discSurv-package
#' @aliases discSurv-package
#' @author Thomas Welchowski \email{t.welchowski@@psychologie.uzh.ch}
#' 
#' Moritz Berger \email{moritz.berger@@zi-mannheim.de} 
#' 
#' David Koehler \email{koehler@@imbie.uni-bonn.de}
#' 
#' Matthias Schmid \email{matthias.schmid@@imbie.uni-bonn.de}
#' 
#' @references
#' \insertRef{bergerTutorial}{discSurv} \cr\cr
#' \insertRef{tutzModelDisc}{discSurv}
#' @keywords package
NULL

# Namespace code
#' @importFrom graphics abline lines plot barplot points
#' @importFrom stats aggregate as.formula formula binomial glm glm.control loess model.matrix na.omit pnorm predict qqline qqnorm terms update quantile .checkMFClasses delete.response model.frame na.pass logLik pchisq lm
#' @importFrom utils tail flush.console
#' @importFrom mgcv gam
#' @importFrom mvtnorm rmvnorm
#' @importFrom data.table rbindlist
#' @importFrom Rdpack reprompt
#' @importFrom VGAM vglm multinomial predictvglm s
#' @importFrom gee gee
#' @importFrom treeClust rpart.predict.leaves
#' @importFrom rpart rpart
#' @importFrom ranger ranger
#' @importFrom utils getFromNamespace
#' @importFrom mvnfast rmvn
#' @importFrom rpart.plot rpart.plot
#' @importFrom moments skewness
#' @importFrom lmtest lrtest
#' @importFrom lme4 glmer
#' @importFrom gbutils isNA
#' @importFrom car linearHypothesis
NULL
