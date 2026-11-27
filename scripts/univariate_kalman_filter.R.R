#Back to original days


rm(list=ls())
#install.packages("miscFuncs")
library(miscFuncs)
KFtemplates()



#3 month treasury bill secondary rate 1996-1998 (see excel sheet)
rates=read.csv("DTB3.csv")
rates=na.omit(rates)  #note this is in percentages
rates$DTB3=rates$DTB3/100
library(dplyr)
# Convert the date column from character to Date type
rates$observation_date <- as.Date(rates$observation_date, format = "%d/%m/%Y")

# Calculate the difference in days from the current date
rates$days_diff <- c(NA, diff(rates$observation_date))
rates$days_diff[1]=exp(10)  #large initial dt
dev.off()
rates

#######
# Create the plot without x-axis labels first
plot(rates$observation_date[50:500], rates$DTB3[50:500], type = 'l', 
     xaxt = 'n',  # Suppress default x-axis
     xlab = "Date", ylab = "Rate",
       main = "3 Month US Treasury Bill")

# Add custom x-axis with month and year
axis.Date(1, at = seq(min(rates$observation_date), 
                      max(rates$observation_date), 
                      by = "month"), 
          format = "%b %Y")

##########
plot(rates$DTB3[50:450],type='l')
#data_rates=(rates$DTB3)
#plot(data_rates,type='l')
# mean(data_rates)
# sd(data_rates)
# data_rates
#plot(data_rates,type='l')
#?KFadvance

####################



#for now we'll just take time as number of days with rates we have, later will adjust for weekends etc
# time_total=length(data_rates)
# time_total
rates_subset=rates[50:450,]
rates_test=rates[451:500,]
#plot(rates_test$DTB3)

rates_subset$days_diff[1]=exp(10)
Yt=matrix(rates_subset$DTB3) #note I am artifically choosing a mean revrting period of rates
dt_list=rates_subset$days_diff
length(dt_list)
par(mfrow=c(2,1))
plot(Yt,type='l')
sd(Yt)
#(sd(Yt))^2
length(dt_list)
dev.off()
NHEAD=20
#Extending dataset for fprecasting
NA_values <- rep(NA, NHEAD)
# Append the NA values to the original matrix Yt
extended_Yt <- c(Yt, NA_values)
extended_Yt <- matrix(extended_Yt, nrow = length(extended_Yt), ncol = 1)
#extended_Yt
extradays=rep(c(1,1,1,1,3),NHEAD/5)
length(extradays)
extended_dt=c(dt_list,extradays)
extended_dt
#Adding empty dates for forecasting
#Still need to correctly add dates

length(Yt)  #451
Yt
#V_t=0.01
# Check data
print(dim(Yt))
print(summary(Yt))
print(range(dt_list))


mean(Yt)

extended_dt

KFfit <- function( param,
                   # model parameters sigma,alpha,mu
                   data,
                   
                   optim=FALSE,
                   # a matrix containing the data ie Y
                   
                   history.means=FALSE,
                   history.vars=FALSE, 
                   prior.mean=NULL,
                   
                   prior.var=NULL,
                   fit=FALSE,
                   
                   se.fit=FALSE,
                   se.predict=FALSE,
                   noisy=TRUE,
                   na.rm=FALSE){
  start <- Sys.time()
  
  if(se.predict & !se.fit){
    stop("Must have se.fit=TRUE in order to compute se.predict") # leads to a computational saving
  }
  
  sigma= exp(param[1]) #int rate volatility >0
  #alpha= exp(param[2])/(1+exp(param[2])) #mean reversion rate [0,1]
  alpha=exp(param[2])
  mu= param[3] #long term mean int rate, not necesarily always positive
  sigma_v=exp(param[4])  #observation sd
  
  T <- dim(data)[1]
  #dt=1 # model is for time in days and each gap between rates is one day
  if(is.null(prior.mean)){
    Xpost=matrix(data=c(0.05),nrow = 1,ncol = 1)
    
  }
  else{
    Xpost <- prior.mean
  }
  
  if(is.null(prior.var)){
    Vpost <- matrix(data=c(0.0001),nrow = 1,ncol = 1)
  }
  else{
    Vpost <- prior.var
  }
  if (history.means){
    Xrec <- Xpost
  }
  if(history.vars){
    Vrec <- list()
    Vrec[[1]] <- Vpost
  }
  # delete or complete the following rows as necessary, also appears in the loop that follows
  #A <- matrix(data=c(1-alpha*dt),nrow = 1,ncol = 1)
  #B <- matrix(data=c(alpha*mu*dt),nrow = 1,ncol = 1)
  #C <- matrix(data=c(sigma*sqrt(dt)),nrow = 1,ncol = 1)
  W = matrix(data = c(sigma^2), nrow = 1, ncol = 1)  #in Vasicek the error follows et~N(0,1)
  D <- matrix(data=c(1),nrow = 1,ncol = 1)
  E <- matrix(data=c(0),nrow = 1,ncol = 1)
  F <- matrix(data=c(1),nrow = 1,ncol = 1)
  V <- matrix(data =c(sigma_v^2) , nrow = 1, ncol = 1)
  
  #NOTE: Once i change data to having gaps more than 1 day i.e weekends or holidays, then soem of these above matrices will be in the time loop
  
  loglik <- 0
  fitmat <- c()
  sefitmat <- c()
  sepredictmat <- c()
  if(noisy){
    pb <- txtProgressBar(min=1,max=T,style=3)
  }
  for(t in 1:T){
    # delete or complete the following rows as necessary
    #dt=rates$timestep[t] #delta t from previous rate to current
    dt=extended_dt[t]
    #A <- matrix(data=c(1-alpha*dt),nrow = 1,ncol = 1)
    #B <- matrix(data=c(alpha*mu*dt),nrow = 1,ncol = 1)
    #C <- matrix(data=c(sigma*sqrt(dt)),nrow = 1,ncol = 1)
    
    #Analytical sln (Vasicek)
    A = matrix(data=c(exp(-alpha*dt)),nrow = 1,ncol = 1)
    B = matrix(data=c((1-exp(-alpha*dt))*mu),nrow = 1,ncol = 1)
    C = matrix(data=c(sqrt((1/(2*alpha))*(1-exp(-2*alpha*dt)))), nrow = 1, ncol = 1)
    
    #W <- IF W IS TIME-VARYING THEN DEFINE IT HERE
    #D <- IF D IS TIME-VARYING THEN DEFINE IT HERE
    #E <- IF E IS TIME-VARYING THEN DEFINE IT HERE
    #F <- IF F IS TIME-VARYING THEN DEFINE IT HERE
    #V <- IF V IS TIME-VARYING THEN DEFINE IT HERE
    # this bit calls KF advance
    new <- KFadvance(obs=data[t,],oldmean=Xpost,oldvar=Vpost,A=A,B=B,C=C,D=D,E=E,F=F,W=W,V=V,marglik=TRUE,log=TRUE,na.rm=na.rm)
    Xpost <- new$mean
    Vpost <- new$var
    if(t==1){ # used when this function is called iteratively one step at a time
      running.mean <- Xpost
      running.var <- Vpost
    }
    loglik <- loglik + new$mlik
    if (history.means){
      Xrec <- cbind(Xrec,Xpost)
    }
    if(history.vars){
      Vrec[[t+1]] <- Vpost # since first entry is the prior
    }
    if(fit){
      fitmat <- cbind(fitmat,D%*%Xpost + E)
    }
    if(se.fit){
      sefitmat <- cbind(sefitmat,sqrt(diag(D%*%Vpost%*%t(D))))
    }
    if(se.predict){
      sepredictmat <- cbind(sepredictmat,sqrt((sefitmat[,ncol(sefitmat)])^2+diag(F%*%V%*%t(F))))
    }
    if(noisy){
      setTxtProgressBar(pb,t)
    }
  }
  if(noisy){
    
    close(pb)
  }
  end <- Sys.time()
  if(noisy){
    cat("Time taken:",difftime(end,start,units="secs")," seconds.\n")
  }
  if(optim){
    return(-loglik) # just return the-log likelihood if in parameter estimation mode
  }
  else{
    retlist <- list(mean=Xpost,var=Vpost,mlik=loglik,data=data,running.mean=running.mean,running.var=running.var)
    if(history.means){
      retlist$history.means <- Xrec
    }
    if(history.vars){
      retlist$history.vars <- Vrec
    }
    if(fit){
      retlist$fit <- fitmat
    }
    if(se.fit){
      retlist$se.fit <- sefitmat
    }
    if(se.predict){
      retlist$se.predict <- sepredictmat
    }
    return(retlist)
  }
}

#optimises params
KFparest <- function( data, # data ie Y
                      ...){ # delete and paste in OTHER ARGUMENTS TO BE PASSED TO KFfit
  start <- Sys.time()
  inits <- c(log(0.005),log(0.1),0.05,log(0.0001)) #initial parameters for sigma,alpha,mu,sigma_c
  # use optim to find optimal parameters
  oppars <- optim(inits,
                  KFfit,
                  data=data,
                  # delete and paste in OTHER ARGUMENTS
                  # TO BE PASSED TO KFfit
                  optim=TRUE,
                  control=list(trace=100),hessian=TRUE)
  end <- Sys.time()
  cat("\n")
  cat("Time Taken",difftime(end,start,units="mins"),"\n")
  cat("\n")
  return(oppars)
  
}

opt=KFparest(data=Yt)  #original data (no NAs to optimise)
#plot(Yt)
opt$hessian
opt$value
?optim

opt$par
#opt$hessian
hes=opt$hessian
eigen(hes) #pos
solve(opt$hessian)
se_1=sqrt(diag(solve(hes)))#diags are second derivatives
se_1
#2nd deriv are bigger than difference one anyway
#95% CI
exp(opt$par+1.96*se_1)
exp(opt$par-1.96*se_1)
c(exp(se_1[1]),exp(se_1[2]),se_1[3],exp(se_1[4]))
options(scipen = 999)
param_est=opt$par
#params not too off, small alpha makes sense as not high level of mean reversion , (mu is good)
c(exp(param_est[1]),exp(param_est[2]),param_est[3],exp(param_est[4]))  #sigma,alpha,mu,sigma_c

#[1] 0.0002829803291 0.0381181065078 0.0505360110591 0.0000000286563



out = KFfit( param=opt$par,
             # model parameters sigma,alpha,mu
             data=extended_Yt,
             
             optim=FALSE,
             # a matrix containing the data ie Y
             
             history.means=TRUE,
             history.vars=TRUE, 
             prior.mean=NULL,
             
             prior.var=NULL,
             fit=TRUE,
             
             se.fit=TRUE,
             se.predict=TRUE,
             noisy=TRUE,
             na.rm=TRUE)
nn=length(extended_Yt)
dev.off()





#par(mfrow=c(1,2))
#plot(1:nn,Yt,col="green",type='l')

#plot(1:nn,as.vector(out$fit),col=rgb(1, 0, 0, 0.5),type='l')
#polygon(c(1:nn,nn:1),c(out$fit+1.96*out$se.predict,rev(out$fit-1.96*out$se.predict)),border=NA,col='blue')



######
x_indices <- c(1:nn, rev(1:nn))
x_indices
# Combine upper and lower bounds into one vector
upper_bound <- out$fit + 1.96 * out$se.predict
lower_bound <- out$fit - 1.96 * out$se.predict
bounds <- c(upper_bound, rev(lower_bound))

dev.off()
# Plot data and confidence interval
plot(1:nn, extended_Yt, col="black",main = "Kalman Filter  (3 month US Tbills)",xlab="time",ylab="rates", ylim=c(min(lower_bound), max(upper_bound)))
lines(1:nn, out$fit, col="red")
transparent_blue <- rgb(0, 0, 1, alpha = 0.5)
polygon(x_indices, bounds, col=transparent_blue,border = NA)


rates_test
ntest=length(rates_test$DTB3)
points(402:421,rates_test$DTB3[1:20],col="green")
abline(v=401,col = "black",lwd=3)

#####
legend("topleft", 
       legend = c("Observed data", "Fitted values", "95% Confidence interval"),
       col = c("black", "red", transparent_blue),
       lty = c(NA, 1, NA),
       pch = c(1, NA, 15),
       pt.cex = c(1, NA, 2),
       cex = 1,
       bg = "white")
legend("topleft", 
      legend=c("Observed Data", "Fitted Line with opt params", "95% Confidence Interval"), 
      col=c( "black","red","blue") ,
      pch=c(1, NA, NA), 
      lwd=c(NA, 1, NA), 
      fill=c(NA, NA, rgb(0, 0, 1, alpha=0.3)), 
       cex=0.9) 




#Bayesian update/iterative forecasting
#NOTE: Params optimised using ORIGINAL data are used throughout forecast

#1 ahead
Ytupdate=Yt

errors=numeric(12)
se1=numeric(12)

par(mfrow = c(2, 6))
for(i in 1:12){
  
  Ytupdate=rbind(Ytupdate,NA)
  
  
  
  outupdate = KFfit( param=opt$par,
                     # model parameters sigma,alpha,mu
                     data=Ytupdate,
                     
                     optim=FALSE,
                     # a matrix containing the data ie Y
                     
                     history.means=TRUE,
                     history.vars=TRUE, 
                     prior.mean=NULL,
                     
                     prior.var=NULL,
                     fit=TRUE,
                     
                     se.fit=TRUE,
                     se.predict=TRUE,
                     noisy=TRUE,
                     na.rm=TRUE)
  ###
  errors[i]=abs(rates_test$DTB3[i]-outupdate$fit[401+i])/rates_test$DTB3[i]
  se1[i]=((rates_test$DTB3[i]-outupdate$fit[401+i])^2)/outupdate$se.predict[401+i]
  #check se formula^
  
  
  ###
  nn=length(Ytupdate)
  x_indices <- c(1:nn, rev(1:nn))
  x_indices
  # Combine upper and lower bounds into one vector
  upper_bound <- outupdate$fit + 1.96 * outupdate$se.predict
  lower_bound <- outupdate$fit - 1.96 * outupdate$se.predict
  bounds <- c(upper_bound, rev(lower_bound))
  
  upper_bound2 <- outupdate$fit[390:401+i] + 1.96 * outupdate$se.predict[390:401+i]
  lower_bound2 <- outupdate$fit[390:401+i] - 1.96 * outupdate$se.predict[390:401+i]
  bounds2=c(upper_bound2, rev(lower_bound2))
  
  #Plotting
  plot(1:nn, Ytupdate, col="black",xlab="time",ylab="rates",main = paste(" Day  ", i, ""), ylim=c(min(lower_bound), max(upper_bound)),xlim = c(390+i,401+i))
  lines(1:nn, outupdate$fit, col="red")
  transparent_blue <- rgb(0, 0, 1, alpha = 0.5)
  polygon(c(390:401+i,rev(390:401+i)), bounds2, col=transparent_blue,border = NA)
  
  
  rates_test
  ntest=length(rates_test$DTB3[1])
  ntest
  points(401+i,rates_test$DTB3[i],col="green",pch=16,cex=1.2)
  abline(v=400+i,col = "black",lwd=0.5)
  
  
  Ytupdate[length(Ytupdate)]=rates_test$DTB3[i]
}
# After your loop is complete
par(mfrow = c(1, 1))
plot.new()
legend("center", 
       legend = c("Observed data", "Fitted values", "95% Confidence interval", "Test point"),
       col = c("black", "red", transparent_blue, "green"),
       lty = c(NA, 1, NA, NA),
       pch = c(1, NA, 15, 16),
       pt.cex = c(1, NA, 2, 1.2),
       cex = 1,
       bg = "white")

length(Ytupdate)
MAPE=sum(errors)/12
MAPE*100
se1
round(errors*100,digits = 5)
plot(errors,type = 'l')
#2 ahead
Ytupdate=Yt
Ytupdate

skips=seq(from = 2, to = 24, by = 2)
skips
par(mfrow = c(2, 6))
for(i in skips){
  
  Ytupdate=rbind(Ytupdate,NA,NA)
  
  
  
  outupdate = KFfit( param=opt$par,
                     # model parameters sigma,alpha,mu
                     data=Ytupdate,
                     
                     optim=FALSE,
                     # a matrix containing the data ie Y
                     
                     history.means=TRUE,
                     history.vars=TRUE, 
                     prior.mean=NULL,
                     
                     prior.var=NULL,
                     fit=TRUE,
                     
                     se.fit=TRUE,
                     se.predict=TRUE,
                     noisy=TRUE,
                     na.rm=TRUE)
  
  nn=length(Ytupdate)
  x_indices <- c(1:nn, rev(1:nn))
  x_indices
  # Combine upper and lower bounds into one vector
  upper_bound <- outupdate$fit + 1.96 * outupdate$se.predict
  lower_bound <- outupdate$fit - 1.96 * outupdate$se.predict
  bounds <- c(upper_bound, rev(lower_bound))
  
  upper_bound2 <- outupdate$fit[390:401+i] + 1.96 * outupdate$se.predict[390:401+i]
  lower_bound2 <- outupdate$fit[390:401+i] - 1.96 * outupdate$se.predict[390:401+i]
  bounds2=c(upper_bound2, rev(lower_bound2))
  
  plot(1:nn, Ytupdate, col="black",main = "Kalman Filter with forecast",xlab="time",ylab="rates", ylim=c(min(lower_bound), max(upper_bound)),xlim = c(390+i,401+i))
  lines(1:nn, outupdate$fit, col="red")
  transparent_blue <- rgb(0, 0, 1, alpha = 0.5)
  polygon(c(390:401+i,rev(390:401+i)), bounds2, col=transparent_blue,border = NA)
  
  
  rates_test
  ntest=length(rates_test$DTB3[1])
  ntest
  points(401+i,rates_test$DTB3[i],col="green",pch=16,cex=1.2)
  abline(v=400+i,col = "black",lwd=0.5)
  
  Ytupdate[length(Ytupdate)-1]=rates_test$DTB3[i-1]
  Ytupdate[length(Ytupdate)]=rates_test$DTB3[i]
}




#########
#Diagnostics
# 1: residuals ..
Yhat=out$fit[1:401]
Yt
Yup=upper_bound <- Yhat + 1.96 * out$se.predict[1:401]
Ydown=lower_bound <- Yhat - 1.96 * out$se.predict[1:401]

length(Ydown)
dev.off()
Ymatrix=cbind(Yt, Yhat, Yup, Ydown)
Ymatrix
sortedMatrix <- Ymatrix[order(Ymatrix[, "Yhat"]), ]
sortedMatrix
plot(1:401, sortedMatrix[,1],pch=4, col="blue",main = "Univariate Residuals (US 3 month)",xlab="index",ylab="rates")
points(1:401, sortedMatrix[,2],pch=16, col="red")
transparent_red <- rgb(1, 0, 0, alpha = 0.35)
x_indices <- c(1:401, rev(1:401))
polygon(x_indices, c(sortedMatrix[,3],rev(sortedMatrix[,4])), col=transparent_red,border = NA)
legend("topleft", 
       legend = c("Observed ", "Fitted values ", "95% prediction Interval"),
       col = c("blue", "red", transparent_red),
       lty = c(NA, 1, NA),
       pch = c(4, NA, 15),
       pt.cex = c(1, NA, 2),
       cex = 0.7,
       bg = "white")
#conclusion - just one datapoint outside band and consistent interval length with values 
#evenly above and below estimate
#goodfit?


#Diagnostics 2
#Qnorm

qt=numeric(401)
for (t in 1:401){
  qt[t]=pnorm(Yt[t],mean = Yhat[t],sd=out$se.predict[t])
}

hist(qt)
pt=pnorm(out$data[1:401],out$fit[1:401],out$se.predict[1:401])
hist(pt)

#diag 3
plot(qt)
points(Yt,col='red')
stop()