#US 3 month and US 6 month for same period
#Testing bivariate on this data



rm(list=ls())
#install.packages("miscFuncs")
library(miscFuncs)
KFtemplates()

###


#6-MONTH US TBILLS
ratesnew=read.csv("DTB6.csv")
ratesnew=na.omit(ratesnew)
ratesnew$DTB6=ratesnew$DTB6/100
#plot(ratesnew$DTB6[91:510],type='l')

###
#3-MONTH US TBILLS
ratesnew2=read.csv("DTB3.csv")
ratesnew2=na.omit(ratesnew2)
ratesnew2$DTB3=ratesnew2$DTB3/100
ratesnew2=ratesnew2[50:450,]


plot(ratesnew2$DTB3,type='l')
#names(ratesnew2)[names(ratesnew2) == "observation_date"] <- "date"

###

options(scipen = 9)

length(ratesnew2$DGS10)


###
#Combine two datasets
library(dplyr)

result_df <- inner_join(ratesnew, ratesnew2, by = "observation_date")
result_df

Yt <- matrix(c(result_df$DTB6, result_df$DTB3), nrow = length(result_df$DTB6), ncol = 2, byrow = FALSE)
Yt
cor(result_df$DTB6,result_df$DTB3)

library(dplyr)
# Convert the date column from character to Date type
result_df$observation_date <- as.Date(result_df$observation_date, format = "%d/%m/%Y")
result_df$days_diff <- c(NA, diff(result_df$observation_date))
result_df$days_diff[1]=exp(10)  #large initial dt

dt_list=result_df$days_diff
dt_list
###




# Check data
print(dim(Yt))
print(summary(Yt))
print(range(dt_list))

mean(result_df$DTB6)
dev.off()


par(mfrow=c(2,1))
plot(result_df$DTB6,type='l')
plot(result_df$DTB3,type='l')




iteration_data <- list()
iteration_counter <- 0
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
  print(param)
  if(se.predict & !se.fit){
    stop("Must have se.fit=TRUE in order to compute se.predict") # leads to a computational saving
  }
  
  sigma1= exp(param[1]) #int rate volatility >0
  sigma2= exp(param[2])
  #alpha= exp(param[2])/(1+exp(param[2])) #mean reversion rate [0,1]
  alpha1=exp(param[3])/(1+exp(param[3]))
  alpha2=exp(param[4])/(1+exp(param[4]))
  mu1= param[5] #long term mean int rate, not necesarily always positive under vasicek
  mu2= param[6]
  sigma_v1=exp(param[7]) #obs 1 standard dev
  sigma_v2=exp(param[8]) #obs 2 standard dev
  ro=(param[9])
  
  T <- dim(data)[1]
  dt=1 # model is for time in days and each gap between rates is one day
  if(is.null(prior.mean)){
    Xpost=matrix(data=c(0.041,0.042),nrow = 2,ncol = 1)
    
  }
  else{
    Xpost <- prior.mean
  }
  
  if(is.null(prior.var)){
    Vpost <- matrix(data=c(0.009,0,0,0.009),nrow = 2,ncol = 2)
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
  W = matrix(data = c(sigma1^2,ro,ro,sigma2^2), nrow = 2, ncol = 2)  #in Vasicek the error follows et~N(0,1)
  D <- matrix(data=c(1,0,0,1),nrow = 2,ncol = 2)
  E <- matrix(data=c(0,0),nrow = 2,ncol = 1)
  F <- matrix(data=c(1,0,0,1),nrow = 2,ncol = 2)
  V <- matrix(data =c(sigma_v1^2,0,0,sigma_v2^2) , nrow = 2, ncol = 2) #assumes independent obs noise
  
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
    dt=dt_list[t]
    A <- matrix(data=c(1-alpha1*dt,0,0,1-alpha2*dt),nrow = 2,ncol = 2)
    B <- matrix(data=c(alpha1*mu1*dt,alpha2*mu2*dt),nrow = 2,ncol = 1)
    C <- matrix(data=c(sqrt(dt),0,0,sqrt(dt)),nrow = 2,ncol = 2)  
    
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
  
  # to help track xpost,vpost
  if(optim){
    if(exists("iteration_counter", envir = .GlobalEnv)) {
      iteration_data[[iteration_counter]]$final_Xpost <<- Xpost
      iteration_data[[iteration_counter]]$final_Vpost <<- Vpost
    }
    
    return(-loglik) # just return the-log likelihood if in parameter estimation mode # just return the-log likelihood if in parameter estimation mode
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


KFparest <- function( data, # data ie Y
                      ...){ # delete and paste in OTHER ARGUMENTS TO BE PASSED TO KFfit
  start <- Sys.time()
  # Reset the global tracking variables
  iteration_data <<- list()
  iteration_counter <<- 0
  
  # Create a wrapper function for KFfit that tracks parameters
  KFfit_tracker = function(param, data, ...) {
    # Increment counter
    iteration_counter <<- iteration_counter + 1
    
    # Transform params to their actual values 
    actual_params = c(
      sigma1 = exp(param[1]),
      sigma2 = exp(param[2]),
      alpha1 = exp(param[3])/(1+exp(param[3])),
      alpha2 = exp(param[4])/(1+exp(param[4])),
      mu1 = param[5],
      mu2 = param[6],
      sigma_v1 = exp(param[7]),
      sigma_v2 = exp(param[8]),
      ro = param[9]
    )
    
    # Store the params
    iteration_data[[iteration_counter]] <<- list(
      iteration = iteration_counter,
      raw_params = param,
      actual_params = actual_params,
      loglik = NA,  # Will be filled after calling KFfit
      final_Xpost = NA, # Will be filled in KFfit
      final_Vpost = NA  # Will be filled in KFfit
    )
    
    # Call the original KFfit function
    result <- KFfit(param, data, ...)
    
    # Store the log-likelihood
    iteration_data[[iteration_counter]]$loglik <<- -result
    
    # Print a summary of the current iteration
    cat(sprintf("\nIteration %d: LogLik = %.4f\n", iteration_counter, -result))
    cat("Params: ", paste(sprintf("%.6f", actual_params), collapse = ", "), "\n")
    cat("Xpost: ", paste(sprintf("%.6f", iteration_data[[iteration_counter]]$final_Xpost), collapse = ", "), "\n")
    cat("Vpost diag: ", 
        paste(sprintf("%.6f", diag(iteration_data[[iteration_counter]]$final_Vpost)), collapse = ", "), "\n")
    
    return(result)
  }
  
  
  
  
  #sigma1,sigma2,alpha1,alpha2,mu1,mu2,sigma_v1,sigma_v2,ro
  inits <- c(log(0.009),log(0.0091),log(0.2/(1-0.2)),log(0.2/(1-0.2)),0.052,0.051,log(0.0001),log(0.0001),0) #initial parameters for sigma,alpha,mu,sigma_c
  # use optim to find optimal parameters
  oppars <- optim(inits,
                  KFfit_tracker,
                  data=data,
                  # delete and paste in OTHER ARGUMENTS
                  # TO BE PASSED TO KFfit
                  optim=TRUE,
                  control=list(trace = 1, maxit = 3000),hessian=FALSE                 # ro
  )
  end <- Sys.time()
  cat("\n")
  cat("Time Taken",difftime(end,start,units="mins"),"\n")
  cat("\n")
  return(oppars)
  
  
  # Add the parameter tracking data to the output
  oppars$iteration_history <- iteration_data
  
  return(oppars)
  
}











opt=KFparest(data=Yt)
#plot(Yt)

opt$value #likelihood
opt$par


options(scipen = 999)
param_est=opt$par

#Actual values
c(exp(param_est[1]),exp(param_est[2]),exp(param_est[3])/(1+exp(param_est[3])),exp(param_est[4])/(1+exp(param_est[4])),param_est[5],param_est[6],exp(param_est[7]),exp(param_est[8]),param_est[9])  #sigma,alpha,mu,sigma_c
0.0189914205/(sqrt(0.148*0.172))

out = KFfit( param=opt$par,
             # model parameters sigma,alpha,mu
             data=Yt,
             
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
             na.rm=FALSE)
nn=length(Yt[,1])
nn
dev.off()
#par(mfrow=c(1,2))
#plot(1:nn,Yt,col="green",type='l')

#plot(1:nn,as.vector(out$fit),col=rgb(1, 0, 0, 0.5),type='l')
#polygon(c(1:nn,nn:1),c(out$fit+1.96*out$se.predict,rev(out$fit-1.96*out$se.predict)),border=NA,col='blue')



######
x_indices <- c(1:nn, rev(1:nn))

ukfit=out$fit[1,]
ukse=out$se.predict[1,]
out$se.predict
# Combine upper and lower bounds into one vector
upper_bound <- ukfit + 1.96 * ukse
lower_bound <- ukfit - 1.96 * ukse
bounds <- c(upper_bound, rev(lower_bound))
bounds
out$fit[1,]
out$fit
dev.off()
# Plot data and confidence interval
plot(1:nn, Yt[,1], col="black", ylim=c(min(lower_bound), max(upper_bound)))
lines(1:nn, out$fit[1,], col="red")
transparent_blue <- rgb(0, 0, 1, alpha = 0.5)
polygon(x_indices, bounds, col=transparent_blue,border = NA)
#####
legend("topright", 
       legend=c("Observed Data", "Fitted Line with opt params", "95% Confidence Interval"), 
       col=c( "black","red","blue"), 
       pch=c(20, NA, NA), 
       lwd=c(1, 1, NA), 
       fill=c(NA, NA, rgb(0, 0, 1, alpha=0.3)), 
       y.intersp=1.5, cex=0.8)
