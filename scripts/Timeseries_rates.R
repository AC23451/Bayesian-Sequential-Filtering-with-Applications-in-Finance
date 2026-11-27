rm(list=ls())
#Decompose time series
rates=read.csv("DTB3.csv")
rates=na.omit(rates)  #note this is in percentages
rates$DTB3=rates$DTB3/100
library(dplyr)
library(forecast)
# Convert the date column from character to Date type
rates$observation_date <- as.Date(rates$observation_date, format = "%d/%m/%Y")
rates

# First, ensure the observation_date is in Date format
rates$observation_date <- as.Date(rates$observation_date)

# Sort the dataframe by date to ensure chronological order
rates <- rates[order(rates$observation_date), ]

# Create a time series object using the DTB3 column
# Specify the start parameter based on the first date in your dataset
# For daily data, you'll need to specify the year and the day of the year
first_date <- rates$observation_date[1]
start_year <- as.numeric(format(first_date, "%Y"))
start_day <- as.numeric(format(first_date, "%j"))

#  Daily frequency (365 or 252 for trading days)
#rates_ts <- ts(rates$DTB3, 
               start = c(1996, as.numeric(format(rates$observation_date[1], "%j"))), 
               frequency = 5/7)  # 252 trading days per year is standard for financial data
#decompose(rates_ts)

rates_ts
mod2=ts(rates$DTB3,start = c(1,1) , deltat=1)
decompose(mod2)
#
mod1=ts(rates$DTB3,start = 1 , deltat=1)
decompose(mod1)
#

class(rates$DTB3)
plot(decompose(rates_ts))

#Time series anlsysis of rates
rates_ts2=ts(rates$DTB3)
rates_ts2

#ACF,PACF
dev.off()
# Adjusting margins and layout
# Define the layout matrix, ensuring no overlapping
#Create a layout for the plots
layout(matrix(c(1, 1, 2, 3), 2, 2, byrow = TRUE))
plot(rates_ts2,type='o',xlab="Time ",ylab="Rate",main='3 month US T-Bill')
# Adjust margins for ACF and PACF plots
# Reduce margins to increase space
lines(rates_ts2,lty=2)
acf(rates_ts2, lag.max = 20,main="ACF")  # Specify max lags
pacf(rates_ts2, lag.max = 20,main="PACF")
#AR(1)?
#include acf,pacf graph?


#check most appropriate model


# Example time series data
# Replace 'your_time_series_data' with your actual time series object
data=rates_ts2
best_aic <- Inf
best_order <- c(0, 0, 0)

# Store AICs and orders
aic_values <- matrix(ncol = 4, nrow = 0)
colnames(aic_values) <- c("p", "d", "q", "AIC")

# Loop over possible values of p, d, and q
for (p in 0:5) {
  for (d in 0:3) {
    for (q in 0:5) {
      # Fit the ARIMA model
      model <- try(Arima(data, order = c(p, d, q)), silent = TRUE)
      
      # Check if the model was successfully fitted
      if (!inherits(model, "try-error")) {
        current_aic <- AIC(model)
        aic_values <- rbind(aic_values, c(p, d, q, current_aic))
        
        # Update the best model info
        if (current_aic < best_aic) {
          best_aic <- current_aic
          best_order <- c(p, d, q)
        }
      }
    }
  }
}

# Output the matrix of AIC values
print(aic_values)

# Output the best model's parameters and AIC
cat("Best model (p, d, q): (", best_order[1], ",", best_order[2], ",", best_order[3], ") with AIC: ", best_aic, "\n", sep="")

#best model
model1=arima(rates_ts2,order=c(5,0,4))
dev.off()
model1
summary(model1)
acf(model1)
####
arima_model <- auto.arima(rates_ts)
arima_model

dev.off()
# Adjusting margins and layout
# Define the layout matrix, ensuring no overlapping
#Create a layout for the plots
layout(matrix(c(1, 1, 2, 3), 2, 2, byrow = TRUE))
plot(model1$residuals,ylab="residuals",main="Series Residuals ARMA(5,4) ")
acf(residuals(model1),main="ACF")
pacf(residuals(model1),main="PACF")


install.packages("tseries")
library(tseries)
adf_result <- adf.test(rates_ts, alternative = "stationary")
adf_result

library(zoo)

# Convert to zoo time series first
rates_zoo <- zoo(rates$DTB3, as.Date(rates$observation_date))

# Convert to monthly or quarterly data to ensure enough periods for decomposition
rates_monthly <- aggregate(rates_zoo, as.yearmon, mean)

# Convert monthly zoo to time series
rates_monthly_ts <- ts(rates_monthly, frequency = 12)

# Now try decomposition
decompose_result <- decompose(rates_monthly_ts)
plot(decompose_result)

# Alternative robust decomposition
stl_result <- stl(rates_monthly_ts, s.window = "periodic")
plot(stl_result)

plot(stl_result)
