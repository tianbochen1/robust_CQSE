source('fn2.R')
data <- readym("ym.xlsx")
tau = (5:95)/100
index = which(data$year<=2019)
data1 = data$count[index]

location = cbind(tau,rep(0,length(tau)))
n <- length(data1)
freq <- c(0:(n-1))/n
freq <- freq[freq>0 & freq<0.5]
q1 <- lap.spec.new2(data1,freq,tau,intercept=T,type=1,n.cores=16)
# q1 = spec.normalize(q1)


res = fit_sdf(q1, tau, freq,
              r = 5, K = 100,
              dia = 0.4, gamma = 0.1,
              cv = F,
              lambda1= 2,lambda2 = 0.1, )

par(mar=c(3.8,3.8,1.5,2),mgp=c(2,0.5,0))
set.panel(1,1)
n <- length(data1)
X <- seq(2013, 2019, length.out = n)
plot(X, data1 ,type='l',xaxt="n",yaxt="n",xlab='',ylab='', xlim = c(2013,2019))
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
title(xlab="Year",ylab='Arrivals', line=2, cex.lab=1.2)

plot(1:365, data1[1:365] ,type='l',xaxt="n",yaxt="n",xlab='',ylab='',xlim=c(1,365))
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
title(xlab="Day",ylab='Arrivals: 2013', line=2, cex.lab=1.2)

# image(res$omega[1:639], tau,  q1[1:639,],xaxt="n",yaxt="n",xlab='',ylab='',col=tim.colors())
# axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
# title(xlab='Freq',ylab='Quantile', line=2, cex.lab=1.2)

image(res$omega[1:639], tau,  res$sdfhat[1:639,],xaxt="n",yaxt="n",xlab='',ylab='',col=tim.colors())
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
title(xlab='Freq',ylab='Quantile', line=2, cex.lab=1.2)


den = density(data1)
plot(den$x,den$y,type='l',xaxt="n",yaxt="n",xlab='',ylab='')
lines(x=rep(quantile(data1,0.9),100), y=seq(from=0,to=8e-5,length.out=100),col='red')
lines(x=rep(quantile(data1,0.1),100), y=seq(from=0,to=8e-5,length.out=100),col='blue')
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
title(xlab="x",ylab='Density', line=2, cex.lab=1.2)
legend("topright", c('Density','0.1 quantile','0.9 quantile'),inset = 0.01,
       lty=c(1, 1),  col=c( "black", "blue",'red'),
       seg.len=2)
grid()

########################eeg
tau=(5:95)/100
library(R.matlab)
data = readMat('Patient-3_seizure-2_Q5-Q6_17-21.mat')
data = data$tmpdata
data = data[1,1000:4000]
location =  tau
n = length(data)
pg = (1/n)*(abs(fft(data)[2:301]))^2
pgsmo = smooth.spline(pg)$y
freq <- c(0:(n-1))/n
freq <- freq[freq>0 & freq<0.1]
q1 <- lap.spec.new2(data,freq,tau,intercept=T,type=1,n.cores=1)
# q2 = spec.normalize(q1)
reseeg = fit_sdf(q1, location, freq,
              r = 5, K = 50,
              dia = 0.3, gamma = 0.2,
              cv = F,
              lambda1= 2,lambda2 = 0.1, )

image.plot(reseeg$omega, tau,  reseeg$sdfhat)


################sp500#################
tau=(5:95)/100
data = read.csv('sp.csv')
data = data$Close[14540:22103]
data = diff(log(data))
n <- length(data)
freq <- c(0:(n - 1)) / n 
freq <- freq[freq>0 & freq <0.025]
q1 = lap.spec.new2(data,freq,tau,intercept=T,type=1,n.cores=1)
q1 = spec.normalize(q1)

ressp = fit_sdf(q1, tau, freq,
                 r = 3, K = 6,
                 dia = 0.3, gamma = 0.2,
                 cv = F,
                 lambda1= 2,lambda2 = 1, )
image.plot(ressp$sdfhat)