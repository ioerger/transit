args <- commandArgs(trailingOnly = TRUE)

data = read.table(args[1],comment='#',head=F,sep='\t',fill=T,quote='"')

colSat = 9
colNZmean = 10
colCall1 = 11
colCall2 = 16

par(mfrow=c(2,2))

nzmeans = data[,colNZmean]
sats = data[,colSat]

plot(nzmeans,sats)

plot(log10(nzmeans+1),log(sats/(1-sats)))

##################

mapcolors = function(calls)
{
  temp = calls
  temp[temp=="ambig"] = 1
  temp[temp=="ES"] = 2
  temp[temp=="GD"] = 3
  temp[temp=="NE"] = 4
  temp[temp=="GA"] = 7
  return(temp)
}


call1 = data[,colCall1]
call2 = data[,colCall2]
NZmean = data[,colNZmean]
Sat = data[,colSat]

plot(log10(NZmean+1),log(Sat/(1.-Sat)),xlab="log10(NZmean)",ylab="logit(Saturation)",col=mapcolors(call1),pch=20,main="Original calls")

plot(log10(NZmean+1),log(Sat/(1.-Sat)),xlab="log10(NZmean)",ylab="logit(Saturation)",col=mapcolors(call2),pch=20,main="LDA model")

####################################
####################################

# re-plot it for comparison
plot(log10(NZmean+1),log(Sat/(1.-Sat)),xlab="log10(NZmean)",ylab="logit(Saturation)",col=mapcolors(call2),pch=20,main="LDA model")

temp = data[data[,9]==1,] # matched calls

call1 = temp[,colCall1]
call2 = temp[,colCall2]
NZmean = temp[,colNZmean]
Sat = temp[,colSat]

logYLIM = c(-4,4)
logXLIM = c(0,3)

#plot(log10(NZmean+1),log(Sat/(1-Sat)),xlab="log10(NZmean)",ylab="logit(Saturation)",col=mapcolors(call1),pch='.',xlim=logXLIM,ylim=logYLIM,main="Mis-matched calls")

##################

#par(new=T)

temp = data[data[,colCall2+1]==0,] # mismatched

call1 = temp[,colCall1]
call2 = temp[,colCall2]
NZmean = temp[,colNZmean]
Sat = temp[,colSat]

plot(log10(NZmean+1),log(Sat/(1-Sat)),xlab="log10(NZmean)",ylab="logit(Saturation)",col=mapcolors(call1),pch='x',xlim=logXLIM,ylim=logYLIM,main="Inconsistent calls")
