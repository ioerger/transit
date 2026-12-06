import sys,numpy
import scipy.stats,scipy.linalg

STATES = "ES GD NE GA".split()

# first pass...

headers = []
data,fields = [],{}
all = []
Sats = {}
NZmeans = {}
Means = {}
TAs = {}
Consistency = {}
Calls = {}
for line in open(sys.argv[1]):
  line = line.strip()
  if line[0]=='#': headers.append(line); continue
  w = line.split('\t')
  nTA = int(w[3])
  if nTA==0: continue
  votes = [int(x) for x in w[4:8]]
  m = max(votes)
  consistency = m/float(nTA)
  id = w[0]
  Sats[id] = float(w[-3])
  NZmeans[id] = float(w[-2])
  ###Means[id] = Sats[id]*NZmeans[id] # is this correct?
  Means[id] = NZmeans[id] # is this correct?
  TAs[id] = nTA
  Calls[id] = w[-1]
  all.append(consistency)
  data.append(w)
  fields[id] = w
  Consistency[id] = consistency

Info = ["###### HMM confidence evaluation #####"]
Info.append("# avg gene-level consistency of HMM states: %s" % (round(numpy.mean(all),4)))

cons = numpy.mean(all)

IDs = [x[0] for x in data]

meanSats,meanNZmeans = {},{}
stdSats,stdNZmeans = {},{}
SatParams = {}
NZmeanParams = {}
MeanParams = {}

Info.append("# state statistics:")
for st in ["ES","GD","NE","GA"]:
  sub = list(filter(lambda id: Calls[id]==st,IDs))
  nzmeans = [NZmeans[id] for id in sub]
  sats = [Sats[id] for id in sub]
  means = [Means[id] for id in sub]

  meanSat = numpy.mean(sats)
  medSat = numpy.median(sats)
  meanNZmean = numpy.mean(nzmeans)
  stdSat = numpy.std(sats)
  stdNZmean = numpy.std(nzmeans)
  medNZmeans = numpy.median(nzmeans)
  iqrNZmeans = scipy.stats.iqr(nzmeans)
  meanMeans = -999 if len(means)==0 else numpy.median(means) # -999 if there are no GA genes, for example
  stdMeans = max(1.0,0.7314*scipy.stats.iqr(means)) # don't let stdev collapse to 0 for ES

  # model NZmean with robust Normal distribution: use median and IQR
  sigma = 0.7413*iqrNZmeans
  sigma = max(0.01,sigma) # don't let it collapse to 0
  NZmeanParams[st] = (medNZmeans,sigma)

  # model saturation as Beta distribution, fit by method of moments:
  # https://real-statistics.com/distribution-fitting/method-of-moments/method-of-moments-beta-distribution/
  alpha = meanSat*( (meanSat*(1.0-meanSat)/(stdSat*stdSat) - 1.0) )
  beta = alpha*(1.0-meanSat)/meanSat
  #SatParams[st] = (alpha,beta) # for Beta distribution, calc_probs3()
  SatParams[st] = (medSat,stdSat) # for Gaussian distribution, calc_probs5()
  MeanParams[st] = (meanMeans,stdMeans)

  #Info.append("# state=%s, median NZmean=%0.1f (std=%0.2f), median Sat=%0.3f (std=%0.2f)" % (st,medNZmeans,sigma,medSat,stdSat))

def normalize(L):
  tot = sum(L)
  return [x/float(tot) for x in L]

# prob of each state is joint prob over saturation (Beta) and NZmean (Normal)
# for all 4 states; uses globals

def calc_probs3(sats,nzmean):
  A,B = [],[]
  for st in STATES:
    alpha,beta = SatParams[st]
    meanNZmean,stdNZmean = NZmeanParams[st]
    A.append(scipy.stats.beta.pdf(sat,a=alpha,b=beta))
    B.append(scipy.stats.norm.pdf(nzmean,loc=meanNZmean,scale=stdNZmean))
  A = normalize(A)
  B = normalize(B)
  probs = [a*b for a,b in zip(A,B)]
  return normalize(probs)

# prob of each state is based Gaussian density for Mean count for each gene (combines Sat and NZmean)
# note: I probably should have done nzmean/sat, not sat*nzmean, to estimate the mean

def calc_probs4(sats,nzmean):
  probs = []
  for st in STATES:
    meanMeans,stdMeans = MeanParams[st]
    probs.append(0 if meanMeans<0 else scipy.stats.norm.pdf(sat*nzmean,loc=meanMeans,scale=stdMeans))
  return normalize(probs)

def calc_probs5(sat,nzmean):
  probs = []
  for st in STATES:
    m1,s1 = NZmeanParams[st]
    m2,s2 = SatParams[st]
    if s1<=0 or s2<=0: p = 0
    else: p = scipy.stats.norm.pdf(nzmean,loc=m1,scale=s1) * scipy.stats.norm.pdf(sat,loc=m2,scale=s2)
    probs.append(p)
  return normalize(probs)

##################################
# LDA (Fisher's Linear Discriminant)
# https://en.wikipedia.org/wiki/Linear_discriminant_analysis#Fisher's_linear_discriminant

Info.append('\t'.join("#state meanNZmean stdNZmean medNZmean iqrstdNZmean meanSat stdSat medSat iqrstdSat".split()))
for st in ["ES","GD","NE","GA"]:
  sub = list(filter(lambda id: Calls[id]==st,IDs))
  nzmeans = [NZmeans[id] for id in sub]
  sats = [Sats[id] for id in sub]
  vals = [st,round(numpy.mean(nzmeans),1),round(numpy.std(nzmeans),2)]
  vals +=   [round(numpy.median(nzmeans),1),round(0.7413*scipy.stats.iqr(nzmeans),2)]
  vals +=   [round(numpy.mean(sats),3),round(numpy.std(sats),3)]
  vals +=   [round(numpy.median(sats),3),round(0.7413*scipy.stats.iqr(sats),3)]
  Info.append('#'+'\t'.join([str(x) for x in vals]))

Mats = {}
LDm1 = {}
LDm2 = {}
for st in ["ES","GD","NE","GA"]:
  sub = list(filter(lambda id: Calls[id]==st,IDs))
  nzmeans = [NZmeans[id] for id in sub]
  sats = [Sats[id] for id in sub]

  # maybe the mean for ES should be high (non-zero), reflecting dispersion; recognized more by low Sat
  m1,m2 = numpy.mean(nzmeans),numpy.mean(sats)
  nzmeans = [x-m1 for x in nzmeans]
  sats = [x-m2 for x in sats]
  X = numpy.array([nzmeans,sats])
  mat = numpy.cov(X)

  #print(st); print(mat)
  Mats[st] = mat
  LDm1[st] = m1
  LDm2[st] = m2

Delta = {} # this is the w vector from the wiki page
Thresh = {}
for a,b in [("ES","GD"),("GD","NE"),("NE","GA")]:
  Amat = Mats[a]
  Am1,Am2 = LDm1[a],LDm2[a]
  Bmat = Mats[b]
  Bm1,Bm2 = LDm1[b],LDm2[b]
  vec = numpy.array([Bm1-Am1,Bm2-Am2]).transpose() # vector of difference between means of two states
  Sig = scipy.linalg.inv(Amat+Bmat)
  delta = Sig@vec # weighted by inverse of covariance matrix
  pooled_mean = 0.5*numpy.array([Am1+Bm1,Am2+Bm2]) # pooled mean of two states
  c = numpy.dot(delta,pooled_mean)

  #print("%s->%s, thresh=%s" % (a,b,c))
  #print("vec:  ",vec)
  #print("delta:",delta)
  Delta[(a,b)] = delta
  Thresh[(a,b)] = c

Confusion = {}
results = []
for id in IDs:
  call1 = Calls[id]
  nzmean,sat = NZmeans[id],Sats[id]
  m1,m2 = numpy.mean(nzmeans),numpy.mean(sats)
  nzmeans = [x-m1 for x in nzmeans]
  sats = [x-m2 for x in sats]

  Theta = [] # the discriminant value
  for a,b in [("ES","GD"),("GD","NE"),("NE","GA")]:
    vec = numpy.array([nzmean,sat])
    delta = Delta[(a,b)]
    theta = numpy.dot(delta,vec)
    theta -= Thresh[(a,b)]
    Theta.append(theta)

  call2 = "ambig"
  if Theta[0]>0 and Theta[1]>0 and Theta[2]>0: call2 = "GA"
  if Theta[0]>0 and Theta[1]>0 and Theta[2]<0: call2 = "NE"
  if Theta[0]>0 and Theta[1]<0 and Theta[2]<0: call2 = "GD"
  if Theta[0]<0 and Theta[1]<0 and Theta[2]<0: call2 = "ES"
  match = 1 if call1==call2 else 0
  if (call1,call2) not in Confusion: Confusion[(call1,call2)] = 0
  Confusion[(call1,call2)] += 1

  vals = fields[id]+[Consistency[id]]
  vals += [round(x,3) for x in Theta]
  vals += [call2,match]
  results.append(vals)

Info.append("#Confusion matrix:")
Info.append("#\t"+'\t'.join("ES GD NE GA ambig".split()))
for st in ["ES","GD","NE","GA"]:
  vals = [st]+[Confusion.get((st,x),0) for x in ["ES","GD","NE","GA","ambig"]]
  Info.append("#"+'\t'.join([str(x) for x in vals]))

matches = 0
for st in ["ES","GD","NE","GA"]: matches += Confusion.get((st,st),0)
mismatches = sum(Confusion.values())-matches
Info.append("# genes with matching calls: %s, inconsistent calls: %s" % (matches,mismatches))


###############
# print results

for line in headers[:-1]: print(line) # from HMM output file
for line in Info: print(line) # new info about LDA

newheaders = headers[-1].split('\t') # assume last comment line is column headers
newheaders += "consis ES->GD GD->NE NE->GA call2 match?".split()
print('\t'.join(newheaders))

for vals in results:
  print ('\t'.join([str(x) for x in vals]))

