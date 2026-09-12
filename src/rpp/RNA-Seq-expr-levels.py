import sys

def read_genes(fname,descriptions=False):
  genes = []
  for line in open(fname):
    w = line.rstrip().split('\t')
    data = [int(w[1])-1,int(w[2])-1,w[8],w[7],w[3]]
    if descriptions==True: data.append(w[0])
    genes.append(data)
  return genes

if len(sys.argv)<5:
  print("usage: python RNA-Seq-expr-levels.py <prot_table> <pos.cov> <neg.cov> <readlen>")
  sys.exit(0)

W = int(sys.argv[4])
trunc = 100000

genes = read_genes(sys.argv[1])
n = len(genes)

pos,neg = [],[]

# assume cov files have all coords

totcov = 0
for line in open(sys.argv[2]):
  w = line.split()
  c = int(w[1])
  pos.append(min(trunc,c))
  totcov += c

for line in open(sys.argv[3]):
  w = line.split()
  c = int(w[1])
  neg.append(min(trunc,c))
  totcov += c

# convert coverage (nucs) to fractional read count
rcpos = [x/float(W) for x in pos] 
rcneg = [x/float(W) for x in neg]

psum,nsum = sum(rcpos),sum(rcneg)
#tot = psum+nsum # this is how I used to do it, summed over all sites

results,hash = [],{}
#for start,end,rv,gene,strand in genes:
#  #if strand=='+': data,tot = pos,psum
#  #else: data,tot = neg,nsum
#  if strand=='+': data = rcpos
#  else: data = rcneg
#  c = sum(data[start:end]) 
#  rpkm = c/float(1e-9*tot*(end-start+1)) 
#  #print "%s\t%s\t%s\t%0.1f" % (rv,gene,int(c/float(W)),rpkm)
#  results.append((rpkm,rv,c))
#  hash[rv] = rpkm,c

# on 12/17/20, I changed how tot is computed for calculating RPKMs
# previous method summed coverage over all sites in genome (though truncated)
# now I sum only cov within genes
# previous projects to consider: otsA, biotin, LepA? Rip1/phenanthroline

sums = []
for start,end,rv,gene,strand in genes:
  if strand=='+': data = rcpos
  else: data = rcneg
  c = sum(data[start:end]) 
  sums.append(c)

tot = sum(sums) # only in coding regions

for i in range(len(sums)):
  c = sums[i]
  start,end,rv,gene,strand = genes[i]
  rpkm = c/float(1e-9*tot*(end-start+1)) 
  results.append((rpkm,rv,c))
  hash[rv] = rpkm,c

results.sort()

print(' '.join(["# python3"]+sys.argv))
print("# readlen=%s, trunc=%s" % (W,trunc))
print("# reads mapping to ORFs=%0.1f" % tot)
mean = sum([x[0] for x in results])/float(n)
median = results[int(n/2)][0]
print("# RPKM: median=%0.1f, mean=%0.1f, max=%0.1f" % (median,mean,results[n-1][0]))

for start,end,rv,gene,strand in genes:
  rpkm,c = hash[rv]
  vals = [str(x) for x in [rv,gene,end-start+1,strand]]+['%0.1f' % x for x in [c,rpkm]] 
  print('\t'.join(vals))
