import sys

if len(sys.argv)!=3:
  print("usage: python collate_expr.py <metadata> --counts|--RPKM",sys.stderr)
  sys.exit(-1)

headers,metadata = None,[]
for line in open(sys.argv[1]): 
  if line[0]=='#': continue
  w = line.rstrip().split('\t')
  if headers==None: 
    headers = {}
    for i,x in enumerate(w): headers[x] = i # hash from col header to col index
    continue
  metadata.append(w)

if 'sample' not in headers or 'exprfile' not in headers:
  print("error: metadata file must have columns called 'sample' and 'exprfile'",sys.stderr)
  sys.exit(-1)

samples,datasets,GeneInfo = [],[],[]
sampleCol = headers['sample']
exprfileCol = headers['exprfile']

for w in metadata:
  sample = w[sampleCol]
  exprfile = w[exprfileCol]
  samples.append(sample)
  Info,Counts,Rpkm  = [],[],[]
  for line in open(exprfile):
    if line[0]=='#': continue
    w = line.rstrip().split('\t')
    Info.append(w[:4])
    count,rpkm = float(w[4]),float(w[5])
    Counts.append(count)
    Rpkm.append(rpkm)
  GeneInfo = Info
  if "--counts" in sys.argv: datasets.append(Counts)
  elif "--RPKM" in sys.argv: datasets.append(Rpkm)
  else:
    print("error: second arg must be '--counts' or '--RPKM'",sys.stderr)
    sys.exit(-1)


headers = "ORF gene len(bp) strand".split()+samples
print('\t'.join(headers))

for i,Info in enumerate(GeneInfo):
  vals = [x[i] for x in datasets]
  vals = Info+vals
  print('\t'.join([str(x) for x in vals]))

  


  
