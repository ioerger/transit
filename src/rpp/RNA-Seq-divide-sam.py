import sys

if len(sys.argv)<3 or sys.argv[-1] not in "pos neg".split():
  print("usage: python RNA-seq-divide-sam.py <.sam>+ pos|neg")
  sys.exit(0)

strand = sys.argv[-1]

cnt = 0
for file in sys.argv[1:-1]:
 for line in open(file):
  if line[0]=='@': continue
  cnt += 1
  if cnt%1000000==0: sys.stderr.write("%s\n" % cnt)
  line = line.rstrip()
  w = line.split('\t')
  if strand=="pos" and (w[1]=="0" or w[1]=="83" or w[1]=="163"): print(line)
  if strand=="neg" and (w[1]=="16" or w[1]=="99" or w[1]=="147"): print(line)
