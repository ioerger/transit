import sys,re

# assumes file has one seq in fasta format (e.g. skip first line with '>')

def read_genome(filename):
  s = ""
  n = 0
  for line in open(filename):
    if n==0: n = 1 # skip first
    else: s += line[:-1]
  return s

genome = read_genome(sys.argv[1])
counts = {}
for i in range(len(genome)): counts[i] = 0

# TRUNC?
# SOFTCLIP? ignore; drop both reads?
# MINLEN?
# applyPEconstraint?

# returns list of pairs: (num,let)

def parse_cigar(cigar):
  parts = re.findall(r"(\d+)?([A-Za-z])?", cigar)[:-1] # pairs of (number,letter)
  parts = [(int(cnt),let) for cnt,let in parts]
  return parts

totreads,nmatches,indels,softclips = 0,0,0,0
for line in open(sys.argv[2]):
  if line[0]=='@': continue
  w = line.rstrip().split('\t')
  code,cigar = int(w[1]),w[5]
  coord,seq = int(w[3])-1,w[9]
  n = len(seq)

  reads_of_pair_mapped = 0;
  if code==0 or code==16: reads_of_pair_mapped = 1 # single-end read mapped
  if code%16==9: reads_of_pair_mapped = 1 # this read only; mate is unmapped
  if code%16==3: reads_of_pair_mapped = 2 # both the read and its mate mapped

  applyPEconstraint = True
  if applyPEconstraint==True and reads_of_pair_mapped!=2: continue
  if applyPEconstraint==False and reads_of_pair_mapped==0: continue

  strand = 'F'
  if (code>>4)%2==1: strand = 'R'

  totreads += 1
  if totreads%100000==0: sys.stderr.write("%s\n" % totreads)
  if 'S' in cigar: softclips += 1
  if 'I' in cigar or 'D' in cigar: indels += 1
  else: nmatches += 1

  gsize = 0
  parts = parse_cigar(cigar) 
  for i,(cnt,let) in enumerate(parts):
    if let in "MD": gsize += cnt
    # I: simply don't count it
    # S: softclipped ends get trimmed; don't change start, don't add to gsize

  # should I require gsize>=50?

  VERBOSE = False
  if VERBOSE:
    vals = [code,cigar,coord,gsize,strand]
    print('\t'.join([str(x) for x in vals]))
    print(parts)
    print(seq)
    print(genome[coord:coord+gsize])

  for i in range(coord,coord+gsize): counts[i] += 1

for i in range(len(genome)):
  print("%s %s" % (str(i+1),counts[i]))

sys.stderr.write("totreads=%s, nmatches=%s, indels=%s, softclips=%s\n" % (totreads,nmatches,indels,softclips))
