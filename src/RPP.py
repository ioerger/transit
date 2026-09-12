import sys,os,shutil

DIR = os.path.dirname(os.path.abspath(__file__))

def message(m): print("[RPP] "+m)

def usage():
  print("Usage: python RPP.py <fastq1> <fastq2> <ref.fna> <ref.prot_table> <output_base_filename> [--bwa <path_to_bwa_executable>] [--MAX_READS <N>]",sys.stderr)
  sys.exit(0)

if len(sys.argv)<5: usage()

fq1 = sys.argv[1]
fq2 = sys.argv[2]
GENOME = sys.argv[3]
PROT_TABLE = sys.argv[4]
BASE = sys.argv[5]

# should I check that first 4 args are actually files that exist?
for i in range(4):
  if not os.path.isfile(sys.argv[i+1]):
    print("error: the first 4 args must be files that exist; what is %s?" % sys.argv[1],sys.stderr)
    usage()

if fq1.endswith(".gz"):
  cmd = f"gunzip -k {fq1}"
  message("running: "+cmd)
  os.system(cmd)
  fq1 = fq1[:-3]

if fq2.endswith(".gz"):
  cmd = f"gunzip -k {fq2}"
  message("running: "+cmd)
  os.system(cmd)
  fq2 = fq2[:-3]

with open(fq1) as fil: # make sure it closes
  skip = 4
  for line in fil:
    skip -= 1
    if skip==0: READLEN = len(line.rstrip()); break
message("read length=%s bp" % READLEN) # assume all reads are the same length

if "--bwa" in sys.argv:
  BWA = sys.argv[sys.argv.index("--bwa")+1]
else:
  BWA = shutil.which("bwa") # bwa must be in $PATH
  if BWA==None: sys.stderr.write("'bwa' must be in $PATH"); sys.exit(-1)
message("using: %s" % BWA)

MAX_READS = None
if "--MAX_READS" in sys.argv:
  MAX_READS = int(sys.argv[sys.argv.index("--MAX_READS")+1])

# I could also have called 'head' as shell command; but will ">!" work the same in different shells?
#  rpp1 = f"{BASE}.RPP1.fastq"
#  cmd = "head -%s %s >! %s" % (4*MAX_READS,fq1,rpp1)
#  message("running: "+cmd)
#  os.system(cmd)
#  fq1 = rpp1

if MAX_READS!=None:
  rpp1 = f"{BASE}.RPP1.fastq"
  fil = open(rpp1,"w+") # new name for reads
  n = 0
  for line in open(fq1): # might have been gunzipped
    n += 1
    if n>=4*MAX_READS: break
    fil.write(line)
  fil.close()
  fq1 = rpp1

  # this assumes reads are in the same order
  rpp2 = f"{BASE}.RPP2.fastq"
  fil = open(rpp2,"w+")
  n = 0
  for line in open(fq2):
    n += 1
    if n>=4*MAX_READS: break
    fil.write(line)
  fil.close()
  fq2 = rpp2
    
if not os.path.exists(f"{GENOME}.bwt"):
  cmd = f"{BWA} index {GENOME}"
  message("running: "+cmd)
  os.system(cmd)

#####################

sai1 = f"{BASE}.sai1"
sai2 = f"{BASE}.sai2"
sam = f"{BASE}.sam"
sampos = f"{BASE}.pos.sam"
samneg = f"{BASE}.neg.sam"
posdat = f"{BASE}.pos.cov"
negdat = f"{BASE}.neg.cov"
expr = f"{BASE}.expr.txt"

cmd = f"{BWA} aln {GENOME} {fq1} > {sai1}"
message("running: "+cmd)
os.system(cmd)

cmd = f"{BWA} aln {GENOME} {fq2} > {sai2}"
message("running: "+cmd)
os.system(cmd)

cmd = f"{BWA} sampe {GENOME} {sai1} {sai2} {fq1} {fq2} > {sam}"
message("running: "+cmd)
os.system(cmd)

cmd = f"python3 {DIR}/rpp/RNA-Seq-divide-sam.py {sam} pos > {sampos}"
message("running: "+cmd)
os.system(cmd)

cmd = f"python3 {DIR}/rpp/RNA-Seq-divide-sam.py {sam} neg > {samneg}"
message("running: "+cmd)
os.system(cmd)

cmd = f"python3 {DIR}/rpp/sam2cov.py {GENOME} {sampos} > {posdat}"
message("running: "+cmd)
os.system(cmd)

cmd = f"python3 {DIR}/rpp/sam2cov.py {GENOME} {samneg} > {negdat}"
message("running: "+cmd)
os.system(cmd)

cmd = f"python3 {DIR}/rpp/RNA-Seq-expr-levels.py {PROT_TABLE} {posdat} {negdat} {READLEN} > {expr}"
message("running: "+cmd)
os.system(cmd)

message(f"done. created {expr}")
