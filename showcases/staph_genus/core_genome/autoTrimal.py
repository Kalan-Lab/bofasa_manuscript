import os
import sys

indir = os.path.abspath(sys.argv[1]) + '/'
outdir = os.path.abspath(sys.argv[2]) + '/'

for m in os.listdir(indir):
    method_dir = indir + m + '/'
    method_out_dir = outdir + m + '/'
    os.system('mkdir ' + method_out_dir)
    for f in os.listdir(method_dir):
        if not f.endswith('.msa.faa'): continue
        os.system('trimal -in ' + method_dir + f + ' -out ' + method_out_dir + f + ' -strict')
        if os.path.isfile(method_out_dir + f) and os.path.getsize(method_out_dir + f) == 0: 
            os.system('rm ' + method_out_dir + f)
