import os
import sys

scc_dir = os.path.abspath('SCC_OG_Listings/') + '/'
cga_dir = os.path.abspath('FAMSA2_CG_Alignments/') + '/'

for f in os.listdir(scc_dir):
    m = '.'.join(f.split('.')[:-1])
    #if not m.startswith('bofasa'): continue
    outdir = cga_dir + m + '/'
    os.system('mkdir ' + outdir)
    os.system('python createFAMSA2Alignments.py ' + scc_dir + f + ' ' + outdir)
