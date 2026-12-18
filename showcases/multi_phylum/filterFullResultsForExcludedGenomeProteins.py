import os
import sys

og_indir = '../OG_Listings/'
og_outdir = 'Full_OG_Listings_without_Excluded_Genome/'

for f in os.listdir(og_indir):
    with open(og_outdir + f, 'w') as outf:
        with open(og_indir + f) as of:
            for line in of:
                if 'KCBHFKDJ' in line: continue
                outf.write(line)

