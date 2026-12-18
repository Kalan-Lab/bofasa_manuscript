#!/usr/bin/env python3
"""
Program: contextCrawler
Author: Rauf Salamzade
Affiliation: University of Wisconsin - Madison

Decorates each internal node of a gene tree with the context conservation of the
genes (leaves) below it, computed as in 'bofasa run' (v1.3.x): for each instance,
the distinct neighbor OGs within the surrounding window (-sr) are collected, and

    context conservation score = avg. distinct neighbor OGs per instance /
                                 total distinct neighbor OGs across instances

Scores are also standardized by the median score of the protein ortholog groups
with the same number of proteins (if at least -mo such OGs have a score).
"""

import argparse
import os
import statistics
import sys
from collections import defaultdict
from operator import itemgetter
from typing import Any, Dict, List, Optional, Set, Tuple

from ete3 import Tree

try:
    from rich_argparse import RawTextRichHelpFormatter as HelpFormatter
except ImportError:
    HelpFormatter = argparse.RawTextHelpFormatter

FEATURES = [
    'context_conservation_score',
    'context_conservation_score_standardized',
    'context_conservation_score_complete',
    'total_distinct_neighbor_ogs',
    'total_distinct_neighbor_ogs_complete',
    'avg_distinct_neighbor_ogs',
    'avg_distinct_neighbor_ogs_complete',
    'num_instances',
    'num_complete_instances',
]


def create_parser():
    """Parse arguments"""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=HelpFormatter)
    parser.add_argument(
        '-g', '--gene-tree', required=True,
        help='Gene tree file in Newick format where leaf labels are locus tags of genes as they\n'
             'appear in the bofasa results (labels like "<sample>|<locus tag>", as written by\n'
             'extract_og_sequences.py, are also accepted).',
    )
    parser.add_argument(
        '-m', '--og-matrix', required=True,
        help='Sample - protein ortholog matrix produced as a final result by bofasa run\n'
             '(Final_Results/Protein_Ortholog_Groups.tsv).',
    )
    parser.add_argument(
        '-c', '--con-tsv', required=True,
        help='Context conservation file from bofasa run results\n'
             '(Surrounding_Context_Information/OrthoGroup_Contexts.tsv).',
    )
    parser.add_argument('-p', '--prep-dir', required=True, help='Path to the bofasa prep results directory.')
    parser.add_argument('-o', '--output-file', required=True, help='Output file of decorated phylogeny in Newick (NHX) format.')
    parser.add_argument(
        '-sr', '--surrounding-bp', type=int, default=None,
        help='Context window in bp on each side of a gene. By default, the value used by bofasa\n'
             'run (from its Parameter_Inputs.txt), or 10000 if it cannot be found.',
    )
    parser.add_argument(
        '-mo', '--min-ogs-for-standardization', type=int, default=20,
        help='Minimum number of OGs with the same number of proteins (and a context conservation\n'
             'score) needed to standardize a node\'s score [Default is 20].',
    )
    return parser.parse_args()


def validate_file(path: str) -> str:
    if not os.path.isfile(path):
        sys.stderr.write(f'Issues with validating the file {path} exists!\n')
        sys.exit(1)
    return os.path.abspath(path)


def surrounding_bp_from_run(og_matrix_file: str) -> Optional[int]:
    """The -sr value used by bofasa run, from <run dir>/Parameter_Inputs.txt."""
    run_dir = os.path.dirname(os.path.dirname(og_matrix_file))
    param_file = os.path.join(run_dir, 'Parameter_Inputs.txt')
    if os.path.isfile(param_file):
        with open(param_file) as handle:
            for line in handle:
                ls = line.rstrip('\n').split('\t')
                if len(ls) >= 2 and ls[0] == 'Surrounding BP for syntenic conservation assessment':
                    try:
                        return int(ls[1])
                    except ValueError:
                        return None
    return None


def load_og_matrix(og_tsv_file: str) -> Tuple[Dict[str, str], Dict[str, str]]:
    """gene -> OG and gene -> sample from Protein_Ortholog_Groups.tsv."""
    gene_to_og: Dict[str, str] = {}
    gene_to_sample: Dict[str, str] = {}
    with open(og_tsv_file) as handle:
        samples = handle.readline().rstrip('\n').split('\t')[1:]
        for line in handle:
            ls = line.rstrip('\n').split('\t')
            for sample, gs in zip(samples, ls[1:]):
                for g in gs.split(','):
                    g = g.strip()
                    if g:
                        gene_to_og[g] = ls[0]
                        gene_to_sample[g] = sample
    return gene_to_og, gene_to_sample


def load_coords_files(bofasa_prep_dir: str) -> Dict[str, str]:
    """sample -> BED coordinate file, from Info_on_Input_Genome_Files.txt."""
    sample_to_coords_file: Dict[str, str] = {}
    with open(os.path.join(bofasa_prep_dir, 'Info_on_Input_Genome_Files.txt')) as handle:
        for i, line in enumerate(handle):
            if i == 0 or not line.strip():
                continue
            ls = line.rstrip('\n').split('\t')
            sample_to_coords_file[ls[0]] = os.path.join(bofasa_prep_dir, ls[3])
    return sample_to_coords_file


def gene_contexts(
    genes: Set[str],
    gene_to_og: Dict[str, str],
    gene_to_sample: Dict[str, str],
    sample_to_coords_file: Dict[str, str],
    surrounding_bp: int,
) -> Dict[str, Tuple[List[str], bool, str]]:
    """
    Context of each gene, as determined by bofasa run (v1.3.x extract_gene_contexts):
    gene -> (neighbor OGs upstream then downstream, near scaffold edge?, context string).

    The context of a gene does not depend on which other genes it is grouped with,
    so it is computed once per gene and reused for every node of the tree.

    Changes relative to the bofasa v1.2 logic:
    - Neighbors without an OG assignment are skipped and the walk continues. In v1.2
      the missing OG raised an exception that ended the walk and wrongly flagged the
      instance as near a scaffold edge.
    """
    sample_genes: Dict[str, Set[str]] = defaultdict(set)
    for g in genes:
        if g in gene_to_sample:
            sample_genes[gene_to_sample[g]].add(g)

    contexts: Dict[str, Tuple[List[str], bool, str]] = {}
    for sample, focal in sample_genes.items():
        coords_file = sample_to_coords_file.get(sample)
        if not coords_file or not os.path.isfile(coords_file):
            continue

        # BED: scaffold, start, end, name, edge flag ('0' = within 1 kb of a scaffold
        # edge, else '1'), strand - coordinates are 1-based, inclusive
        scaffold_features: Dict[str, List[list]] = defaultdict(list)
        with open(coords_file) as handle:
            for line in handle:
                line = line.strip()
                if not line:
                    continue
                scaffold, start, end, name, score, strand = line.split('\t')[:6]
                scaffold_features[scaffold].append([int(start), int(end), name, score, strand])

        for scaffold, features in scaffold_features.items():
            feats = sorted(features, key=itemgetter(0))
            for idx, cds in enumerate(feats):
                if cds[2] not in focal:
                    continue
                left_boundary = cds[0] - surrounding_bp
                right_boundary = cds[1] + surrounding_bp
                left: Set[Tuple[str, str, int]] = set()
                right: Set[Tuple[str, str, int]] = set()
                near_edge = cds[3] == '0'

                # Walk left
                j = idx - 1
                while True:
                    if j < 0:
                        near_edge = True
                        break
                    nb = feats[j]
                    if nb[1] < left_boundary:
                        near_edge = near_edge or nb[3] == '0'
                        break
                    if nb[3] == '0' and nb[0] < left_boundary:
                        near_edge = True
                    if nb[2] in gene_to_og:
                        left.add((nb[2], gene_to_og[nb[2]], nb[0]))
                    if nb[0] < left_boundary:
                        break
                    j -= 1

                # Walk right
                j = idx + 1
                while True:
                    if j >= len(feats):
                        near_edge = True
                        break
                    nb = feats[j]
                    if nb[0] > right_boundary:
                        near_edge = near_edge or nb[3] == '0'
                        break
                    if nb[3] == '0' and nb[1] > right_boundary:
                        near_edge = True
                    if nb[2] in gene_to_og:
                        right.add((nb[2], gene_to_og[nb[2]], nb[0]))
                    if nb[1] > right_boundary:
                        break
                    j += 1

                # Upstream/downstream relative to the gene's strand
                left_ogs = [x[1] for x in sorted(left, key=itemgetter(2))]
                right_ogs = [x[1] for x in sorted(right, key=itemgetter(2))]
                upstream, downstream = (left_ogs, right_ogs) if cds[4] == '+' else (right_ogs, left_ogs)

                context = ('I:' if near_edge else 'C:') + ', '.join(upstream + [gene_to_og.get(cds[2], 'NA')] + downstream)
                contexts[cds[2]] = (upstream + downstream, near_edge, context)
    return contexts


def context_conservation(genes: Set[str], contexts: Dict[str, Tuple[List[str], bool, str]]) -> Dict[str, Any]:
    """Context conservation of a gene set (same formula as the per-OG scores of bofasa run)."""
    surrounding_nogs: Set[str] = set()
    completed_surrounding_nogs: Set[str] = set()
    context_nogs: List[int] = []
    context_nogs_complete: List[int] = []
    num_complete = 0
    for g in sorted(genes):
        if g not in contexts:
            continue
        neighbor_ogs, near_edge, _ = contexts[g]
        seen = set(neighbor_ogs)
        surrounding_nogs |= seen
        if not near_edge:
            completed_surrounding_nogs |= seen
            num_complete += 1
        context_nogs.append(len(seen))
        context_nogs_complete.append(0 if near_edge else len(seen))

    total_nog = len(surrounding_nogs)
    total_nog_complete = len(completed_surrounding_nogs)
    avg_nog = round(statistics.mean(context_nogs), 2) if context_nogs else 0.0
    avg_nog_complete = round(statistics.mean(context_nogs_complete), 2) if context_nogs_complete else 0.0
    return {
        'context_conservation_score': round(avg_nog / total_nog, 2) if total_nog > 0 else 'NA',
        'context_conservation_score_complete': round(avg_nog_complete / total_nog_complete, 2) if total_nog_complete > 0 else 'NA',
        'total_distinct_neighbor_ogs': total_nog,
        'total_distinct_neighbor_ogs_complete': total_nog_complete,
        'avg_distinct_neighbor_ogs': avg_nog,
        'avg_distinct_neighbor_ogs_complete': avg_nog_complete,
        'num_instances': len(context_nogs),
        'num_complete_instances': num_complete,
    }


def expected_scores_by_og_size(con_tsv_file: str, min_ogs: int) -> Dict[int, float]:
    """Median context conservation score of the OGs with each number of proteins (NA scores skipped)."""
    scores: Dict[int, List[float]] = defaultdict(list)
    with open(con_tsv_file) as handle:
        header = handle.readline().rstrip('\n').split('\t')
        n_col = header.index('Number of protein in OG')
        s_col = header.index('Context conservation score')
        for line in handle:
            ls = line.rstrip('\n').split('\t')
            if ls[s_col] in ('NA', ''):
                continue
            scores[int(ls[n_col])].append(float(ls[s_col]))
    return {n: statistics.median(v) for n, v in scores.items() if len(v) >= min_ogs}


def leaf_gene(label: str) -> str:
    """Locus tag of a leaf label ('<locus tag>' or '<sample>|<locus tag>')."""
    return label.strip().split('|')[-1]


def main():
    myargs = create_parser()

    gene_tree_file = validate_file(myargs.gene_tree)
    og_matrix_file = validate_file(myargs.og_matrix)
    con_tsv_file = validate_file(myargs.con_tsv)
    if not os.path.isdir(myargs.prep_dir):
        sys.stderr.write(f'Issues with validating the directory {myargs.prep_dir} exists!\n')
        sys.exit(1)
    bofasa_prep_dir = os.path.abspath(myargs.prep_dir)

    surrounding_bp = myargs.surrounding_bp
    if surrounding_bp is None:
        surrounding_bp = surrounding_bp_from_run(og_matrix_file) or 10000
    sys.stderr.write(f'Using a context window of {surrounding_bp} bp\n')

    gene_to_og, gene_to_sample = load_og_matrix(og_matrix_file)
    sample_to_coords_file = load_coords_files(bofasa_prep_dir)
    expected = expected_scores_by_og_size(con_tsv_file, myargs.min_ogs_for_standardization)

    gt = Tree(gene_tree_file, format=1)
    leaf_genes = {leaf_gene(l.name) for l in gt.get_leaves() if l.name.strip()}
    contexts = gene_contexts(leaf_genes, gene_to_og, gene_to_sample, sample_to_coords_file, surrounding_bp)
    missing = sorted(leaf_genes - set(contexts))
    if missing:
        sys.stderr.write(
            f'Warning: {len(missing)} leaf gene(s) not found in the bofasa results and ignored: '
            + ', '.join(missing[:10]) + (' ...' if len(missing) > 10 else '') + '\n'
        )

    for n in gt.traverse('postorder'):
        if n.is_leaf():
            continue
        genes = {leaf_gene(l.name) for l in n.get_leaves() if l.name.strip()}
        results = context_conservation(genes, contexts)
        score = results['context_conservation_score']
        exp = expected.get(results['num_instances'])
        if score != 'NA' and exp:
            results['context_conservation_score_standardized'] = round(score / exp, 4)
        for feature in FEATURES:
            if feature in results:
                n.add_feature(feature, results[feature])

    gt.write(format=1, outfile=myargs.output_file, features=FEATURES, format_root_node=True)
    sys.stderr.write(f'Wrote decorated tree to {myargs.output_file}\n')


if __name__ == '__main__':
    main()

