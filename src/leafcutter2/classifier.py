#!/bin/env python3
# SpliceJunctionClassified V0.2 (Updated Apr 2025)
# Written by Yang Li Nov-2023
# NOTE: 2024-08-30 This version takes in GTF file and perind_file from previous leafcutter2 steps. 
# GTF coordinates are kept as 1-based like GTF. Perind count files are BED formatted, and converted into leafcutter 1 format immediately after having read in the ClassifierClassifySpliceJunction( function. (chrom, BEDstart, BEDend) to (chrom, BEDstart, BEDend +1). 
# After solving for NMD, intron junctions are revereted back to chrom, BEDstart, BEDend before writing into text output.


import os
from leafcutter2._junctions import read_gzip
import hashlib
import pickle
import logging
from bisect import bisect_left, bisect_right
from leafcutter2._coding import exon_reader, reference
from leafcutter2._kernels import gtf_values
from statistics import median, multimode
from itertools import takewhile


logger = logging.getLogger(__name__)

def tx_by_gene(gtf_annot, gene_type, transcript_type, gene_name, transcript_name):
    return _read_tables(gtf_annot, transcript_type, gene_name, transcript_name,
                        annotation=False, nmd=False)[1]


def NMD_tx(gtf_annot, gene_type, transcript_type, gene_name, transcript_name):
    return _read_tables(gtf_annot, transcript_type, gene_name, transcript_name,
                        annotation=False, tx=False)[2]


def ptc_pos_from_prot(prot, sub):
    to_return = []
    start = 0
    while True:
        start = prot.find(sub, start)
        if start == -1: return to_return
        else:
            to_return.append(start)
        start += 1


def _matching_transcripts(junc, transcripts, reverse):
    for name, coords in transcripts.items():
        # The last matching genomic junction wins, even when it does not fit.
        for i in range(len(coords) - 2, 0, -2):
            if junc[0] == coords[i - 1] or junc[1] == coords[i]:
                if junc[0] > coords[i - 2] and junc[1] < coords[i + 1]:
                    s = list(coords)
                    s[i - 1:i + 1] = junc
                    if reverse:
                        s.reverse()
                    yield name, s
                break


def _rules(failing, name, transcripts, strand, chrom, fa, nmd, cutoff, long_cutoff,
           nuc_only=False):
    """Evaluate the three auxiliary tables using the same translated exons."""
    ptc, distances, lengths = [], [], []
    before, after = {}, {}
    nuc, ejc = [], []
    exon = exon_reader(fa, chrom, strand)
    for junc in failing:
        tx = transcripts[name]
        # The nucleotide rule stops at the first NMD transcript, regardless
        # of whether that particular transcript matches the junction.
        blocked = not tx.keys().isdisjoint(nmd.get(name, ()))
        if blocked and nuc_only:
            break_at = next(key for key in tx if key in nmd[name])
            tx = dict(takewhile(lambda item: item[0] != break_at, tx.items()))
        prev, following, dist, lens, ejcs = [], [], [], [], []
        for _, s in _matching_transcripts(junc, tx, strand == '-'):
            carry = ''
            short = True
            first = True
            for i in range(0, len(s) - 1, 2):
                a, b = s[i], s[i + 1]
                if a > b:
                    a, b = b, a
                if b - a > cutoff:
                    break
                if b - a > long_cutoff:
                    short = False
                carry, distance, size = exon(a, b, carry)
                if distance is None:
                    continue
                remaining = len(s) - 2 - i
                if first:
                    if remaining > 2:
                        blocked = True
                    else:
                        ejcs.append(distance if remaining else -1)
                    first = False
                if nuc_only:
                    break
                if remaining and not (remaining == 2 and distance < 55):
                    prev.append(i / 2)
                    following.append(remaining / 2)
                    if short:
                        dist.append(distance)
                        lens.append(size)
                    break
            if nuc_only and blocked and not first:
                break
        if dist:
            ptc.append(junc)
            distances.append(median(multimode(dist)))
            lengths.append(median(multimode(lens)))
        if prev:
            before[junc] = median(prev)
            after[junc] = median(following)
        if ejcs and not blocked:
            nuc.append(junc)
            ejc.append(max(ejcs) if max(ejcs) > 50 else max(multimode(ejcs)))
    return (ptc, distances, lengths), (before, after), (nuc, ejc)


def nucleotide_rule(failing_juncs, gene_name, transcripts_by_gene, strand, chrom,
                    nmd_tx_by_gene, fa, exonLcutoff=2000):
    return _rules(failing_juncs, gene_name, transcripts_by_gene, strand, chrom,
                  fa, nmd_tx_by_gene, exonLcutoff, exonLcutoff, nuc_only=True)[2]


def many_junctions(failing_juncs, gene_name, transcripts_by_gene, strand, chrom, fa,
                   exonLcutoff=2000):
    return _rules(failing_juncs, gene_name, transcripts_by_gene, strand, chrom,
                  fa, {}, exonLcutoff, exonLcutoff)[1]


def long_exon_finder(failing_juncs, gene_name, transcripts_by_gene, strand, chrom, fa,
                     exonLcutoff=1000):
    return _rules(failing_juncs, gene_name, transcripts_by_gene, strand, chrom,
                  fa, {}, exonLcutoff, exonLcutoff)[0]


def _utr_bounds(strand, start_codons, stop_codons):
    first, last = ((start_codons, stop_codons) if strand == '+'
                   else (stop_codons, start_codons))
    return max(x for p in first for x in p), min(x for p in last for x in p)


def check_utrs(junc, strand, start_codons, stop_codons):
    start, end = _utr_bounds(strand, start_codons, stop_codons)
    return min(junc) < start or max(junc) > end


class _Path:
    """Only the first path reaching a given terminus is extended."""

    __slots__ = ('parent', 'edge', 'pos', 'carry', 'passing')

    def __init__(self, parent, edge, pos, carry):
        self.parent = parent
        self.edge = edge
        self.pos = pos
        self.carry = carry
        self.passing = False


def _edges(node):
    edges = []
    while node.parent is not None:
        a, b = node.edge
        edges.append(node.edge if a <= b else (b, a))
        node = node.parent
    return reversed(edges)


def _count_path(counts, node, last):
    for edge in _edges(node):
        counts[edge] = counts.get(edge, 0) + 1
    counts[last] = counts.get(last, 0) + 1


def _mark(node):
    while node is not None and not node.passing:
        node.passing = True
        node = node.parent


def _finish(node, stop, plus, exon, ptc):
    # Replay only terminal paths. The positive-strand carry convention here
    # differs from the one used when deciding whether to expand a prefix.
    parts = []
    while node.parent is not None:
        a, b = node.edge
        parts.append((node.pos, stop))
        stop = a if plus else b
        node = node.parent
    parts.append((node.pos, stop))
    left = ''
    had_stop = False
    for a, b in reversed(parts):
        if not plus:
            a, b = b, a
        if a >= b:
            continue
        left, distance, size = exon(a, b, left, plus)
        if size:
            ptc = had_stop or (distance is not None and distance > 0)
            had_stop = had_stop or distance is not None
        elif not had_stop:
            ptc = False
    return ptc


def _candidate_index(junc, plus):
    """Index the search coordinate but return the original traversal order."""
    if plus:
        positions = [x[0] for x in junc]
    else:
        order = sorted(range(len(junc)), key=lambda i: junc[i][1])
        positions = [junc[i][1] for i in order]

    def candidates(pos, width):
        # A recursive junction is one base behind the current position;
        # equality itself is excluded, as is the far boundary.
        if plus:
            lo = bisect_left(positions, pos - 1)
            hi = bisect_left(positions, pos + width)
            mid = bisect_left(positions, pos, lo, hi)
            return junc[lo:mid] + junc[bisect_right(positions, pos, mid, hi):hi]
        lo = bisect_right(positions, pos - width)
        hi = bisect_right(positions, pos + 1)
        mid = bisect_left(positions, pos, lo, hi)
        indices = order[lo:mid] + order[bisect_right(positions, pos, mid, hi):hi]
        return [junc[i] for i in sorted(indices)]

    return candidates


def solve_NMD(chrom, strand, junc, start_codons, stop_codons, gene_name, fa,
              verbose=False, exonLcutoff=2000, max_paths=100000, max_exon_search=100000):
    """Follow the same BFS, with links to expanded prefixes instead of copied paths."""
    plus = strand == '+'
    junc.sort(reverse=strand == '-')
    exon = exon_reader(fa, chrom, strand)
    candidates = _candidate_index(junc, plus)
    roots = [_Path(None, None, c[1] if strand == '-' else c[0], '') for c in start_codons]
    passed, failed = {}, {}
    groups = {}
    depth = explored = 0
    count = len(roots)
    frontier = []
    while count:
        depth += 1
        explored += count
        if explored > max_paths:
            logger.warning(f"{gene_name} exceeded {max_paths} paths at depth {depth}, truncating search")
            break
        if verbose:
            logger.debug(f"Depth {depth}, Seed L = {count}")

        following = []
        final = []
        count = 0

        def expand(node):
            nonlocal count
            pos = node.pos
            width = 0
            carry = node.carry
            while width < max_exon_search:
                # A stop-free window has been translated in full. Only its
                # trailing bases can affect the next 500 bp. The first
                # window covers 501 bases because the endpoints are inclusive.
                delta = width + 1 if width else 0
                width += 500
                a, b = (pos, pos + width) if plus else (pos - width, pos)
                if delta and (a < 1 or (hasattr(fa, 'sequence') and b > len(fa.sequence))):
                    # Preserve pyfastx's handling of an overhanging query.
                    delta, carry = 0, node.carry
                if plus:
                    a += delta
                else:
                    b -= delta
                carry, stop, _ = exon(a, b, carry)
                if stop is not None:
                    break
            if stop_codons:
                final.append((node, width))
            choices = candidates(pos, width) if strand in ('+', '-') else []
            count += len(choices)
            # The original rejects an entire layer before reading its first
            # sequence if explored + count exceeds max_paths. Count all
            # candidates for both warnings, but do not materialize that layer.
            if explored + count <= max_paths and choices:
                following.append((node, choices))

        ptc = False
        if depth == 1:
            for root in roots:
                expand(root)
        else:
            for parent, choices in frontier:
                for edge in choices:
                    a, b = edge
                    x, y = (parent.pos, a) if plus else (b, parent.pos)
                    if x < y:
                        left, stop, _ = exon(x, y, parent.carry)
                        ptc = stop is not None
                    else:
                        left, ptc = parent.carry, False
                    if ptc:
                        _count_path(failed, parent, edge if a <= b else (b, a))
                        continue
                    key = (a, b, left)
                    if key in groups:
                        groups[key][1].append(parent)
                        continue
                    node = _Path(parent, edge, b if plus else a, left)
                    groups[key] = (node, [])
                    expand(node)
        for node, width in final:
            for a, b in stop_codons:
                if plus and 0 < a - node.pos < width:
                    stop = b
                elif strand == '-' and 0 < node.pos - b < width:
                    stop = a
                else:
                    continue
                ptc = _finish(node, stop, plus, exon, ptc)
                if not ptc:
                    _count_path(passed, node, (stop,))
                    _mark(node)
        if count > max_paths:
            logger.warning(f"{gene_name} new_seed size ({count}) exceeds limit, keeping first {max_paths} paths")
            count = max_paths
        frontier = following

    # Every prefix of an expanded path is a leader. Once any incoming
    # prefix passes, all other parents in its group inherit that evidence.
    # Visit groups in insertion order; earlier groups activated by later
    # ones are processed on the next sweep, just as in the original loop.
    pending = list(groups.values())
    for _ in range(50000):
        changed = False
        waiting = []
        for node, others in pending:
            if not node.passing:
                waiting.append((node, others))
                continue
            changed = True
            for parent in others:
                if parent.passing:
                    continue
                _mark(parent)
                for edge in _edges(parent):
                    if edge not in passed:
                        passed[edge] = 0
                        if verbose:
                            logger.debug(f"junction {edge} pass")
        if not changed:
            break
        pending = waiting
    else:
        logger.warning(f"{gene_name} terminus checking exceeded 50000 iterations, stopping")
    return passed, failed


def _gtf_fields(gtf, wanted):
    with (read_gzip(gtf, 'rt', encoding='ascii', newline='\n')
          if '.gz' in gtf else open(gtf)) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            fields = line.strip().split('\t')
            yield fields, gtf_values(fields[8], wanted)


def parse_gtf(gtf, gene_type, transcript_type, gene_name, transcript_name):
    """Iterate annotated GTF records, retaining the public dictionary format."""
    names = ('chrom', 'source', 'type', 'start', 'end', '.', 'strand', 'frame', 'info')
    keys = (gene_type, transcript_type, gene_name, transcript_name)
    for fields, values in _gtf_fields(gtf, keys):
        yield dict(zip(names, fields), gene_type=values[0], transcript_type=values[1],
                   gene_name=values[2], transcript_name=values[3])


def _add_cds(table, gene, tx, kind, fields):
    if kind == 'transcript':
        table.setdefault(gene, {})[tx] = []
    elif kind == 'CDS':
        coords = table[gene][tx]
        coords.extend((int(fields[3]), int(fields[4])))


def _read_tables(gtf, transcript_type, gene_name, transcript_name, *,
                 annotation=True, tx=True, nmd=True, sites=False, utrs=True):
    """Populate the requested tables from one traversal, including unsorted GTFs."""
    coords, transcripts, ss2gene = {}, {}, {}
    by_gene, nmd_by_gene = {}, {}
    keys = (transcript_type, gene_name, transcript_name)
    for fields, (biotype, gene, name) in _gtf_fields(gtf, keys):
        kind = fields[2]
        is_nmd = biotype == 'nonsense_mediated_decay'
        if kind in ('transcript', 'CDS'):
            if tx:
                _add_cds(by_gene, gene, name, kind, fields)
            if nmd and is_nmd:
                _add_cds(nmd_by_gene, gene, name, kind, fields)
        if not annotation or (kind == 'stop_codon' and is_nmd):
            continue
        if kind == 'UTR' and biotype != 'protein_coding':
            continue
        chrom, strand = fields[0], fields[6]
        a, b = int(fields[3]), int(fields[4])
        locus = chrom, strand
        if locus not in coords:
            coords[locus] = []
        key = name, gene
        record = transcripts.get(key)
        if record is None:
            record = transcripts[key] = (kind != 'gene' and biotype == 'protein_coding', [], {})
        if kind == 'gene':
            coords[locus].append(((a, b), gene))
        elif kind == 'exon':
            record[1].append((a, b))
            if sites:
                ss2gene[chrom, a] = ss2gene[chrom, b] = gene
        elif kind in ('start_codon', 'stop_codon') or (kind == 'UTR' and utrs):
            record[2].setdefault('utrs' if kind == 'UTR' else kind, set()).add((a, b))

    for table in (by_gene, nmd_by_gene):
        for group in table.values():
            for cds in group.values():
                cds.sort()

    info = {}
    empty = set()
    for key in list(transcripts):
        gene = key[1]
        pc, exons, features = transcripts.pop(key)
        exons.sort()
        junctions = {(exons[i][1], exons[i + 1][0]) for i in range(len(exons) - 1)}
        if gene not in info:
            info[gene] = dict(junctions=set(), start_codon=set(), stop_codon=set(),
                              utrs=set(), pcjunctions=set())
        d = info[gene]
        # Retain the original set construction order. Seed order matters at a cap.
        for feature in ('start_codon', 'stop_codon', 'utrs'):
            d[feature] = d[feature].union(features.get(feature, empty))
        d['junctions'] = d['junctions'].union(junctions)
        d['pcjunctions'] = d['pcjunctions'].union(junctions if pc else empty)
    return (coords, info, ss2gene), by_gene, nmd_by_gene


def parse_annotation(gtf_annot, gene_type, transcript_type, gene_name, transcript_name):
    return _read_tables(gtf_annot, transcript_type, gene_name, transcript_name,
                        tx=False, nmd=False, sites=True)[0]


def _prune(coords, info):
    for key, rows in coords.items():
        remove = {row for row in rows if row[1] in info and not info[row[1]]['stop_codon']}
        if not remove:
            continue
        for name in {row[1] for row in remove}:
            info.pop(name)
        # list.remove() in the original removes only the first copy of a row.
        kept = []
        for row in rows:
            if row in remove:
                remove.remove(row)
            else:
                kept.append(row)
        coords[key] = kept


def _annotations(gtf, rundir, keep, transcript_type, gene_name, transcript_name):
    # In a fresh working directory without cache reads or writes, the hash
    # has no consumer. Existing caches are still consulted even without -P.
    if not keep:
        with os.scandir(rundir) as files:
            if not any(x.name.endswith('_SJC_annotations.pckle') for x in files):
                ann, tx, nmd = _read_tables(gtf, transcript_type, gene_name,
                                            transcript_name, utrs=False)
                _prune(ann[0], ann[1])
                return ann[:2], tx, nmd
    digest = hashlib.md5()
    with open(gtf, 'rb') as f:
        for data in iter(lambda: f.read(1024 * 1024), b''):
            digest.update(data)
    suffix = digest.hexdigest()[:12] + '_SJC_annotations.pckle'
    paths = [f'{rundir}/{key}_{suffix}' for key in ('genesDict', 'txn2gene', 'nmd_txn2gene')]
    cached = []
    for path in paths:
        try:
            with open(path, 'rb') as f:
                entry = pickle.load(f)
                if not cached:
                    coords, info = entry
                    entry = coords, info
        except Exception:
            entry = None
        cached.append(entry)
    logger.info("Loading annotations...")
    if None in cached:
        missing = [item is None for item in cached]
        logger.info("Parsing missing annotations...")
        ann, tx, nmd = _read_tables(gtf, transcript_type, gene_name, transcript_name,
                                     annotation=missing[0], tx=missing[1], nmd=missing[2])
        if missing[0]:
            _prune(ann[0], ann[1])
        for i, entry in enumerate((ann[:2], tx, nmd)):
            if missing[i]:
                cached[i] = entry
                if keep:
                    with open(paths[i], 'wb') as f:
                        pickle.dump(entry, f)
    logger.info("Loaded annotations.")
    return cached


def get_feature(fname, feature = "exon"):
    ss2gene = {}
    if ".gz" in fname:
        F = read_gzip(fname)
    else:
        F = open(fname)
    for ln in F:
        if ln[0] == "#": continue
        ln = ln.split('\t')
        gID = ln[-1].split('gene_name "')[1].split('"')[0]

        if ln[2] != feature:
            continue
        ss2gene[(ln[0], int(ln[3]))] = gID
        ss2gene[(ln[0], int(ln[4]))] = gID
    return ss2gene


def get_overlap_stream(L1, L2, relax = 0):
    '''                                                                                                                                                                
    L1 and L2 are sorted lists of tuples with key, values                                                                                                              
    '''
    i, j = 0, 0
    while i < len(L1) and j < len(L2):
        if L1[i][0][1] < L2[j][0][0]:
            i += 1
            continue
        elif L2[j][0][1] < L1[i][0][0]:
            j += 1
            continue
        else:
            k = 0
            # hits overlapping, check all L2 that may overlap with intron                                                                                              
            while L2[j+k][0][0] <= L1[i][0][1]:
                if overlaps(L1[i][0], L2[j+k][0]):
                    yield L1[i], L2[j+k]
                k += 1
                if j+k == len(L2): break
            i += 1

def overlaps(A: tuple, B: tuple):
    '''                                                                                                                                                                
    Checks if A and B overlaps                                                                                                                                         
    A: tuple : (start, end)
    B: tuple : (start, end)
    '''
    if A[1] < B[0] or B[1] < A[0]:
        return False
    else: return True


def ClassifySpliceJunction(
    perind_file: str,
    gtf_annot: str,
    fa,
    rundir: str = ".",
    outprefix: str = "Leaf2",
    max_juncs: int = 10000,
    max_paths: int = 100000,
    keepannot: bool = False,
    gene_type: str = "gene_type",
    transcript_type: str = "transcript_type",
    gene_name: str = "gene_name",
    transcript_name: str = "transcript_name",
    verbose: bool = False):
    """
    perind_file: str : LeafCutter perind counts file, e.g. leafcutter_perind.counts.gz
    gtf_annot: str : Annotation GTF file, for example gencode.v37.annotation.gtf.gz
    fa: pyfastx object
    genome: str : Reference genome fasta file
    rundir: str : run directory, default is current directory
    outprefix: str : output prefix (default: Leaf2)
    max_juncs: int : If a gene has more than `max_juncs`, skip solv_NMD function,
                     Set Coding = False (default: 10000)
    verbose: bool : verbose mode (default: False)

    NOTE (Aug 2024): This script expects all coordinates to be 1-based. GTF
    annotations and processed intron junctions should be 1-based going into
    this function and the solve_NMD function.
    """

    # read leafcutter perind file and store junctions in dictionary: dic_junc
    # key = (chrom,strand), value = list of junctions [(start,end)]
    dic_junc = {}
    logger.info(f"Processing junction counts {perind_file}...")
    for ln in read_gzip(perind_file):
        junc_info = ln.decode('ascii').split(None, 1)[0] # first column
        if junc_info == "chrom": continue # header
        
        chrom, start, end, clu_strand = junc_info.split(":")
        strand = clu_strand.split("_")[-1]
        if (chrom,strand) not in dic_junc: 
            dic_junc[(chrom,strand)] = []
        dic_junc[(chrom,strand)].append((int(start), int(end) + 1))

    logger.info("Processed junctions.")
    if verbose:
        for chrstrand in dic_junc:
            logger.debug(f"{len(dic_junc[chrstrand])} jxns on {chrstrand[0]} ({chrstrand[1]}).")


    (g_coords, g_info), transcripts_by_gene, nmd_tx_by_gene = _annotations(
        gtf_annot, rundir, keepannot, transcript_type, gene_name, transcript_name)

    fa = reference(fa)
    gene_juncs = {}
    for chrom,strand in dic_junc:
        if (chrom,strand) not in g_coords: 
            logger.error(f"Could not find {chrom} ({strand}) in annotations...")
            continue
        juncs = [(x,x) for x in dic_junc[(chrom,strand)]]
        juncs.sort()

        coords = g_coords[(chrom,strand)]
        coords.sort()
        
        # save junctions that overlapping a gene in gene_juncs dictionary: (gene_name, chrom, strand) : [junctions]
        for junc, geneinfo in get_overlap_stream(juncs,coords): 
            info = (geneinfo[1], chrom,strand)
            if info not in gene_juncs:
                gene_juncs[info] = []
            gene_juncs[info].append(junc[0])

    fout = open(f"{rundir}/clustering/{outprefix}_junction_classifications.txt",'w')
    fout.write("\t".join(["Gene_name","Intron_coord","Strand","Annot","Coding","UTR","GencodePC"])+'\n')
    lout = open(f"{rundir}/clustering/{outprefix}_long_exon_distances.txt",'w')
    lout.write("\t".join(["Gene_name","Intron_coord","PTC_position","Exon_length"])+'\n')
    eout = open(f"{rundir}/clustering/{outprefix}_exon_stats.txt",'w')
    eout.write("\t".join(["Gene_name","Intron_coord","Exons_before","Exons_after"])+'\n')
    nout = open(f"{rundir}/clustering/{outprefix}_nuc_rule_distances.txt",'w')
    nout.write("\t".join(["Gene_name","Intron_coord","ejc_distance"])+'\n')

    for gene_name, chrom, strand in gene_juncs:

        logger.debug(f"Processing {gene_name} ({chrom}:{strand})")
        
        query_juncs = gene_juncs[(gene_name,chrom,strand)] # from LeafCutter perind file
        if gene_name not in g_info: continue
        junctions = g_info[gene_name]['junctions'] # from annotation
        
        # classify all junctions in gene
        junctions = list(junctions.union(query_juncs))

        start_codons = g_info[gene_name]['start_codon'] 
        stop_codons = g_info[gene_name]['stop_codon']

        if verbose:
            logger.debug(f"LeafCutter junctions ({len(query_juncs)}) All junctions ({len(junctions)}) Start codons ({len(start_codons)}) Stop codons ({len(stop_codons)})")

        
        if len(junctions) <= max_juncs:
            try:
                junc_pass, junc_fail = solve_NMD(chrom, strand, junctions,
                                                start_codons, stop_codons,
                                                gene_name, fa,
                                                max_paths=max_paths)
                junc_fail = set(junc_fail.keys())
                junc_pass = set(junc_pass.keys())
            except:
                if verbose:
                    logger.warning("Skipping... seq fetching problem")
                continue
        else:
            if verbose:
                logger.info(f"Skipping... Too many juncs (> {str(max_juncs)})")
            junc_pass = set()
            #Don't want to run all these junctions through the extra rules
            junc_fail = set()


        failing_juncs = junc_fail.difference(junc_pass)
        long_stats, exon_stats, nuc_stats = _rules(
            failing_juncs, gene_name, transcripts_by_gene, strand, chrom,
            fa, nmd_tx_by_gene, 2000, 1000)
        ptc_junctions, ptc_distances, ptc_exon_lens = long_stats
        exons_before, exons_after = exon_stats
        nuc_junctions, ejc_distances = nuc_stats

        info = g_info[gene_name]
        utr_js = set()
        have_bounds = bool(start_codons and stop_codons)
        if have_bounds:
            first, last = _utr_bounds(strand, start_codons, stop_codons)
            side = 0 if strand == '+' else 1
            coding_5_prime = {j[side] for j in junctions if j in junc_pass}
            limit = (max(k[0] for k in start_codons) if side == 0
                     else min(k[1] for k in start_codons))
        for j in junctions:
            annotated = j in info['junctions']
            bool_pass = j in junc_pass
            gencode = j in info['pcjunctions']
            utr = have_bounds and (min(j) < first or max(j) > last)
            if utr and j[side] in coding_5_prime:
                if (side == 0 and j[0] > limit) or (side == 1 and j[1] < limit):
                    utr = False
            fout.write('\t'.join((gene_name, f'{chrom}:{j[0]}-{j[1]-1}', strand,
                                  str(annotated), str(bool_pass), str(utr), str(gencode))) + '\n')
            if utr:
                utr_js.add(j)

        for w in range(len(ptc_junctions)):
            j = ptc_junctions[w]
            if j not in utr_js:
                if j not in g_info[gene_name]['pcjunctions']:
                    lout.write('\t'.join([gene_name, f'{chrom}:{j[0]}-{j[1]-1}',
                                        str(ptc_distances[w]), str(ptc_exon_lens[w])])+'\n')
        for j in exons_before:
            if j not in utr_js:
                if j not in g_info[gene_name]['pcjunctions']:
                    eout.write('\t'.join([gene_name, f'{chrom}:{j[0]}-{j[1]-1}',
                                        str(exons_before[j]), str(exons_after[j])])+'\n')

        for w in range(len(nuc_junctions)):
            j = nuc_junctions[w]
            if j not in utr_js:
                if j not in g_info[gene_name]['pcjunctions']:
                    nout.write('\t'.join([gene_name, f'{chrom}:{j[0]}-{j[1]-1}',
                                        str(ejc_distances[w])])+'\n')

