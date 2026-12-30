"""Read BED6/BED12 junctions and lay out ordered count matrices."""

from collections import defaultdict
import gzip
from heapq import heappop, heappush
import logging
import os
import pickle
import tempfile

# Select only the input decoder. The standard gzip writer and its options stay unchanged.
if os.environ.get("LEAFCUTTER2_ZLIB_NG") == "1":
    from zlib_ng.gzip_ng import open as read_gzip
else:
    from gzip import open as read_gzip


def junctions(path, offset, log):
    opener = read_gzip if '.gz' in path else open
    with opener(path, 'rt', encoding='utf-8') as fh:
        for line in fh:
            fields = line.split()
            if len(fields) < 6:
                log.error(f"Error in {path} \n")
                continue
            if len(fields) == 12:
                chrom, a, b, _, count, strand = fields[:6]
                if int(fields[9]) > 2:
                    log.debug("ignored junction with blockCount>2")
                    continue
                left, right = fields[10].split(',')[:2]
                a, b = int(a) + int(left), int(b) - int(right)
            elif len(fields) == 6:
                chrom, a, b, _, count, strand = fields
                a, b = int(a), int(b)
            b += offset
            yield chrom, strand, a, b, count


class PooledCounts:
    """Reuse nonzero input counts after clustering, including repeated rows."""

    def __init__(self, spool):
        self.spool = spool
        self.offsets = {}

    def project(self, lookup):
        # Translate the pooled IDs only once, after the final clusters exist.
        route = [None] * self.nsites
        for chrom, selected in lookup.items():
            ids = self.pooled[chrom]
            for pos, row in selected.items():
                route[ids[pos]] = row
        self.route = route
        del self.pooled

    def fill(self, path, result):
        self.spool.seek(self.offsets[path])
        while batch := pickle.load(self.spool):
            pairs = iter(batch)
            for index, value in zip(pairs, pairs):
                row = self.route[index]
                if row is not None:
                    result[row] += value


def add_sample(pool, totals, path, offset, allowed, limit, stranded, unstranded, log,
               cache=None):
    if cache is not None:
        cache.offsets[path] = cache.spool.tell()
        batch = []
    for chrom, strand, a, b, count in junctions(path, offset, log):
        if (allowed and chrom not in allowed) or b - a > limit:
            continue
        if ((unstranded and (chrom, a, b) in unstranded) or
                (stranded and (chrom, a, b, strand) in stranded)):
            continue
        group = chrom, strand
        table = pool.get(group)
        if table is None:
            table = pool[group] = {}
        index = table.setdefault((a, b), len(totals))
        if index == len(totals):
            totals.append(0)
        value = int(count)
        totals[index] += value
        if cache is not None and value:
            batch.append(index)
            batch.append(value)
            if len(batch) == 65536:
                pickle.dump(batch, cache.spool, protocol=5)
                batch.clear()
    if cache is not None:
        if batch:
            pickle.dump(batch, cache.spool, protocol=5)
        pickle.dump(None, cache.spool, protocol=5)


def intervals(items, natural_sort):
    # Upstream's natural sort concatenates the two integer fields before
    # tokenizing. Numeric tuple order differs for unequal coordinate widths.
    if all(a >= 0 and b >= 0 for a, b in items):
        items = sorted(items, key=lambda x: int(f'{x[0]}{x[1]}'))
    else:
        items = natural_sort(items)
    current = items[0]
    clusters, group = [], []
    for item in items:
        if item[1] < current[0] or current[1] < item[0]:
            clusters.append(group)
            group = []
        group.append(item)
        current = item[0], max(current[1], item[1])
    clusters.append(group)
    return clusters, items


def linked(clusters):
    """Reproduce the successive left-to-right scans of shared splice sites."""
    if not clusters:
        raise IndexError('list index out of range')
    if len(clusters) == 1:
        return []
    endpoints = defaultdict(list)
    for i, ((a, b), _) in enumerate(clusters):
        endpoints[a].append(i)
        endpoints[b].append(i)
    seen = bytearray(len(clusters))
    groups = []
    for first in range(len(clusters)):
        if seen[first]:
            continue
        todo = [(0, first)]
        seen[first] = 1
        group = []
        while todo:
            sweep, i = heappop(todo)
            group.append(clusters[i])
            for site in clusters[i][0]:
                for j in endpoints.pop(site, ()):
                    if not seen[j]:
                        # Positions already scanned are visited in the next pass.
                        heappush(todo, (sweep + (j < i), j))
                        seen[j] = 1
        groups.append(group)
    return groups


def _catalog(path):
    lookup = {}
    labels, copies, ends = [], [], []
    with open(path) as fh:
        for num, line in enumerate(fh, 1):
            fields = line.split()
            if len(fields) == 1:
                continue
            chrom, strand = fields[0].split(':')
            sites = lookup.setdefault((chrom, strand), {})
            # The original sort is lexicographic on the two source strings.
            for a, b, count in sorted(item.split(':') for item in fields[1:]):
                a, b = int(a), int(b)
                i = len(labels)
                row = sites.setdefault((a, b), i)
                if row != i:
                    copies.append((i, row))
                labels.append(f'{chrom}:{a}:{b}:clu_{num}_{strand}')
            ends.append(len(labels))
    return lookup, labels, copies, ends


def _column(paths, offset, lookup, size, copies, log, cache):
    result = [0] * size
    for path in paths:
        if cache is not None:
            cache.fill(path, result)
            continue
        for chrom, strand, a, b, count in junctions(path, offset, log):
            count = int(count)
            table = lookup.get((chrom, strand))
            if table:
                i = table.get((a, b))
                if i is not None:
                    result[i] += count
    # A coordinate may occur in multiple clusters or more than once in one.
    for dest, source in copies:
        result[dest] = result[source]
    return result


def _write_sample(fh, sample, labels, ends, counts):
    fh.write(f'chrom {sample}\n')
    start = 0
    for end in ends:
        total = sum(counts[start:end])
        fh.write(''.join(f'{labels[i]} {counts[i]}/{total}\n' for i in range(start, end)))
        start = end


def _blocks(columns, ends, n_samples, budget=1 << 20):
    """Transpose larger matrices on scratch disk at intact cluster boundaries."""
    if not ends or ends[-1] * n_samples <= budget:
        yield 0, ends, list(columns)
        return
    from array import array
    stripes = []
    base, first = 0, 0
    for k, end in enumerate(ends):
        if (end - base) * n_samples > budget and k > first:
            stripes.append((base, ends[first:k], array('Q')))
            base, first = ends[k - 1], k
    stripes.append((base, ends[first:], array('Q')))
    # Store exact Python integers (including high counts); only the spots
    # where each stripe starts in a batch are needed for the row-wise read.
    # Group columns in one pickle per stripe. Limit the extra slices held
    # alongside the input batch even for short, very wide matrices.
    width = max(1, min(64, budget // ends[-1]))
    # Pickle peeks into the file buffer when decoding each stripe. GPFS
    # can default to a multi-MiB read buffer, copied at every peek.
    with tempfile.TemporaryFile(buffering=128 * 1024) as spool:
        from itertools import islice
        while batch := list(islice(columns, width)):
            for start, boundaries, offsets in stripes:
                offsets.append(spool.tell())
                pickle.dump([col[start:boundaries[-1]] for col in batch], spool, protocol=5)
            del batch
        for start, boundaries, offsets in stripes:
            block = []
            for position in offsets:
                spool.seek(position)
                block.extend(pickle.load(spool))
            yield start, boundaries, block
            # Avoid retaining two decoded stripes across a generator resume.
            del block


def quantify(libs, options, sample_name, *, sorted_only=False, keep_sorted=True,
             keep_numerators=True, cache=None):
    """Read each library once for quantification and emit both matrix views."""
    from contextlib import ExitStack
    from leafcutter2._matrix import matrix_row
    run = os.path.join(options.rundir, options.outprefix)
    catalog = options.cluster if options.cluster is not None else (
        f'{options.rundir}/clustering/{options.outprefix}_clusters')
    lookup, labels, copies, ends = _catalog(catalog)
    if cache is not None:
        cache.project(lookup)
        lookup = None
    samples = {}
    for line in libs:
        sample, path = sample_name(line)
        if os.path.isfile(path):
            samples.setdefault(sample, []).append(path)
    offset = int(options.offset)
    level = getattr(options, 'gzip_level', 1)
    log = logging.getLogger('leafcutter2.pipeline')

    def columns():
        with ExitStack() as stack:
            if keep_sorted:
                files = stack.enter_context(open(run + '_sortedlibs', 'w'))
            for sample, paths in samples.items():
                counts = _column(paths, offset, lookup, len(labels), copies, log, cache)
                if keep_sorted:
                    path = f'{run}_{sample}.junc.sorted.gz'
                    files.write(path + '\n')
                    # The published one-sample merge moves this file to the
                    # final matrix, leaving only the filename in sortedlibs.
                    if sorted_only or len(samples) > 1:
                        with gzip.open(path, 'wt', compresslevel=level) as fh:
                            _write_sample(fh, sample, labels, ends, counts)
                yield counts

    if sorted_only:
        for _ in columns():
            pass
        return
    if not samples:
        raise IndexError('list index out of range')
    suffix = '.constcounts.gz' if options.const else '.counts.gz'
    with ExitStack() as stack:
        ratios = stack.enter_context(gzip.open(run + '_perind' + suffix, 'wt', compresslevel=level))
        header = ' '.join(samples)
        if len(samples) > 1:
            header = ' '.join(header.split())
        ratios.write('chrom ' + header + '\n')
        if keep_numerators:
            numerators = stack.enter_context(gzip.open(
                run + '_perind_numers' + suffix, 'wt', compresslevel=level))
            numerators.write(header + '\n')
        for offset0, boundaries, block in _blocks(columns(), ends, len(samples)):
            start = 0
            for end in boundaries:
                stop = end - offset0
                totals = [str(sum(col[start:stop])) for col in block]
                for i in range(start, stop):
                    prefix = labels[i + offset0] + ' '
                    fractions, row = matrix_row(block, i, totals, keep_numerators)
                    ratios.write(prefix + fractions + '\n')
                    if keep_numerators:
                        numerators.write(prefix + row + '\n')
                start = stop
            del block
