"""Measure lengths of close runs in the mm coordinates exported by contour-bends.R."""
import argparse
import csv
import itertools
import math
import sys
from collections import defaultdict


def near_intervals(a, b, c, d, width):
    """Arc-length intervals on AB inside the width-radius capsule around CD."""
    length = math.dist(a, b)
    other = math.dist(c, d)
    if not length or not other:
        return []
    ux, uy = (b[0] - a[0]) / length, (b[1] - a[1]) / length
    vx, vy = (d[0] - c[0]) / other, (d[1] - c[1]) / other
    x, y = a[0] - c[0], a[1] - c[1]

    def clip(start, rate, low, high):
        if abs(rate) < 1e-12:
            return (0, length) if low <= start <= high else (1, 0)
        return sorted(((low - start) / rate, (high - start) / rate))

    along = clip(x * vx + y * vy, ux * vx + uy * vy, 0, other)
    across = clip(x * vy - y * vx, ux * vy - uy * vx, -width, width)
    intervals = [(max(along[0], across[0]), min(along[1], across[1]))]
    for px, py in (c, d):
        x, y = px - a[0], py - a[1]
        offset = x * uy - y * ux
        if abs(offset) < width:
            centre = x * ux + y * uy
            half = math.sqrt(width * width - offset * offset)
            intervals.append((centre - half, centre + half))
    return [(max(0, lo), min(length, hi)) for lo, hi in intervals if max(0, lo) < min(length, hi)]


def longest(first, second, width, skip):
    spans = []
    offset = 0
    for a, b in zip(first, first[1:]):
        for c, d in zip(second, second[1:]):
            for lo, hi in near_intervals(a, b, c, d, width):
                if offset + hi > skip:
                    spans.append((max(skip, offset + lo), offset + hi))
        offset += math.dist(a, b)
    merged = []
    for lo, hi in sorted(spans):
        if merged and lo <= merged[-1][1] + 1e-9:
            merged[-1][1] = max(merged[-1][1], hi)
        else:
            merged.append([lo, hi])
    return max((hi - lo for lo, hi in merged), default=0)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('detail', nargs='+', help='contour-bends detail CSV files')
    parser.add_argument('--width', type=float, default=.25, help='centreline separation in mm')
    parser.add_argument('--skip', type=float, default=.30, help='initial source length to exclude, in mm')
    parser.add_argument('--terminal-only', action='store_true',
                        help='measure between the two long segments, excluding the source stems; '
                             '--skip then starts at each elbow')
    args = parser.parse_args()
    maps = defaultdict(dict)
    for path in args.detail:
        with open(path, newline='') as stream:
            for row in csv.DictReader(stream):
                if row['geometry'] == 'one_bend':
                    maps[row['slug']][row['request_id']] = [
                        (float(row[key + '_x_mm']), float(row[key + '_y_mm'])) for key in ('start', 'elbow', 'end')]
    writer = csv.writer(sys.stdout)
    writer.writerow(('slug', 'leaders', 'stem_min_mm', 'stem_max_mm', 'min_terminal_mm',
                     'terminal_not_longer', 'near_half_mm', 'near_one_mm', 'longest_near_mm'))
    for slug, paths in maps.items():
        lines = list(paths.values())
        compared = [line[1:] for line in lines] if args.terminal_only else lines
        runs = [max(longest(a, b, args.width, args.skip), longest(b, a, args.width, args.skip))
                for a, b in itertools.combinations(compared, 2)]
        stems = [math.dist(a, b) for a, b, c in lines]
        tails = [math.dist(b, c) for a, b, c in lines]
        writer.writerow((slug, len(lines), round(min(stems), 3), round(max(stems), 3), round(min(tails), 3),
                         sum(t <= s for s, t in zip(stems, tails)), sum(r >= .5 for r in runs),
                         sum(r >= 1 for r in runs), round(max(runs, default=0), 3)))


if __name__ == '__main__':
    main()
