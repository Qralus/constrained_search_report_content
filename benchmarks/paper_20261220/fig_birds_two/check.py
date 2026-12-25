"""Read back the line geometry, labels and markers. Requires Python 3 and Pillow."""
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from xml.etree import ElementTree as ET
import csv
import json
import math
import re

from PIL import Image, ImageColor

OUT = Path(__file__).resolve().parent
SRC = OUT.parents[1] / 'birds48_22_58_v1'
NS = '{http://www.w3.org/2000/svg}'
GRAY, RED, PURPLE, GREEN, BLUE = '#32404A', '#CE202E', '#7929B6', '#008347', '#1264CE'


def table(name):
    with (SRC / name).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def canonical(part, all_leaves):
    return min((part, all_leaves - part), key=lambda x: (len(x), sorted(x)))


def parse_tree(name):
    """These archived Newicks have bare species codes and no branch lengths."""
    path = SRC / 'runs' / name / 'tree.nw'
    nwk = path.read_text(encoding='utf-8-sig').strip()
    stack, clades = [], []
    tokens = re.findall(r'[A-Z]{5}|[(),;]', nwk)
    assert ''.join(tokens) == nwk
    for token in tokens:
        if token == '(':
            stack.append(None)
        elif token == ')':
            b, a, opening = stack.pop(), stack.pop(), stack.pop()
            assert opening is None and a.isdisjoint(b)
            stack.append(a | b)
            clades.append(a | b)
        elif token not in ',;':
            stack.append(frozenset([token]))
    leaves, = stack
    splits = {canonical(c, leaves) for c in clades if 2 <= len(c) <= len(leaves)-2}
    assert len(leaves) == 48 and len(splits) == 45
    return leaves, splits


def cross(a, b, c):
    return (b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0])


def point(a, b, ratio):
    return tuple(x + ratio*(y-x) for x, y in zip(a, b))


def main():
    svg = ET.parse(OUT / 'birds48_pair.svg').getroot()
    assert svg.get('viewBox') == '0 0 1800 1098' and svg.get('width') == '160mm'
    image = Image.open(OUT / 'birds48_pair.png')
    assert image.size == (4800, 2928) and image.mode == 'RGB'
    assert all(abs(d-762) < .01 for d in image.info['dpi'])
    pix = image.load()

    def match(xy, hexvalue):
        x, y = [round(z*8/3) for z in xy]
        assert pix[x, y] == ImageColor.getrgb(hexvalue), (xy, hexvalue, pix[x, y])

    leaves, old = parse_tree('original')
    other_leaves, new = parse_tree('random')
    assert leaves == other_leaves and len(old & new) == 24
    groups = json.loads((SRC / 'selection.json').read_text(encoding='utf8'))['groups']['random']
    groups = {g: tuple(map(set, sides)) for g, sides in groups.items()}
    assert groups == {r['id']: (set(r['A'].split(',')), set(r['B'].split(',')))
                      for r in table('random.tsv')}
    markers = {t: (g, s) for g, sides in groups.items() for s, side in zip('AB', sides) for t in side}
    assert len(markers) == 17
    assert Counter(markers.values()) == {('G1','A'):2, ('G1','B'):2, ('G2','A'):5, ('G2','B'):8}

    for label, original_panel, target, cx, dy in [('a', 'A', old, 450, 12),
                                                   ('b', 'D', new, 1350, -886)]:
        panel = svg.find(f".//*[@id='panel-{label}']")
        graph = defaultdict(set)
        segments = {}
        layout = {r['edge']: r for r in table('layout.tsv') if r['panel'] == original_panel}
        expected = {r['edge_id']: canonical(frozenset(r['side1'].split(',')), leaves)
                    for r in table('splits.tsv') if r['panel'] == original_panel}
        assert len(layout) == 93 and set(expected.values()) == target
        for line in panel.iter(NS+'line'):
            a, b = [tuple(float(line.get(k+i)) for k in 'xy') for i in '12']
            eid = line.get('id').split('-')[-1]
            coords = layout[eid]
            for pt, i in [(a, '1'), (b, '2')]:
                assert math.dist(pt, (float(coords['x'+i]), float(coords['y'+i])+dy)) < .00001
            graph[a].add(b)
            graph[b].add(a)
            segments[a, b] = (eid, line)
        assert len(segments) == 93 and Counter(map(len, graph.values())) == {1:48, 3:46}
        for (a, b), (c, d) in combinations(segments, 2):
            assert not (cross(a,b,c)*cross(a,b,d) < 0 and cross(c,d,a)*cross(c,d,b) < 0)

        ends = {x for x in graph if len(graph[x]) == 1}
        species = {}
        seen = {}
        for tip in panel.findall(".//*[@class='tip']"):
            text = tip.find(NS+'text')
            name = text.text
            x, y, angle = map(float, re.findall(r'-?\d+(?:\.\d+)?', text.get('transform')))
            v = min(ends, key=lambda a: math.dist((x, y), a))
            assert v not in species and abs(math.dist(v, (x, y))-10) < .001
            species[v] = name
            assert abs(angle) <= 90 and text.get('font-size') == '26.6'
            assert (text.get('text-anchor') == 'end') == (x < cx)
            theta = math.radians(angle)
            assert abs((x-cx)*math.sin(theta)-(y-495)*math.cos(theta)) < .001
            marks = [m for m in tip if m.tag in (NS+'polygon', NS+'circle')]
            if label == 'a' or name not in markers:
                assert not marks and text.get('font-weight') == '400'
                continue
            symbol, = marks
            g, side = markers[name]
            assert (tip.get('data-group'), tip.get('data-side')) == (g, side)
            assert text.get('font-weight') == '700'
            assert symbol.get('fill') == (RED if g == 'G1' else BLUE)
            if side == 'A':
                assert symbol.tag == NS+'polygon'
                vertices = [tuple(map(float, p.split(','))) for p in symbol.get('points').split()]
                assert len(vertices) == 10
                center = tuple(sum(v)/10 for v in zip(*vertices))
                for i, pt in enumerate(vertices):
                    assert abs(math.dist(pt, center)-(6.95 if i%2 else 15.5)) < .001
            else:
                assert symbol.tag == NS+'circle'
                center = tuple(float(symbol.get('c'+k)) for k in 'xy')
            assert math.dist(center, point((cx,495), v, 429/301)) < .001
            assert 16 < center[1] < 948-16 and abs(center[0]-cx) < 450-16
            match(center, symbol.get('fill'))
            seen[name] = (g, side)
        assert set(species.values()) == leaves and seen == (markers if label == 'b' else {})

        def taxa(v, parent):
            if v in species:
                return frozenset([species[v]])
            return frozenset().union(*(taxa(u, v) for u in graph[v] - {parent}))

        colors = Counter()
        drawn = {}
        dashed = []
        for (a, b), (eid, line) in segments.items():
            cut = canonical(taxa(a,b), leaves)
            if len(cut) == 1:
                assert eid in cut
                color = GRAY
            else:
                drawn[eid] = cut
                mixed = lambda part: any((a & part) and (b & part) and
                                         (a & (leaves-part)) and (b & (leaves-part))
                                         for a, b in groups.values())
                if label == 'a' and mixed(cut):
                    color = RED
                elif cut in old & new:
                    color = GRAY
                elif label == 'a':
                    color = PURPLE
                else:
                    color = GREEN
                colors[color] += 1
            assert line.get('stroke') == color
            if color == PURPLE:
                dashed.append(eid)
                dash, gap = map(float, line.get('stroke-dasharray').split())
                length = math.dist(a, b)
                assert dash + gap < length
                match(point(a, b, dash/2/length), color)
                match(point(a, b, (dash+gap/2)/length), '#FFFFFF')
            else:
                assert line.get('stroke-dasharray') is None
                match(point(a, b, .5), color)
        assert drawn == expected
        assert colors == ({GRAY:24, RED:17, PURPLE:4} if label == 'a' else {GRAY:24, GREEN:21})
        hits = {g: sorted(e for e, cut in drawn.items() if
                          (a <= cut and b.isdisjoint(cut)) or (b <= cut and a.isdisjoint(cut)))
                for g, (a,b) in groups.items()}
        assert [bool(hits[x]) for x in ('G1','G2')] == [True, label == 'b']
        print(label, '48 leaves, 45 splits, no crossings;', len(seen), 'markers;',
              dict(colors), 'dashed', sorted(dashed), 'witnesses', hits)
    key = svg.find(".//*[@id='legend']")
    assert [n.text for n in key.iter(NS+'text')] == [
        'Internal splits', 'Taxon markers', 'Must replace', '2+2, side A',
        'Also replaced', '2+2, side B', 'Added', '5+8, side A', 'Retained', '5+8, side B']
    for j, color in enumerate([RED, PURPLE, GREEN, GRAY]):
        line = key.findall(NS+'line')[j+1]
        x = float(line.get('x1'))
        assert line.get('stroke') == color
        assert (line.get('stroke-dasharray') is not None) == (color == PURPLE)
        match((x+4, 1003), color)
        shape = list(key.findall(NS+'g')[j])[0]
        assert shape.tag == NS+('circle' if j%2 else 'polygon')
        assert shape.get('fill') == (RED if j<2 else BLUE)
        match((x+37, 1060), shape.get('fill'))
    print('OK', image.size, image.info['dpi'], 'legend: 4 branches, 4 symbols')


if __name__ == '__main__':
    main()
