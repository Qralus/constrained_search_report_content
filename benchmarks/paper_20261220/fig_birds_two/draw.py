"""Paired unrooted bird trees. Run with Python 3.11+, ReportLab, Arial (or Liberation Sans)
and Poppler pdftoppm. All intermediate drawing data stays in memory.
"""
from collections import Counter
from io import BytesIO
from pathlib import Path
from xml.etree import ElementTree as ET
import csv
import math
import os
import subprocess

from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

OUT = Path(__file__).resolve().parent
SRC = OUT.parents[1] / 'birds48_22_58_v1'
FONT = Path(os.environ.get('BIRD_FONT_DIR', str(Path(os.getenv('WINDIR', 'C:/Windows')) / 'Fonts')))
FACES = {'regular': ('arial.ttf', 'Arial', '400'), 'bold': ('arialbd.ttf', 'Arial', '700')}
if not (FONT / 'arial.ttf').is_file():
    FONT = Path(os.environ.get('BIRD_FONT_DIR', '/usr/share/fonts/truetype/liberation2'))
    FACES = {'regular': ('LiberationSans-Regular.ttf', 'Liberation Sans', '400'),
             'bold': ('LiberationSans-Bold.ttf', 'Liberation Sans', '700')}
W, H, MM = 1800, 1098, 160
S = MM / 25.4 * 72 / W
INK = '#17222D'
RED, BLUE = '#CE202E', '#1264CE'
STROKE = {'terminal': ('#32404A', 2.5), 'shared': ('#32404A', 2.5),
          'conflict': (RED, 5.6), 'other': ('#7929B6', 6.7), 'new': ('#008347', 5.6)}


def rows(name):
    with (SRC / name).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def num(value):
    return f'{value:.6f}'.rstrip('0').rstrip('.')


def width(s, size, face):
    return pdfmetrics.stringWidth(s, face, size)


class Drawing:
    def __init__(self):
        for key, (filename, _, _) in FACES.items():
            pdfmetrics.registerFont(TTFont(key, str(FONT / filename)))
        self.svg = ET.Element('svg', xmlns='http://www.w3.org/2000/svg',
                              width=f'{MM}mm', height=num(MM * H / W) + 'mm',
                              viewBox=f'0 0 {W} {H}', role='img')
        ET.SubElement(self.svg, 'title').text = 'Unrooted trees for 48 avian taxa'
        ET.SubElement(self.svg, 'desc').text = (
            'In ASTER2 (left), solid red edges conflict with the constraints. Dashed purple edges are additional removals. '
            'Green edges are new splits in ASTER-PS (right). Red markers denote the 2+2 group and blue markers the 5+8 group. '
            'Stars mark side A and circles mark side B of each group.')
        ET.SubElement(self.svg, 'rect', width='100%', height='100%', fill='white')
        self.buffer = BytesIO()
        self.c = Canvas(self.buffer, pagesize=(W*S, H*S), invariant=1)
        self.c.scale(S, S)
        self.c.setLineJoin(1)

    def label(self, node, xy, text, size, face='regular', angle=0.0, reverse=False):
        x, y = xy
        _, family, weight = FACES[face]
        offset = width(text, size, face) if reverse else 0
        baseline = size * .355
        transform = f'translate({num(x)} {num(y)}) rotate({num(angle)})'
        ET.SubElement(node, 'text', {
            'transform': transform, 'x': '0', 'y': num(baseline),
            'text-anchor': 'end' if reverse else 'start',
            'font-family': family + ', sans-serif', 'font-weight': weight,
            'font-size': num(size), 'fill': INK}).text = text
        c = self.c
        c.saveState()
        c.translate(x, H - y)
        c.rotate(-angle)
        c.setFillColor(HexColor(INK))
        c.setFont(face, size)
        c.drawString(-offset, -baseline, text)
        c.restoreState()

    def branch(self, node, start, end, kind, eid, split):
        col, weight = STROKE[kind]
        x, y = start
        u, v = end
        attrs = {'id': node.get('id') + '-' + eid, 'class': kind, 'data-split': split,
                 'x1': num(x), 'y1': num(y), 'x2': num(u), 'y2': num(v), 'stroke': col,
                 'stroke-width': num(weight), 'stroke-linecap': 'round'}
        c = self.c
        c.saveState()
        c.setLineCap(1)
        c.setLineWidth(weight)
        c.setStrokeColor(HexColor(col))
        if kind == 'other':
            # Start and finish on ink, including on the shortest of the four edges.
            length = math.dist(start, end)
            gap = 6.2
            n = max(2, round((length + gap) / 17.0))
            dash = (length - (n - 1) * gap) / n
            attrs.update({'stroke-dasharray': num(dash) + ' ' + num(gap),
                          'stroke-linecap': 'butt'})
            c.setDash([dash, gap])
            c.setLineCap(0)
        c.line(x, H - y, u, H - v)
        c.restoreState()
        ET.SubElement(node, 'line', attrs)

    def mark(self, node, xy, group, side):
        col = RED if group == 'G1' else BLUE
        c = self.c
        x, y = xy
        c.setFillColor(HexColor(col))
        if side == 'A':
            points = []
            for k in range(10):
                a = math.pi * k / 5
                r = 15.5 if not k % 2 else 6.95
                points.append((x + r * math.sin(a), y - r * math.cos(a)))
            ET.SubElement(node, 'polygon', {
                'points': ' '.join(num(px)+','+num(py) for px, py in points),
                'fill': col, 'stroke': col, 'stroke-width': '1', 'stroke-linejoin': 'round'})
            path = c.beginPath()
            path.moveTo(points[0][0], H-points[0][1])
            for px, py in points[1:]:
                path.lineTo(px, H-py)
            path.close()
            c.setLineWidth(1)
            c.setStrokeColor(HexColor(col))
            c.drawPath(path, fill=1, stroke=1)
        else:
            ET.SubElement(node, 'circle', cx=num(x), cy=num(y), r='10.5', fill=col)
            c.circle(x, H-y, 10.5, fill=1, stroke=0)

    def legend(self, groups):
        key = ET.SubElement(self.svg, 'g', id='legend')
        ET.SubElement(key, 'line', x1='24', y1='960', x2='1776', y2='960',
                      stroke='#B7C4CD', **{'stroke-width': '2'})
        c = self.c
        c.saveState()
        c.setStrokeColor(HexColor('#B7C4CD'))
        c.setLineWidth(2)
        c.line(24, H-960, 1776, H-960)
        c.restoreState()
        self.label(key, (34, 1003), 'Internal splits', 33, 'bold')
        self.label(key, (34, 1060), 'Taxon markers', 33, 'bold')
        kinds = [('conflict', 'Must replace'), ('other', 'Also replaced'),
                 ('new', 'Added'), ('shared', 'Retained')]
        for j, (kind, text) in enumerate(kinds):
            x = 314 + j * 374
            self.branch(key, (x, 1003), (x+74, 1003), kind, kind, '')
            self.label(key, (x+100, 1003), text, 33, 'regular')
            group, side = ('G1', 'G2')[j // 2], 'AB'[j % 2]
            sample = ET.SubElement(key, 'g', id=f'key-{group}-{side}')
            self.mark(sample, (x+37, 1060), group, side)
            sizes = [len(s) for s in groups[group]]
            label = f'{sizes[0]}+{sizes[1]}, side {side}'
            self.label(sample, (x+100, 1060), label, 33, 'regular')

    def save(self):
        self.c.showPage()
        self.c.save()
        result = subprocess.run(['pdftoppm', '-singlefile', '-r', '762', '-png', '-'],
                                input=self.buffer.getvalue(), capture_output=True, check=True)
        if not result.stdout.startswith(b'\x89PNG\r\n\x1a\n'):
            raise RuntimeError(result.stderr.decode(errors='replace'))
        (OUT / 'birds48_pair.png').write_bytes(result.stdout)
        ET.indent(self.svg)
        ET.ElementTree(self.svg).write(OUT / 'birds48_pair.svg', 'utf-8', xml_declaration=True)


def main():
    drawing = Drawing()
    groups = {r['id']: [set(r[s].split(',')) for s in 'AB'] for r in rows('random.tsv')}
    marks = {name: (group, side) for group, sides in groups.items()
             for side, leaves in zip('AB', sides) for name in leaves}
    assert len(marks) == 17
    partitions = {p: {r['edge_id']: frozenset(r['side1'].split(',')) for r in rows('splits.tsv')
                      if r['panel'] == p} for p in 'AD'}
    common = set(partitions['A'].values()) & set(partitions['D'].values())
    assert len(common) == 24
    for p, letter, algo, condition, old, center in (
            ('A', 'a', 'ASTER2', 'no constraints', (450, 483), (450, 495)),
            ('D', 'b', 'ASTER-PS', 'random constraints', (1350, 1381), (1350, 495))):
        def coord(row, i):
            return tuple(float(row[c + i]) - old[k] + center[k] for k, c in enumerate('xy'))
        panel = ET.SubElement(drawing.svg, 'g', {'id': 'panel-' + letter, 'data-source': p})
        first = center[0] - 427
        drawing.label(panel, (first, 30), letter, 42, 'bold')
        drawing.label(panel, (first+51, 32), algo, 34, 'bold')
        drawing.label(panel, (first+51+width(algo, 34, 'bold'), 32),
                      ' (' + condition + ')', 28, 'regular')
        branches = ET.SubElement(panel, 'g', id=letter+'-edges')
        tips, lines = {}, []
        for row in rows('layout.tsv'):
            if row['panel'] != p:
                continue
            eid = row['edge']
            a, b = coord(row, '1'), coord(row, '2')
            cut = partitions[p].get(eid)
            if cut is None:
                kind = 'terminal'
                tips[eid] = b
            elif cut in common:
                kind = 'shared'
            else:
                bad = any(u & cut and u - cut and v & cut and v - cut for u, v in groups.values())
                if p == 'A':
                    kind = 'conflict' if bad else 'other'
                else:
                    assert not bad
                    kind = 'new'
            lines.append((a, b, kind, eid, row['split']))
        print(letter, Counter(e[2] for e in lines))
        for line in sorted(lines, key=lambda e: STROKE[e[2]][1]):
            drawing.branch(branches, *line)
        labels = ET.SubElement(panel, 'g', id=letter+'-labels')
        for row in rows('labels.tsv'):
            if row['panel'] != p:
                continue
            name = row['species']
            group, side = marks.get(name, ('', '')) if p == 'D' else ('', '')
            assert (group, side) == (row['group'], row['side'])
            d = tuple((a-b) / 301 for a, b in zip(tips[name], center))
            assert abs(math.hypot(*d) - 1) < .000001
            def radial(r):
                return tuple(o + r * u for o, u in zip(center, d))
            reverse = d[0] < 0
            angle = math.degrees(math.atan2(d[1], d[0]))
            if reverse:
                angle -= math.copysign(180, angle)
            node = ET.SubElement(labels, 'g', {'class': 'tip', 'data-species': name,
                                               'data-group': group, 'data-side': side})
            face = 'bold' if group else 'regular'
            drawing.label(node, radial(311), name, 26.6, face, angle, reverse)
            if group:
                assert 311 + width(name, 26.6, face) + 20 < 429
                drawing.mark(node, radial(429), group, side)
    drawing.legend(groups)
    drawing.save()


if __name__ == '__main__':
    main()
