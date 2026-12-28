#!/usr/bin/env python3
"""Render the measured and computed NACA 0012 polar with the standard library."""
import argparse
import csv
from html import escape
from pathlib import Path


def render(rows):
    colors = {'coarse': '#ca6230', 'medium': '#4572ab', 'fine': '#006a61'}
    dark = '#182e40'
    lines = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1040 456" role="img">',
             '<title>NACA 0012 lift and drag, three meshes versus the tripped Ladson data</title>',
             '<desc>Measured lift and drag are shown as open black circles. Lines join predictions at the same angles.</desc>',
             '<rect width="1040" height="456" rx="10" fill="#f8fafc"/>',
             '<g font-family="Helvetica,Arial,sans-serif" font-size="14" fill="#32495c">']

    def label(x, y, s, anchor='start', size=14, bold=False, color='#32495c'):
        lines.append(f'<text x="{x:.2f}" y="{y:.2f}" text-anchor="{anchor}" font-size="{size}" '
                     f'font-weight="{600 if bold else 400}" fill="{color}">{escape(s)}</text>')

    def line(x, y, x2, y2, c, w=1):
        lines.append(f'<path d="M{x:.2f} {y:.2f}L{x2:.2f} {y2:.2f}" fill="none" stroke="{c}" stroke-width="{w}"/>')

    def dot(x, y, c, r):
        lines.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" stroke="{c}" stroke-width="2" fill="white"/>')

    label(32, 38, 'NACA 0012', size=23, bold=True, color=dark)
    label(195, 37, 'Mach 0.15   /   Re 6 million   /   SSTm', size=15)
    levels = {k: sorted((r for r in rows if r['level'] == k), key=lambda r: float(r['alpha_deg'])) for k in colors}
    for i, (k, c) in enumerate(colors.items()):
        x = 512 + 118*i
        line(x, 32, x+24, 32, c, 2.5)
        dot(x+12, 32, c, 2.5)
        label(x+32, 37, k.title())
    dot(878, 32, dark, 4)
    label(892, 37, 'Ladson · 80 grit')
    for k, left, title, ticks, scale in (
            ('cl', 76, 'Lift coefficient', [-.5, 0, .5, 1, 1.5], 1),
            ('cd', 578, 'Drag counts  (10⁴ × drag coefficient)', [60, 100, 140, 180, 220], 1e4)):
        def X(a):
            return left + 414*(a+5)/20
        def Y(v):
            return 363 - 250*(v-ticks[0])/(ticks[-1]-ticks[0])
        label(left, 85, title, size=17, bold=True, color=dark)
        for v in ticks:
            line(left, Y(v), left+414, Y(v), '#d7e1e9')
            label(left-13, Y(v)+5, '%g' % v, anchor='end')
        for v in (-4, 0, 4, 8, 12, 14):
            line(X(v), 363, X(v), 369, '#849bac')
            label(X(v), 389, str(v), anchor='middle')
        label(left+207, 427, 'Angle of attack (degrees)', anchor='middle', size=15)
        for level, c in colors.items():
            coords = [(X(float(r['alpha_deg'])), Y(scale*float(r[k]))) for r in levels[level]]
            path = ' '.join(f'{x:.2f},{y:.2f}' for x, y in coords)
            lines.append(f'<polyline points="{path}" fill="none" stroke="{c}" stroke-width="2.3"/>')
            for x, y in coords:
                dot(x, y, c, 2.3)
        for r in levels['fine']:
            dot(X(float(r['alpha_deg'])), Y(scale*float(r[k+'_exp'])), dark, 4.2)
    lines += ['</g>', '</svg>']
    return '\n'.join(lines) + '\n'


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('csv', type=Path)
    parser.add_argument('svg', type=Path)
    args = parser.parse_args()
    with args.csv.open() as f:
        table = list(csv.DictReader(f))
    if len(table) != 18 or any(r['model'] != 'SSTm' for r in table):
        parser.error('expected the complete SSTm series')
    args.svg.write_text(render(table))
