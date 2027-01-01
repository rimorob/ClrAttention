#!/usr/bin/env python3
"""Stdlib-only xlsx reader (no code in the file is executed): writes each sheet to <outprefix>_<sheetname>.tsv. Run with python3 -I."""
import sys, zipfile, re
import xml.etree.ElementTree as ET
ns = {'m': 'http://schemas.openxmlformats.org/spreadsheetml/2006/main',
      'r': 'http://schemas.openxmlformats.org/officeDocument/2006/relationships'}
def col(ref):
    s = re.match(r'[A-Z]+', ref).group(0); n = 0
    for ch in s: n = n * 26 + ord(ch) - 64
    return n - 1
def main(path, outprefix):
    z = zipfile.ZipFile(path)
    ss = []
    if 'xl/sharedStrings.xml' in z.namelist():
        for si in ET.fromstring(z.read('xl/sharedStrings.xml')).findall('m:si', ns):
            ss.append(''.join(t.text or '' for t in si.iter('{%s}t' % ns['m'])))
    wb = ET.fromstring(z.read('xl/workbook.xml'))
    rels = {r.get('Id'): r.get('Target') for r in ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))}
    for sh in wb.find('m:sheets', ns):
        name = sh.get('name'); tgt = rels[sh.get('{%s}id' % ns['r'])]
        p = 'xl/' + tgt.lstrip('/').replace('xl/', '') if not tgt.startswith('/') else tgt.lstrip('/')
        rows = []
        for row in ET.fromstring(z.read(p)).find('m:sheetData', ns):
            cells = {}
            for c in row:
                v = c.find('m:v', ns); t = c.get('t')
                if t == 'inlineStr': val = ''.join(x.text or '' for x in c.iter('{%s}t' % ns['m']))
                elif v is None: val = ''
                elif t == 's': val = ss[int(v.text)]
                else: val = v.text
                cells[col(c.get('r'))] = val.replace('\t', ' ').replace('\n', ' ')
            rows.append([cells.get(i, '') for i in range(max(cells) + 1)] if cells else [])
        fn = '%s_%s.tsv' % (outprefix, re.sub(r'\W+', '_', name))
        with open(fn, 'w') as f:
            for r in rows: f.write('\t'.join(r) + '\n')
        print(fn, len(rows))
main(sys.argv[1], sys.argv[2])
