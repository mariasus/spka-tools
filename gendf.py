"""
gendf.py - minimal reader of GENDF files (group-wise output of NJOY/GROUPR).

Used by gendf2spectrapka.py through parse() and matrix().
Run directly, it lists the sections of a GENDF file:
    python3 gendf.py gendf.dat
"""


import re, sys
from collections import defaultdict

FLOAT = re.compile(r'^\s*([+-]?\d*\.?\d+)([+-]\d+)\s*$')    # to get numbers as 1.0-5 -- NJOY prints floats w/o the e

def endf_float(s):
    """NJOY float to Python float, e.g. 1.0-5 -> 1.0e-5 (blank = 0, unreadable = nan)."""
    s = s.strip()
    if not s:
        return 0.0
    m = FLOAT.match(s)
    if m:
        return float(m.group(1) + 'E' + m.group(2))
    try:
        return float(s)
    except ValueError:
        return float('nan')

def fields(line):
    """Split a line: list of the 6 fields of 11 characters, MAT, MF, MT."""
    c = [line[i*11:(i+1)*11] for i in range(6)]
    mat = int(line[66:70])
    mf = int(line[70:72])
    mt = int(line[72:75])
    return c, mat, mf, mt

def load(path):
    with open(path) as f:
        lines = [l.rstrip('\n') for l in f if l.strip()]
    return lines

def parse(path):
    """Return (sections, group boundaries in eV). Each section is a dict: mf, mt and, for reactions, nl, nz, za and the list of records (one per incident group)."""
    lines = load(path)
    # skip TPID i = 0
    i = 1
    sections = []          # list of dict(mf, mt, head, records)
    egn = None
    title = None
    while i < len(lines):
        c, mat, mf, mt = fields(lines[i])
        if mf == 0 or mt == 0:
            i += 1
            continue
        # HEAD
        za = endf_float(c[0]); awr = endf_float(c[1])
        l1 = int(c[2]); l2 = int(c[3]); n1 = int(c[4]); n2 = int(c[5])
        i += 1
        if mf == 1 and mt == 451:
            # LIST record
            c2, _, _, _ = fields(lines[i])
            temp = endf_float(c2[0]); ngn = int(c2[2]); ngg = int(c2[3]); nw = int(c2[4])
            i += 1
            vals = []
            while len(vals) < nw:
                c3, _, _, _ = fields(lines[i])
                for k in range(6):
                    if len(vals) < nw:
                        vals.append(c3[k])
                i += 1
            ntw = n2; nz = l2
            title = ''.join(vals[:ntw])
            sig0 = [endf_float(v) for v in vals[ntw:ntw+nz]]
            egn = [endf_float(v) for v in vals[ntw+nz:ntw+nz+ngn+1]]
            sections.append(dict(mf=mf, mt=mt, ngn=ngn, sig0=sig0, title=title))
            continue
        # reaction section: sequence of LIST records until SEND (mt==0)
        recs = []
        nl, nz = l1, l2
        while i < len(lines):
            c2, mat2, mf2, mt2 = fields(lines[i])
            if mf2 == 0 or mt2 == 0:
                i += 1
                break
            ng2 = int(c2[2]); ig2lo = int(c2[3]); nw = int(c2[4]); ig = int(c2[5])
            i += 1
            vals = []
            while len(vals) < nw:
                c3, _, _, _ = fields(lines[i])
                for k in range(6):
                    if len(vals) < nw:
                        vals.append(endf_float(c3[k]))
                i += 1
            recs.append(dict(ng2=ng2, ig2lo=ig2lo, nw=nw, ig=ig, a=vals))
        sections.append(dict(mf=mf, mt=mt, nl=nl, nz=nz, za=za, recs=recs))
    return sections, egn

def matrix(sec):
    """Return (out, flux) for a group-to-group matrix section:
    out[(ig, jg)] = (P0, P1, ...) and flux[ig] = weighting flux of incident group ig."""
    nl = sec['nl']; nz = sec['nz']
    out = {}
    flux = {}
    for r in sec['recs']:
        ig = r['ig']; ig2lo = r['ig2lo']; ng2 = r['ng2']; a = r['a']
        # a(nl, nz, ng2): first nl*nz words = flux
        flux[ig] = a[0:nl*nz]
        for k in range(1, ng2):
            base = k*nl*nz
            jg = ig2lo + k - 1
            out[(ig, jg)] = tuple(a[base:base+nl])
    return out, flux

def vector(sec):
    """For a vector section (MF3): dict[ig] = (record data, ng2, ig2lo);
    the record data are the flux values followed by the cross sections."""
    nl = sec['nl']; nz = sec['nz']
    out = {}
    for r in sec['recs']:
        a = r['a']
        # for mf=3: a = flux(nz), sigma(nz) ... ng2=2
        out[r['ig']] = (a, r['ng2'], r['ig2lo'])
    return out

if __name__ == '__main__':
    secs, egn = parse(sys.argv[1])
    print('NGN =', len(egn)-1 if egn else None)
    for s in secs:
        if s['mt'] == 451 and s['mf'] == 1:
            print('title:', s['title'], 'sig0:', s['sig0'])
        else:
            print(f"MF={s['mf']:3d} MT={s['mt']:4d}  NL={s['nl']} NZ={s['nz']}  records={len(s['recs'])}")
