#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# gendf2spectrapka.py
#
# Converts a GENDF file produced by NJOY/GROUPR into the .asc format
# read by SPECTRA-PKA.
#
#   Usage:   python3 gendf2spectrapka.py  gendf.dat  output.asc
#
# The GENDF file is read by gendf.py (gendf.parse and gendf.matrix),
# which must be in the same folder. This script only writes the .asc file.
#
# ---------------------------------------------------------------------------
# STRUCTURE OF A .asc FILE (SPECTRA-PKA format)
#
# A sequence of blocks. Each block is:
#     one fixed-format header line
#     [first block only] the two energy grids, in MeV
#     the data lines
#
# Header of a matrix block (87 characters):
#     columns  1-30 : descriptor, right-aligned, e.g. "(n,elastic) recoil matrix"
#     columns 31-35 : MT, integer
#     columns 36-47 : maximum energy in eV, Fortran E12.5 format ("0.30000E+08")
#     then 4 integers of 10 columns:
#          number of recoil boundaries, number of incident groups, flag1=1, flag2=2
#
# Header of a vector block (77 characters): as above, but
#     3 integers of 10 columns: number of incident boundaries, 1, 1
#     and the descriptor must NOT contain the word "matrix"
#
# SPECTRA-PKA only uses the following words of the descriptor: "matrix"
# (matrix or vector), "recoil" (heavy nucleus or light particle) and the
# name of the light particle ("proton", "alpha", "deuteron", "triton", "he3").
#
# Grids: recoil boundaries + incident boundaries, 6 per line, in MeV,
#     format 1PE15.7, rounded to 5 significant figures.
#
# Data lines of a matrix:  I10, I10, 1PE15.7, 1PE15.7
#     incident group, recoil group, P0, P1
#
# Data lines of a vector:  I6, 1PE17.7
#     incident group, cross section
# ---------------------------------------------------------------------------

import sys
import math
import gendf

# ===========================================================================
# 1. TABLES
# ===========================================================================

# reaction name from the MT number
MT_NAME = {
    1: '(n,total)',   2: '(n,elastic)', 4: '(n,n)',      5: '(n,x)',
    11: '(n,2nd)',   16: '(n,2n)',     17: '(n,3n)',    18: '(n,fission)',
    22: '(n,na)',    23: '(n,n3a)',    24: '(n,2na)',   25: '(n,3na)',
    28: '(n,np)',    29: '(n,n2a)',    30: '(n,2n2a)',  32: '(n,nd)',
    33: '(n,nt)',    34: '(n,nh)',     35: '(n,nd2a)',  36: '(n,nt2a)',
    37: '(n,4n)',    41: '(n,2np)',    42: '(n,3np)',   44: '(n,n2p)',
    45: '(n,npa)',   91: '(n,nc)',    102: '(n,g)',    103: '(n,p)',
    104: '(n,d)',   105: '(n,t)',     106: '(n,h)',    107: '(n,a)',
    108: '(n,2a)',  109: '(n,3a)',    111: '(n,2p)',   112: '(n,pa)',
    113: '(n,t2a)', 114: '(n,d2a)',   115: '(n,pd)',   116: '(n,pt)',
    117: '(n,da)',
}

# discrete inelastic levels: MT=51 -> (n,n01), MT=52 -> (n,n02), ...
for _mt in range(51, 91):
    MT_NAME[_mt] = '(n,n%02d)' % (_mt - 50)

# discrete levels of the charged-particle channels (p, d, t, he-3, alpha)
for _base, _sym in ((600, 'p'), (650, 'd'), (700, 't'), (750, 'h'), (800, 'a')):
    for _k in range(50):
        _mt = _base + _k
        MT_NAME[_mt] = '(n,%s%02d)' % (_sym, _k) if _k < 49 else '(n,%sc)' % _sym

# product name from the MF number
# 21-26 = data from File 6 ; 31-36 = the same from File 4

MF_NAME = {
    21: 'proton', 22: 'deuteron', 23: 'triton', 24: 'he3', 25: 'alpha', 26: 'recoil',
    31: 'proton', 32: 'deuteron', 33: 'triton', 34: 'he3', 35: 'alpha', 36: 'recoil',
}

# ===========================================================================
# 2. FORMAT UTILITIES
# ===========================================================================

def e12(x):
    """Fortran E12.5 format: mantissa between 0.1 and 1, e.g. ' 0.30000E+08'."""
    if x == 0.0:
        return ' 0.00000E+00'
    exp = int(math.floor(math.log10(abs(x)))) + 1
    man = x / 10.0 ** exp
    # rounding can turn the mantissa into 1.00000: correct it
    if abs(round(man, 5)) >= 1.0:
        man = man / 10.0
        exp = exp + 1
    return '%12s' % ('%.5fE%+03d' % (man, exp))


def five_digits(x):
    """Round to 5 significant figures, as in the UKAEA files."""
    if x == 0.0:
        return 0.0
    return float('%.4E' % x)


# ===========================================================================
# 3. READ THE GENDF FILE AND WRITE THE .asc FILE
# ===========================================================================

if len(sys.argv) != 3:
    print('Usage: python3 gendf2spectrapka.py  gendf.dat  output.asc')
    sys.exit(1)

sections, bounds = gendf.parse(sys.argv[1])   # group boundaries, in eV
ngn = len(bounds) - 1                         # number of incident groups
emax = bounds[-1]                             # maximum energy, in eV

out = open(sys.argv[2], 'w')
grid_written = False
n_blocks = 0
n_data_lines = 0

for s in sections:
    if s['mf'] == 1:                          # general information: already read
        continue

    mf = s['mf']
    mt = s['mt']
    nl = s['nl']
    nz = s['nz']

    # block name and header 
    name = MT_NAME.get(mt, '(n,mt%d)' % mt)
    if mf == 3:
        is_matrix = False
        descr = name + ' cross section'       # vector block, no "matrix"
        out.write('%30s%5d%s%10d%10d%10d\n'
                  % (descr, mt, e12(emax), ngn + 1, 1, 1))
    else:
        is_matrix = True
        descr = name + ' ' + MF_NAME.get(mf, 'mf%d' % mf) + ' matrix'
        out.write('%30s%5d%s%10d%10d%10d%10d\n'
                  % (descr, mt, e12(emax), ngn + 1, ngn, 1, 2))

    # the grids, first block only 
    if not grid_written:
        values = []
        for e in bounds:                      # recoil axis first
            values.append(five_digits(e * 1.0e-6))
        for e in bounds:                      # then incident axis
            values.append(five_digits(e * 1.0e-6))
        for k in range(0, len(values), 6):
            out.write(''.join('%15.7E' % v for v in values[k:k + 6]) + '\n')
        grid_written = True

    # data lines 
    # Records with IG=0 (constant low-energy spectrum) are not used.
    written = 0
    if is_matrix:
        m, flux = gendf.matrix(s)             # (ig, jg) -> (P0, P1, ...)
        for (ig, jg), p in m.items():
            if ig == 0:
                continue
            p1 = p[1] if nl > 1 else 0.0
            out.write('%10d%10d%15.7E%15.7E\n' % (ig, jg, p[0], p1))
            written += 1
    else:
        # vector: body = flux (nl*nz words), cross section (nl*nz words)
        for r in s['recs']:
            if r['ig'] == 0:
                continue
            out.write('%6d%17.7E\n' % (r['ig'], r['a'][nl * nz]))
            written += 1

    # a block without any data line would be discarded by SPECTRA-PKA:
    # write an explicit zero record
    if written == 0 and is_matrix:
        out.write('%10d%10d%15.7E%15.7E\n' % (ngn, 1, 0.0, 0.0))
        written += 1

    n_blocks += 1
    n_data_lines += written

out.close()
print('written %d blocks, %d data lines, grid of %d groups'
      % (n_blocks, n_data_lines, ngn))
