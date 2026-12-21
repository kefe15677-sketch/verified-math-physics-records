#!/usr/bin/env python3
"""certify_69_lines.py  --  Computational benchmark package.

Reads a rational coordinate file (69 lines in R^5, one vector per row, 5 numbers per row;
each number a decimal string or fraction like 3/7) and certifies, with EXACT rational
arithmetic (python fractions, no floating point anywhere in the decision):

  1. exactly 69 nonzero vectors in R^5;
  2. r_max = max over all 69*68/2 = 2346 pairs of (u.v)^2 / ((u.u)(v.v))   (exact Fraction);
     this is cos^2 of the smallest angle between any two of the lines;
  3. s = 1 - r_max  = sin^2(min angle) = the "squared chordal distance" used in Cohn's table;
     PASS needs s > 0.4644118240, which is above every value that rounds to the table's
     0.4644118239 (so strictly beats Cohn's table entry for d=5, N=69);
  4. rigorous interval (mpmath.iv, outward rounding) for the min angle in degrees,
     theta = atan2(sqrt(s), sqrt(r_max)); PASS needs lower end > 42.9592221103 + 1e-9 degrees.

Needs: python 3 and mpmath (only for step 4 interval arithmetic).
Usage: python3 certify_69_lines.py [coordinate_file]
"""
import sys
from fractions import Fraction
from itertools import combinations

COORD = sys.argv[1] if len(sys.argv) > 1 else "coordinates_69_lines_R5_rational.txt"
COHN_S = Fraction("0.4644118239")          # Cohn table, d=5, N=69 (sq. chordal distance)
COHN_S_UPPER = Fraction("0.4644118240")    # anything that rounds to the table value is below this
COHN_DEG = Fraction("42.9592221103")       # Cohn's value as a minimum angle in degrees (derived)

rows = []
for line in open(COORD):
    line = line.split("#")[0].strip()
    if line:
        rows.append([Fraction(t) for t in line.replace(",", " ").split()])

ok = True
def check(name, cond, extra=""):
    global ok
    ok = ok and bool(cond)
    print(("PASS " if cond else "FAIL ") + name + (("  " + extra) if extra else ""))

check("69 vectors", len(rows) == 69, "(found %d)" % len(rows))
check("each vector has 5 coordinates", all(len(r) == 5 for r in rows))
nn = [sum(x * x for x in r) for r in rows]
check("all vectors nonzero", all(n > 0 for n in nn))

rmax, arg = Fraction(0), None
for i, j in combinations(range(len(rows)), 2):
    d = sum(a * b for a, b in zip(rows[i], rows[j]))
    r = d * d / (nn[i] * nn[j])
    if r > rmax:
        rmax, arg = r, (i, j)
npairs = len(rows) * (len(rows) - 1) // 2
check("pairs checked = 2346", npairs == 2346, "(%d)" % npairs)
check("lines distinct (r_max < 1)", rmax < 1)

s = 1 - rmax
print("r_max = cos^2(min angle), exact fraction has %d-digit numerator; attained at pair %s" % (len(str(rmax.numerator)), arg))
print("r_max  ~ %s" % (rmax.numerator * 10**40 // rmax.denominator / 10**40))
print("s=1-r_max (sin^2 of min angle) ~ %s" % (s.numerator * 10**40 // s.denominator / 10**40))
check("exact: s > 0.4644118240  (beats Cohn table 0.4644118239)", s > COHN_S_UPPER,
      "margin >= %s" % float(s - COHN_S_UPPER))
print("   margin over table value 0.4644118239 itself ~ %.3e" % float(s - COHN_S))

try:
    from mpmath import iv
except ImportError:
    print("FAIL mpmath not installed (needed for the angle interval)")
    sys.exit(1)
iv.dps = 80
def ivf(q):           # exact rational -> rigorous interval enclosure
    return iv.mpf(q.numerator) / iv.mpf(q.denominator)
theta = iv.atan2(iv.sqrt(ivf(s)), iv.sqrt(ivf(rmax))) * 180 / iv.pi
lo, hi = theta.a, theta.b
from mpmath import mp, mpf
mp.dps = 40
print("certified min angle (degrees) in [%s , %s]" % (mp.nstr(mpf(lo), 30), mp.nstr(mpf(hi), 30)))
print("width of interval = %s" % iv.nstr(theta.delta if hasattr(theta,"delta") else theta.b-theta.a, 3))
cohn_deg_iv = ivf(COHN_DEG)
check("interval: min angle lower end > 42.9592221103 + 1e-9 deg", iv.mpf(lo) > cohn_deg_iv + iv.mpf("1e-9"),
      "improvement over Cohn >= %s deg" % mp.nstr(mpf(lo) - mpf(42.9592221103), 6))
print()
print("RESULT: " + ("PASS" if ok else "FAIL"))
sys.exit(0 if ok else 1)
