#!/usr/bin/env python3
"""Rebuild the boundary data for the Region Map Builder.

Usage:
  python3 -I build_data.py cb_YYYY_51_bg_500k.shp OUT_DIR

Input
  The Census cartographic boundary file of Virginia block groups (cb_YYYY_51_bg_500k, with its .dbf beside it).
  It is clipped to the shoreline, and neighbouring shapes share their edges exactly, so county and city
  lines, Ready Region borders and the state outline are all derived from it by dissolving.
  Use a 2020-or-later vintage so the block groups match current Census and ACS data.

Output (in OUT_DIR)
  geo.js            window.RRGEO = [...]   state outline, nine Ready Region outlines, 133 localities
  bg/region-N.js    window.RRBG[N] = [...] block-group rings for Ready Region N (1 to 9), loaded on demand
  Rings are Google-polyline strings at 1e-5 degrees.

Which locality belongs to which Ready Region comes from the REGIONS table below, taken from the
Child Care Aware of Virginia "Ready Region Contact" list (as of March 2024). Edit it if a locality moves.
"""
import json
import math
import os
import struct
import sys
from collections import defaultdict

REGIONS = [
    ('Southwest', [
        ('51021', 'Bland', 'county'),
        ('51520', 'Bristol', 'city'),
        ('51027', 'Buchanan', 'county'),
        ('51035', 'Carroll', 'county'),
        ('51051', 'Dickenson', 'county'),
        ('51063', 'Floyd', 'county'),
        ('51640', 'Galax', 'city'),
        ('51071', 'Giles', 'county'),
        ('51077', 'Grayson', 'county'),
        ('51105', 'Lee', 'county'),
        ('51121', 'Montgomery', 'county'),
        ('51720', 'Norton', 'city'),
        ('51155', 'Pulaski', 'county'),
        ('51750', 'Radford', 'city'),
        ('51167', 'Russell', 'county'),
        ('51169', 'Scott', 'county'),
        ('51173', 'Smyth', 'county'),
        ('51185', 'Tazewell', 'county'),
        ('51191', 'Washington', 'county'),
        ('51195', 'Wise', 'county'),
        ('51197', 'Wythe', 'county'),
    ]),
    ('West', [
        ('51005', 'Alleghany', 'county'),
        ('51017', 'Bath', 'county'),
        ('51023', 'Botetourt', 'county'),
        ('51530', 'Buena Vista', 'city'),
        ('51580', 'Covington', 'city'),
        ('51045', 'Craig', 'county'),
        ('51067', 'Franklin', 'county'),
        ('51089', 'Henry', 'county'),
        ('51091', 'Highland', 'county'),
        ('51678', 'Lexington', 'city'),
        ('51690', 'Martinsville', 'city'),
        ('51141', 'Patrick', 'county'),
        ('51770', 'Roanoke', 'city'),
        ('51161', 'Roanoke', 'county'),
        ('51163', 'Rockbridge', 'county'),
        ('51775', 'Salem', 'city'),
    ]),
    ('Southside', [
        ('51007', 'Amelia', 'county'),
        ('51009', 'Amherst', 'county'),
        ('51011', 'Appomattox', 'county'),
        ('51019', 'Bedford', 'county'),
        ('51025', 'Brunswick', 'county'),
        ('51031', 'Campbell', 'county'),
        ('51037', 'Charlotte', 'county'),
        ('51049', 'Cumberland', 'county'),
        ('51590', 'Danville', 'city'),
        ('51083', 'Halifax', 'county'),
        ('51111', 'Lunenburg', 'county'),
        ('51680', 'Lynchburg', 'city'),
        ('51117', 'Mecklenburg', 'county'),
        ('51135', 'Nottoway', 'county'),
        ('51143', 'Pittsylvania', 'county'),
        ('51147', 'Prince Edward', 'county'),
    ]),
    ('Central', [
        ('51036', 'Charles City', 'county'),
        ('51041', 'Chesterfield', 'county'),
        ('51570', 'Colonial Heights', 'city'),
        ('51053', 'Dinwiddie', 'county'),
        ('51595', 'Emporia', 'city'),
        ('51075', 'Goochland', 'county'),
        ('51081', 'Greensville', 'county'),
        ('51085', 'Hanover', 'county'),
        ('51087', 'Henrico', 'county'),
        ('51670', 'Hopewell', 'city'),
        ('51127', 'New Kent', 'county'),
        ('51730', 'Petersburg', 'city'),
        ('51145', 'Powhatan', 'county'),
        ('51149', 'Prince George', 'county'),
        ('51760', 'Richmond', 'city'),
        ('51181', 'Surry', 'county'),
        ('51183', 'Sussex', 'county'),
    ]),
    ('Southeastern', [
        ('51001', 'Accomack', 'county'),
        ('51550', 'Chesapeake', 'city'),
        ('51620', 'Franklin', 'city'),
        ('51093', 'Isle of Wight', 'county'),
        ('51710', 'Norfolk', 'city'),
        ('51131', 'Northampton', 'county'),
        ('51740', 'Portsmouth', 'city'),
        ('51175', 'Southampton', 'county'),
        ('51800', 'Suffolk', 'city'),
        ('51810', 'Virginia Beach', 'city'),
    ]),
    ('Chesapeake Bay', [
        ('51057', 'Essex', 'county'),
        ('51073', 'Gloucester', 'county'),
        ('51650', 'Hampton', 'city'),
        ('51095', 'James City', 'county'),
        ('51101', 'King William', 'county'),
        ('51097', 'King and Queen', 'county'),
        ('51103', 'Lancaster', 'county'),
        ('51115', 'Mathews', 'county'),
        ('51119', 'Middlesex', 'county'),
        ('51700', 'Newport News', 'city'),
        ('51133', 'Northumberland', 'county'),
        ('51735', 'Poquoson', 'city'),
        ('51159', 'Richmond', 'county'),
        ('51193', 'Westmoreland', 'county'),
        ('51830', 'Williamsburg', 'city'),
        ('51199', 'York', 'county'),
    ]),
    ('Capital Area', [
        ('51510', 'Alexandria', 'city'),
        ('51013', 'Arlington', 'county'),
        ('51059', 'Fairfax', 'county'),
        ('51600', 'Fairfax', 'city'),
        ('51610', 'Falls Church', 'city'),
    ]),
    ('North Central', [
        ('51033', 'Caroline', 'county'),
        ('51047', 'Culpeper', 'county'),
        ('51061', 'Fauquier', 'county'),
        ('51630', 'Fredericksburg', 'city'),
        ('51099', 'King George', 'county'),
        ('51107', 'Loudoun', 'county'),
        ('51683', 'Manassas', 'city'),
        ('51685', 'Manassas Park', 'city'),
        ('51153', 'Prince William', 'county'),
        ('51177', 'Spotsylvania', 'county'),
        ('51179', 'Stafford', 'county'),
    ]),
    ('Blue Ridge', [
        ('51003', 'Albemarle', 'county'),
        ('51015', 'Augusta', 'county'),
        ('51029', 'Buckingham', 'county'),
        ('51540', 'Charlottesville', 'city'),
        ('51043', 'Clarke', 'county'),
        ('51065', 'Fluvanna', 'county'),
        ('51069', 'Frederick', 'county'),
        ('51079', 'Greene', 'county'),
        ('51660', 'Harrisonburg', 'city'),
        ('51109', 'Louisa', 'county'),
        ('51113', 'Madison', 'county'),
        ('51125', 'Nelson', 'county'),
        ('51137', 'Orange', 'county'),
        ('51139', 'Page', 'county'),
        ('51157', 'Rappahannock', 'county'),
        ('51165', 'Rockingham', 'county'),
        ('51171', 'Shenandoah', 'county'),
        ('51790', 'Staunton', 'city'),
        ('51187', 'Warren', 'county'),
        ('51820', 'Waynesboro', 'city'),
        ('51840', 'Winchester', 'city'),
    ]),
]

TOL_LOC, TOL_BG, TOL_STATE = 1e-4, 1e-4, 2e-4


def read_shp(path):
    """Yield (record_index, rings) for polygon records."""
    data = open(path, "rb").read()
    pos, idx = 100, 0
    while pos < len(data):
        _, clen = struct.unpack(">ii", data[pos:pos + 8])
        pos += 8
        body = data[pos:pos + clen * 2]
        pos += clen * 2
        idx += 1
        if struct.unpack("<i", body[:4])[0] != 5:
            continue
        npart, npts = struct.unpack("<2i", body[36:44])
        parts = list(struct.unpack(f"<{npart}i", body[44:44 + 4 * npart])) + [npts]
        off = 44 + 4 * npart
        flat = struct.unpack(f"<{2 * npts}d", body[off:off + 16 * npts])
        pts = [(flat[2 * i], flat[2 * i + 1]) for i in range(npts)]
        yield idx - 1, [pts[parts[i]:parts[i + 1]] for i in range(npart)]


def read_dbf(path):
    d = open(path, "rb").read()
    n, hlen, rlen = struct.unpack("<IHH", d[4:12])
    fields, p = [], 32
    while d[p] != 0x0D:
        fields.append((d[p:p + 11].split(b"\0")[0].decode(), d[p + 16]))
        p += 32
    rows = []
    for i in range(n):
        rec = d[hlen + i * rlen:hlen + (i + 1) * rlen]
        off, row = 1, {}
        for name, ln in fields:
            row[name] = rec[off:off + ln].decode("latin-1").strip()
            off += ln
        rows.append(row)
    return rows


def dissolve(ring_lists):
    """Outer boundary loops: drop every edge that a neighbour also has, reversed."""
    edges = set()
    for rings in ring_lists:
        for r in rings:
            for a, b in zip(r[:-1], r[1:]):
                edges.add((a, b))
    nxt = defaultdict(list)
    for a, b in edges:
        if (b, a) not in edges:
            nxt[a].append(b)
    loops = []
    for a in list(nxt):
        while nxt[a]:
            cur, loop = a, [a]
            while nxt[cur]:
                n = nxt[cur].pop()
                loop.append(n)
                cur = n
                if cur == a:
                    break
            assert loop[-1] == loop[0], "boundary did not close; shared edges do not match"
            loops.append(loop)
    return loops


def thin(ring, tol):
    out = [ring[0]]
    for p in ring[1:-1]:
        if math.hypot(p[0] - out[-1][0], p[1] - out[-1][1]) >= tol:
            out.append(p)
    out.append(ring[-1])
    return out


def enc_num(v):
    v = ~(v << 1) if v < 0 else (v << 1)
    s = ""
    while v >= 0x20:
        s += chr((0x20 | (v & 0x1F)) + 63)
        v >>= 5
    return s + chr(v + 63)


def encode(ring, tol):
    s, plat, plon = "", 0, 0
    for lon, lat in thin(ring, tol):
        ilat, ilon = round(lat * 1e5), round(lon * 1e5)
        s += enc_num(ilat - plat) + enc_num(ilon - plon)
        plat, plon = ilat, ilon
    return s


shp_path, out_dir = sys.argv[1:3]
os.makedirs(os.path.join(out_dir, "bg"), exist_ok=True)

print("reading", shp_path)
dbf = read_dbf(os.path.splitext(shp_path)[0] + ".dbf")
by_loc = defaultdict(list)
for i, rings in read_shp(shp_path):
    if dbf[i]["STATEFP"] == "51":
        by_loc[dbf[i]["GEOID"][:5]].append(rings)
n_bg = {g: len(v) for g, v in by_loc.items()}

table = [(ri, f, n, k) for ri, (_, locs) in enumerate(REGIONS) for f, n, k in locs]
assert len(table) == 133 and len({t[1] for t in table}) == 133, "REGIONS must list each locality once"
assert set(by_loc) == {t[1] for t in table}, "block groups and REGIONS disagree on the list of localities"
print("localities:", len(table), " block groups:", sum(n_bg.values()))

rec = []
loops_of = {}
for i, (ri, f, n, k) in enumerate(table):
    loops_of[f] = dissolve(by_loc[f])
    rec.append({"t": "loc", "i": i, "f": f, "n": n, "k": k, "g": ri, "b": n_bg[f],
                "r": [encode(l, TOL_LOC) for l in loops_of[f]]})
head_rec = []
for ri, (name, locs) in enumerate(REGIONS):
    loops = dissolve([loops_of[f] for f, _, _ in locs])
    head_rec.append({"t": "region", "i": ri, "n": name, "r": [encode(l, TOL_LOC) for l in loops]})
    print("  %d %-15s %2d localities, %4d block groups, %d outline loop(s)" % (
        ri + 1, name, len(locs), sum(n_bg[f] for f, _, _ in locs), len(loops)))
state = dissolve(list(loops_of.values()))
print("state loops:", len(state))
head_rec.append({"t": "state", "r": [encode(l, TOL_STATE) for l in state]})

banner = ("/* Boundary data for the Region Map Builder. Built by build_data.py from the U.S. Census Bureau\n"
          "   cartographic boundary block groups (shoreline-clipped). Rings are Google polylines at 1e-5 degrees. */\n")
with open(os.path.join(out_dir, "geo.js"), "w") as fh:
    fh.write(banner + "window.RRGEO=[\n" + ",\n".join(json.dumps(x, separators=(",", ":")) for x in head_rec + rec) + "\n];\n")
print("geo.js", round(os.path.getsize(os.path.join(out_dir, "geo.js")) / 1e6, 2), "MB")

for ri, (name, locs) in enumerate(REGIONS):
    rings = [encode(r, TOL_BG) for f, _, _ in locs for poly in by_loc[f] for r in poly]
    p = os.path.join(out_dir, "bg", "region-%d.js" % (ri + 1))
    with open(p, "w") as fh:
        fh.write("window.RRBG=window.RRBG||{};window.RRBG[%d]=%s;\n" % (ri, json.dumps(rings, separators=(",", ":"))))
    print("  bg/region-%d.js" % (ri + 1), round(os.path.getsize(p) / 1e6, 2), "MB")
