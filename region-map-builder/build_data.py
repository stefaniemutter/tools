#!/usr/bin/env python3
"""Rebuild geo.js for the Region Map Builder.

Usage:
  python3 -I build_data.py CB_COUNTY.shp TIGER_COUNTY.shp BLOCKGROUPS.geojson geo.js

Inputs
  CB_COUNTY.shp      Census cartographic boundary counties (cb_YYYY_us_county_500k), with its .dbf beside it.
                     Clipped to the shoreline, so Virginia gets a clean coast. Used for the state outline,
                     every locality, and the Ready Region at the "outline" and "counties and cities" levels.
  TIGER_COUNTY.shp   Full-detail TIGER/Line counties (tl_YYYY_us_county). Includes water out to the state line.
                     Used only so county and region lines match the block groups, which are also TIGER.
  BLOCKGROUPS.geojson  Block groups for the 11 Ready Region North Central localities (properties.GEOID).

Output
  geo.js, one record per line: window.RRNC_GEO = [ ... ].  Rings are Google-polyline strings (1e-5 degrees).
    rr / rrT        the 11 localities, cb / TIGER geometry     region / regionT   dissolved region outline
    state           dissolved Virginia outline (cb)             va                 the other 122 localities (cb)
    bg              block-group rings, one record per locality (same index order as rr)
"""
import json
import math
import os
import struct
import sys
from collections import defaultdict

cb_path, tl_path, bg_path, out_path = sys.argv[1:5]

REGION_FIPS = {  # Ready Region North Central
    "51033": "Caroline", "51047": "Culpeper", "51061": "Fauquier", "51099": "King George",
    "51107": "Loudoun", "51153": "Prince William", "51177": "Spotsylvania", "51179": "Stafford",
    "51630": "Fredericksburg", "51683": "Manassas", "51685": "Manassas Park",
}
CITY = {"51630", "51683", "51685"}


def ring_area(r):
    return 0.5 * sum(r[i][0] * r[i + 1][1] - r[i + 1][0] * r[i][1] for i in range(len(r) - 1))


def centroid(rings):
    big = max(rings, key=lambda r: abs(ring_area(r)))
    a = ring_area(big)
    cx = sum((big[i][0] + big[i + 1][0]) * (big[i][0] * big[i + 1][1] - big[i + 1][0] * big[i][1])
             for i in range(len(big) - 1)) / (6 * a)
    cy = sum((big[i][1] + big[i + 1][1]) * (big[i][0] * big[i + 1][1] - big[i + 1][0] * big[i][1])
             for i in range(len(big) - 1)) / (6 * a)
    return cx, cy


def read_shp(path, bbox=None):
    """Yield (record_index, rings) for polygon records, optionally only those touching bbox."""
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
        xmin, ymin, xmax, ymax = struct.unpack("<4d", body[4:36])
        if bbox and (xmax < bbox[0] or xmin > bbox[2] or ymax < bbox[1] or ymin > bbox[3]):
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


# ---- cartographic boundary file: Virginia by GEOID ----
print("reading", cb_path)
dbf = read_dbf(os.path.splitext(cb_path)[0] + ".dbf")
cb = {}
for i, rings in read_shp(cb_path, bbox=(-84, 36, -75, 40)):
    if dbf[i]["STATEFP"] == "51":
        cb[dbf[i]["GEOID"]] = rings
print("virginia localities:", len(cb))
assert len(cb) == 133, "expected 95 counties + 38 independent cities"
assert set(REGION_FIPS) <= set(cb)

# ---- TIGER file: match the 11 localities by centroid ----
print("reading", tl_path)
cb_cent = {g: centroid(cb[g]) for g in REGION_FIPS}
tl = {}
for i, rings in read_shp(tl_path, bbox=(-78.4, 37.7, -76.8, 39.4)):
    c = centroid(rings)
    for g, cc in cb_cent.items():
        d = math.hypot(c[0] - cc[0], c[1] - cc[1])
        if d < 0.03 and (g not in tl or d < tl[g][0]):
            tl[g] = (d, rings)
assert set(tl) == set(REGION_FIPS), sorted(set(REGION_FIPS) - set(tl))
tl = {g: v[1] for g, v in tl.items()}

TOL_RR, TOL_STATE = 1e-4, 2e-4
order = sorted(REGION_FIPS, key=lambda g: REGION_FIPS[g])
rec = []
for i, g in enumerate(order):
    rec.append({"t": "rr", "i": i, "n": REGION_FIPS[g], "k": "city" if g in CITY else "county",
                "r": [encode(r, TOL_RR) for r in cb[g]]})
for i, g in enumerate(order):
    rec.append({"t": "rrT", "i": i, "r": [encode(r, TOL_RR) for r in tl[g]]})
rec.append({"t": "region", "r": [encode(l, TOL_RR) for l in dissolve([cb[g] for g in REGION_FIPS])]})
rec.append({"t": "regionT", "r": [encode(l, TOL_RR) for l in dissolve([tl[g] for g in REGION_FIPS])]})
state_loops = dissolve(list(cb.values()))
print("state loops:", len(state_loops), " region loops:", len(rec[-2]["r"]), len(rec[-1]["r"]))
rec.append({"t": "state", "r": [encode(l, TOL_STATE) for l in state_loops]})
for g in sorted(set(cb) - set(REGION_FIPS)):
    rec.append({"t": "va", "r": [encode(r, TOL_STATE) for r in cb[g]]})

# ---- block groups ----
print("reading", bg_path)
idx = {g: i for i, g in enumerate(order)}
bg = [[] for _ in order]
n = 0
for f in json.load(open(bg_path))["features"]:
    i = idx[f["properties"]["GEOID"][:5]]
    for poly in f["geometry"]["coordinates"]:
        for ring in poly:
            bg[i].append(encode([tuple(p) for p in ring], TOL_RR))
    n += 1
print("block groups:", n)
for i, rings in enumerate(bg):
    rec.append({"t": "bg", "i": i, "r": rings})

with open(out_path, "w") as f:
    f.write("/* Boundary data for the Region Map Builder. Built by build_data.py.\n"
            "   Virginia and Ready Region outlines: U.S. Census Bureau cartographic boundary counties (shoreline-clipped).\n"
            "   Block groups and the lines that sit with them: Census TIGER/Line. Rings are Google polylines at 1e-5 degrees. */\n")
    f.write("window.RRNC_GEO=[\n" + ",\n".join(json.dumps(x, separators=(",", ":")) for x in rec) + "\n];\n")
print("wrote", out_path, round(os.path.getsize(out_path) / 1e6, 2), "MB")
