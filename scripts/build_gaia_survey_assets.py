"""Build a Gaia density map, sortable sample, and spatial detail tiles."""
import argparse
import base64
from collections import Counter
import csv
import hashlib
import heapq
import io
import json
import math
from pathlib import Path
import re
import struct
import time
from urllib.parse import urlencode
from urllib.request import Request, urlopen

import astropy.units as u
from astropy.coordinates import SkyCoord

from build_expanded_gaia_assets import corrected_excess

ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = "https://dc.g-vo.org/tap/sync"
TABLE_URL = "https://dc.g-vo.org/tableinfo/gedr3dist.litewithdist"
RADIUS = 15000
OVERVIEW_COUNT = 32000
RANDOM_INDEX_LIMIT = 350_000
PAGE_SIZE = 2000
TILE_CAPACITY = 3500
GRID = 32
TILE_ROW = struct.Struct("<Q8f")
QUERY = """
SELECT source_id,random_index,ra,dec,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,
       phot_bp_rp_excess_factor,phot_g_mean_flux_over_error,phot_bp_mean_flux_over_error,
       phot_rp_mean_flux_over_error,r_med_geo,r_lo_geo,r_hi_geo
FROM gedr3dist.litewithdist
WHERE {index_selection} AND r_med_geo BETWEEN 0.1 AND 15000 AND r_lo_geo>0
      AND r_hi_geo-r_lo_geo<0.7*r_med_geo AND ruwe<1.4 AND visibility_periods_used>8
""".strip()


def download(path, index_limit):
    lower, pages, header = 0, [], None
    while lower < index_limit:
        upper = min(index_limit, lower + 10000)
        query = QUERY.format(index_selection=f"random_index>={lower} AND random_index<{upper}")
        query = query.replace("SELECT", f"SELECT TOP {PAGE_SIZE}", 1) + " ORDER BY random_index"
        form = {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": query, "MAXREC": 10000}
        with urlopen(Request(ARCHIVE, data=urlencode(form).encode()), timeout=90) as response:
            raw = response.read()
        if not raw.startswith(b"source_id,random_index,"):
            raise ValueError(f"Invalid TAP CSV for random indices {lower}–{upper}")
        page_header, records = raw.split(b"\n", 1)
        header = page_header if header is None else header
        indices = [int(row["random_index"]) for row in csv.DictReader(io.StringIO(raw.decode("utf-8")))]
        if (page_header != header or len(indices) > PAGE_SIZE or indices != sorted(set(indices))
                or not all(lower <= value < upper for value in indices)):
            raise ValueError(f"Unexpected source indices in {lower}–{upper}")
        pages.append(records.rstrip(b"\r\n") + b"\n" if records else b"")
        # A full page may have more matches. Resume at the next index.
        lower = indices[-1] + 1 if len(indices) == PAGE_SIZE else upper
        print(f"Downloaded through random_index {lower:,}", flush=True)
        if lower < index_limit:
            time.sleep(1)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(header + b"\n" + b"".join(pages))


def read_pool(path, index_limit):
    pool, seen = [], set()
    with path.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            source_id, random_index = int(row["source_id"]), int(row["random_index"])
            lo, distance, hi = (float(row[key]) for key in ("r_lo_geo", "r_med_geo", "r_hi_geo"))
            if source_id in seen or not (0 <= random_index < index_limit and 0 < lo <= distance <= hi
                                         and .1 <= distance <= RADIUS and hi - lo < .7 * distance):
                raise ValueError("Duplicate or unexpected source in Gaia TAP result")
            seen.add(source_id)
            pool.append((source_id, random_index, float(row["ra"]), float(row["dec"]), distance, lo, hi, row))
    if len(pool) <= OVERVIEW_COUNT:
        raise ValueError("Unexpected Gaia candidate count")
    return sorted(pool)


def diagram_photometry(row, distance, lo, hi):
    if hi - lo > .6 * distance:
        return None
    fields = ("phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag", "phot_bp_rp_excess_factor",
              "phot_g_mean_flux_over_error", "phot_bp_mean_flux_over_error", "phot_rp_mean_flux_over_error")
    if any(not row[key].strip() for key in fields):
        return None
    g, bp, rp, excess, g_snr, bp_snr, rp_snr = (float(row[key]) for key in fields)
    if not all(math.isfinite(value) for value in (g, bp, rp, excess, g_snr, bp_snr, rp_snr)):
        return None
    color, absolute_g = bp - rp, g - 5 * math.log10(distance) + 5
    if not (-1 <= color <= 6 and -10 <= absolute_g <= 18 and g_snr > 50 and bp_snr > 10 and rp_snr > 10):
        return None
    cstar, sigma = corrected_excess(color, excess, g)
    return (color, g, absolute_g) if abs(cstar) <= 3 * sigma else None


def encode_tiles(stars, origin, half, key=""):
    if len(stars) <= TILE_CAPACITY:
        if stars:
            yield key, origin, half, stars
        return
    child_half = half / 2
    octants = [[] for _ in range(8)]
    for row in stars:
        octant = sum((row[i + 1] >= center) << i for i, center in enumerate(origin))
        octants[octant].append(row)
    for i, rows in enumerate(octants):
        center = [value + child_half * (1 if i & (1 << axis) else -1) for axis, value in enumerate(origin)]
        yield from encode_tiles(rows, center, child_half, key + str(i))


def build(path, query, index_limit):
    pool = read_pool(path, index_limit)
    positions = SkyCoord(ra=[row[2] for row in pool] * u.deg, dec=[row[3] for row in pool] * u.deg,
                         distance=[row[4] for row in pool] * u.pc, frame="icrs").galactic
    voxels, candidates, beyond = {}, [], Counter()
    for (source_id, random_index, _, _, distance, lo, hi, raw), xyz in zip(pool, positions.cartesian.xyz.to_value(u.pc).T):
        x, y, z = (float(value) for value in xyz)
        index = tuple(min(GRID - 1, max(0, int((v / RADIUS + 1) * GRID / 2))) for v in (x, y, z))
        cell = voxels.setdefault(index, [0., 0., 0., 0])
        cell[0] += x
        cell[1] += y
        cell[2] += z
        cell[3] += 1
        beyond["beyond5000pc"] += distance > 5000
        beyond["beyond10000pc"] += distance > 10000
        photometry = diagram_photometry(raw, distance, lo, hi)
        if photometry is None:
            continue
        color, g, absolute_g = photometry
        # A continuous weight makes both the luminous and white-dwarf regions
        # easier to see in the sortable sample. Every eligible star has a tile.
        weight = (1 + 8 / (1 + math.exp(absolute_g + 1))
                  + 20 / (1 + math.exp(9 + 3 * color - absolute_g)) / (1 + math.exp(4 * (color - 1.6))))
        quantile = (random_index + .5) / index_limit
        score = -math.log(quantile) / weight
        candidates.append((score, (source_id, x, y, z, color, g, distance, lo, hi)))
    if len(candidates) <= OVERVIEW_COUNT or not beyond["beyond10000pc"]:
        raise ValueError("The Gaia survey lacks the expected coverage")

    overview = sorted(row for _, row in heapq.nsmallest(OVERVIEW_COUNT, candidates))
    chosen = {row[0] for row in overview}
    detail = [row for _, row in candidates if row[0] not in chosen]
    directory = ROOT / "assets/gaia-survey"
    directory.mkdir(exist_ok=True)
    tiles, digest = [], hashlib.sha256()
    for key, (x, y, z), half, rows in encode_tiles(detail, [0, 0, 0], RADIUS):
        payload = b"".join(TILE_ROW.pack(*row) for row in rows)
        name = f"tile-{key or '0'}.bin"
        (directory / name).write_bytes(payload)
        digest.update(name.encode("ascii"))
        digest.update(payload)
        tiles.append([name, x, y, z, half, len(rows)])

    raw_hash = hashlib.sha256(path.read_bytes()).hexdigest()
    asset = {
        "version": digest.hexdigest()[:16], "release": "Gaia DR3", "label": "Galactic survey", "radiusPc": RADIUS,
        "epoch": "J2016.0", "source": "ESA/Gaia/DPAC DR3 and Bailer-Jones et al. (2021) geometric distances",
        "query": query, "archive": ARCHIVE, "distanceCatalogUrl": TABLE_URL, "sourceSha256": raw_hash,
        "queryExecution": "Disjoint, ordered pages of up to 2000 matches covering the complete random-index interval",
        "colorRange": [-1, 6], "magnitudeRange": [-10, 18],
        "densitySourceCount": len(pool), "sortableCount": len(overview), "detailCount": len(detail), **beyond,
        "voxelSizePc": 2 * RADIUS / GRID,
        "density": [[round(x / n, 2), round(y / n, 2), round(z / n, 2), n] for x, y, z, n in voxels.values()],
        "tiles": tiles,
        "overview": base64.b64encode(b"".join(TILE_ROW.pack(*row) for row in overview)).decode("ascii"),
    }
    data = json.dumps(asset, separators=(",", ":"), allow_nan=False).replace("<", r"\u003c").encode()
    html = ROOT / "index.html"
    updated, count = re.subn(rb'<script type="application/json" id="survey-catalog">.*?</script>',
                             lambda _: b'<script type="application/json" id="survey-catalog">' + data + b'</script>',
                             html.read_bytes())
    if count != 1:
        raise ValueError("Expected one Gaia survey catalog slot in index.html")
    html.write_bytes(updated)

    manifest_path = ROOT / "assets/source-manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest[path.name] = {"endpoint": ARCHIVE, "queryIn": "index.html#survey-catalog", "sha256": raw_hash}
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({key: asset[key] for key in ("densitySourceCount", "sortableCount", "detailCount",
                                                "beyond5000pc", "beyond10000pc")}, indent=2))
    print(f"{len(tiles)} tiles")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=ROOT / ".star-data-cache/gaia-survey.csv")
    parser.add_argument("--random-index-limit", type=int, default=RANDOM_INDEX_LIMIT)
    parser.add_argument("--download", action="store_true", help="Download the Gaia TAP sample before building")
    args = parser.parse_args()
    query = QUERY.format(index_selection=f"random_index<{args.random_index_limit}")
    if not args.input.exists():
        if not args.download:
            parser.error(f"Missing {args.input}; use --download")
        download(args.input, args.random_index_limit)
    build(args.input, query, args.random_index_limit)
