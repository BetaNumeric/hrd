"""Build the 15 kpc teaching sample from ESA's Gaia DR4 all-sky extract."""
import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import re
from urllib.request import urlopen

import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parents[1]
SOURCE = "https://cdn.gea.esac.esa.int/Gaia/gdr4/GaiaSource/_thumbnail.parquet"
RELEASE = "https://www.cosmos.esa.int/web/gaia/data-release-4"
DOCUMENTATION = ("https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/"
                 "chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_gaia_source.html")
RADIUS_PC = 15000
FIELD_SIZE = 20000
FIELDS = """
source_id random_index ref_epoch ra dec l b
parallax parallax_error tentative_parallax_bias ruwe visibility_periods_used unreliable_astrometry
unreliable_g_photometry blended bp_rp phot_g_mean_mag phot_g_mean_flux_over_error
phot_bp_mean_flux_over_error phot_rp_mean_flux_over_error
distance_gspphot ap_origin classprob_dsc_combmod_star
""".split()


def finite(value):
    return value is not None and math.isfinite(value)


def sample(path):
    rows = pq.read_table(path, columns=FIELDS).to_pylist()
    if (len(rows) != FIELD_SIZE or {r["random_index"] for r in rows} != set(range(FIELD_SIZE))
            or len({r["source_id"] for r in rows}) != FIELD_SIZE
            or any(r["ref_epoch"] != 2017.5 for r in rows)):
        raise ValueError("Expected the complete Gaia DR4 all-sky extract at J2017.5")

    stars, counts = [], Counter()
    for row in sorted(rows, key=lambda row: row["source_id"]):
        color, apparent_g = row["bp_rp"], row["phot_g_mean_mag"]
        g_snr, bp_snr, rp_snr = (row[f"phot_{band}_mean_flux_over_error"] for band in ("g", "bp", "rp"))
        if not (row["unreliable_g_photometry"] is False and row["blended"] == 0
                and all(finite(v) for v in (color, apparent_g, g_snr, bp_snr, rp_snr))
                and -1 <= color <= 6 and g_snr > 50 and bp_snr > 10 and rp_snr > 10):
            continue

        parallax, error, bias = (row[key] for key in ("parallax", "parallax_error", "tentative_parallax_bias"))
        ruwe = row["ruwe"]
        model_distance = None
        if (row["unreliable_astrometry"] is False and (row["visibility_periods_used"] or 0) > 8
                and all(finite(v) for v in (parallax, error, bias, ruwe))
                and error > 0 and ruwe < 1.4 and parallax - bias >= 5 * error):
            distance = 1000 / (parallax - bias)
            method = "parallax"
        else:
            model_distance = row["distance_gspphot"]
            if (row["ap_origin"] != "ap_xp" or not .99 <= (row["classprob_dsc_combmod_star"] or 0) <= 1
                    or not finite(model_distance) or model_distance <= 0):
                continue
            distance = model_distance
            method = "GSP-Phot"

        absolute_g = apparent_g - 5 * math.log10(distance) + 5
        if distance > RADIUS_PC or not -10 <= absolute_g <= 18:
            continue
        if not all(finite(row[key]) for key in ("ra", "dec", "l", "b")):
            continue
        longitude, latitude = math.radians(row["l"]), math.radians(row["b"])
        in_plane = distance * math.cos(latitude)
        xyz = [in_plane * math.cos(longitude), in_plane * math.sin(longitude), distance * math.sin(latitude)]
        counts[method] += 1
        counts["beyond5000pc"] += distance > 5000
        counts["beyond10000pc"] += distance > 10000
        stars.append([
            str(row["source_id"]), row["ra"], row["dec"], parallax if finite(parallax) else None,
            error if finite(error) else None, *[round(v, 6) for v in xyz], color,
            None, None, None, None, False, absolute_g, apparent_g, row["b"],
            None, None, None, None, model_distance, bias if method == "parallax" else None,
        ])
    if not (counts["parallax"] and counts["GSP-Phot"] and counts["beyond10000pc"]):
        raise ValueError("Missing distance-method or distant-star coverage")
    return stars, dict(counts)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache-dir", type=Path, default=ROOT / ".star-data-cache")
    parser.add_argument("--download", action="store_true", help="Download ESA's all-sky Parquet extract if missing")
    args = parser.parse_args()
    raw = args.cache_dir / "dr4-GaiaSource.parquet"
    if not raw.exists():
        if not args.download:
            parser.error(f"Missing {raw}; use --download")
        with urlopen(SOURCE, timeout=60) as response:
            payload = response.read()
        if not (payload.startswith(b"PAR1") and payload.endswith(b"PAR1")):
            raise ValueError("Expected an ESA Parquet file")
        raw.parent.mkdir(parents=True, exist_ok=True)
        raw.write_bytes(payload)

    stars, counts = sample(raw)
    asset = {
        "version": 1, "release": "Gaia DR4", "releaseUrl": RELEASE, "epoch": "J2017.5",
        "source": "ESA/Gaia/DPAC gaiadr4.gaia_source", "sourceUrl": SOURCE, "documentation": DOCUMENTATION,
        "license": "CC BY-NC 3.0 IGO", "licenseUrl": "https://www.cosmos.esa.int/web/gaia-users/license",
        "sampling": "ESA GaiaSource all-sky extract, random_index 0 through 19999, with display cuts",
        "selection": "Reliable G photometry, no blended-transit flag, G flux SNR > 50, BP/RP flux SNR > 10, "
                     "BP-RP from -1 to 6, absolute G from -10 to 18 and estimated distance <= 15000 pc",
        "distanceMethod": "Use 1000/(parallax-tentative_parallax_bias) when corrected parallax SNR >= 5, "
                          "unreliable_astrometry is false, RUWE < 1.4 and visibility periods > 8. "
                          "Otherwise use published distance_gspphot for ap_origin=ap_xp and DSC single-star probability >= 0.99.",
        "magnitudeMethod": "G - 5*log10(distance_pc) + 5 from observed G without additional extinction correction",
        "coordinateSystem": "Solar-barycentric Galactic XYZ from Gaia DR4 l, b, and the selected distance",
        "selectionStats": {"input": FIELD_SIZE, "retained": len(stars), **counts},
        "columns": ["sourceId", "ra", "dec", "parallax", "parallaxError", "xPc", "yPc", "zPc", "bpRp",
                    "luminosity", "temperature", "luminosityLower", "luminosityUpper", "luminosityIntervalValid",
                    "absoluteG", "apparentG", "galacticLatitude", "correctedExcess",
                    "distanceMedianPc", "distanceLowerPc", "distanceUpperPc", "modelDistancePc", "parallaxBias"],
        "distanceRangePc": [0, RADIUS_PC], "radiusPc": RADIUS_PC,
        "colorRange": [-1, 6], "magnitudeRange": [-10, 18], "stars": stars,
    }

    output = "assets/gaia-dr4-catalog.json"
    serialized = json.dumps(asset, separators=(",", ":"), allow_nan=False).replace("<", r"\u003c")
    html_path = ROOT / "index.html"
    html = html_path.read_bytes()
    pattern = rb'<script type="application/json" id="dr4-catalog">.*?</script>'
    tag = f'<script type="application/json" id="dr4-catalog">{serialized}</script>'.encode("utf-8")
    updated, replacements = re.subn(pattern, lambda _: tag, html)
    if replacements != 1:
        raise ValueError("Expected exactly one DR4 catalog slot in index.html")
    (ROOT / output).write_bytes(serialized.encode("utf-8") + b"\n")
    html_path.write_bytes(updated)

    manifest_path = ROOT / "assets/source-manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest[raw.name] = {"url": SOURCE, "asset": output, "sha256": hashlib.sha256(raw.read_bytes()).hexdigest()}
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(asset["selectionStats"], indent=2))


if __name__ == "__main__":
    main()
