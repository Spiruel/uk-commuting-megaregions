# /// script
# requires-python = ">=3.11"
# dependencies = ["geopandas", "igraph", "leidenalg", "numpy", "pandas", "shapely", "pyogrio"]
# ///
"""Build England & Wales commuting megaregions from ONS Census 2021 ODWP01EW.

Run from the project root:  uv run build_megaregions.py
Inputs are listed under DATA_DIR; see README.md for download commands.
"""

import json
import sys
from pathlib import Path

import geopandas as gpd
import igraph as ig
import leidenalg as la
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
DATA_DIR = ROOT / "data" / "raw"
OD_CSV = DATA_DIR / "odwp01ew" / "ODWP01EW_MSOA.csv"
MSOA_GEO = DATA_DIR / "MSOA_2021_EW_BSC_V3.geojson"
MSOA_CENTROIDS = DATA_DIR / "msoa_pwc.gpkg"          # ONS PWC GPKG; MSOA code column is "CODE"
MSOA_TO_LAD = DATA_DIR / "OA_LSOA_MSOA_LAD_Dec2021.csv"  # OA-level lookup; deduped to MSOA below
OUT_DIR = ROOT / "docs"

MAX_COMMUTE_KM = 160.0
TARGET_COMMUNITIES = 22
MIN_INTERNAL_FLOW = 40
MIN_CROSS_FLOW = 10
MSOA_RE = r"^(E02|W02)\d{6}$"

# Greater London's 32 boroughs + City of London (LAD22NM). A region whose top LAD is one of these is named "London".
LONDON_LADS = {
    "Barking and Dagenham", "Barnet", "Bexley", "Brent", "Bromley", "Camden", "City of London",
    "Croydon", "Ealing", "Enfield", "Greenwich", "Hackney", "Hammersmith and Fulham", "Haringey",
    "Harrow", "Havering", "Hillingdon", "Hounslow", "Islington", "Kensington and Chelsea",
    "Kingston upon Thames", "Lambeth", "Lewisham", "Merton", "Newham", "Redbridge",
    "Richmond upon Thames", "Southwark", "Sutton", "Tower Hamlets", "Waltham Forest", "Wandsworth",
    "Westminster",
}


def find_col(df_or_gdf, *must_contain):
    """Return the first column whose upper-cased name contains every fragment."""
    for c in df_or_gdf.columns:
        u = c.upper()
        if all(m.upper() in u for m in must_contain):
            return c
    raise KeyError(f"No column containing {must_contain}; have {list(df_or_gdf.columns)}")


def load_od() -> pd.DataFrame:
    raw = pd.read_csv(OD_CSV, nrows=5)
    print("ODWP01EW columns:", list(raw.columns))
    od = pd.read_csv(OD_CSV)
    # Residence MSOA is the first "...code" column; workplace MSOA is the one mentioning "workplace".
    orig_col = find_col(od, "residence", "code") if any("residence" in c.lower() for c in od.columns) else od.columns[0]
    dest_col = find_col(od, "workplace", "code")
    cnt_col = find_col(od, "count") if any("count" in c.lower() for c in od.columns) else od.columns[-1]
    od = od[[orig_col, dest_col, cnt_col]].rename(columns={orig_col: "orig", dest_col: "dest", cnt_col: "count"})
    od["count"] = pd.to_numeric(od["count"], errors="coerce").fillna(0).astype(int)
    valid = od["orig"].str.match(MSOA_RE) & od["dest"].str.match(MSOA_RE)
    od = od[valid & (od["orig"] != od["dest"]) & (od["count"] > 0)].copy()
    return od


def load_centroids() -> pd.DataFrame:
    pts = gpd.read_file(MSOA_CENTROIDS).to_crs(27700)
    code = "MSOA21CD" if "MSOA21CD" in pts.columns else "CODE"
    pts = pts.set_index(code)
    pts["x"] = pts.geometry.x
    pts["y"] = pts.geometry.y
    wgs = pts.to_crs(4326)
    pts["lon"] = wgs.geometry.x
    pts["lat"] = wgs.geometry.y
    return pts[["x", "y", "lon", "lat"]]


def attach_geometry(od: pd.DataFrame, pts: pd.DataFrame) -> pd.DataFrame:
    od = od.join(pts, on="orig", how="inner")
    od = od.join(pts, on="dest", how="inner", rsuffix="_d")
    dist_km = np.hypot(od["x"] - od["x_d"], od["y"] - od["y_d"]) / 1000.0
    od = od[dist_km < MAX_COMMUTE_KM].copy()
    print(f"Kept {od['count'].sum():,} commuters across {len(od):,} MSOA-to-MSOA flows (< {MAX_COMMUTE_KM} km).")
    return od


def run_leiden(od: pd.DataFrame, target_k: int):
    nodes = sorted(set(od["orig"]) | set(od["dest"]))
    idx = {n: i for i, n in enumerate(nodes)}
    g = ig.Graph(n=len(nodes), edges=list(zip(od["orig"].map(idx), od["dest"].map(idx))), directed=False)
    g.es["weight"] = od["count"].to_numpy(dtype=float)
    g.simplify(combine_edges="sum")

    lo, hi, best = 0.05, 5.0, None
    for _ in range(18):
        mid = (lo + hi) / 2
        part = la.find_partition(g, la.RBConfigurationVertexPartition, weights="weight",
                                 resolution_parameter=mid, seed=42)
        best = (mid, part)
        if len(part) < target_k:
            lo = mid
        elif len(part) > target_k:
            hi = mid
        else:
            break
    res, part = best
    print(f"Leiden: {len(part)} megaregions at resolution {res:.4f}, modularity {part.quality():.4f}")

    base = np.array(part.membership)
    agree = np.zeros(len(nodes), dtype=int)
    for seed in range(10):
        p = la.find_partition(g, la.RBConfigurationVertexPartition, weights="weight",
                              resolution_parameter=res, seed=seed)
        m = np.array(p.membership)
        aligned = np.empty_like(m)
        for cid in np.unique(m):
            mask = m == cid
            vals, cnts = np.unique(base[mask], return_counts=True)
            aligned[mask] = vals[np.argmax(cnts)]
        agree += aligned == base
    print(f"Stability: {(agree >= 9).mean() * 100:.1f}% of MSOAs in the same megaregion in >= 9/10 runs.")
    return pd.Series(base, index=nodes, name="mr_id")


def export(od: pd.DataFrame, membership: pd.Series):
    od = od.copy()
    od["mr_o"] = od["orig"].map(membership)
    od["mr_d"] = od["dest"].map(membership)

    lu = pd.read_csv(MSOA_TO_LAD)
    m_col = find_col(lu, "MSOA21CD")
    l_col = find_col(lu, "LAD22NM")
    msoa_to_lad = lu[[m_col, l_col]].drop_duplicates(m_col).set_index(m_col)[l_col].to_dict()

    internal = od[od["mr_o"] == od["mr_d"]].copy()
    internal["lad"] = internal["dest"].map(msoa_to_lad)
    names = (internal.groupby(["mr_d", "lad"])["count"].sum().reset_index()
             .sort_values("count", ascending=False).drop_duplicates("mr_d")
             .set_index("mr_d")["lad"].to_dict())
    names = {k: ("London" if v in LONDON_LADS else v) for k, v in names.items()}

    stats = {}
    for mr in sorted(membership.unique()):
        stats[int(mr)] = {
            "id": int(mr),
            "name": names.get(mr, f"Region {mr}"),
            "internal": int(od.loc[(od.mr_o == mr) & (od.mr_d == mr), "count"].sum()),
            "inflow": int(od.loc[(od.mr_o != mr) & (od.mr_d == mr), "count"].sum()),
            "outflow": int(od.loc[(od.mr_o == mr) & (od.mr_d != mr), "count"].sum()),
        }

    gdf = gpd.read_file(MSOA_GEO).to_crs(27700)
    gcode = find_col(gdf, "MSOA21CD")
    gdf["mr_id"] = gdf[gcode].map(membership)
    gdf = gdf.dropna(subset=["mr_id"]).copy()
    gdf["mr_id"] = gdf["mr_id"].astype(int)
    dissolved = gdf.dissolve(by="mr_id").reset_index()
    dissolved["geometry"] = dissolved.geometry.simplify(400, preserve_topology=True)
    dissolved = dissolved.to_crs(4326)
    for k in ("name", "internal", "inflow", "outflow"):
        dissolved[k] = dissolved["mr_id"].map(lambda i, k=k: stats[i][k])
    OUT_DIR.mkdir(exist_ok=True)
    dissolved[["mr_id", "name", "internal", "inflow", "outflow", "geometry"]].to_file(
        OUT_DIR / "megaregions.geojson", driver="GeoJSON")

    cross = od["mr_o"] != od["mr_d"]
    keep = (~cross & (od["count"] >= MIN_INTERNAL_FLOW)) | (cross & (od["count"] >= MIN_CROSS_FLOW))
    drawn = od[keep].sort_values("count", ascending=False)

    payload = {
        "total_commuters": int(od["count"].sum()),
        "total_flows": int(len(od)),
        "drawn_commuters": int(drawn["count"].sum()),
        "megaregions": sorted(stats.values(), key=lambda s: s["internal"], reverse=True),
        "flows": [[round(r.lon, 4), round(r.lat, 4), round(r.lon_d, 4), round(r.lat_d, 4),
                   int(r.count), int(r.mr_o), int(r.mr_d)]
                  for r in drawn.itertuples(index=False)],
    }
    (OUT_DIR / "flows.json").write_text(json.dumps(payload, separators=(",", ":")))
    print(f"Wrote {OUT_DIR / 'megaregions.geojson'} and {OUT_DIR / 'flows.json'} ({len(drawn):,} drawn flows).")


if __name__ == "__main__":
    for p in (OD_CSV, MSOA_GEO, MSOA_CENTROIDS, MSOA_TO_LAD):
        if not p.exists():
            sys.exit(f"Missing input: {p}  (see README.md)")
    od = attach_geometry(load_od(), load_centroids())  # adds lon/lat (orig) and lon_d/lat_d (dest)
    membership = run_leiden(od, TARGET_COMMUNITIES)
    export(od, membership)
