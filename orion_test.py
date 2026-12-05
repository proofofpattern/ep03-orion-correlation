"""Proof of Pattern, Test 03: do the Giza pyramids match Orion's Belt, and is that match special?
Shape match = Procrustes fit (move, turn, resize; optionally mirror). Score = leftover misfit as % of layout size.
"""
import itertools, json, numpy as np, pandas as pd

# --- pyramid centres (GeoNames for Khafre/Menkaure, Wikipedia for Khufu) ---
PYR = {"Khufu": (29.9791750, 31.1343583), "Khafre": (29.97601, 31.13096), "Menkaure": (29.97259, 31.12826)}
HEIGHT_M = {"Khufu": 146.6, "Khafre": 143.5, "Menkaure": 65.0}   # original heights
lat0 = np.mean([v[0] for v in PYR.values()])
def enu(lat, lon):  # metres east, north of plateau centre
    return np.array([(lon - np.mean([v[1] for v in PYR.values()])) * 111320 * np.cos(np.radians(lat0)),
                     (lat - lat0) * 110574])
G = np.array([enu(*PYR[k]) for k in ["Khufu", "Khafre", "Menkaure"]])

# --- stars (HYG v3.8) ---
d = pd.read_csv("data/hyg_v38.csv.gz", low_memory=False)
d = d[(d.id != 0)]
def sky_xy(ra_h, dec_d):
    """gnomonic projection about the group's centre; x points east on the sky as seen (RA increases to the left)."""
    ra = np.radians(np.asarray(ra_h) * 15); de = np.radians(np.asarray(dec_d))
    v = np.stack([np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)], -1)
    c = v.mean(0); c /= np.linalg.norm(c)
    ra0 = np.arctan2(c[1], c[0]); de0 = np.arcsin(c[2])
    cosc = np.sin(de0) * np.sin(de) + np.cos(de0) * np.cos(de) * np.cos(ra - ra0)
    x = np.cos(de) * np.sin(ra - ra0) / cosc
    y = (np.cos(de0) * np.sin(de) - np.sin(de0) * np.cos(de) * np.cos(ra - ra0)) / cosc
    return np.stack([-x, y], -1)  # minus: east is left when looking up, so flip to a "picture of the sky"
BELT = ["Alnitak", "Alnilam", "Mintaka"]
b = d.set_index("proper").loc[BELT]
S = sky_xy(b.ra.values, b.dec.values)

def norm(P):
    P = P - P.mean(0); return P / np.linalg.norm(P)
def misfit(A, B, mirror):
    """Procrustes misfit between point sets (same order), as RMS % of layout size."""
    A, B = norm(A), norm(B)
    U, s, Vt = np.linalg.svd(A.T @ B)
    if not mirror and np.linalg.det(U @ Vt) < 0: s[-1] *= -1
    return float(np.sqrt(max(0.0, 1 - s.sum() ** 2)) / np.sqrt(3) * 100)
def best_perm(A, B, mirror):
    return min(misfit(A, B[list(p)], mirror) for p in itertools.permutations(range(3)))

res = {}
res["belt_vs_giza_as_seen"] = misfit(G, S, mirror=False)   # map as the sky appears, north up on both
res["belt_vs_giza_mirrored"] = misfit(G, S, mirror=True)   # allowed to flip one of them
# was the flip needed? which reflection fits?
res["flip_needed"] = res["belt_vs_giza_mirrored"] < res["belt_vs_giza_as_seen"] - 1e-9

# kink: perpendicular offset of the third point from the line through the first two, as % of the first spacing
def kink(P):
    a, bb, c = P; u = (bb - a) / np.linalg.norm(bb - a)
    w = c - bb; off = u[0] * w[1] - u[1] * w[0]; return float(off / np.linalg.norm(bb - a) * 100)
res["kink_giza_pct"] = kink(G); res["kink_belt_pct"] = kink(S)
def ratio(P): return float(np.linalg.norm(P[2] - P[1]) / np.linalg.norm(P[1] - P[0]))
res["spacing_ratio_giza"] = ratio(G); res["spacing_ratio_belt"] = ratio(S)
res["giza_span_m"] = float(np.linalg.norm(G[2] - G[0]))
res["belt_span_deg"] = float(np.degrees(np.linalg.norm(S[2] - S[0])))
res["mags"] = dict(zip(BELT, b.mag.round(2).tolist()))
res["heights_m"] = HEIGHT_M
# azimuth of pyramid line Khufu->Menkaure (degrees from north)
v = G[2] - G[0]; res["giza_line_azimuth_deg"] = float((np.degrees(np.arctan2(v[0], v[1]))) % 360)

# --- null: bright, compact star triplets anywhere in the sky ---
out = {}
for mag_lim in [3.0, 3.5]:
    st = d[d.mag <= mag_lim].reset_index(drop=True)
    ra = np.radians(st.ra.values * 15); de = np.radians(st.dec.values)
    V = np.stack([np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)], -1)
    sep = np.degrees(np.arccos(np.clip(V @ V.T, -1, 1)))
    for max_span in [6.0, 10.0]:
        n = len(st); scores = []; names = []
        for i in range(n):
            nb = np.where((sep[i] <= max_span) & (np.arange(n) > i))[0]
            for j, k in itertools.combinations(nb, 2):
                if sep[j, k] > max_span: continue
                P = sky_xy(st.ra.values[[i, j, k]], st.dec.values[[i, j, k]])
                scores.append(best_perm(G, P, mirror=True)); names.append((st.proper[i], st.proper[j], st.proper[k], st.con[i]))
        scores = np.array(scores)
        thr = res["belt_vs_giza_mirrored"]
        better = int((scores <= thr + 1e-9).sum())
        top = np.argsort(scores)[:12]
        out[f"mag{mag_lim}_span{max_span:g}"] = {"stars": n, "triplets": len(scores), "as_good_or_better": better,
            "best": [[*map(lambda x: x if isinstance(x, str) else "", names[t]), round(float(scores[t]), 2)] for t in top]}
res["sky_null"] = out
json.dump(res, open("results.json", "w"), indent=1)
print(json.dumps({k: v for k, v in res.items() if k != "sky_null"}, indent=1))
for k, v in out.items(): print(k, v["stars"], v["triplets"], v["as_good_or_better"]); print("  ", v["best"][:6])
