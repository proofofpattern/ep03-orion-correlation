import json, numpy as np
exec(open("orion_test.py").read().split("# --- null")[0])
BASE = {"Khufu": 230.33, "Khafre": 215.25, "Menkaure": 103.4}
names = ["Khufu", "Khafre", "Menkaure"]
# SE corner = centre + (half side east, half side south); pyramids are aligned to cardinal directions
SE = np.array([G[i] + np.array([BASE[n] / 2, -BASE[n] / 2]) for i, n in enumerate(names)])
def offset_m(P):
    a, b_, c = P; u = (c - a) / np.linalg.norm(c - a); w = b_ - a
    return float(u[0] * w[1] - u[1] * w[0])  # Khafre's distance from the Khufu-Menkaure line
r = json.load(open("results.json"))
r["se_corners_khafre_off_line_m"] = offset_m(SE)
r["centres_khafre_off_line_m"] = offset_m(G)
# rotation needed: best no-mirror Procrustes rotation from sky picture (north up) onto ground map (north up)
A, B = norm(S), norm(G)
U, s, Vt = np.linalg.svd(A.T @ B); R = U @ Vt
r["rotation_needed_deg"] = float(np.degrees(np.arctan2(R[0, 1], R[0, 0])))
# misfit if forced to keep north = north (rotation 0, scale+shift free)
def fit_fixed(A, B):
    A = A - A.mean(0); B = B - B.mean(0); sc = (A * B).sum() / (A * A).sum()
    return float(np.sqrt(((sc * A - B) ** 2).sum() / 3) / np.linalg.norm(B) * np.sqrt(3) / np.sqrt(3) * 100 / np.sqrt(3) * np.sqrt(3))
A0 = norm(S); B0 = norm(G)
sc = (A0 * B0).sum(); r["misfit_north_up_pct"] = float(np.sqrt(((sc * A0 - B0) ** 2).sum()) / np.sqrt(3) * 100)
# predicted kink if the corners sat exactly on one straight line
def kink_from_corners(SE):
    a, c = SE[0], SE[2]; u = (c - a) / np.linalg.norm(c - a); nrm = np.array([-u[1], u[0]])
    # project Khafre's corner exactly onto line, then rebuild centres
    b_ = a + u * np.dot(SE[1] - a, u)
    C = np.array([p - np.array([BASE[n] / 2, -BASE[n] / 2]) for p, n in zip([a, b_, c], names)])
    return C
Cpred = kink_from_corners(SE)
r["kink_pred_from_corner_line_pct"] = kink(Cpred)
r["belt_vs_corner_model_misfit"] = misfit(Cpred, S, mirror=False)
json.dump(r, open("results.json", "w"), indent=1)
for k in ["se_corners_khafre_off_line_m", "centres_khafre_off_line_m", "rotation_needed_deg", "misfit_north_up_pct", "kink_giza_pct", "kink_pred_from_corner_line_pct", "kink_belt_pct", "belt_vs_giza_as_seen", "belt_vs_corner_model_misfit", "giza_line_azimuth_deg"]:
    print(k, round(r[k], 2))
