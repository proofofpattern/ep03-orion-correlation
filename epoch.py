import json, numpy as np
exec(open("orion_test.py").read().split("# --- null")[0])
EPS = np.radians(23.44)
# belt unit vectors (J2000 equatorial)
ra = np.radians(b.ra.values * 15); de = np.radians(b.dec.values)
V = np.stack([np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)], -1)
# ecliptic coords
Rx = lambda a: np.array([[1, 0, 0], [0, np.cos(a), np.sin(a)], [0, -np.sin(a), np.cos(a)]])
Rz = lambda a: np.array([[np.cos(a), np.sin(a), 0], [-np.sin(a), np.cos(a), 0], [0, 0, 1]])
E = (Rx(EPS) @ V.T).T            # equatorial -> ecliptic
def at_year(year):
    dpsi = 2 * np.pi * (year - 2000) / 25772.0   # general precession in longitude (simple model)
    Ee = (Rz(-dpsi) @ E.T).T     # star ecliptic longitudes shift by +dpsi... direction sign: longitudes increase with time
    Q = (Rx(-EPS) @ Ee.T).T      # back to equatorial of that epoch
    ra2 = np.degrees(np.arctan2(Q[:, 1], Q[:, 0])) / 15 % 24; de2 = np.degrees(np.arcsin(Q[:, 2]))
    P = sky_xy(ra2, de2)
    A, B = norm(P), norm(G); U, s, Vt = np.linalg.svd(A.T @ B); R = U @ Vt
    rot = float(np.degrees(np.arctan2(R[0, 1], R[0, 0])))
    sc = (A * B).sum(); mis_north = float(np.sqrt(((sc * A - B) ** 2).sum()) / np.sqrt(3) * 100)
    # belt tilt: angle of Mintaka->Alnitak line from north on the sky picture
    v = P[0] - P[2]; tilt = float(np.degrees(np.arctan2(v[0], v[1])))
    return dict(year=year, dec_alnilam=float(de2[1]), rotation_deg=rot, misfit_north_up=mis_north, tilt_deg=tilt)
r = json.load(open("results.json"))
r["epochs"] = [at_year(y) for y in [2000, -2550, -10500]]
json.dump(r, open("results.json", "w"), indent=1)
for e in r["epochs"]: print({k: round(v, 1) for k, v in e.items()})
