"""Read the Fluent solution files directly (no Fluent needed) and compare them
with the reported results.

For each solution: mean heated-wall temperature, heat entering the wall, heat
crossing the copper-coolant interface, and mean y+ on the interface.

Requires:  pip install h5py numpy
Run:       python Analysis/solution_check.py
"""
from pathlib import Path

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
FLAT, RIBS = ROOT / "Flat Pipe Study", ROOT / "Ribbed Cases"
Q, L, PITCH = 3.0e6, 0.150, 0.002   # W/m2, m, m

# solution file stem, reported mean wall temperature [K], heated length [m]
SOLUTIONS = [
    (FLAT / "Case 02 - Water 2.0mm 15ms/solution", 367.0702, L),
    (FLAT / "Case 04 - Kerosene 2.0mm 15ms/solution", 628.2710, L),
    (FLAT / "Case 05 - Water 1.5mm 10ms/solution", 386.5970, L),
    (FLAT / "Case 07 - Kerosene 1.5mm 15ms/solution", 618.4025, L),
    (FLAT / "Case 08 - Water 1.0mm 10ms/solution", 384.3098, L),
    (FLAT / "Case 10 - Kerosene 1.0mm 15ms/solution", 604.6948, L),
    (FLAT / "Grid Convergence/coarse", 389.5435, L),
    (FLAT / "Grid Convergence/medium", 388.6306, L),
    (FLAT / "Grid Convergence/fine", 388.6016, L),
    (RIBS / "Square Rib/solution", 507.2376, PITCH),
    (RIBS / "Triangular Rib/solution", 510.2586, PITCH),
    (RIBS / "Pentagonal Rib/solution", 503.2266, PITCH),
]


def face_field(data, name, n_faces):
    """Fluent stores each field in zone sections; join them into one array."""
    out = np.full(n_faces, np.nan)
    for section in data[f"results/1/phase-1/faces/{name}"].values():
        first = int(np.ravel(section.attrs["minId"])[0]) - 1
        out[first:first + len(section)] = section[:]
    return out


def check(stem):
    with h5py.File(f"{stem}.cas.h5") as cas, h5py.File(f"{stem}.dat.h5") as dat:
        mesh = cas["meshes/1"]
        n_faces = int(mesh.attrs["faceCount"][0])
        xy = np.concatenate([g[:] for g in mesh["nodes/coords"].values()])
        edge = mesh["faces/nodes/1/nodes"][:].reshape(-1, 2).astype(int) - 1
        length = np.linalg.norm(xy[edge[:, 1]] - xy[edge[:, 0]], axis=1)
        topo = mesh["faces/zoneTopology"]
        names = topo["name"][0].decode().split(";")
        zones = {n: slice(int(a) - 1, int(b))
                 for n, a, b in zip(names, topo["minId"][:], topo["maxId"][:])}
        T = face_field(dat, "SV_T", n_faces)
        heat = face_field(dat, "SV_HEAT_FLUX", n_faces)     # W per face, per m depth
        yplus = face_field(dat, "SV_WALL_YPLUS", n_faces)

    wall = zones["bottom_wall"]
    wet = next(z for n, z in zones.items()
               if n.startswith("interface") and np.isfinite(yplus[z]).all())
    return (np.average(T[wall], weights=length[wall]), heat[wall].sum(),
            abs(heat[wet].sum()), np.average(yplus[wet], weights=length[wet]))


if __name__ == "__main__":
    print(f"{'solution':<46}{'T_wall':>9}{'report':>9}{'Q in':>10}{'Q interface':>13}{'y+':>7}")
    ok = True
    for stem, reported, heated in SOLUTIONS:
        T_wall, q_in, q_if, yp = check(stem)
        good = abs(T_wall - reported) < 1e-3 and abs(q_if / (Q * heated) - 1) < 2e-3
        ok &= good
        label = str(stem.relative_to(ROOT)).split("/", 1)[-1].replace("/solution", "")
        print(f"{label:<46}{T_wall:9.3f}{reported:9.3f}{q_in:10.1f}{q_if:13.1f}{yp:7.2f}"
              f"{'' if good else '  MISMATCH'}")
    print("\nAll solutions match the reported results." if ok else "\nMismatch found.")
    raise SystemExit(0 if ok else 1)
