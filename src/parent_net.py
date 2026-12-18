"""Combinatorial icosahedral parent-net decoder for large spherical crystals.

Given a unit-sphere configuration X with 12 localized positive disclination
complexes separated by defect-free hexagonal domains, recovers:
  - exact Delaunay / convex-hull topological defect census (n5, n7, clusters)
  - lifted 30-edge integer triangulation u in Z[zeta_6]^30 satisfying face
    closure u_{f,0} + R_120 u_{f,1} + R_240 u_{f,2} = 0 (Eq. 2)
  - parent vertex count H and quadratic distortion weight W >= 0 (Eqs. 3-4)
  - combinatorial automorphism order |Aut(u)| and per-vertex deficits d_1..d_12
"""
from __future__ import annotations

from collections import Counter, deque
import numpy as np
from scipy.linalg import orthogonal_procrustes
from scipy.optimize import linear_sum_assignment
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import ConvexHull, cKDTree
from scipy.spatial.distance import cdist
from scipy.spatial.transform import Rotation

# Eisenstein lattice Z[zeta_6] basis and 60-degree rotation powers.
UV = np.array([[0, 0], [1, 0], [0, 1]], dtype=np.int64)
P6 = np.array([[0, -1], [1, 1]], dtype=np.int64)
SIX = np.array([np.linalg.matrix_power(P6, k) for k in range(6)], dtype=np.int64)
ROT = SIX[[0, 2, 4]]


def unit(x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=np.float64)
    return x / np.linalg.norm(x, axis=-1, keepdims=True)


def length2(v: np.ndarray) -> np.ndarray:
    a, b = np.asarray(v).T
    return a * a + a * b + b * b


def det2(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]


def triangles(x: np.ndarray) -> np.ndarray:
    v = ConvexHull(x).simplices.copy()
    signs = np.linalg.det(x[v])
    assert float(np.min(np.abs(signs))) > 1e-10
    v[signs < 0] = v[signs < 0][:, [0, 2, 1]]
    return v


def edges(f) -> tuple[tuple[int, int], tuple[int, int], tuple[int, int]]:
    return ((int(f[0]), int(f[1])), (int(f[1]), int(f[2])), (int(f[2]), int(f[0])))


def hull_adjacency(x: np.ndarray) -> csr_matrix:
    n = len(x)
    a, b, c = ConvexHull(x).simplices.T
    m = csr_matrix(
        (np.ones(len(a) * 3, dtype=bool), (np.r_[a, b, c], np.r_[b, c, a])),
        shape=(n, n),
    )
    return m.maximum(m.T)


# Canonical regular icosahedron frame and 60-element chiral rotation group I.
I_GROUP = Rotation.create_group("I").as_matrix()
_PHI = (1.0 + 5.0 ** 0.5) / 2.0
_V0 = unit(np.array([(0.0, i, j * _PHI) for i in (-1.0, 1.0) for j in (-1.0, 1.0)]))
V_ICO = np.concatenate([np.roll(_V0, k, axis=1) for k in range(3)])
H_ICO = triangles(V_ICO)
E_ICO = sorted({tuple(sorted(e)) for f in H_ICO for e in edges(f)})
_EDGE_ID = {e: idx for idx, e in enumerate(E_ICO)}


def _eid(e) -> int:
    return _EDGE_ID[tuple(sorted((int(e[0]), int(e[1]))))]


FE_ICO = np.array([[_eid(e) for e in edges(f)] for f in H_ICO], dtype=np.int64)
_VPERM = np.stack([cKDTree(V_ICO).query(V_ICO @ A)[1] for A in I_GROUP])
EPERM = np.array([[_eid((p[i], p[j])) for i, j in E_ICO] for p in _VPERM], dtype=np.int64)


def defect_anatomy(x: np.ndarray) -> dict:
    """Compute exact Delaunay coordination numbers and connected defect components."""
    u = unit(x)
    a = hull_adjacency(u)
    deg = np.diff(a.indptr)
    n5 = int((deg == 5).sum())
    n7 = int((deg == 7).sum())
    n_other = int(((deg != 5) & (deg != 6) & (deg != 7)).sum())
    if n5 - n7 != 12 or n_other != 0:
        raise ValueError(f"Unexpected degree counts: n5={n5}, n7={n7}, other={n_other}")

    defects = np.flatnonzero(deg != 6)
    n_comp, labels = connected_components(a[defects][:, defects])
    comps = []
    for k in range(n_comp):
        g = defects[labels == k]
        c5 = int((deg[g] == 5).sum())
        c7 = int((deg[g] == 7).sum())
        comps.append((len(g), c5, c7))
    cc = Counter(comps)

    parts = []
    for (sz, c5, c7), cnt in sorted(cc.items()):
        if sz == 2:
            parts.append(f"{cnt}p")
        elif sz == 11 and c5 == 6 and c7 == 5:
            parts.append(f"{cnt}R")
        else:
            parts.append(f"{cnt}xS{sz}")

    return {
        "n5": n5,
        "n7": n7,
        "clusters": {f"{sz}({c5}/{c7})": cnt for (sz, c5, c7), cnt in sorted(cc.items())},
        "compact": " + ".join(parts),
    }


def _group_icosahedral(x: np.ndarray):
    a = hull_adjacency(x)
    deg = np.diff(a.indptr)
    d = np.flatnonzero(deg != 6)
    n_comp, cc = connected_components(a[d][:, d])
    groups = [d[cc == i] for i in range(n_comp)]
    pos = [g for g in groups if int(np.sum(6 - deg[g])) == 1]
    neut = [g for g in groups if int(np.sum(6 - deg[g])) == 0]
    centers = unit(np.array([(x[g] * (6 - deg[g])[:, None]).sum(0) for g in pos]))
    assert len(centers) == 12

    def frame(p, q):
        c = np.cross(p, q)
        c = c / np.linalg.norm(c)
        return np.array([p, np.cross(c, p), c])

    p0 = centers[0]
    q0 = centers[1 + int(np.argmin(np.linalg.norm(centers[1:] - p0, axis=1)))]
    w0 = V_ICO[1 + int(np.argmin(np.linalg.norm(V_ICO[1:] - V_ICO[0], axis=1)))]
    R = frame(V_ICO[0], w0).T @ frame(p0, q0)
    for _ in range(4):
        _, ids = linear_sum_assignment(cdist(V_ICO @ R, centers))
        R = orthogonal_procrustes(V_ICO, centers[ids])[0]

    anchors = V_ICO @ R
    return anchors, [pos[k] for k in ids], neut, deg


class _AffineConnection:
    """Flat hexagonal affine connection on the exterior triangulation."""

    def __init__(self, faces: np.ndarray):
        self.F = faces
        self.ind = {e: (i, s) for i, f in enumerate(faces) for s, e in enumerate(edges(f))}
        assert len(self.ind) == 3 * len(faces)
        self.adj = np.zeros((len(faces), 3), dtype=np.int64)
        self.map = np.zeros((len(faces), 3, 3, 3), dtype=np.int64)
        for (a, b), (i, s) in self.ind.items():
            j, k = self.ind[(b, a)]
            self.adj[i, s] = j
            U = np.empty((3, 2), dtype=np.int64)
            U[k] = UV[(s + 1) % 3]
            U[(k + 1) % 3] = UV[s]
            U[(k + 2) % 3] = U[k] + U[(k + 1) % 3] - UV[(s + 2) % 3]
            T = self.map[i, s]
            T[:2, :2] = (U[1:] - U[0]).T
            T[:2, 2] = U[0]
            T[2, 2] = 1

    def loop(self, inside: np.ndarray):
        M = inside[self.F]
        cross = M & ~np.roll(M, -1, axis=1)
        first = int(np.flatnonzero(cross.any(axis=1))[0])
        i = first
        U = np.eye(3, dtype=np.int64)
        visited = {}
        boundary = []
        while i not in visited:
            visited[i] = U
            ks = np.flatnonzero(cross[i])
            assert len(ks) == 1
            s = int(ks[0])
            if int(M[i].sum()) == 1:
                a, b = UV[(s + 1) % 3], UV[(s + 2) % 3]
                boundary.append((U[:2, :2] @ a + U[:2, 2], U[:2, :2] @ b + U[:2, 2]))
            U = U @ self.map[i, s]
            i = int(self.adj[i, s])
        assert i == first and len(visited) == int(cross.sum())
        A = np.eye(2, dtype=np.int64) - U[:2, :2]
        assert round(float(np.linalg.det(A))) == 1
        center = np.rint(np.linalg.solve(A, U[:2, 2])).astype(np.int64)
        assert np.all(A @ center == U[:2, 2])
        area = sum(int(det2(a - center, b - center)) for a, b in boundary)
        faces = int(M.any(axis=1).sum())
        assert area > 0 and (area - faces) % 2 == 0
        ideal = {}
        for idx, Q in visited.items():
            pos = np.rint(np.linalg.solve(Q[:2, :2], center - Q[:2, 2])).astype(np.int64)
            assert np.all(Q[:2, :2] @ pos + Q[:2, 2] == center)
            ideal[idx] = pos
        return ideal, (area - faces) // 2

    def develop(self, start_face: int, targets: list[dict], forbidden: np.ndarray):
        left = set(range(len(targets)))
        seen = {start_face: np.eye(3, dtype=np.int64)}
        q = deque([start_face])
        centers = np.zeros((len(targets), 2), dtype=np.int64)
        while left and q:
            j = q.popleft()
            T = seen[j]
            for k in list(left):
                if j in targets[k]:
                    centers[k] = T[:2, :2] @ targets[k][j] + T[:2, 2]
                    left.remove(k)
            if forbidden[j]:
                continue
            for s, w in enumerate(self.adj[j]):
                w = int(w)
                if w not in seen:
                    q.append(w)
                    seen[w] = T @ self.map[j, s]
        assert not left
        return centers


def _canonical_gauge(u: np.ndarray) -> np.ndarray:
    z = u.sum(axis=0)
    for A in SIX:
        d = A @ z
        if d[0] > 0 and d[1] >= 0:
            return u @ A.T
    raise ValueError("Degenerate lattice gauge")


def decode_parent_net(x: np.ndarray) -> dict:
    """Decode the 30-edge Eisenstein parent net (H, W, |Aut(u)|, deficits) from unit-sphere coords."""
    u = unit(x)
    anchors, pos, neut, deg = _group_icosahedral(u)
    F = triangles(u)
    C = _AffineConnection(F)
    H = triangles(anchors)
    sp = np.sqrt(4.0 * np.pi / len(u))

    ext = [list(p) for p in pos]
    for g in neut:
        c_g = unit(np.mean(u[g], axis=0, keepdims=True))[0]
        idx = int(np.argmin(np.linalg.norm(anchors - c_g, axis=1)))
        ext[idx].extend(g)

    W_centers = np.array([unit(np.mean(u[g], axis=0, keepdims=True))[0] for g in ext])
    Ds = cdist(u, W_centers) / sp
    who = Ds.argmin(axis=1)
    for i, g in enumerate(ext):
        who[g] = i

    disks, offers, deficits = [], [], []
    for i, g in enumerate(ext):
        rad = float(np.max(Ds[g, i])) + 0.46
        mask = (who == i) & (Ds[:, i] < rad)
        assert set(g) == set(np.flatnonzero(mask & (deg != 6)))
        info, d_i = C.loop(mask)
        disks.append(mask)
        offers.append(info)
        deficits.append(int(d_i))

    blocked = np.logical_or.reduce(disks)[F].all(axis=1)
    bary = unit(u[F].sum(axis=1))
    macro_bary = unit(anchors[H].sum(axis=1))
    roots = cKDTree(bary).query(macro_bary)[1]
    U = np.array([C.develop(int(j), [offers[m] for m in f], blocked) for j, f in zip(roots, H)])
    vec = np.roll(U, -1, axis=1) - U

    # Lift to a single consistent phase across all 30 macroedges.
    remaining = set(range(20))
    w_edge: dict[int, np.ndarray] = {}
    while remaining:
        for i in sorted(remaining):
            f = H[i]
            slots = [_eid(e) for e in edges(f)]
            a = np.einsum("sij,sj->si", SIX[[0, 4, 2]], vec[i])
            known = [j for j, s in enumerate(slots) if s in w_edge]
            if not w_edge:
                A = SIX[0]
            elif known:
                j0 = known[0]
                A = next(M for M in SIX if np.array_equal(M @ a[j0], w_edge[slots[j0]]))
            else:
                continue
            for j, s in enumerate(slots):
                val = A @ a[j]
                if s in w_edge:
                    assert np.array_equal(w_edge[s], val)
                w_edge[s] = val
            remaining.remove(i)
            break
        else:
            raise ValueError("Disconnected icosahedral faces")

    uv = _canonical_gauge(np.stack([w_edge[i] for i in range(30)]))

    # Verify exact face closure (Eq. 2) and quadratic distortion identity (Eqs. 3-4).
    labels = uv[FE_ICO]
    face_vecs = np.einsum("sij,fsj->fsi", ROT, labels)
    assert int(np.max(np.abs(face_vecs.sum(axis=1)))) == 0
    areas = det2(face_vecs[:, 0], face_vecs[:, 1])
    assert int(areas.min()) > 0 and int(areas.sum()) % 2 == 0
    strain = length2(labels[:, 0] - labels[:, 1])
    h_vertices = int(areas.sum() // 2 + 2)
    w_strain = int(strain.sum())
    assert int(np.sum(length2(uv))) - w_strain == 3 * (h_vertices - 2)
    assert h_vertices - sum(deficits) == len(u)

    aut_order = int(np.sum(np.all(uv[None] == uv[EPERM], axis=(1, 2))))
    return {
        "H": h_vertices,
        "W": w_strain,
        "aut_order": aut_order,
        "deficits": sorted(deficits, reverse=True),
    }
