"""Fibula free-flap planning engine (py -3.10: numpy, scipy, trimesh, manifold3d, shapely).

Units are mm. The plan lives on the mandible: two resection planes (A, B), a
centreline between them, N segments whose ends are joint points on that
centreline. Each fibula segment is mapped rigidly onto its mandible segment;
the fibula cut planes are the mandible planes pulled back through that map.

Conventions
- Joint planes: P_0 = resection A, P_N = resection B, interior = bisector of the
  two adjacent segment axes (flush contact), optionally tilted. Normals point
  along the chain A -> B.
- Plan faces are FINAL bone faces. The saw kerf is removed on the waste side of
  every fibula face; the guide slot is centred kerf/2 into the waste.
- Roll: the fibula medial direction (towards the tibia) maps onto the buccal
  direction (away from the mandible centroid) of the most horizontal segment,
  rotated by `roll` about the chain, carried segment to segment by minimal
  rotation (no twist), plus an optional per-segment twist.
- Height: joint points move towards superior by h * (sup - (sup.t) t), which
  tapers to zero where the bone runs vertical (ramus).
- The pedicle end of the mandible receives the proximal end of the bone chain.
"""
import hashlib
import json
import sys
import time

import numpy as np
import trimesh
import manifold3d as mf
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra

PALETTE = [(0.20, 0.55, 0.95), (0.98, 0.70, 0.15), (0.25, 0.75, 0.35),
           (0.80, 0.35, 0.85), (0.10, 0.80, 0.80), (0.95, 0.45, 0.55)]
KERF_COLOR = (0.90, 0.05, 0.05)
VESSEL_COLOR = (0.85, 0.10, 0.10)


# ---------------------------------------------------------------- utilities
def unit(v):
    v = np.asarray(v, float)
    n = np.linalg.norm(v)
    return v / n if n > 1e-12 else v


def rodrigues(axis, deg):
    a = unit(axis)
    t = np.radians(deg)
    K = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    return np.eye(3) + np.sin(t) * K + (1 - np.cos(t)) * K @ K


def minrot(a, b):
    a, b = unit(a), unit(b)
    v = np.cross(a, b)
    c = float(a @ b)
    if c < -0.999999:
        p = unit(np.cross(a, [1, 0, 0] if abs(a[0]) < 0.9 else [0, 1, 0]))
        return rodrigues(p, 180)
    K = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + K + K @ K / (1 + c)


def perp(v, axis):
    a = unit(axis)
    return unit(v - (v @ a) * a)


def to_manifold(m):
    return mf.Manifold(mf.Mesh(vert_properties=np.asarray(m.vertices, np.float32),
                               tri_verts=np.asarray(m.faces, np.uint32)))


def from_manifold(M):
    mesh = M.to_mesh()
    return trimesh.Trimesh(np.asarray(mesh.vert_properties)[:, :3], np.asarray(mesh.tri_verts), process=False)


def trim(M, origin, normal):
    """Keep the half-space (x - origin) . normal >= 0."""
    n = unit(normal)
    return M.trim_by_plane(tuple(float(x) for x in n), float(n @ np.asarray(origin)))


def nearest_component(M, pts):
    parts = M.decompose() if not M.is_empty() else []
    if len(parts) <= 1:
        return M
    best, bd = None, 1e18
    for p in parts:
        v = np.asarray(p.to_mesh().vert_properties)[:, :3]
        d = cKDTree(v).query(pts)[0].mean()
        if d < bd:
            best, bd = p, d
    return best


def section_loops(mesh, origin, normal):
    """Closed section polylines (list of (k,3) arrays)."""
    sec = mesh.section(plane_origin=origin, plane_normal=normal)
    if sec is None:
        return []
    return [np.asarray(d) for d in sec.discrete]


def loop_near(mesh, origin, normal, near):
    loops = section_loops(mesh, origin, normal)
    if not loops:
        return None
    return min(loops, key=lambda L: np.linalg.norm(L - near, axis=1).min())


def plane_basis(n):
    n = unit(n)
    u = unit(np.cross(n, [0, 0, 1] if abs(n[2]) < 0.9 else [1, 0, 0]))
    return u, np.cross(n, u)


def poly_area_centroid(loop, origin, normal):
    u, v = plane_basis(normal)
    q = loop - origin
    x, y = q @ u, q @ v
    x2, y2 = np.roll(x, -1), np.roll(y, -1)
    c = x * y2 - x2 * y
    A = c.sum() / 2
    if abs(A) < 1e-9:
        return loop.mean(0), 0.0
    cx = ((x + x2) * c).sum() / (6 * A)
    cy = ((y + y2) * c).sum() / (6 * A)
    return origin + cx * u + cy * v, abs(A)


def mesh_out(name, m, color, opacity=1.0, group=''):
    v = np.round(np.asarray(m.vertices, float), 3)
    f = np.asarray(m.faces, np.int64)
    key = hashlib.md5(v.tobytes() + f.tobytes() + repr((color, opacity)).encode()).hexdigest()[:16]
    try:
        n = np.round(trimesh.Trimesh(v, f, process=False).vertex_normals, 3)
    except Exception:
        n = np.zeros((0, 3))
    return {'name': name, 'group': group, 'color': list(color), 'opacity': opacity, 'key': key,
            'v': v.ravel().tolist(), 'f': f.ravel().tolist(), 'n': n.ravel().tolist()}


def apply(R, t, pts):
    return np.asarray(pts) @ R.T + t


def resample(P, step):
    seg = np.linalg.norm(np.diff(P, axis=0), axis=1)
    s = np.concatenate([[0], np.cumsum(seg)])
    n = max(int(round(s[-1] / step)), 2)
    t = np.linspace(0, s[-1], n + 1)
    return np.stack([np.interp(t, s, P[:, k]) for k in range(3)], 1)


def arclen(P):
    return np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))])


def point_at(P, s_cum, t):
    return np.array([np.interp(t, s_cum, P[:, k]) for k in range(3)])


# ---------------------------------------------------------------- case
class Case:
    def __init__(self):
        self.mand = self.fib = self.tib = None
        self.vessels = []
        self._cache = {}

    def load(self, meshes):
        def L(p):
            if isinstance(p, dict):
                v = np.fromfile(p['coords'], dtype='<f8').reshape(-1, 3)
                f = np.fromfile(p['tris'], dtype='<i4').reshape(-1, 3)
                m = trimesh.Trimesh(v, f, process=True)
                m.merge_vertices()
                return m
            return trimesh.load(p, force='mesh')
        self.mand = L(meshes['mandible'])
        self.fib = L(meshes['fibula'])
        self.tib = L(meshes['tibia']) if meshes.get('tibia') else None
        self.vessels = [L(p) for p in meshes.get('vessels', [])]
        self.mand_M = to_manifold(self.mand)
        self.fib_M = to_manifold(self.fib)
        self.ves_M = [to_manifold(v) for v in self.vessels if v.is_watertight]
        self._fibula_frame(meshes.get('medial'), meshes.get('flip_fibula', False))
        self._mandible_frame(meshes.get('superior'))
        self._graph = None
        self._cache = {}
        # display only: the leg drawn beside the jaw (CT puts it ~1 m away)
        mc = self.mand.vertices.mean(0)
        fc = self.fpoint(self.f_smin + min(140.0, 0.45 * (self.f_smax - self.f_smin)))
        sg = 1.0 if (fc - mc)[0] >= 0 else -1.0
        self.leg_shift = mc + np.array([sg * 170.0, 0.0, 0.0]) - fc
        return self.info()

    # ---- fibula: straight shaft line, proximal sense, medial direction
    def _fibula_frame(self, medial=None, flip=False):
        v = self.fib.vertices
        c0 = v.mean(0)
        w, U = np.linalg.eigh(np.cov((v - c0).T))
        ax = U[:, 2]
        s = (v - c0) @ ax
        cents = []
        for si in np.linspace(s.min() + 30, s.max() - 30, 25):
            L = loop_near(self.fib, c0 + ax * si, ax, c0 + ax * si)
            if L is not None:
                cents.append(poly_area_centroid(L, c0 + ax * si, ax)[0])
        cents = np.array(cents)
        cc = cents.mean(0)
        w, U = np.linalg.eigh(np.cov((cents - cc).T))
        ax = unit(U[:, 2])
        # proximal: the end where the tibia is wider (tibial plateau), else +z
        if self.tib is not None:
            tv = self.tib.vertices
            st = (tv - cc) @ ax
            def spread(m):
                q = tv[m] - np.outer(tv[m] @ ax, ax)
                return np.ptp(q, axis=0).max()
            if spread(st > st.max() - 30) < spread(st < st.min() + 30):
                ax = -ax
        elif ax[2] < 0:
            ax = -ax
        if flip:
            ax = -ax
        s = (v - cc) @ ax
        self.f_origin = cc
        self.f_axis = ax                      # points proximal
        self.f_smin, self.f_smax = float(s.min()), float(s.max())   # distal tip, proximal tip
        self.f_cents = cents
        if medial is not None:
            med = perp(np.asarray(medial, float), ax)
        elif self.tib is not None:
            tc = self.tib.vertices.mean(0)
            med = perp(tc - cc, ax)
        else:
            med = perp(np.linalg.eigh(np.cov((v - v.mean(0)).T))[1][:, 1], ax)
        self.f_medial = med

    def fpoint(self, s):
        return self.f_origin + self.f_axis * s

    # ---- mandible: superior direction (long tail of the ramus points up)
    def _mandible_frame(self, superior=None):
        v = self.mand.vertices
        c = v.mean(0)
        if superior is not None:
            self.m_sup = unit(superior)
            return
        w, U = np.linalg.eigh(np.cov((v - c).T))
        sup = U[:, 0]
        h = (v - c) @ sup
        if ((h - h.mean()) ** 3).mean() < 0:
            sup = -sup
        self.m_sup = sup

    def info(self):
        return {'fibula_length': self.f_smax - self.f_smin,
                'fibula_axis': self.f_axis.tolist(), 'fibula_origin': self.f_origin.tolist(),
                'fibula_medial': self.f_medial.tolist(), 'mandible_superior': self.m_sup.tolist(),
                'mandible_faces': len(self.mand.faces), 'fibula_faces': len(self.fib.faces),
                'vessels': len(self.vessels)}

    # ---- resection plane from a picked point: perpendicular to the local bone axis
    def pick_plane(self, point):
        p = np.asarray(point, float)
        v = self.mand.vertices
        idx = cKDTree(v).query_ball_point(p, 14.0)
        q = v[idx]
        if len(q) < 10:
            raise ValueError('pick point %s is not on the mandible' % np.round(p, 1).tolist())
        w, U = np.linalg.eigh(np.cov((q - q.mean(0)).T))
        n = U[:, 2]
        L = loop_near(self.mand, p, n, p)
        o = poly_area_centroid(L, p, n)[0] if L is not None else p
        return {'origin': o.tolist(), 'normal': n.tolist()}

    # ---- centreline between the resection planes
    def _mesh_graph(self):
        if self._graph is None:
            m = self.mand
            e = m.edges_unique
            w = m.edges_unique_length
            n = len(m.vertices)
            G = coo_matrix((np.r_[w, w], (np.r_[e[:, 0], e[:, 1]], np.r_[e[:, 1], e[:, 0]])), shape=(n, n)).tocsr()
            self._graph = (G, cKDTree(m.vertices))
        return self._graph

    def centreline(self, A, B, iters=3, step=2.0):
        key = ('cl', tuple(np.round(A['origin'], 3)), tuple(np.round(A['normal'], 4)),
               tuple(np.round(B['origin'], 3)), tuple(np.round(B['normal'], 4)))
        if key in self._cache:
            return self._cache[key]
        oA, nA, oB, nB = (np.asarray(A['origin'], float), unit(A['normal']),
                          np.asarray(B['origin'], float), unit(B['normal']))
        LA = loop_near(self.mand, oA, nA, oA)
        LB = loop_near(self.mand, oB, nB, oB)
        cA = poly_area_centroid(LA, oA, nA)[0] if LA is not None else oA
        cB = poly_area_centroid(LB, oB, nB)[0] if LB is not None else oB
        G, kd = self._mesh_graph()
        ia, ib = kd.query(cA)[1], kd.query(cB)[1]
        dist, pred = dijkstra(G, indices=ia, return_predecessors=True)
        path = [ib]
        while path[-1] != ia and path[-1] >= 0:
            path.append(pred[path[-1]])
        P = self.mand.vertices[path[::-1]]
        P = np.vstack([cA, P, cB])
        P = resample(P, step)
        for _ in range(iters):
            T = np.gradient(P, axis=0)
            Q = P.copy()
            for k in range(1, len(P) - 1):
                n = unit(T[k])
                L = loop_near(self.mand, P[k], n, P[k])
                if L is not None:
                    c = poly_area_centroid(L, P[k], n)[0]
                    if np.linalg.norm(c - P[k]) < 15:
                        Q[k] = c
            Q[0], Q[-1] = cA, cB
            for _s in range(3):
                Q[1:-1] = 0.25 * Q[:-2] + 0.5 * Q[1:-1] + 0.25 * Q[2:]
            P = resample(Q, step)
        P[0], P[-1] = cA, cB
        self._cache[key] = P
        return P

    # ---- resected piece and stumps
    def resection(self, A, B, cl):
        key = ('res', tuple(np.round(A['origin'], 3)), tuple(np.round(A['normal'], 4)),
               tuple(np.round(B['origin'], 3)), tuple(np.round(B['normal'], 4)))
        if key in self._cache:
            return self._cache[key]
        oA, nA, oB, nB = (np.asarray(A['origin'], float), unit(A['normal']),
                          np.asarray(B['origin'], float), unit(B['normal']))
        inner = cl[len(cl) // 4: 3 * len(cl) // 4 + 1]
        X = nearest_component(trim(self.mand_M, oA, nA), inner)
        res = nearest_component(trim(X, oB, -nB), inner)
        stumps = self.mand_M - res
        out = (from_manifold(res), from_manifold(stumps))
        self._cache[key] = out
        return out


# ---------------------------------------------------------------- planning
def tilted_plane(p, chain_dir):
    """Resection plane dict -> (origin, normal along chain) after tilt/shift."""
    o = np.asarray(p['origin'], float)
    n = unit(p['normal'])
    if n @ chain_dir < 0:
        n = -n
    u, v = plane_basis(n)
    n = rodrigues(u, p.get('tilt_u', 0.0)) @ n
    n = unit(rodrigues(v, p.get('tilt_v', 0.0)) @ n)
    o = o + n * p.get('shift', 0.0)
    return o, n


def auto_joints(cl, n_seg, min_len=20.0, step=1.0):
    """Arc-length positions of the N-1 interior joints minimising the summed
    squared deviation of the centreline from the chord polyline (DP)."""
    P = resample(cl, step)
    s = arclen(P)
    M = len(P)
    if n_seg <= 1:
        return [], P
    cost = np.full((M, M), np.inf)
    for i in range(M):
        for j in range(i + 1, M):
            if s[j] - s[i] < min_len:
                continue
            a, b = P[i], P[j]
            d = unit(b - a)
            q = P[i:j + 1] - a
            r = q - np.outer(q @ d, d)
            cost[i, j] = (r * r).sum()
    D = np.full((n_seg + 1, M), np.inf)
    arg = np.zeros((n_seg + 1, M), int)
    D[0, 0] = 0
    for k in range(1, n_seg + 1):
        for j in range(1, M):
            c = D[k - 1, :j] + cost[:j, j]
            i = int(np.argmin(c))
            D[k, j], arg[k, j] = c[i], i
    if not np.isfinite(D[n_seg, M - 1]):
        return None, P
    idx = [M - 1]
    for k in range(n_seg, 0, -1):
        idx.append(arg[k, idx[-1]])
    idx = idx[::-1]
    return [float(s[i]) for i in idx[1:-1]], P


def chord_deviation(cl, pts):
    """Max distance of the centreline from the polyline through pts."""
    best = np.full(len(cl), np.inf)
    for a, b in zip(pts[:-1], pts[1:]):
        d = b - a
        L2 = d @ d
        t = np.clip(((cl - a) @ d) / L2, 0, 1)
        r = np.linalg.norm(cl - (a + np.outer(t, d)), axis=1)
        best = np.minimum(best, r)
    return float(best.max())


def plan(case, p):
    t0 = time.time()
    kerf = float(p.get('kerf', 0.4))
    bridge = float(p.get('bridge', 0.5))
    n_seg = int(p.get('n_seg', 3))
    min_len = float(p.get('min_len', 20.0))
    m_dist = float(p.get('margin_distal', 70.0))
    m_prox = float(p.get('margin_proximal', 50.0))
    pedicle = p.get('pedicle', 'A')
    raw = lambda q: {'origin': np.asarray(q['origin'], float), 'normal': unit(q['normal'])}
    cl0 = case.centreline(raw(p['resA']), raw(p['resB']))
    oA, nA = tilted_plane(p['resA'], unit(cl0[min(3, len(cl0) - 1)] - cl0[0]))
    oB, nB = tilted_plane(p['resB'], unit(cl0[-1] - cl0[max(len(cl0) - 4, 0)]))
    A = {'origin': oA, 'normal': nA}
    B = {'origin': oB, 'normal': nB}
    cl = case.centreline(A, B)
    s_cl = arclen(cl)
    Ltot = float(s_cl[-1])
    warnings = []

    # ---- joints
    joints = p.get('joints')
    if not joints or len(joints) != n_seg - 1:
        joints, _ = auto_joints(cl, n_seg, min_len)
        if joints is None:
            joints = list(np.linspace(0, Ltot, n_seg + 1)[1:-1])
            warnings.append('Defect too short for %d segments of %.0f mm' % (n_seg, min_len))
    joints = [float(min(max(t, 1.0), Ltot - 1.0)) for t in joints]
    pts = np.array([cl[0]] + [point_at(cl, s_cl, t) for t in joints] + [cl[-1]])
    # height: shift joint points towards superior (alveolar) by h * (sup minus its tangent part);
    # the shift tapers to zero where the bone runs vertical (ramus). End points stay on their planes.
    h = float(p.get('height', 0.0))
    hj = p.get('joint_height') or [0.0] * (n_seg + 1)
    sup = case.m_sup
    jt_s = [0.0] + list(joints) + [Ltot]
    for k in range(n_seg + 1):
        hk = h + float(hj[k])
        if not hk:
            continue
        tg = unit(point_at(cl, s_cl, min(jt_s[k] + 2, Ltot)) - point_at(cl, s_cl, max(jt_s[k] - 2, 0)))
        dv = hk * (sup - (sup @ tg) * tg)
        if k == 0:
            dv = dv - (dv @ nA) * nA
        if k == n_seg:
            dv = dv - (dv @ nB) * nB
        pts[k] = pts[k] + dv
    dirs = [unit(b - a) for a, b in zip(pts[:-1], pts[1:])]
    lens = [float(np.linalg.norm(b - a)) for a, b in zip(pts[:-1], pts[1:])]

    # ---- mandible planes (normals along chain)
    jt = p.get('joint_tilt') or [[0, 0]] * (n_seg - 1)
    planes = [(pts[0], nA)]
    for k in range(1, n_seg):
        n = unit(dirs[k - 1] + dirs[k])
        u, v = plane_basis(n)
        n = unit(rodrigues(v, jt[k - 1][1]) @ (rodrigues(u, jt[k - 1][0]) @ n))
        planes.append((pts[k], n))
    planes.append((pts[-1], nB))
    # end planes pass through the centreline end points
    planes[0] = (pts[0], nA)
    planes[-1] = (pts[-1], nB)

    # ---- mandible frames with roll carried by minimal rotation
    # roll 0: fibula medial face towards buccal (away from the mandible centroid) on the
    # most horizontal segment, then carried along the chain without twist
    k0 = int(np.argmin([abs(d @ sup) for d in dirs]))
    Y = [None] * n_seg
    mc = case.mand.vertices.mean(0)
    buc = perp((pts[k0] + pts[k0 + 1]) / 2 - mc, dirs[k0])
    Y[k0] = rodrigues(dirs[k0], p.get('roll', 0.0)) @ buc
    for k in range(k0 + 1, n_seg):
        Y[k] = perp(minrot(dirs[k - 1], dirs[k]) @ Y[k - 1], dirs[k])
    for k in range(k0 - 1, -1, -1):
        Y[k] = perp(minrot(dirs[k + 1], dirs[k]) @ Y[k + 1], dirs[k])
    tw = p.get('twist') or [0.0] * n_seg
    Y = [perp(rodrigues(dirs[k], tw[k]) @ Y[k], dirs[k]) for k in range(n_seg)]

    # ---- fibula: chain sense and placement from the distal end
    ax = case.f_axis
    zf = -ax if pedicle == 'A' else ax        # fibula direction matching mandible A->B
    order = list(range(n_seg - 1, -1, -1)) if pedicle == 'A' else list(range(n_seg))  # distal -> proximal
    extra = p.get('extra_gap') or [0.0] * n_seg
    s_start = case.f_smin + float(p.get('distal_offset', m_dist))

    def frame_T(k, s_mid):
        Zm, Ym = dirs[k], Y[k]
        Xm = np.cross(Ym, Zm)
        Zf, Yf = zf, perp(case.f_medial, zf)
        Xf = np.cross(Yf, Zf)
        R = np.column_stack([Xm, Ym, Zm]) @ np.column_stack([Xf, Yf, Zf]).T
        t = (pts[k] + pts[k + 1]) / 2 - R @ case.fpoint(s_mid)
        return R, t

    def fib_planes(k, s_mid):
        R, t = frame_T(k, s_mid)
        out = []
        for (o, n) in (planes[k], planes[k + 1]):
            out.append((R.T @ (o - t), R.T @ n))
        return out, R, t

    def seg_faces(k, s_mid):
        """(distal, proximal) faces of fibula segment k, each (origin, outward normal)."""
        fp, _, _ = fib_planes(k, s_mid)
        sc = [((o - case.f_origin) @ n) / (ax @ n) for (o, n) in fp]
        lo, hi = (fp[0], fp[1]) if sc[0] < sc[1] else (fp[1], fp[0])
        nd = lo[1] if lo[1] @ ax < 0 else -lo[1]
        npx = hi[1] if hi[1] @ ax > 0 else -hi[1]
        return (lo[0], nd), (hi[0], npx)

    def axis_pt(o):
        return case.fpoint((o - case.f_origin) @ ax)

    def gap_between(qk, qs, k, s_mid):
        _, (oQ, nQ) = seg_faces(qk, qs)
        (oD, nD), _ = seg_faces(k, s_mid)
        LQ = loop_near(case.fib, oQ, nQ, axis_pt(oQ))
        LD = loop_near(case.fib, oD, nD, axis_pt(oD))
        g1 = ((LQ - oD) @ nD).min() if LQ is not None else 1e9
        g2 = ((LD - oQ) @ nQ).min() if LD is not None else 1e9
        return float(min(g1, g2))

    seg_s = {}
    prev = None
    for k in order:
        L = lens[k]
        if prev is None:
            s_mid = s_start + L / 2
        else:
            pk, ps = prev
            need = 2 * kerf + bridge + float(extra[k])
            lo = ps + lens[pk] / 2 + L / 2 - 30
            hi = lo + 120
            for _ in range(40):
                mid = (lo + hi) / 2
                if gap_between(pk, ps, k, mid) >= need:
                    hi = mid
                else:
                    lo = mid
            s_mid = hi
        seg_s[k] = s_mid
        prev = (k, s_mid)
    # the distal margin is measured to the fragment's most distal bone, not the axis crossing
    (oD, nD), _ = seg_faces(order[0], seg_s[order[0]])
    LD = loop_near(case.fib, oD, nD, axis_pt(oD))
    if LD is not None:
        shift = s_start - float(((LD - case.f_origin) @ ax).min())
        seg_s = {k: v + shift for k, v in seg_s.items()}

    # ---- geometry
    out = []
    report = {'segments': [], 'joints': joints, 'defect_length': Ltot}
    leg_pieces = []
    cl_line = cl
    near_line = lambda s: case.fpoint(s)
    fragments_leg = {}
    for k in range(n_seg):
        fp, R, t = fib_planes(k, seg_s[k])
        (o1, n1), (o2, n2) = fp
        M = trim(case.fib_M, o1, n1)
        M = trim(M, o2, -n2)
        M = nearest_component(M, case.fpoint(seg_s[k])[None])
        frag = from_manifold(M)
        fragments_leg[k] = (frag, R, t, fp)
        col = PALETTE[k % len(PALETTE)]
        out.append(mesh_out('Fibula segment %d (leg)' % (k + 1), frag, col, 1.0, 'leg'))
        out.append(mesh_out('Fibula segment %d (mandible)' % (k + 1),
                            trimesh.Trimesh(apply(R, t, frag.vertices), frag.faces, process=False), col, 1.0, 'mandible'))
        sv = (frag.vertices - case.f_origin) @ ax
        angs = [float(np.degrees(np.arccos(min(1.0, abs(n @ ax))))) for (_, n) in fp]
        report['segments'].append({
            'id': k + 1, 'length_axis': lens[k], 'length_min_cortex': None,
            'fibula_s_range': [float(sv.min() - case.f_smin), float(sv.max() - case.f_smin)],
            'osteotomy_angles_deg': angs, 'volume': float(frag.volume), 'color': list(col)})
        if lens[k] < min_len:
            warnings.append('Segment %d is %.1f mm (< %.0f mm)' % (k + 1, lens[k], min_len))
        for a in angs:
            if a > float(p.get('max_angle', 45.0)):
                warnings.append('Segment %d osteotomy %.0f deg off perpendicular' % (k + 1, a))

    # kerf slabs and waste, in the leg; faces of each fragment
    faces = []
    for k in range(n_seg):
        _, _, _, fp = fragments_leg[k]
        (o1, n1), (o2, n2) = fp
        faces.append((o1, -n1, k))   # outward normal (into waste)
        faces.append((o2, n2, k))
    kerf_out = []
    guide_planes = []
    for (o, n, k) in faces:
        M = trim(case.fib_M, o, n)
        M = trim(M, o + n * kerf, -n)
        M = nearest_component(M, (o + n * kerf / 2)[None])
        if not M.is_empty():
            kerf_out.append(from_manifold(M))
        guide_planes.append({'segment': k + 1, 'origin': (o + n * kerf / 2).tolist(), 'normal': n.tolist()})
    if kerf_out:
        out.append(mesh_out('Saw kerf', trimesh.util.concatenate(kerf_out), KERF_COLOR, 1.0, 'leg'))
    # waste = fibula minus fragments minus kerf, kept translucent
    rest = case.fib_M
    for k in range(n_seg):
        _, _, _, fp = fragments_leg[k]
        (o1, n1), (o2, n2) = fp
        slab = trim(trim(case.fib_M, o1 - n1 * kerf, n1), o2 + n2 * kerf, -n2)
        rest = rest - slab
    out.append(mesh_out('Fibula remainder', from_manifold(rest), (0.75, 0.75, 0.72), 0.35, 'leg'))

    # gaps between consecutive fragments on the fibula
    gaps = []
    for a, b in zip(order[:-1], order[1:]):
        gaps.append(gap_between(a, seg_s[a], b, seg_s[b]))
    report['fibula_gaps_min'] = gaps
    allv = np.vstack([fragments_leg[k][0].vertices for k in range(n_seg)])
    sv = (allv - case.f_origin) @ ax
    report['margin_distal'] = float(sv.min() - case.f_smin)
    report['margin_proximal'] = float(case.f_smax - sv.max())
    report['fibula_used'] = float(sv.max() - sv.min())
    if report['margin_distal'] < m_dist - 0.5:
        warnings.append('Distal margin %.0f mm < %.0f mm' % (report['margin_distal'], m_dist))
    if report['margin_proximal'] < m_prox:
        warnings.append('Proximal margin %.0f mm < %.0f mm' % (report['margin_proximal'], m_prox))

    # joint contact: overlap of adjacent end sections on the mandible joint plane
    contact = []
    try:
        from shapely.geometry import Polygon
        def poly(mesh, o, n):
            L = loop_near(mesh, o, n, o)
            if L is None:
                return None
            u, v = plane_basis(n)
            q = L - o
            g = Polygon(np.c_[q @ u, q @ v]).buffer(0)
            return g
        mand_frags = []
        for k in range(n_seg):
            frag, R, t, _ = fragments_leg[k]
            mand_frags.append(trimesh.Trimesh(apply(R, t, frag.vertices), frag.faces, process=False))
        res_piece, stumps = case.resection(A, B, cl)
        for j in range(n_seg + 1):
            o, n = planes[j]
            ga = poly(mand_frags[j - 1], o - n * 0.05, n) if j > 0 else poly(stumps, o - n * 0.3, n)
            gb = poly(mand_frags[j], o + n * 0.05, n) if j < n_seg else poly(stumps, o + n * 0.3, n)
            if ga is None or gb is None or ga.area == 0 or gb.area == 0:
                contact.append(None)
                continue
            inter = ga.intersection(gb).area
            contact.append(float(inter / min(ga.area, gb.area)))
        out.append(mesh_out('Mandible', stumps, (0.93, 0.90, 0.82), 1.0, 'mandible'))
        out.append(mesh_out('Resected', res_piece, (0.95, 0.80, 0.80), 0.20, 'mandible'))
    except Exception as e:
        warnings.append('contact check failed: %s' % e)
    report['joint_contact'] = contact

    # vessels: in the leg as they are; at the mandible per segment + pedicle
    for vi, VM in enumerate(case.ves_M):
        out.append(mesh_out('Vessels (leg)', from_manifold(VM), VESSEL_COLOR, 1.0, 'leg'))
        prox_k = order[-1]
        for k in range(n_seg):
            frag, R, t, fp = fragments_leg[k]
            (o1, n1), (o2, n2) = fp
            if k == prox_k:
                # most proximal segment carries the pedicle: everything proximal of its distal face
                (oD, nD), (oP, _) = seg_faces(k, seg_s[k])
                piece = trim(VM, oD, -nD)
                if p.get('pedicle_len', 60) > 0:
                    piece = trim(piece, oP + ax * float(p.get('pedicle_len', 60)), -ax)
            else:
                piece = trim(trim(VM, o1, n1), o2, -n2)
            if piece.is_empty():
                continue
            pm = from_manifold(piece)
            out.append(mesh_out('Vessels seg %d (mandible)' % (k + 1),
                                trimesh.Trimesh(apply(R, t, pm.vertices), pm.faces, process=False),
                                VESSEL_COLOR, 1.0, 'mandible'))

    # planes for display
    def quad(o, n, r):
        u, v = plane_basis(n)
        return [(o + r * (a * u + b * v)).tolist() for a, b in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
    disp_planes = []
    for j, (o, n) in enumerate(planes):
        disp_planes.append({'name': 'Mandible plane %d' % j, 'group': 'mandible', 'corners': quad(o, n, 16),
                            'origin': o.tolist(), 'normal': n.tolist()})
    for g in guide_planes:
        o, n = np.array(g['origin']), np.array(g['normal'])
        k = g['segment'] - 1
        disp_planes.append({'name': 'Fibula cut S%d' % g['segment'], 'group': 'leg', 'corners': quad(o, n, 13),
                            'origin': g['origin'], 'normal': g['normal'], 'color': list(PALETTE[k % len(PALETTE)])})
    # deviation for N = 1..5 so the clinician sees what another segment buys
    dev_by_n = {}
    for nn in (range(1, 6) if not p.get('fast') else ()):
        jj, _ = auto_joints(cl, nn, min_len, step=2.0)
        if jj is None:
            break
        pp = [cl[0]] + [point_at(cl, s_cl, t) for t in jj] + [cl[-1]]
        dev_by_n[nn] = chord_deviation(cl, np.array(pp))
    report['deviation_by_n'] = dev_by_n
    report['deviation'] = chord_deviation(cl, pts)
    report['segment_s_mid'] = [float(seg_s[k] - case.f_smin) for k in range(n_seg)]
    report['order_distal_to_proximal'] = [k + 1 for k in order]
    report['warnings'] = warnings
    report['ms'] = int((time.time() - t0) * 1000)
    transforms = []
    for k in range(n_seg):
        _, R, t, _ = fragments_leg[k]
        transforms.append({'R': R.tolist(), 't': t.tolist()})
    if case.tib is not None:
        out.append(mesh_out('Tibia', case.tib, (0.80, 0.80, 0.78), 0.25, 'leg'))
    tip = {'point': case.fpoint(case.f_smin).tolist(), 'axis': case.f_axis.tolist()}
    polylines = [{'name': 'Centreline', 'group': 'mandible', 'pts': np.round(cl, 3).tolist()},
                 {'name': 'Fibula axis', 'group': 'leg',
                  'pts': [case.fpoint(case.f_smin).tolist(), case.fpoint(case.f_smax).tolist()]}]
    shift = np.zeros(3)
    if p.get('leg_beside', True):
        shift = case.leg_shift
        for i, m in enumerate(out):
            if m['group'] == 'leg':
                v = np.reshape(m['v'], (-1, 3)) + shift
                tm = trimesh.Trimesh(v, np.reshape(m['f'], (-1, 3)), process=False)
                out[i] = mesh_out(m['name'], tm, m['color'], m['opacity'], 'leg')
        for d in disp_planes:
            if d['group'] == 'leg':
                d['corners'] = (np.array(d['corners']) + shift).tolist()
                d['origin'] = (np.array(d['origin']) + shift).tolist()
        for pl in polylines:
            if pl['group'] == 'leg':
                pl['pts'] = (np.array(pl['pts']) + shift).tolist()
        tip['point'] = (np.array(tip['point']) + shift).tolist()
    return {'meshes': out, 'planes': disp_planes, 'fibula_tip': tip, 'leg_shift': shift.tolist(), 'polylines': polylines,
            'joint_points': pts.tolist(), 'guide_planes': guide_planes, 'transforms': transforms,
            'report': report, 'params_used': {**p, 'joints': joints}}


# ---------------------------------------------------------------- server
CASE = Case()


def handle(req):
    cmd = req.get('cmd')
    if cmd == 'load':
        return {'ok': True, 'info': CASE.load(req['meshes'])}
    if cmd == 'pick':
        return {'ok': True, 'plane': CASE.pick_plane(req['point'])}
    if cmd == 'plan':
        res = plan(CASE, req['params'])
        have = set(req.get('have') or ())
        for m in res['meshes']:
            if m['key'] in have:
                m.pop('v'); m.pop('f'); m.pop('n')
        return {'ok': True, **res}
    if cmd == 'export':
        res = plan(CASE, dict(req['params'], leg_beside=False, fast=False))
        import os
        os.makedirs(req['dir'], exist_ok=True)
        files = []
        for m in res['meshes']:
            if m['opacity'] < 1 and 'Resected' not in m['name']:
                continue
            tm = trimesh.Trimesh(np.reshape(m['v'], (-1, 3)), np.reshape(m['f'], (-1, 3)), process=False)
            fn = os.path.join(req['dir'], m['name'].replace(' ', '_').replace('(', '').replace(')', '') + '.stl')
            tm.export(fn)
            files.append({'name': m['name'], 'path': fn, 'group': m['group'], 'color': m['color']})
        return {'ok': True, 'files': files, 'report': res['report'], 'params_used': res['params_used']}
    if cmd == 'ping':
        return {'ok': True}
    return {'ok': False, 'error': 'unknown cmd %s' % cmd}


def serve():
    import traceback
    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue
        try:
            resp = handle(json.loads(line))
        except Exception:
            resp = {'ok': False, 'error': traceback.format_exc()}
        sys.stdout.write(json.dumps(resp) + '\n')
        sys.stdout.flush()


if __name__ == '__main__':
    if '--serve' in sys.argv:
        serve()
