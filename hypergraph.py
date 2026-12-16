"""Open regular hyperbolic flakes and one-spin hopping matrices, disk radius 1.

Faces follow counterclockwise coordinate order. The flux convention is the
product of (-H[i,j]/t) along successive row indices of a face. Quantum
transport in the opposite orientation has the conjugate phase. JSON interchange
uses zero-based face indices, including when exchanging data with MATLAB.
"""
from collections import defaultdict, deque
from dataclasses import dataclass
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path


@dataclass
class Flake:
    p: int
    q: int
    z: np.ndarray
    faces: np.ndarray
    edges: np.ndarray
    adjacency: csr_matrix
    degree: np.ndarray
    eta: np.ndarray
    boundary: np.ndarray
    face_edges: np.ndarray
    face_signs: np.ndarray


def _check_tiling(p, q):
    if (p != int(p) or q != int(q) or p < 4 or p % 2
            or q < 3 or (p - 2) * (q - 2) <= 4):
        raise ValueError("Use even p >= 4, integer q >= 3 and (p-2)(q-2)>4")


def graph_from_faces(p, q, z, faces):
    """Build a connected simply connected flake; all supplied sites must be used."""
    _check_tiling(p, q)
    z = np.asarray(z, dtype=complex).reshape(-1)
    raw = np.asarray(faces)
    if raw.ndim == 1:
        raw = raw.reshape(1, -1)
    if (raw.ndim != 2 or not len(raw) or raw.shape[1] != p or
            not np.issubdtype(raw.dtype, np.integer)):
        raise ValueError("faces must be a nonempty F-by-p integer array")
    f = raw.copy()
    if (not len(z) or not np.all(np.isfinite(z)) or np.any(abs(z) >= 1)
            or np.any(f < 0) or np.any(f >= len(z))):
        raise ValueError("Invalid disk coordinate or face index")
    if np.any(np.diff(np.sort(f, axis=1), axis=1) == 0):
        raise ValueError("A face contains a repeated vertex")
    # Use centered coordinates to avoid cancellation near the disk boundary.
    centered = z[f] - z[f[:, :1]]
    area = np.sum((centered.conj() * np.roll(centered, -1, axis=1)).imag, axis=1)
    if np.any(area == 0):
        raise ValueError("A face has zero oriented area")
    f[area < 0] = f[area < 0, ::-1]
    next_site = np.roll(f, -1, axis=1)
    directed = np.column_stack((f.ravel(), next_site.ravel()))
    edges, ids, counts = np.unique(np.sort(directed, axis=1), axis=0,
                                   return_inverse=True, return_counts=True)
    fe = ids.reshape(f.shape)
    signs = np.where(f < next_site, 1, -1)
    incident = np.bincount(fe.ravel(), weights=signs.ravel(), minlength=len(edges))
    if np.any(counts > 2) or np.any(incident[counts == 2] != 0):
        raise ValueError("Faces have inconsistent incidences or orientations")
    i, j = edges.T
    row, col = np.r_[i, j], np.r_[j, i]
    adj = csr_matrix((np.ones(len(row)), (row, col)), shape=(len(z), len(z)))
    degree = np.diff(adj.indptr)
    if np.any(degree > q) or np.any(degree == 0):
        raise ValueError("Degree exceeds q or unused vertices supplied")
    dist = shortest_path(adj, directed=False, indices=0, unweighted=True)
    if not np.all(np.isfinite(dist)) or len(z) - len(edges) + len(f) != 1:
        raise ValueError("Use a connected open patch without holes")
    eta = np.where(dist.astype(np.int64) % 2, -1, 1)
    if np.any(eta[i] == eta[j]):
        raise ValueError("Patch is not bipartite")
    return Flake(int(p), int(q), z, f, edges, adj, degree, eta, degree < q, fe, signs)


def _reflect(points, a, b):
    """Hyperbolic reflection through the geodesic containing a,b."""
    direction = (b - a) / (1 - a.conjugate() * b)
    direction /= abs(direction)
    w = (points - a) / (1 - a.conjugate() * points)
    reflected = direction**2 * w.conj()
    return (reflected + a) / (1 + a.conjugate() * reflected)


def hypergraph(p, q, shells):
    """Grow shells of edge-sharing complete plaquettes around a central p-gon.

    shells=0 gives one polygon. This convention applies for all q; use
    graph_from_faces to import a different growth or boundary convention.
    """
    _check_tiling(p, q)
    if shells != int(shells) or shells < 0:
        raise ValueError("shells must be a nonnegative integer")
    p, q = int(p), int(q)
    radius = np.sqrt(np.cos(np.pi / p + np.pi / q) / np.cos(np.pi / p - np.pi / q))
    central = radius * np.exp(2j * np.pi * np.arange(p) / p)
    tol = 5e-10
    sites, buckets = [], defaultdict(list)

    def site(w):
        x, y = round(w.real/tol), round(w.imag/tol)
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for k in buckets.get((x+dx, y+dy), ()):
                    if abs(sites[k] - w) < tol:
                        return k
        k = len(sites)
        sites.append(w)
        buckets[x, y].append(k)
        return k

    first = tuple(map(site, central))
    faces, seen, frontier = [first], {tuple(sorted(first))}, [central]
    for _ in range(int(shells)):
        following = []
        for poly in frontier:
            for k in range(p):
                other = _reflect(poly, poly[k], poly[(k+1) % p])
                ids = tuple(map(site, other))
                key = tuple(sorted(ids))
                if key not in seen:
                    seen.add(key)
                    faces.append(ids)
                    following.append(other)
        frontier = following
    return graph_from_faces(p, q, sites, faces)


def geometric_flux(p, q):
    """Unwrapped spin-up phase around a CCW plaquette, in radians."""
    return np.pi * ((p - 2)/2 - p/q)


def kasteleyn_flux(p):
    """Kasteleyn phase for an even-sided plaquette, reduced to 0 or pi."""
    return np.pi * ((p//2 - 1) % 2)


def _gauge_links(g, flux):
    """Impose face constraints on a dual spanning tree rooted at the exterior."""
    nf = len(g.faces)
    desired = np.broadcast_to(np.asarray(flux, dtype=float).reshape(-1), (nf,)).copy()
    if not np.all(np.isfinite(desired)):
        raise ValueError("flux must be finite, in radians")
    outer = nf
    sides = [[] for _ in g.edges]
    for f, (edge_ids, signs) in enumerate(zip(g.face_edges, g.face_signs)):
        for e, sign in zip(edge_ids, signs):
            sides[e].append((f, sign))
    dual = [[] for _ in range(nf+1)]
    for e, around in enumerate(sides):
        f, sf = around[0]
        other, so = around[1] if len(around) == 2 else (outer, -sf)
        dual[f].append((other, e, so))
        dual[other].append((f, e, sf))
    parent = np.full(nf+1, -1, dtype=int)
    parent[outer] = outer
    pivot = np.zeros(nf, dtype=int)
    sign = np.ones(nf, dtype=int)
    order, queue = [], deque([outer])
    while queue:
        f = queue.popleft()
        for child, edge, child_sign in dual[f]:
            if parent[child] < 0:
                parent[child] = f
                pivot[child], sign[child] = edge, child_sign
                order.append(child)
                queue.append(child)
    if len(order) != nf:
        raise ValueError("Disconnected dual graph")
    residual = np.remainder(desired, 2*np.pi)
    angles = np.zeros(len(g.edges))
    for f in reversed(order):
        angles[pivot[f]] = sign[f]*residual[f]
        if parent[f] != outer:
            residual[parent[f]] = (residual[parent[f]] + residual[f]) % (2*np.pi)
    if np.all(np.abs(np.sin(desired)) < 1e-14):
        return np.where(np.cos(angles) < 0, -1., 1.)
    return np.exp(1j*angles)


def hopping(g, mode="geometric", flux=0.0, t=1.0):
    """Hermitian one-spin matrix H=-tL. Spin down uses H.conjugate().

    For mode 'flux', flux is one scalar or one phase per CCW face in radians.
    The outer plaquette is open. Handle fluxes on a compact quotient are outside
    this disk prescription. 'geometric' uses the smooth spin frame of Eq. S4.
    """
    if not np.isscalar(t) or not np.isreal(t) or not np.isfinite(t) or t <= 0:
        raise ValueError("t must be positive and finite")
    i, j = g.edges.T
    if mode == "ordinary":
        link = np.ones(len(i))
    elif mode == "geometric":
        phase = 1 - g.z[i]*np.conj(g.z[j])
        link = phase/abs(phase)
    elif mode in ("kasteleyn", "flux"):
        link = _gauge_links(g, kasteleyn_flux(g.p) if mode == "kasteleyn" else flux)
    else:
        raise ValueError("Unknown mode: ordinary, geometric, kasteleyn or flux")
    return csr_matrix((-t*np.r_[link, link.conj()], (np.r_[i,j], np.r_[j,i])),
                      shape=g.adjacency.shape)


def plaquette_products(g, H, t=1.0):
    """Gauge-invariant link products in the face ordering of g.faces."""
    start = g.faces.ravel()
    end = np.roll(g.faces, -1, axis=1).ravel()
    links = -np.asarray(H[start,end]).ravel()/t
    return np.prod(links.reshape(g.faces.shape), axis=1)


def save_graph(path, g):
    """Write finite graph to portable JSON; MATLAB save_hypergraph uses the same format."""
    doc = dict(format="hyperbolic-open-flake-v1", p=g.p, q=g.q,
               x=g.z.real.tolist(), y=g.z.imag.tolist(), faces0=g.faces.tolist())
    Path(path).write_text(json.dumps(doc, separators=(",", ":")), encoding="utf-8")


def load_graph(path):
    """Load the graph, checking topology and orientations before exposing it."""
    doc = json.loads(Path(path).read_text(encoding="utf-8"))
    if doc["format"] != "hyperbolic-open-flake-v1":
        raise ValueError("Unknown graph format")
    return graph_from_faces(doc["p"], doc["q"], np.array(doc["x"])+1j*np.array(doc["y"]),
                            doc["faces0"])
