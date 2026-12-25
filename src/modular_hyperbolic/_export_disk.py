"""The surface on the Poincare disk."""

import numpy as np

from ._export import FIGS_DIR, plt, save
from ._surfaces import get_surface

FACE_COLOR = {"X": "#FFB3B3", "Z": "#B8DBFF"}
LETTERS = "abcdefghijklmnopqrstuvwxyz"


def export_png(name, L, pdf=False, rotate=0):
    # L: data qubits drawn along a side of a square; rotate: in degrees
    surface = get_surface(name)
    turn = np.exp(1j * np.radians(rotate))
    corners = layout(surface.N, surface.glue, surface.vertex_degree)
    corners = {k: turn * c for k, c in corners.items()}

    fig, ax = plt.subplots(figsize=(8, 8))
    ax.add_patch(plt.Circle((0, 0), 1, fill=False, color="0.7"))
    for c in corners.values():
        draw_square(ax, c, L)
    draw_sides(ax, corners, surface.glue)
    ax.set_aspect("equal")
    ax.set_xlim(-1.05, 1.05)
    ax.set_ylim(-1.05, 1.05)
    ax.axis("off")

    if pdf:
        fig.savefig(FIGS_DIR / f"surface_{name}.pdf", bbox_inches="tight")
    return save(fig, f"surface_{name}")


def draw_square(ax, c, L):
    half = (np.arange(L) + 0.5) / L
    data = grid_point(c, half[:, None], half[None, :])

    frame = np.empty((L + 2, L + 2), complex)
    frame[1:-1, 1:-1] = data
    frame[0, 1:-1] = foot(data[0], c[3], c[0])
    frame[-1, 1:-1] = foot(data[-1], c[1], c[2])
    frame[1:-1, 0] = foot(data[:, 0], c[0], c[1])
    frame[1:-1, -1] = foot(data[:, -1], c[2], c[3])
    frame[0, 0], frame[-1, 0], frame[-1, -1], frame[0, -1] = c

    t = np.linspace(0, 1, 8)
    for i in range(L + 1):
        for j in range(L + 1):
            ring = frame[[i, i + 1, i + 1, i], [j, j, j + 1, j + 1]]
            face = np.concatenate(
                [along(ring[n], ring[(n + 1) % 4], t) for n in range(4)]
            )
            color = FACE_COLOR["X" if (i + j) % 2 == 0 else "Z"]
            ax.fill(face.real, face.imag, facecolor=color, edgecolor=color, lw=0.4)

    data = data.ravel()
    size = 6 + 30 * (1 - abs(data) ** 2)
    ax.scatter(data.real, data.imag, s=size, c="k", lw=0, zorder=3)


def draw_sides(ax, corners, glue):
    n_boundary = 0
    for (k, s), (k2, s2) in glue.items():
        if (k, s) > (k2, s2):
            continue
        a, b = side(corners[k], s), side(corners[k2], s2)
        if abs(a[0] - b[-1]) + abs(a[-1] - b[0]) < 1e-6:
            ax.plot(a.real, a.imag, color="k", lw=0.8)
            continue
        label = LETTERS[n_boundary] if n_boundary < 26 else str(n_boundary)
        n_boundary += 1
        draw_boundary_side(ax, corners[k], a, label)
        draw_boundary_side(ax, corners[k2], b[::-1], label)


def draw_boundary_side(ax, c, points, label):
    ax.plot(points.real, points.imag, color="k", lw=2)
    arrow = dict(arrowstyle="-|>", color="k", lw=0, mutation_scale=16)
    ax.annotate("", xy=xy(points[22]), xytext=xy(points[18]), arrowprops=arrow)
    middle = points[20]
    out = middle - centre(c)
    position = middle + 0.3 * (1 - abs(middle) ** 2) * out / abs(out)
    ax.text(*xy(position), label, ha="center", va="center", fontsize=12)


def xy(z):
    return z.real, z.imag


def shift(z, a):
    return (z - a) / (1 - np.conj(a) * z)


def along(a, b, t):
    w = shift(b, a)
    z = np.tanh(t * np.arctanh(abs(w))) * w / abs(w)
    return shift(z, -a)


def side(c, s, n=41):
    return along(c[s - 2], c[s - 1], np.linspace(0, 1, n))


def centre(c):
    return along(c[0], c[2], 0.5)


def grid_point(c, u, v):
    def klein(z):
        return 2 * z / (1 + abs(z) ** 2)

    def cross(x, y):
        return (np.conj(x) * y).imag

    a, b = klein(along(c[0], c[1], u)), klein(along(c[3], c[2], u))
    p, r = klein(along(c[0], c[3], v)), klein(along(c[1], c[2], v))
    z = a + cross(p - a, r - p) / cross(b - a, r - p) * (b - a)
    return z / (1 + np.sqrt(1 - abs(z) ** 2))


def foot(z, p, r):
    w = shift(r, p)
    z = shift(z, p)
    mirror = (w / abs(w)) ** 2 * np.conj(z)
    return shift(along(z, mirror, 0.5), -p)


def isometry(a, a2, b, b2):
    turn = shift(b2, b) / shift(a2, a)
    turn /= abs(turn)
    return lambda z: shift(turn * shift(z, a), -b)


def layout(N, glue, q):
    edge = np.tanh(np.arccosh(np.cos(np.pi / 4) / np.sin(np.pi / q)))
    diagonal = np.tanh(np.arccosh(1 / np.tan(np.pi / q)))
    base = np.array(
        [0, edge * np.exp(-1j * np.pi / q), diagonal, edge * np.exp(1j * np.pi / q)]
    )
    corners, queue = {0: base}, [0]
    while queue:
        k = queue.pop(0)
        for s in range(1, 5):
            k2, s2 = glue[k, s]
            if k2 in corners:
                continue
            start, end = corners[k][s - 2], corners[k][s - 1]
            corners[k2] = isometry(base[s2 - 1], base[s2 - 2], start, end)(base)
            queue.append(k2)
    assert len(corners) == N, "the surface is not connected"
    return corners
