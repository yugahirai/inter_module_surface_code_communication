def module_data_coords(L):
    if L % 2 == 0:
        raise ValueError(f"L must be odd, got L={L}")
    return [(x, y) for x in range(1, 2 * L, 2) for y in range(1, 2 * L, 2)]


def cells_around(i, j, L):
    return [(a, b) for a in (i - 1, i) for b in (j - 1, j) if 0 <= a < L and 0 <= b < L]


def site_type(i, j):
    return "X" if (i + j) % 2 == 0 else "Z"


def is_vertex(cls):
    return len(cls) > 4


def is_vertex_corner(cls, L):
    return len(cls) == 1 and cls[0][1] in (0, L) and cls[0][2] in (0, L)


def host_module(cls, L, dirs):
    for k, i, j in cls:
        (di, dj), (ri, rj) = dirs[k]
        for a, b in cells_around(i, j, L):
            ox, oy = a + 0.5 - i, b + 0.5 - j
            if ox * di + oy * dj < 0 and ox * ri + oy * rj < 0:
                return (k, i, j)
    return cls[0]


def source_corner(k, L, dirs):
    (zi, zj), (xi, xj) = dirs[k]
    return (k, 0 if zi + xi > 0 else L, 0 if zj + xj > 0 else L)


def ancilla_sites(L, surface, placement, flow_start, source_ancilla=False):
    dirs = surface.flow_dirs(flow_start)
    if not surface.traversable:
        sources = set()
        if not source_ancilla:
            sources = {source_corner(k, L, dirs) for k in range(surface.N)}
        return [
            [(k, i, j)]
            for k in range(surface.N)
            for i in range(L + 1)
            for j in range(L + 1)
            if (k, i, j) not in sources
        ]
    sites = surface.sites(L)
    shared = []
    for cls in sites:
        if is_vertex(cls):
            continue
        if placement == "ul" and len(cls) > 1:
            host = host_module(cls, L, dirs)
            cls = [host] + [member for member in cls if member != host]
        shared.append(cls)
    corners = [[member] for cls in sites if is_vertex(cls) for member in cls]
    return shared + corners


def grid_point(k, i, j, L, gap, surface):
    ox, oy = surface.origin(k, L, gap)
    return ox + 2 * i, oy + 2 * j


def data_qubit_coords(L, gap, surface):
    coords = {}
    for k in range(surface.N):
        ox, oy = surface.origin(k, L, gap)
        coords[k] = [(ox + x, oy + y) for x, y in module_data_coords(L)]
    return coords
