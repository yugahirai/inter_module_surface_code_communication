import math

CORNER_PULL = 0.35


def slerp(a, b, t):
    dot = max(-1.0, min(1.0, sum(p * q for p, q in zip(a, b))))
    w = math.acos(dot)
    if w < 1e-12:
        return a
    sa, sb = math.sin((1 - t) * w) / math.sin(w), math.sin(t * w) / math.sin(w)
    return tuple(sa * p + sb * q for p, q in zip(a, b))


def sphere_dir(psi, phi):
    return (
        math.sin(psi) * math.cos(phi),
        math.sin(psi) * math.sin(phi),
        math.cos(psi),
    )


class Model:
    # the genus-3 surface in space: two spheres joined by four tubes
    fill_subdivision = 12
    H, RHO, R_TUBE = 1.7, 0.6, 0.2
    Y_TUBE = (1 / 3, 2 / 3)
    PSI_FOOT = math.pi - math.asin(RHO)
    R_FOOT = math.asin(R_TUBE)

    def surface_grid(self, k):
        grid = [t / 48 for t in range(49)]
        return grid, grid

    def normal(self, k, x, y):
        e = 1e-4
        outward = self.outward(k, x, y)
        px, mx = self.square_point(k, x + e, y), self.square_point(k, x - e, y)
        py, my = self.square_point(k, x, y + e), self.square_point(k, x, y - e)
        du = [a - b for a, b in zip(px, mx)]
        dv = [a - b for a, b in zip(py, my)]
        n = (
            du[1] * dv[2] - du[2] * dv[1],
            du[2] * dv[0] - du[0] * dv[2],
            du[0] * dv[1] - du[1] * dv[0],
        )
        sign = 1.0 if sum(a * b for a, b in zip(n, outward)) >= 0 else -1.0
        length = math.sqrt(sum(a * a for a in n)) or 1.0
        return tuple(sign * a / length for a in n)

    def lifted(self, k, i, j, L, h):
        p, n = self.square_point(k, i / L, j / L), self.normal(k, i / L, j / L)
        return tuple(a + h * b for a, b in zip(p, n))

    def _foot_dir(self, theta, sigma, x):
        psi, r = self.PSI_FOOT, self.R_FOOT
        c = sphere_dir(psi, theta)
        e_psi = (
            math.cos(psi) * math.cos(theta),
            math.cos(psi) * math.sin(theta),
            -math.sin(psi),
        )
        e_phi = (-math.sin(theta), math.cos(theta), 0.0)
        beta = math.pi * x
        return tuple(
            math.cos(r) * c[n]
            + math.sin(r)
            * (-math.cos(beta) * e_psi[n] + sigma * math.sin(beta) * e_phi[n])
            for n in range(3)
        )

    def square_point(self, k, x, y):
        H = self.H
        sigma = -1 if k % 2 == 0 else +1
        theta = (k // 2) * math.pi / 2
        phi_m = theta + sigma * math.pi / 4
        y1, y2 = self.Y_TUBE
        up_foot = self._foot_dir(theta, sigma, x)
        lo_foot = (up_foot[0], up_foot[1], -up_foot[2])
        if y <= y1:
            d = slerp(sphere_dir(math.pi * x, phi_m), up_foot, y / y1)
            return d[0], d[1], d[2] + H
        if y >= y2:
            meridian = sphere_dir(math.pi * (1 - x), phi_m)
            d = slerp(lo_foot, meridian, (y - y2) / (1 - y2))
            return d[0], d[1], d[2] - H
        t = (y - y1) / (y2 - y1)
        return tuple(
            (1 - t) * (up_foot[n] + (H if n == 2 else 0))
            + t * (lo_foot[n] - (H if n == 2 else 0))
            for n in range(3)
        )

    def outward(self, k, x, y):
        p = self.square_point(k, x, y)
        y1, y2 = self.Y_TUBE
        if y <= y1:
            return (p[0], p[1], p[2] - self.H)
        if y >= y2:
            return (p[0], p[1], p[2] + self.H)
        theta = (k // 2) * math.pi / 2
        return (
            p[0] - self.RHO * math.cos(theta),
            p[1] - self.RHO * math.sin(theta),
            0.0,
        )

    def site_point(self, cls, L, h):
        k, i, j = cls[0]
        if k % 2 == 1:
            i, j = j, i
        if len(cls) == 1 and i in (0, L) and j in (0, L):
            # a vertex copy is drawn inside its corner
            i += CORNER_PULL if i == 0 else -CORNER_PULL
            j += CORNER_PULL if j == 0 else -CORNER_PULL
        return self.lifted(k, i, j, L, h)
