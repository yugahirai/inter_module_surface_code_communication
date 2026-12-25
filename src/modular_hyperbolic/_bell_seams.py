from ._hyperbolic_alloc import cells_around
from ._hyperbolic_builder import SECOND_CELL, HyperbolicBuilder


class BellBuilder(HyperbolicBuilder):
    SCHEDULES = ("Z2Z_X2X_bell", "zigzag_bell")

    def _setup_slots(self):
        super()._setup_slots()
        if self.placement != "ul":
            raise ValueError(
                f'{self.schedule} needs placement = "ul", got {self.placement!r}'
            )
        L = self.L
        copies = {}
        for cls in self.surface.sites(L):
            copies.update({point: cls for point in cls})

        self.helpers = {s: {} for s in self.slot}
        for s, slot in self.slot.items():
            for name in ("ll", "ur"):
                k, a, b = slot[name]
                if k == slot["ul"][0]:
                    continue
                (point,) = [
                    p
                    for p in copies[self.sites[s][0]]
                    if p[0] == k and (a, b) in cells_around(*p[1:], L)
                ]
                self.helpers[s][name] = self.add_ancilla([point])
        used = self.helpers_of(self.slot)
        assert len(set(used)) == len(used), "a helper is used twice"
        assert not set(used) & set(self.slot), "a helper is used twice"
        self.slot_by = {
            side: {frozenset(v[side]): s for s, v in self.slot.items()}
            for side in ("up", "left")
        }

    def helpers_of(self, sites):
        return [h for s in sites for h in self.helpers[s].values()]

    def coupler(self, s, name):
        return self.anc(self.helpers[s].get(name, s))

    def _links(self, sites, name, from_slot):
        pairs = [
            (self.anc(s), self.anc(self.helpers[s][name]))
            for s in sites
            if name in self.helpers[s]
        ]
        return pairs if from_slot else [pair[::-1] for pair in pairs]

    def syndrome_round(self, r):
        A, B = self.roles(r)
        zz, xx = self.pairs(r)
        zz_cell, xx_cell = SECOND_CELL[zz], SECOND_CELL[xx]
        of_A, of_B = self.helpers_of(A), self.helpers_of(B)

        self.tick()
        self.cx_layer(self._links(A, xx_cell, True) + self._links(B, zz_cell, False))
        self.cnot_layers(A, B, zz, xx)
        self.cx_layer(self._links(A, zz_cell, False) + self._links(B, xx_cell, True))
        self.end_round(r, A + B + of_A + of_B, B + of_A)

        for sites, pair in ((A, zz), (B, xx)):
            if r == 0 and pair == xx:
                continue
            for s in sites:
                t = self.walked_from(s, pair)
                if t is not None and t not in self.sub_slots:
                    now = [(s, r)] + self._helper_records([t], r)
                    self.detector(now + self._before(r, [t]), self.anc(s), r)
        in_B = set(B)
        for group in self.vertex_groups:
            subs = group["subs"]
            pair = zz if subs[0] in in_B else xx
            if r == 0 and pair == xx:
                continue
            now = [(s, r) for s in group[pair]] + self._helper_records(subs, r)
            self.detector(now + self._before(r, subs), self.anc(subs[0]), r)
        self.manual_detectors_for(r)

    def _helper_records(self, sites, r):
        return [(h, r) for h in self.helpers_of(sites)]

    def _before(self, r, subs):
        return self._handed_over(subs, r - 1) if r else []

    def _handed_over(self, subs, r):
        group = next((g for g in self.vertex_groups if g["subs"] == subs), None)
        if group is None:
            (t,) = subs
            slot = self.slot[t]
            right = [self.slot_by["left"][frozenset(slot["right"])]]
            below = [self.slot_by["up"][frozenset(slot["down"])]]
        else:
            right, below = group["left"], group["up"]
        helpers = [self.helpers[s].get("ll") for s in right]
        helpers += [self.helpers[s].get("ur") for s in below]
        return [(s, r) for s in subs] + [(h, r) for h in helpers if h is not None]
