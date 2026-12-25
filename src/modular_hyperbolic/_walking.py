from ._hyperbolic_builder import HyperbolicBuilder

PAIR_OF = {"ur": "up", "ll": "left"}
OTHER_KIND = {"X": "Z", "Z": "X"}


class WalkingBuilder(HyperbolicBuilder):
    SCHEDULES = ("walking", "zigzag_walking", "normal_walking")

    def _setup_slots(self):
        super()._setup_slots()
        slot = self.slot
        self.normal = self.schedule == "normal_walking"
        self.slot_at = {
            role: {v[role]: s for s, v in slot.items()} for role in ("ul", "ur", "ll")
        }
        if self.normal:
            self.lr = {
                s: slot[self.slot_at["ul"][v["ur"]]]["ll"] for s, v in slot.items()
            }
            self.slot_at["lr"] = {cell: s for s, cell in self.lr.items()}
        assert all(
            len(slots) == self.n_data == len(slot) for slots in self.slot_at.values()
        ), "cells and slots do not pair up"

        kind_of = {}
        for cell, s in self.slot_at["ul"].items():
            kind = slot[s]["kind"]
            kind_of[cell] = kind if self.normal else OTHER_KIND[kind]
        self.x_cells = [c for c in self.cells if kind_of[c] == "X"]
        self.z_cells = [c for c in self.cells if kind_of[c] == "Z"]

        self.cell_checks = [
            dict(kind=v["kind"], slots=[s])
            for s, v in slot.items()
            if s not in self.sub_slots
        ]
        self.cell_checks += [
            dict(kind=group["kind"], slots=group["subs"])
            for group in self.vertex_groups
        ]

        self.came, self.goes, self.slot_checks = [], [], []
        for parity in (0, 1):
            zz, xx = self._partner_cells(parity)
            if self.normal:
                self.came.append({s: v["ul"] for s, v in slot.items()})
                self.goes.append(dict(self.lr))
            else:
                self.came.append(
                    {s: v[xx if v["kind"] == "X" else zz] for s, v in slot.items()}
                )
                self.goes.append(
                    {s: v[zz if v["kind"] == "X" else xx] for s, v in slot.items()}
                )
            checks, grouped = [], set()
            for group in self.vertex_groups:
                kind = OTHER_KIND[group["kind"]]
                side = "up" if self.normal else PAIR_OF[xx if kind == "X" else zz]
                checks.append(dict(kind=kind, slots=group[side]))
                grouped.update(group[side])
            checks += [
                dict(kind=v["kind"], slots=[s])
                for s, v in slot.items()
                if s not in grouped
            ]
            self.slot_checks.append(checks)

    def _partner_cells(self, parity):
        if self.schedule == "zigzag_walking" and parity:
            return "ll", "ur"
        return "ur", "ll"

    def _layers(self, parity):
        ul, came, goes, first, second = [], [], [], [], []
        for s, v in self.slot.items():
            a, is_x = self.anc(s), v["kind"] == "X"

            def cx(cell, slot_controls):
                q = self.q[cell]
                return (a, q) if slot_controls else (q, a)

            ul.append(cx(v["ul"], is_x))
            came.append(cx(self.came[parity][s], is_x))
            goes.append(cx(self.goes[parity][s], not is_x))
            first.append(cx(v["ur" if is_x else "ll"], is_x))
            second.append(cx(v["ll" if is_x else "ur"], is_x))
        if self.normal and parity == 0:
            return [came, first, second, goes]
        if self.normal:
            return [goes, first, second, came]
        if parity == 0:
            return [ul, came, goes, ul]
        return [ul, goes, came, ul]

    def syndrome_round(self, r):
        parity = r % 2
        if parity == 0:
            held_x, held_z = self.x_cells, self.z_cells
        else:
            held_x, held_z = self.x_sites, self.z_sites

        self.tick()
        for layer in self._layers(parity):
            self.cx_layer(layer)
        self.end_round(r, held_x + held_z, held_x)

        if parity == 0:
            goes = self.goes[0]
            for check in self.cell_checks:
                if r == 0 and check["kind"] == "X":
                    continue
                now = [(goes[s], r) for s in check["slots"]]
                before = [(s, r - 1) for s in check["slots"]] if r else []
                self.detector(now + before, self.q[now[0][0]], r)
        else:
            came = self.came[1]
            for check in self.slot_checks[1]:
                now = [(s, r) for s in check["slots"]]
                before = [(came[s], r - 1) for s in check["slots"]]
                self.detector(now + before, self.anc(now[0][0]), r)
        self.manual_detectors_for(r)
