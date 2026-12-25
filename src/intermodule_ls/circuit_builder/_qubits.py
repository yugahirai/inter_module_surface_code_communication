class Qubits:
    patches = (1, 2)

    def __init__(
        self, d: int, gap: int = 0, boundary_gap: int = 0, bridge: bool = False
    ):
        self.d = d
        self.gap = gap
        self.boundary_gap = boundary_gap
        size = 2 * (d - 1)
        left = size + 4 if bridge else size + 2
        self.patch_bounds = {
            1: (0, size, 0, size),
            2: (left, left + size, 0, size),
            (1, 2): (0, left + size, 0, size),
        }
        self.bridge_columns = [size + 2] if bridge else []
        self.cut = left - 1 if bridge else left

    def bounds(self, patch):
        return self.patch_bounds[patch]

    def left(self, patch) -> int:
        return self.patch_bounds[patch][0]

    def right(self, patch) -> int:
        return self.patch_bounds[patch][1]

    def top(self, patch) -> int:
        return self.patch_bounds[patch][2]

    def bottom(self, patch) -> int:
        return self.patch_bounds[patch][3]

    def seam_column(self, patch) -> int:
        # the data column of the patch that faces the seam
        return self.right(patch) if patch == self.patches[0] else self.left(patch)

    def position(self, x: int, y: int):
        if x >= self.cut:
            x += self.gap + self.boundary_gap
        return x, y

    def module(self, x: float) -> int:
        return int(x >= self.cut + self.gap / 2)


class MirroredQubits(Qubits):
    # One patch is placed mirrored, so both patches face the seam with the same
    # column. The seam half-ancillas sit at physical x = cut - 1 and cut - 1 + gap:
    # column left - 1 of each patch if patch 1 is mirrored, right + 1 if patch 2 is.
    mirrored_patch = 1

    def __init__(
        self, d: int, gap: int = 0, boundary_gap: int = 0, bridge: bool = False
    ):
        # the patches are as far apart as with a bridge column, which stays empty
        super().__init__(d, gap, boundary_gap, bridge=True)
        self.bridge_columns = []
        self.cut -= 1

    def seam_column(self, patch) -> int:
        return self.left(patch) if self.mirrored_patch == 1 else self.right(patch)

    def position(self, x: int, y: int):
        left = self.left(2)
        if x < left - 1:
            return (self.right(1) - x if self.mirrored_patch == 1 else x), y
        offset = self.cut - 1 + self.gap + self.boundary_gap
        if self.mirrored_patch == 2:
            return self.right(2) + 1 - x + offset, y
        return x - (left - 1) + offset, y


class RightMirroredQubits(MirroredQubits):
    mirrored_patch = 2
