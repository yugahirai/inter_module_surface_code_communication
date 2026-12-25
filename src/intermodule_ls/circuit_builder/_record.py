KNOWN_ZERO = "known zero"


class Record:
    def __init__(self):
        self.record = {}
        self.known_zeros = set()
        self.t = 0

    def __len__(self):
        return len(self.record)

    def add_record(self, x: int, y: int, t: int):
        self.record[(x, y, t)] = len(self.record)

    def add_extra_record(self):
        index = len(self.record)
        self.record[("extra", index)] = index
        return index

    def add_known_zero(self, x: int, y: int, t: int):
        self.known_zeros.add((x, y, t))

    def get_record(self, key: tuple):
        if key in self.known_zeros:
            return KNOWN_ZERO
        return self.record.get(key)
