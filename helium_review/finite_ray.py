"""Exact dyadic replay of a homogeneous strict Y direction on one finite export."""
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json

HERE = Path(__file__).resolve().parent
SOURCE = Path.home() / "codex-scratch/helium-referee-20261207"


def principal_minors(m):
    a = m[0][0]
    yield a
    if len(m) > 1:
        b, d = m[0][1], m[1][1]
        yield a*d-b*b
    if len(m) == 3:
        c, e, f = m[0][2], m[1][2], m[2][2]
        yield a*d*f + 2*b*c*e - a*e*e - d*c*c - f*b*b


def action(row, alpha):
    return sum(Q(float(v)) * a for v, a in zip(row, alpha, strict=True) if v)


def main():
    import numpy as np
    receipt = json.loads((HERE / "small-y.json").read_text())
    path = SOURCE / "higher_derivative_spinfit_dec9_union66_train.npz"
    assert hashlib.sha256(path.read_bytes()).hexdigest() == receipt["export_sha256"]
    ray = [Q(float.fromhex(x)) for x in receipt["alpha_hex"]]
    with np.load(path, allow_pickle=False) as data:
        identity = data["identity"]
        p = int(np.argmax(abs(identity)))
        ray[p] -= action(identity, ray) / Q(float(identity[p]))
        assert action(identity, ray) == 0
        normalized = list(ray)
        normalized[p] += 1 / Q(float(identity[p]))
        assert action(identity, normalized) == 1
        for alpha in (ray, normalized):
            for i, key in enumerate(data["keys"]):
                m = data[f"m{i}"]
                assert np.array_equal(m, m.swapaxes(0, 1)) and 1 <= len(m) <= 3
                u = [[action(row, alpha) for row in line] for line in m]
                assert all(x > 0 for x in principal_minors(u)), key
    print("Two exact strict witnesses on 121 binary64 blocks. Identity actions 0 and 1.")


if __name__ == "__main__":
    main()
