"""Opt-in local integrity and force check; no GitHub runner."""
from pathlib import Path
import numpy as np
from huckeltherm.model import Model, structure, classify, load_model

root = Path(__file__).resolve().parents[1]
for name in ("carbon2d_sp2_v1", "carbon2d_sp_sp2_v1"):
    load_model(name)
a = structure(root / "examples/structures/graphene.extxyz")
name, _ = classify(a)
assert name == "carbon2d_sp2_v1"
m = Model(name, (6, 6, 1), "reference")
s = Model(name, (6, 6, 1), "stream")
try:
    e, f = m.evaluate(a)
    g, h = s.evaluate(a)
    assert abs(e - g) / len(a) < 1e-9
    assert np.max(np.abs(f - h)) < 1e-7
finally:
    m.close()
    s.close()
print("Frozen model integrity and CPU force equivalence passed.")

