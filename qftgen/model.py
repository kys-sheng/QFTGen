"""Model input and the all-left Weyl convention."""
from dataclasses import dataclass
from pathlib import Path
import re
import yaml
import sympy as s
from .groups import algebra, rep


class StrictLoader(yaml.SafeLoader):
    def construct_mapping(self, node, deep=False):
        result = super().construct_mapping(node, deep)
        if len(result) != len(node.value):
            raise ValueError("Duplicate YAML key")
        return result


def keys(obj, allowed):
    if not isinstance(obj, dict) or set(obj) - set(allowed.split()):
        raise ValueError(f"Expected mapping with keys from {allowed}, got {obj!r}")


def name(obj):
    value = obj.get("name")
    if not isinstance(value, str) or not re.fullmatch("[A-Za-z][A-Za-z0-9_]*", value):
        raise ValueError(f"Invalid identifier {value!r}")
    return value


def positive(x):
    if type(x) is not int or x < 1:
        raise ValueError(f"Expected positive integer, got {x!r}")
    return x


@dataclass(frozen=True)
class Slot:
    name: str
    spinor: str | None
    blocks: tuple
    discrete: tuple
    source: str

    @property
    def dims(self):
        return tuple(b[0].rows for b in self.blocks)

    @property
    def dimension(self):
        return int(s.prod(self.dims))

    def conjugate(self, label, spinor=None):
        blocks = tuple(tuple(a.conjugate() for a in b) for b in self.blocks)
        return Slot(label, spinor, blocks, tuple(-q for q in self.discrete), self.source)


class Model:
    @classmethod
    def load(cls, path):
        return cls(yaml.load(Path(path).read_text(), Loader=StrictLoader))

    def __init__(self, spec):
        keys(spec, "model gauge_groups global_symmetries fields contractions limits")
        self.spec = spec
        self.limits = {"representation": 256, "generators": 80, "components": 10000, "solutions": 500}
        keys(spec.get("limits", {}), "representation generators components solutions")
        self.limits.update({k:positive(v) for k,v in spec.get("limits", {}).items()})
        self.groups, self.moduli, self.slots = {}, {}, {}
        used = set()
        for section in ("gauge_groups", "global_symmetries", "fields"):
            for obj in spec.get(section, []):
                key = name(obj)
                if key in used:
                    raise ValueError(f"Repeated name {key}")
                used.add(key)
                if section == "fields":
                    self.add_field(obj)
                    continue
                keys(obj, "name group N")
                kind = obj["group"]
                if kind in ("U1", "G2"):
                    if "N" in obj:
                        raise ValueError("N is not needed for U1 or G2")
                    size = {"U1":1, "G2":14}[kind]
                else:
                    n = positive(obj["N"])
                    if kind == "Z" and section == "global_symmetries":
                        self.moduli[key] = n
                        continue
                    size = {"Spin":n*(n-1)//2, "SO":n*(n-1)//2, "SU":n*n-1, "USp":n*(n+1)//2}.get(kind)
                    if size is None:
                        raise ValueError(f"Unsupported group {kind}")
                if size > self.limits["generators"]:
                    raise ValueError(f"{key} exceeds generators limit")
                algebra(kind, obj.get("N",0))
                self.groups[key] = obj

    def add_field(self, f):
        keys(f, "name type representations charges generations chirality right_representations right_charges")
        kind = f["type"]
        if kind not in ("real_scalar","complex_scalar","weyl","dirac","majorana"):
            raise ValueError(f"Unknown field type {kind}")
        if kind != "dirac" and ("right_representations" in f or "right_charges" in f):
            raise ValueError("Right assignments require a Dirac field")
        if "chirality" in f and (kind != "weyl" or f["chirality"] not in ("L","R")):
            raise ValueError("Weyl chirality must be L or R")
        for idx in range(positive(f.get("generations",1))):
            label = name(f) + (f"[{idx+1}]" if f.get("generations",1)>1 else "")
            def make(tag, four, right=False):
                def assignment(k):
                    return f.get("right_"+k, f.get(k,{})) if right else f.get(k,{})
                reps, charges = assignment("representations"), assignment("charges")
                if set(reps)-self.groups.keys() or set(charges)-self.moduli.keys():
                    raise ValueError(f"Unknown symmetry on {label}")
                q = tuple(charges.get(k,0) for k in self.moduli)
                if any(type(x) is not int for x in q):
                    raise ValueError("Z_N charges must be integers")
                def block(k,g):
                    from .higher import real_basis
                    r = reps.get(k, 0 if g["group"]=="U1" else "singlet")
                    matrices = tuple(s.ImmutableMatrix(a) for a in rep(g,r,self.limits["representation"]))
                    if kind in ("real_scalar","majorana") and isinstance(r,dict) and "dynkin" in r:
                        from .weights import fixed_basis
                        w=tuple(r["dynkin"])
                        if g["group"]=="SU":
                            matrices=real_basis(g["N"],w,matrices)
                        if any(a.conjugate()!=a for a in matrices):
                            return fixed_basis(g["group"],g["N"],w)
                    return matrices
                blocks = tuple(block(k,g) for k,g in self.groups.items())
                return Slot(tag, four, blocks, q, kind)

            if kind == "dirac":
                left = make(label+".L", label)
                right = make(label+".R", label, True)
                slots = [left, right.conjugate(label+".Rc", label+"^c")]
            else:
                x = make(label, None if kind.endswith("scalar") else label)
                if kind in ("real_scalar","majorana"):
                    if (x.blocks != x.conjugate(label).blocks or
                        any(2*q % n for q,n in zip(x.discrete,self.moduli.values()))):
                        raise ValueError(f"{label} needs a real representation in this basis")
                slots = [x]
                if kind == "complex_scalar":
                    slots.append(x.conjugate(label+"*"))
                if f.get("chirality") == "R":
                    slots = [x.conjugate(label+".Rc", label+"^c")]
            self.slots.update((x.name,x) for x in slots)
