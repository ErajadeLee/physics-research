# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Stable, model-bound labels for kinetic spaces, parameters and tensor components."""
from __future__ import annotations

from dataclasses import dataclass, field
from fractions import Fraction
from math import prod
import json

from .lie import ResourceLimit, LieGroup
from .schema import check_keys, _finite_group, _identifier
from .model import Model, source_digest, _json


def kinetic_blocks(model, max_generators):
    """Group identical covariant fields even when split over multiple IDs."""
    families = {}
    for field in model["fields"]:
        key = (tuple(field["lorentz"]), field["reality"], field["canonical_dimension"],
               tuple(str(field["representations"][g["id"]]) for g in model["groups"]))
        families.setdefault(key, []).append(field)
    order, blocks, dimension = [], [], 0
    for fields in families.values():
        ref = fields[0]
        n = sum(f["flavours"] for f in fields)
        real = ref["reality"] == "real"
        d = n*(n-1)//2 if real else n*n
        dimension += d
        if dimension > max_generators or len(order)+n > 2*max_generators + 32:
            raise ResourceLimit("Kinetic flavour space too large. Increase max_flavour_generators.")
        slots = [(f["id"], j) for f in fields for j in range(f["flavours"])]
        blocks.append({"id": ref["id"], "offset": len(order), "size": n,
                       "members": [list(slot) for slot in slots],
                       "lorentz": ref["lorentz"], "representations": ref["representations"],
                       "reality": ref["reality"], "group": f"{'O' if real else 'U'}({n})",
                       "dimension": d})
        order.extend(slots)
    return blocks, order


def _bound(value):
    if type(value) is not int or value < 1:
        raise ValueError("max_generators must be a positive integer.")
    return value


def _size(group, rep):
    if group["kind"] == "lie":
        return LieGroup(group["family"], group["rank"]).dimension(rep)
    if group["kind"] == "finite":
        return _finite_group(group["order"], group["catalog_id"], group.get("data_file")).dimensions[rep - 1]
    return 1


@dataclass(frozen=True, slots=True)
class TensorIndex:
    """One species' component layout. Last axis varies fastest, from zero."""
    basis_id: str
    species: str
    axes: tuple
    shape: tuple

    def __post_init__(self):
        if (not isinstance(self.shape, tuple) or not isinstance(self.axes, tuple)
                or not self.shape or len(self.axes) != len(self.shape)
                or any(type(n) is not int or n <= 0 for n in self.shape)
                or len(set(self.axes)) != len(self.axes)):
            raise ValueError("Invalid tensor shape or duplicate axes.")

    @property
    def size(self):
        return prod(self.shape)

    def flatten(self, indices):
        if isinstance(indices, dict):
            if set(indices) != set(self.axes):
                raise ValueError(f"Expected exactly the axes {self.axes}.")
            indices = [indices[k] for k in self.axes]
        if not isinstance(indices, (list, tuple)) or len(indices) != len(self.shape):
            raise ValueError(f"Expected {len(self.shape)} zero-based indices.")
        result = 0
        for label, index, n in zip(self.axes, indices, self.shape):
            if type(index) is not int or not 0 <= index < n:
                raise ValueError(f"Index {label} must be in [0,{n}).")
            result = result*n + index
        return result

    def unflatten(self, offset):
        if type(offset) is not int or not 0 <= offset < self.size:
            raise ValueError(f"Offset must be in [0,{self.size}).")
        values = []
        for n in reversed(self.shape):
            offset, i = divmod(offset, n)
            values.append(i)
        return tuple(reversed(values))

    def component(self, offset):
        return [self.species, *self.unflatten(offset)]

    def to_document(self):
        return dict(basis_id=self.basis_id, species=self.species, axes=list(self.axes),
                    shape=list(self.shape), size=self.size)


@dataclass(frozen=True, slots=True, init=False)
class Basis:
    """Canonical kinetic basis, ordered exactly as in the polynomial compiler."""
    # The source document may change on report replay. basis_id already binds model_id.
    model: Model = field(repr=False, compare=False)
    basis_id: str
    order: tuple
    _blocks: str = field(repr=False)

    def __init__(self, document, *, max_generators=4096):
        model = Model.from_document(document)
        blocks, order = kinetic_blocks(model.to_document(), _bound(max_generators))
        key = source_digest({"schema": "physics_core.basis.v1", "model_id": model.model_id,
                             "order": order, "blocks": blocks})
        object.__setattr__(self, "model", model)
        object.__setattr__(self, "basis_id", key)
        object.__setattr__(self, "order", tuple(order))
        object.__setattr__(self, "_blocks", _json(blocks))

    @classmethod
    def from_document(cls, document, *, max_generators=4096):
        return cls(document, max_generators=max_generators)

    @property
    def model_id(self):
        return self.model.model_id

    @property
    def blocks(self):
        self.model.assert_current()
        return json.loads(self._blocks)

    def tensor_index(self, species):
        """Species can be a field identifier or its entrywise conjugate ~X."""
        if not isinstance(species, str):
            raise ValueError("Expected a species name.")
        table = self.model.to_document()
        name = species.removeprefix("~")
        f = next((f for f in table["fields"] if f["id"] == name), None)
        if f is None:
            raise ValueError(f"Unknown species {species!r}.")
        spin = tuple(int(2*Fraction(j)+1) for j in f["lorentz"])
        if species.startswith("~"):
            spin = spin[::-1]
        labels = tuple("group:"+g["id"] for g in table["groups"])
        internal = tuple(_size(g, f["representations"][g["id"]]) for g in table["groups"])
        return TensorIndex(self.basis_id, species, ("flavour", "left", "right", *labels),
                           (f["flavours"], *spin, *internal))

    def transform(self, rotations):
        from .symbolic import BasisTransform
        return BasisTransform(self, rotations)

    def to_report(self):
        report = self.model.to_report()
        report.update(task="basis", basis_id=self.basis_id, order=[list(p) for p in self.order],
                      blocks=self.blocks, tensors=[self.tensor_index(f["id"]).to_document()
                                                  for f in report["structured_input"]["fields"]])
        return report

    @classmethod
    def from_report(cls, report, **kwargs):
        basis = cls(Model.from_report(report), **kwargs)
        if report.get("basis_id") != basis.basis_id:
            raise ValueError("Inconsistent basis_id.")
        return basis


def _exact_tree(value):
    if isinstance(value, dict):
        for k, v in value.items():
            if not isinstance(k, str):
                raise ValueError("Expected string names in the input.")
            _exact_tree(v)
    elif isinstance(value, list):
        for v in value:
            _exact_tree(v)
    elif type(value) is not int and not (isinstance(value, str) and value.strip()):
        raise ValueError("Expected exact JSON integer or expression text, without floats or booleans.")


def _check_coordinates(basis, config):
    """Check geometric shapes without importing the optional symbolic backend."""
    fields = {f["id"]: f for f in basis.model.to_document()["fields"]}
    def matrix(data, n, m):
        if not isinstance(data, list) or len(data) != n or any(
                not isinstance(row, list) or len(row) != m
                or any(type(v) not in (int, str) for v in row) for row in data):
            raise ValueError(f"Expected a {n} by {m} matrix of exact scalars.")
    for row in config.get("matrices", []):
        check_keys(row, {"factors", "matrix"}, "Parameter matrix")
        factors = row.get("factors")
        if (not isinstance(factors, list) or len(factors) not in (2, 3)
                or any(not isinstance(x, str) or x.removeprefix("~") not in fields for x in factors)):
            raise ValueError("Expected two or three known matrix factors.")
        matrix(row.get("matrix"), *(fields[x.removeprefix("~")]["flavours"] for x in factors[:2]))
    sizes = {b["id"]: b["size"] for b in basis.blocks}
    check_keys(config.get("rotations", {}), set(sizes), "Rotations")
    for key, data in config.get("rotations", {}).items():
        matrix(data, sizes[key], sizes[key])
    slots = set()
    for row in config.get("vevs", []):
        check_keys(row, {"field", "flavour", "indices", "value"}, "Background")
        name = row.get("field")
        if (not isinstance(name, str) or name not in fields or fields[name]["lorentz"] != ["0", "0"]
                or fields[name]["statistics"] != "boson" or type(row.get("value")) not in (int, str)):
            raise ValueError("Expected a VEV for a known scalar with an exact value.")
        layout = basis.tensor_index(name)
        dims = layout.shape[3:]
        internal = row.get("indices", [0]*len(dims) if all(n == 1 for n in dims) else None)
        if not isinstance(internal, list):
            raise ValueError("Expected explicit VEV indices.")
        key = name, layout.flatten([row.get("flavour", 0), 0, 0, *internal])
        if key in slots:
            raise ValueError("Duplicate VEV component.")
        slots.add(key)


@dataclass(frozen=True, slots=True, init=False)
class ParameterPoint:
    """Bindings or affine family in the local operator basis. No symbolic evaluation here."""
    basis: Basis = field(repr=False)
    point_id: str
    background_id: str | None
    _config: str = field(repr=False)

    def __init__(self, document, configuration=None, *, max_generators=4096):
        basis = document if isinstance(document, Basis) else Basis(document, max_generators=max_generators)
        basis.model.assert_current()
        config = {} if configuration is None else configuration
        check_keys(config, {"unspecified", "parameters", "matrices", "real_symbols", "vevs", "rotations"},
                   "Parameter point")
        _exact_tree(config)
        settings = dict(parameters={}, matrices=[], real_symbols=[], unspecified="independent")
        settings.update({k: config[k] for k in settings if k in config})
        if settings["unspecified"] not in ("independent", "error", "zero"):
            raise ValueError("unspecified must be independent, zero or error.")
        if not isinstance(settings["parameters"], dict) or any(
                type(x) not in (int, str) for x in settings["parameters"].values()):
            raise ValueError("parameters must map names to exact scalars.")
        for key in ("matrices", "vevs"):
            data = config.get(key, [])
            if not isinstance(data, list) or any(not isinstance(x, dict) for x in data):
                raise ValueError(f"{key} must be a list of objects.")
        if not isinstance(config.get("rotations", {}), dict):
            raise ValueError("rotations must be a mapping.")
        _check_coordinates(basis, config)
        names = settings["real_symbols"]
        if not isinstance(names, list) or any(not isinstance(n, str) for n in names) or len(set(names)) != len(names):
            raise ValueError("real_symbols requires a list of distinct names.")
        for name in names:
            _identifier(name, "real symbol")
        point = source_digest(dict(schema="physics_core.point.v1", basis_id=basis.basis_id, bindings=settings))
        background = (source_digest(dict(schema="physics_core.background.v1", point_id=point, vevs=config["vevs"]))
                      if "vevs" in config else None)
        object.__setattr__(self, "basis", basis)
        object.__setattr__(self, "point_id", point)
        object.__setattr__(self, "background_id", background)
        object.__setattr__(self, "_config", _json(config))

    @classmethod
    def from_document(cls, model, configuration=None, **kwargs):
        return cls(model, configuration, **kwargs)

    @property
    def basis_id(self):
        return self.basis.basis_id

    @property
    def model_id(self):
        return self.basis.model_id

    def to_document(self):
        self.basis.model.assert_current()
        return json.loads(self._config)

    def to_report(self):
        report = self.basis.model.to_report()
        config = self.to_document()
        report.update(task="point", basis_id=self.basis_id, point_id=self.point_id,
                      background_id=self.background_id, configuration=config,
                      configuration_sha256=source_digest(config),
                      binding_check="schema_only", operator_coefficients_verified=False)
        return report

    @classmethod
    def from_report(cls, report, **kwargs):
        if not isinstance(report, dict) or not isinstance(report.get("configuration"), dict):
            raise ValueError("A point report must contain the input configuration.")
        point = cls(Model.from_report(report), report["configuration"], **kwargs)
        for k, v in (("basis_id", point.basis_id), ("point_id", point.point_id),
                     ("background_id", point.background_id), ("configuration_sha256", source_digest(report["configuration"]))):
            if k not in report or report[k] != v:
                raise ValueError(f"Missing or inconsistent {k}.")
        return point


def rename_fields(document, mapping):
    """Apply one simultaneous, injective relabelling including monomial and Dirac references."""
    table = Model.from_document(document).to_document()
    if not isinstance(mapping, dict):
        raise ValueError("A field mapping must be an object.")
    ids = {f["id"] for f in table["fields"]}
    origins = {f["origin_field"] for f in table["fields"] if "origin_field" in f}
    check_keys(mapping, ids | origins, "Field mapping")
    names = {a: _identifier(b, "Target field ID") for a, b in mapping.items()}
    for origin in origins:
        pair = [origin+"_L", origin+"_Rc"]
        if origin in ids and origin in names:
            raise ValueError("Ambiguous Dirac origin also used as a carrier ID.")
        if origin not in names and any(k in names for k in pair):
            first = names.get(pair[0], pair[0])
            if not first.endswith("_L"):
                raise ValueError("Dirac carriers must retain _L and _Rc suffixes.")
            names[origin] = first[:-2]
        if origin in names:
            for suffix in ("_L", "_Rc"):
                new_name = names[origin]+suffix
                if names.setdefault(origin+suffix, new_name) != new_name:
                    raise ValueError("Inconsistent Dirac pair mapping.")
    def rename(x):
        return names.get(x, x)
    if len({rename(i) for i in ids}) != len(ids):
        raise ValueError("Field mapping is not injective.")
    for f in table["fields"]:
        for k in ("id", "dirac_pair", "origin_field"):
            if k in f:
                f[k] = rename(f[k])
    for item in table.get("interactions", []):
        factors = item["factors"] if isinstance(item, dict) else item
        factors[:] = [("~" if x.startswith("~") else "") + rename(x.removeprefix("~")) for x in factors]
    return Model(table)
