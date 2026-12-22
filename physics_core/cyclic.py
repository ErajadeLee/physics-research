# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Exact embeddings of a single cyclic factor into a product of cyclic groups.

This module only handles the group map. Roles, conditions on states, selected
backgrounds and the physical interpretation are the caller's responsibility.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from math import gcd, lcm

from .model import Model, source_digest
from .schema import cyclic_charge


def cyclic_order(orders, elements):
    """Order of an element of a direct product, in additive coordinates."""
    orders, elements = tuple(orders), tuple(elements)
    if len(orders) != len(elements) or any(type(n) is not int or n <= 0 for n in orders):
        raise ValueError("Expected one positive cyclic order for each generator coordinate.")
    if any(type(k) is not int for k in elements):
        raise ValueError("Cyclic generator coordinates must be integers.")
    return lcm(*(n // gcd(n, k) for n, k in zip(orders, elements)))


def restrict_cyclic(orders, elements, charges):
    """Return the integer charge seen by the selected generator of order h.

    With UV generator components k_i, q_H/h = sum_i q_i k_i/n_i mod 1.
    """
    orders, elements, charges = tuple(orders), tuple(elements), tuple(charges)
    order = cyclic_order(orders, elements)
    if len(charges) != len(orders) or any(type(q) is not int for q in charges):
        raise ValueError("Expected an integer charge for each cyclic factor.")
    return sum(q * ((order*k)//n) for n, k, q in zip(orders, elements, charges)) % order


@dataclass(frozen=True, slots=True, init=False)
class CyclicEmbedding:
    """An injective cyclic generator map tied to two normalized model IDs."""
    uv_model_id: str
    ir_model_id: str
    ir_factor: str
    order: int
    embedding_id: str
    _components: tuple = field(repr=False)

    def __init__(self, uv, ir, embedding):
        left, right = Model.from_document(uv), Model.from_document(ir)
        if not isinstance(embedding, dict):
            raise ValueError("Expected a cyclic embedding record.")
        keys = {"ir_factor", "uv_generator"}
        meta = {"schema", "uv_model_id", "ir_model_id", "order", "embedding_id"}
        if set(embedding) not in (keys, keys | meta):
            raise ValueError("Expected uv_generator and ir_factor, or a complete model-bound embedding record.")
        factor = embedding["ir_factor"]
        target = {g["id"]: g["order"] for g in right.to_document()["groups"] if g["kind"] == "cyclic"}
        if not isinstance(factor, str) or factor not in target or target[factor] < 2:
            raise ValueError("ir_factor must name a nontrivial cyclic IR factor.")
        generator = embedding["uv_generator"]
        groups = {g["id"]: g["order"] for g in left.to_document()["groups"] if g["kind"] == "cyclic"}
        if not isinstance(generator, dict) or not generator or not generator.keys() <= groups.keys():
            raise ValueError("uv_generator must map known cyclic UV factors to generator coordinates.")
        if any(type(k) is not int or not 0 <= k < groups[key] for key, k in generator.items()):
            raise ValueError("Use integer uv_generator coordinates in [0, order).")
        components = tuple((key, n, generator[key]) for key, n in groups.items() if generator.get(key, 0))
        h = cyclic_order([n for _, n, _ in components], [k for _, _, k in components])
        if h != target[factor]:
            raise ValueError(f"The UV image has order {h}, but {factor} has order {target[factor]}.")
        object.__setattr__(self, "uv_model_id", left.model_id)
        object.__setattr__(self, "ir_model_id", right.model_id)
        object.__setattr__(self, "ir_factor", factor)
        object.__setattr__(self, "order", h)
        object.__setattr__(self, "_components", components)
        object.__setattr__(self, "embedding_id", source_digest(self._record()))
        if "schema" in embedding and (type(embedding["order"]) is not int or embedding != self.to_report()):
            raise ValueError("Inconsistent embedding_id, model IDs or cyclic generator map.")

    @classmethod
    def from_document(cls, uv, ir, embedding):
        if isinstance(embedding, cls):
            if (Model.from_document(uv).model_id != embedding.uv_model_id
                    or Model.from_document(ir).model_id != embedding.ir_model_id):
                raise ValueError("Cyclic embedding is bound to different model IDs.")
            return embedding
        return cls(uv, ir, embedding)

    @property
    def uv_generator(self):
        return {name: k for name, _, k in self._components}

    def charge(self, reps):
        if not isinstance(reps, dict) or not self.uv_generator.keys() <= reps.keys():
            raise ValueError("Expected a character for every participating cyclic factor.")
        return restrict_cyclic([n for _, n, _ in self._components],
                               [k for _, _, k in self._components],
                               [cyclic_charge(reps[key], n) for key, n, _ in self._components])

    def to_document(self):
        return dict(uv_generator=self.uv_generator, ir_factor=self.ir_factor)

    def _record(self):
        return dict(schema="physics_core.cyclic_embedding.v1", uv_model_id=self.uv_model_id,
                    ir_model_id=self.ir_model_id, order=self.order, **self.to_document())

    def to_report(self):
        return dict(self._record(), embedding_id=self.embedding_id)


def cyclic_subgroups(orders, *, max_elements=4096):
    """Produce one generator per nontrivial cyclic subgroup, without aliases."""
    from itertools import product
    from math import prod
    from .lie import ResourceLimit

    orders = tuple(orders)
    if any(type(n) is not int or n < 1 for n in orders):
        raise ValueError("Cyclic group orders must be positive integers.")
    if type(max_elements) is not int or max_elements <= 0:
        raise ValueError("max_elements must be a positive integer.")
    if prod(orders) > max_elements:
        raise ResourceLimit("Product group order exceeds max_elements.")
    seen = set()
    for g in product(*(range(n) for n in orders)):
        if not any(g) or g in seen:
            continue
        d = cyclic_order(orders, g)
        # The units modulo d exhaust all generators of this subgroup.
        for u in range(1, d):
            if gcd(u, d) == 1:
                seen.add(tuple((x*u) % n for x, n in zip(g, orders)))
        yield g, d
