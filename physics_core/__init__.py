# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Shared model identity, exact representations, invariant tensors and native backend."""

__version__ = "0.7.0"

from . import native
from .integer_minimum import minimum_degree
from .parameter_relations import parameter_relations as relation_record, validate_relation_id, attach_relations
from .cyclic import CyclicEmbedding, cyclic_order, restrict_cyclic, cyclic_subgroups
from .phase_equations import solve_phase_equations
from .basis import Basis, ParameterPoint, TensorIndex, rename_fields
from .lie import LieGroup, ResourceLimit
from .finite import FiniteGroup, Cyclotomic, finite_group_catalog
from .schema import _finite_group as finite_group, rational, validate_model, field_dimension
from .model import Model, normalize_model, read_model_document, source_digest
from .discrete_stabilizer import _smith_kernel as smith_kernel
from .interactions import enumerate_interactions, validate_monomial
from .tensors import invariant_tensors, encode_exact, decode_exact
from .generators import factor_representation

__all__ = ["minimum_degree", "relation_record", "validate_relation_id", "attach_relations",
           "cyclic_subgroups", "solve_phase_equations", "CyclicEmbedding", "cyclic_order", "restrict_cyclic", "Basis", "ParameterPoint", "TensorIndex", "rename_fields", "__version__", "Model", "normalize_model", "read_model_document", "source_digest",
           "validate_model", "field_dimension", "LieGroup", "FiniteGroup", "finite_group",
           "finite_group_catalog", "Cyclotomic", "ResourceLimit", "native", "rational",
           "smith_kernel", "enumerate_interactions", "validate_monomial", "invariant_tensors",
           "factor_representation", "encode_exact", "decode_exact"]

# Keep wildcard imports and non-symbolic tasks usable without SymPy.
_SYMBOLIC_EXPORTS = frozenset({"analyze_relations", "PolynomialIdeal", "rank_strata",
                               "basis_invariants", "unitary_intertwiner", "polynomial_expression"})


def __getattr__(name):
    if name == "quadratic_box":
        from .minimize import quadratic_box
        return quadratic_box
    if name == "minimize_box":
        from .minimize import minimize_box
        return minimize_box
    if name == "BackgroundAction":
        from .background import BackgroundAction
        return BackgroundAction
    if name == "background_spectrum":
        from .background import background_spectrum
        return background_spectrum
    if name == "minimize_orthant2":
        from .orthant2 import minimize_orthant2
        return minimize_orthant2
    if name in ("contract", "canonicalize_indices", "analyze_contraction"):
        from . import contractions
        return getattr(contractions, name)
    if name in ("real_points", "analyze_real_solve", "orthant_quadratic"):
        from . import real_algebra
        return getattr(real_algebra, name)
    if name in ("analyze_differential", "directional_derivative"):
        from . import differential
        return getattr(differential, name)
    if name not in _SYMBOLIC_EXPORTS:
        raise AttributeError(name)
    from . import algebra
    return getattr(algebra, name)


def __dir__():
    return sorted(set(globals()) | _SYMBOLIC_EXPORTS | {"analyze_differential", "directional_derivative"})
