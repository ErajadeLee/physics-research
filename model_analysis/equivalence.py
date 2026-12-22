# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Exact certificates for field-table isomorphisms and local-action comparisons."""
from collections import Counter, defaultdict
from copy import deepcopy
from itertools import permutations
from math import factorial, prod

from physics_core import ParameterPoint, ResourceLimit, finite_group, source_digest
from physics_core.schema import check_keys
from . import __version__
from .session import _resolve


def _group_signature(g):
    data = {k: v for k, v in g.items() if k not in ("id", "data_file")}
    if g["kind"] == "finite":
        # Two catalogues can reuse the same integer ID for different tables.
        data["record"] = finite_group(g["order"], g["catalog_id"], g.get("data_file")).record
    return source_digest(data)


def _field_signature(f, axes):
    return (tuple(f["lorentz"]), f["reality"], f["statistics"], f["canonical_dimension"],
            f["flavours"], tuple(tuple(v) if isinstance(v, list) else v
                                 for v in (f["representations"][k] for k in axes)))


def _validate_map(mapping, left, right, section):
    keys = {row["id"] for row in left}
    values = {row["id"] for row in right}
    if (not isinstance(mapping, dict) or set(mapping) != keys
            or any(not isinstance(x, str) for x in mapping.values())
            or len(keys) != len(values) or set(mapping.values()) != values):
        raise ValueError(f"{section} must bijectively map all left IDs onto the right IDs.")


def _permutation_product(blocks):
    """Lazy Cartesian product. Never materialize a factorial-sized pool."""
    values, stack = {}, []
    level = 0
    while level >= 0:
        if level == len(blocks):
            yield values.copy()
            level -= 1
            continue
        key, items = blocks[level]
        if level == len(stack):
            stack.append(permutations(items))
        try:
            values[key] = next(stack[level])
            level += 1
        except StopIteration:
            stack.pop()
            level -= 1


def _bijections(left, right, fixed):
    if fixed is not None:
        if all(left[key] == right[val] for key, val in fixed.items()):
            yield fixed
        return
    if Counter(left.values()) != Counter(right.values()):
        return
    sources, targets = defaultdict(list), defaultdict(list)
    for key in sorted(left):
        sources[left[key]].append(key)
    for key in sorted(right):
        targets[right[key]].append(key)
    # Try identifiers already in common first, independently of list order.
    blocks = []
    for signature, names in sources.items():
        shared = set(names).intersection(targets[signature])
        order = lambda x: (x not in shared, x)
        names.sort(key=order)
        blocks.append((signature, sorted(targets[signature], key=order)))
    for choices in _permutation_product(blocks):
        yield {a: b for sig, values in choices.items() for a, b in zip(sources[sig], values)}


def _point(data):
    check_keys(data, {"parameters", "matrices", "unspecified"}, "Fixed local coefficients")
    data = dict(data)
    if data.setdefault("unspecified", "error") not in ("zero", "error"):
        raise ValueError("An action comparison requires fixed coefficients. Use zero or error.")
    return data


class _Budget:
    def __init__(self, report):
        self.search = report["search"]
        self.limits = report["limits"]

    def charge(self, n):
        self.search["operations"] += n
        if self.search["operations"] > self.limits["max_operations"]:
            raise ResourceLimit("Equivalence comparison exceeded max_operations.")

    def candidate(self):
        if self.search["tested"] >= self.limits["max_mappings"]:
            raise ResourceLimit("Equivalence comparison exceeded max_mappings.")
        self.search["tested"] += 1


def _structural_maps(a, b, config, budget):
    if a["spacetime"] != b["spacetime"]:
        return
    axis_order = [g["id"] for g in a["groups"]]
    budget.charge(sum((len(m["fields"])+1)*(len(m["groups"])+1) for m in (a, b)))
    ag, bg = ({g["id"]: _group_signature(g) for g in m["groups"]} for m in (a, b))
    af = {f["id"]: _field_signature(f, axis_order) for f in a["fields"]}
    for groups in _bijections(ag, bg, config.get("group_map")):
        axes = [groups[k] for k in axis_order]
        budget.charge((len(b["fields"])+1)*(len(axes)+1))
        bf = {f["id"]: _field_signature(f, axes) for f in b["fields"]}
        feasible = False
        for fields in _bijections(af, bf, config.get("field_map")):
            feasible = True
            yield groups, fields
        if not feasible:
            budget.candidate()


def _action(compile_action, point, bounds, limits, budget, rotations=None):
    try:
        from .flavour_input import real_coordinates
        from .flavour_polynomial import PolynomialSpace
    except ImportError as exc:
        raise ImportError("Action comparison needs SymPy. Install model-analysis[flavour].") from exc
    basis = point.basis
    lag = compile_action(**bounds)
    if lag["status"] != "complete":
        raise ResourceLimit("Incomplete action compilation. Check representation and monomial budgets.")
    values, _ = real_coordinates(lag, point.to_document(), limits["max_entries"])
    if any(v.free_symbols for v in values.values()):
        raise ValueError("Every coefficient must have a specified exact value.")
    budget.charge(1)
    space = PolynomialSpace(lag, basis.order, max_operations=max(
        1, limits["max_operations"] - budget.search["operations"]))
    poly = space.combine(values)
    budget.charge(len(poly))
    norms = _norms(poly)
    transform = None
    if rotations is not None:
        budget.charge(sum(b["size"]**3 for b in basis.blocks))
        transform = basis.transform(rotations)
        poly = space.rotate(poly, transform.matrix)
    budget.charge(space.operations)
    return poly, transform, norms


def _norms(poly):
    """Squared norm of each degree in the symmetric/exterior tensor space.

    Repeated bosons require factorials because commuting permutations were
    already collected. Repeated identical Grassmann components vanish.
    """
    from sympy import simplify
    norms = defaultdict(int)
    for term, value in poly.items():
        weight = prod(factorial(n) for n in Counter(term).values())
        norms[len(term)] += weight * value * value.conjugate()
    return {degree: simplify(value) for degree, value in norms.items()}


def _compare_norms(left, right, report):
    from sympy import simplify
    report["degree_norms"] = []
    for degree in sorted(left.keys() | right.keys()):
        x, y = left.get(degree, 0), right.get(degree, 0)
        report["degree_norms"].append({"degree": degree, "left": str(x), "right": str(y)})
        if simplify(x-y).is_zero is False:
            return False
    return True


def _relabel(left, a, b, groups, fields, flavours, canonical, budget):
    """Rename species, permute tensor axes, and recanonicalize Grassmann order."""
    axes = {groups[g["id"]]: i+4 for i, g in enumerate(a["groups"])}
    positions = tuple(axes[g["id"]] for g in b["groups"])
    budget.charge(len(left)*(len(positions)+4))
    result = {}
    for term, coefficient in left.items():
        renamed = []
        for index in term:
            name = index[0].removeprefix("~")
            dest = ("~" if index[0].startswith("~") else "") + fields[name]
            flavour = flavours[name][index[1]] if name in flavours else index[1]
            renamed.append((dest, flavour, index[2], index[3], *(index[i] for i in positions)))
        key, sign = canonical(renamed)
        if not sign:
            raise ArithmeticError("A bijective component map lost a fermionic slot.")
        result[key] = sign * coefficient
    return result


def _residual(left, right, a, b, groups, fields, flavours, canonical, budget):
    from sympy import simplify
    budget.charge(len(right)*(len(b["groups"])+4))
    residual = right.copy()
    for key, value in _relabel(left, a, b, groups, fields, flavours, canonical, budget).items():
        residual[key] = residual.get(key, 0) - value
    undecided = False
    for key, coeff in residual.items():
        if coeff == 0:
            continue
        delta = simplify(coeff)
        if delta.is_zero is False:
            return {"components": [list(c) for c in key], "right_minus_left": str(delta)}
        if delta.is_zero is None:
            undecided = True
    if undecided:
        raise ResourceLimit("Could not certify an exact algebraic zero.")
    return None


def compare_models(left, right, configuration=None, *, max_mappings=256,
                   max_operations=2_000_000, max_flavour_generators=64,
                   max_weights=20000, max_monomials=20000, max_components=4096,
                   max_entries=2_000_000, max_rep_dimension=128, max_gauge_generators=128):
    """Check table isomorphism or two fixed local actions in declared conventions.

    A witness maps left identifiers to right identifiers. Applied first, a
    supplied rotation expresses the old left fields in a new left basis.
    Equal norms alone never certify equivalence.
    """
    config = {} if configuration is None else configuration
    check_keys(config, {"group_map", "field_map", "left", "right", "rotations"},
               "Equivalence configuration")
    config = dict(config)
    fixed = "left" in config or "right" in config
    if fixed and not ("left" in config and "right" in config):
        raise ValueError("Supply both left and right parameter points.")
    if "rotations" in config and (not fixed or not isinstance(config["rotations"], dict)):
        raise ValueError("rotations requires a block mapping and two fixed parameter points.")
    bounds = dict(max_weights=max_weights, max_monomials=max_monomials,
                  max_components=max_components, max_entries=max_entries,
                  max_rep_dimension=max_rep_dimension, max_gauge_generators=max_gauge_generators)
    limits = dict(bounds, max_mappings=max_mappings, max_operations=max_operations,
                  max_flavour_generators=max_flavour_generators)
    if any(type(v) is not int or v <= 0 for v in limits.values()):
        raise ValueError("Equivalence budgets must be positive integers.")
    src, compile_left = _resolve(left)
    dst, compile_right = _resolve(right)
    for key, model in (("left", src), ("right", dst)):
        point = config.get(key)
        if isinstance(point, ParameterPoint):
            if point.model_id != model.model_id:
                raise ValueError(f"Wrong model for the {key} parameter point.")
            config[key] = point.to_document()
            config[key].setdefault("unspecified", "independent")
    config = deepcopy(config)
    a, b = src.to_document(), dst.to_document()
    for key, section in (("field_map", "fields"), ("group_map", "groups")):
        if key in config:
            _validate_map(config[key], a[section], b[section], key)
    restricted = "field_map" in config or "group_map" in config
    report = {"version": __version__, "task": "equivalence", "status": "partial",
              "mode": "action" if fixed else "structure", "verdict": "undetermined",
              "model_id": src.model_id, "right_model_id": dst.model_id,
              "source_model_sha256": src.source_model_sha256,
              "right_source_model_sha256": dst.source_model_sha256,
              "structured_input": a, "right_structured_input": b,
              "configuration": config, "configuration_sha256": source_digest(config),
              "limits": limits, "diagnostics": [], "witness": None,
              "search": {"tested": 0, "operations": 0, "exhausted": False},
              "scope": {
                  "structure": "Factor and field renaming and reordering. Preserve declared group data, "
                               "roles, weight and charge conventions, chirality, reality and flavour counts "
                               "per field. Compare expanded Dirac carriers. Ignore provenance, names, "
                               "metadata and interaction probes.",
                  "action": "All compiled renormalizable local matter terms at fixed coefficients. "
                            "Canonical flavour kinetics, matching gauge parameters and vacuum energy assumed. "
                            "No quantum, background, group-automorphism or CP equivalence.",
                  "basis": "Old left fields = U times the new left fields, followed by left-to-right "
                           "renaming and tensor-axis permutation. Automatic within-field flavour permutations "
                           "only when neither field_map nor rotations is supplied."}}
    budget = _Budget(report)
    prepared = False
    try:
        if fixed:
            point_a = ParameterPoint(src, _point(config["left"]), max_generators=max_flavour_generators)
            point_b = ParameterPoint(dst, _point(config["right"]), max_generators=max_flavour_generators)
            report.update(point_id=point_a.point_id, right_point_id=point_b.point_id,
                          basis_id=point_a.basis_id, right_basis_id=point_b.basis_id)
        for groups, fields in _structural_maps(a, b, config, budget):
            witness = {"group_map": groups, "field_map": fields}
            if not fixed:
                budget.candidate()
                report.update(status="complete", verdict="equivalent", witness=witness,
                              reason="field_table_isomorphism")
                return report
            if not prepared:
                from physics_core.operator_basis import OperatorBasis
                p, transform, left_norms = _action(compile_left, point_a, bounds, limits, budget,
                                                   config.get("rotations"))
                q, _, right_norms = _action(compile_right, point_b, bounds, limits, budget)
                if transform is not None:
                    report["transform_id"] = transform.transform_id
                if not _compare_norms(left_norms, right_norms, report):
                    report.update(status="complete", verdict="inequivalent",
                                  reason="different_invariant_degree_norm")
                    return report
                permute = "rotations" not in config and "field_map" not in config
                blocks = [(f["id"], range(f["flavours"])) for f in a["fields"]
                          if permute and f["flavours"] > 1]
                canonical = OperatorBasis(b)._canonical
                prepared = True
            for permutation in _permutation_product(blocks):
                budget.candidate()
                residue = _residual(p, q, a, b, groups, fields, permutation, canonical, budget)
                candidate = dict(witness, rotations=config.get("rotations", {}),
                                 flavour_map={k: list(v) for k, v in permutation.items()})
                if residue is None:
                    report.update(status="complete", verdict="equivalent",
                                  reason="all_component_residuals_zero",
                                  witness=dict(candidate, matched_monomials=len(q)))
                    return report
                if "first_rejection" not in report:
                    report["first_rejection"] = dict(candidate, **residue)
        report["search"]["exhausted"] = True
        report["status"] = "complete"
        if prepared:
            report["reason"] = "no_certificate_in_tested_bases"
            report["diagnostics"].append("The finite search did not test all continuous flavour rotations.")
        elif restricted:
            report["reason"] = "specified_map_incompatible"
            report["diagnostics"].append("The supplied map failed. Other mappings may exist.")
        else:
            report.update(verdict="inequivalent", reason="no_field_table_isomorphism")
    except ResourceLimit as exc:
        report["diagnostics"].append(str(exc))
        report["reason"] = "incomplete_comparison"
    return report
