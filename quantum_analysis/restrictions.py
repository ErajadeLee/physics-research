# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Weyl-fermion anomaly restrictions, twisted spin structures and matching.

Only consume field tables and subgroup embeddings. These checks cannot infer a
broken vacuum, a heavy-light split, Wess-Zumino terms or topological sectors.
"""
from copy import deepcopy
from fractions import Fraction
from math import prod

from physics_core import Model, CyclicEmbedding, restrict_cyclic, source_digest
from physics_core.cyclic import cyclic_subgroups

from . import __version__
from .anomalies import _fermions
from .discrete import _check, _field_row, _ordinary


def _inputs(document):
    model = Model.from_document(document)
    table = model.to_document()
    return model, table, {g["id"]: g for g in table["groups"]}


def _cyclic(groups, key):
    if not isinstance(key, str) or key not in groups or groups[key]["kind"] != "cyclic":
        raise ValueError("Use the ID of a declared cyclic factor, not a finite-group irrep index.")
    n = groups[key]["order"]
    if n < 2:
        raise ValueError("Choose a nontrivial cyclic factor.")
    return n


def _base(model, task, structure):
    return {"version": __version__, "task": task, "model_id": model.model_id,
            "source_model_sha256": model.source_model_sha256, "status": "partial", "complete": False,
            "diagnostics": [], "scope": {
                "dimension": 4, "structure": structure,
                "matter": "Weyl-fermion contributions only. Left minus right with all spectator dimensions.",
                "not_tested": ["vacuum and classical action", "additional anomaly-cancelling sectors",
                               "non-liftable bundles of continuous quotient groups",
                               "general mixed bordism classification"]},
            "references": [{"url": "https://arxiv.org/abs/1808.02881",
                            "equations": ["2.31", "2.32", "2.49", "2.50"]}]}


def _finalize(result, failed):
    result["diagnostics"] = list(dict.fromkeys(result["diagnostics"]))
    result["complete"] = not result["diagnostics"]
    result["status"] = "failed" if failed else "passed" if result["complete"] else "partial"
    return result


def _validate_parity(table, factor, order):
    if order % 2:
        raise ValueError("Spin x_{Z2} Z_(2m) requires an even cyclic order.")
    for f in table["fields"]:
        if f["representations"][factor] % 2 != int(f["statistics"] == "fermion"):
            raise ValueError(f"Field {f['id']} violates spin-charge parity. Fermion charges must be odd "
                             "and boson charges even.")


def _twisted(fields, factor, order, diagnostics):
    """Hsieh (2.49). The two phases can be related, even at order four."""
    m = order // 2
    for f in fields:
        if f["sign"] is None:
            diagnostics.append(f"Field {f['id']} has unsupported non-Weyl Lorentz spin.")
    return [
        _check(fields, "SpinZn_eta1", [factor], 48*m, "d ((2m^2+m+1) s^3 - (m+3) s)",
               lambda f: f["copies"]*((2*m*m+m+1)*f["s"]**3 - (m+3)*f["s"])),
        _check(fields, "SpinZn_eta2", [factor], 2*m, "d (m s^3 + s)",
               lambda f: f["copies"]*(m*f["s"]**3 + f["s"])),
    ]


def analyze_twisted(model, factor):
    """Test the two pure Spin x_{Z2} Z_(2m) Weyl invariants.

    The choice of spin structure is explicit and never inferred from an even
    order alone. All other internal symmetry backgrounds are trivial here.
    """
    snapshot, table, groups = _inputs(model)
    n = _cyclic(groups, factor)
    _validate_parity(table, factor, n)
    report = _base(snapshot, "twisted", "Spin x_{Z2} Z_(2m)")
    fields = _fermions(table, {})
    for f in fields:
        f["s"] = f["reps"][factor] % n
    checks = _twisted(fields, factor, n, report["diagnostics"])
    report.update(factor=factor, order=n, m=n//2, role=groups[factor]["role"],
                  spin_charge_verified=True, checks=checks, fermions=[_field_row(f) for f in fields])
    report["scope"].update(spin_charge_identification=True,
                           spectator_backgrounds="trivial",
                           spectators=[k for k in groups if k != factor],
                           pure="Both phases must vanish. They are not necessarily independent.")
    report["scope"]["not_tested"].append("mixed anomalies with any spectator")
    return _finalize(report, any(c["status"] == "failed" for c in checks))


def _mixed_ref(report):
    report["references"].extend([
        {"url": "https://arxiv.org/abs/1808.00009", "equations": ["4.2", "4.5", "4.19"]},
        {"url": "https://arxiv.org/abs/2207.10700", "topic": "anomaly pullback to subgroups"},
    ])


def analyze_joint(model, factors, *, max_elements=4096, max_checks=20_000):
    """Screen every cyclic subgroup of a product under an ordinary spin structure.

    Completeness refers to this finite list of restrictions, not to all
    anomalies on arbitrary bundles of the full product.
    """
    if any(type(v) is not int or v <= 0 for v in (max_elements, max_checks)):
        raise ValueError("max_elements and max_checks must be positive integers.")
    snapshot, table, groups = _inputs(model)
    if not isinstance(factors, (tuple, list)) or len(factors) < 2:
        raise ValueError("Specify at least two cyclic factors.")
    orders = tuple(_cyclic(groups, k) for k in factors)
    if len(set(factors)) != len(factors):
        raise ValueError("Repeated cyclic factor.")
    report = _base(snapshot, "joint", "Spin x product(Z_n)")
    _mixed_ref(report)
    report.update(factors=list(factors), orders=list(orders), roles=[groups[k]["role"] for k in factors],
                  group_order=prod(orders), subgroups=[], subgroups_tested=0, failed_subgroups=0,
                  enumeration_complete=False, checks_used=0,
                  limits={"max_elements": max_elements, "max_checks": max_checks})
    scope = report["scope"]
    scope.update(full_classification=False, u1_charge_units={}, lie_forms={},
                 coverage="All nontrivial cyclic subgroups of the selected product, one generator each. "
                          "Mixed checks use unit instantons and product magnetic fluxes only.")
    scope["not_tested"].extend(["noncyclic bundles", "twisted spin structures"])
    if report["group_order"] > max_elements:
        report["diagnostics"].append("Product group order exceeds max_elements. No restriction evaluated.")
        return report
    fields = _fermions(table, {})
    # Bound field-channel products, not just the number of subgroups.
    counts = {kind: sum(g["role"] == "gauge" and g["kind"] == kind for g in groups.values())
              for kind in ("lie", "u1")}
    u = counts["u1"]
    cost = max(1, len(fields))*(2 + counts["lie"] + u + u*(u+1)//2)
    for gen, d in cyclic_subgroups(orders, max_elements=max_elements):
        if report["checks_used"] + cost > max_checks:
            report["diagnostics"].append("Stopped before the next whole restriction due to max_checks.")
            break
        generator = dict(zip(factors, gen))
        spectrum = [dict(f, s=restrict_cyclic(orders, gen, [f["reps"][k] for k in factors]))
                    for f in fields]
        checks, notes = [], []
        _ordinary(groups, generator, spectrum, "subgroup", d, scope, notes, checks)
        failed = any(c["status"] == "failed" for c in checks)
        report["diagnostics"].extend(notes)
        report["subgroups"].append({
            "generator": generator, "order": d, "diagonal": sum(bool(x) for x in gen) > 1,
            "status": "failed" if failed else "partial" if notes else "passed",
            "charges": {f["id"]: f["s"] for f in spectrum}, "checks": checks})
        report["subgroups_tested"] += 1
        report["failed_subgroups"] += int(failed)
        report["checks_used"] += cost
    else:
        report["enumeration_complete"] = True
    return _finalize(report, report["failed_subgroups"] > 0)


def _gauge_ids(groups):
    return {k for k, g in groups.items() if g["role"] == "gauge" and g["kind"] in ("lie", "u1")}


def _same_bundle(a, b):
    if a["kind"] != b["kind"]:
        return False
    if a["kind"] == "u1":
        return Fraction(a["charge_unit"]) == Fraction(b["charge_unit"])
    return (a["family"] == b["family"] and a["rank"] == b["rank"] and
            a.get("global_form", "simply_connected") == b.get("global_form", "simply_connected") and
            a.get("center_quotient_order", 1) == b.get("center_quotient_order", 1))


def _gauge_map(uv_groups, ir_groups, config, notes):
    uv, ir = _gauge_ids(uv_groups), _gauge_ids(ir_groups)
    if "gauge_map" in config:
        mapping = config["gauge_map"]
        if (not isinstance(mapping, dict) or set(mapping) != uv or len(uv) != len(ir)
                or any(not isinstance(x, str) for x in mapping.values()) or set(mapping.values()) != ir):
            raise ValueError("gauge_map must map all continuous gauge factors bijectively.")
    else:
        mapping = {k: k for k in uv & ir}
        if uv != ir:
            notes.append("Continuous gauge IDs differ. Only their common factors were compared.")
    result = {}
    for key, target in sorted(mapping.items()):
        if _same_bundle(uv_groups[key], ir_groups[target]):
            result[key] = target
        else:
            notes.append(f"Incompatible gauge declarations or charge lattices for {key} and {target}.")
    return result


def _restricted(table, groups, charge, n, structure, label):
    fields = _fermions(table, {})
    for f in fields:
        f["s"] = charge(f["reps"])
    scope = {"u1_charge_units": {}, "lie_forms": {}}
    checks, notes = [], []
    if structure == "twisted":
        checks = _twisted(fields, label, n, notes)
    else:
        spectator = {k for k, g in groups.items() if g["kind"] in ("cyclic", "finite")}
        _ordinary(groups, spectator, fields, label, n, scope, notes, checks)
    return {"checks": checks, "diagnostics": notes,
            "fermions": [_field_row(f) for f in fields], "scope": scope}


def _compare(report, mapping):
    """Compare phases in R/Z. Raw numerators need not agree."""
    def key(c, names):
        return c["kind"], tuple(sorted(names[i] for i in c["factors"][:-1]))

    ir = {(c["kind"], tuple(sorted(c["factors"][:-1]))): c for c in report["ir"]["checks"]}
    for u in report["uv_restricted"]["checks"]:
        if any(k not in mapping for k in u["factors"][:-1]):
            continue
        kind, continuous = key(u, mapping)
        v = ir[kind, continuous]
        a, b = u["phase_turns"], v["phase_turns"]
        difference = None if a is None or b is None else str((Fraction(a)-Fraction(b)) % 1)
        report["checks"].append({
            "kind": kind, "factors": [*continuous, report["embedding"]["ir_factor"]],
            "uv_phase_turns": a, "ir_phase_turns": b, "difference_turns": difference,
            "status": "partial" if difference is None else "matched" if difference == "0" else "mismatched"})
    report["complete"] = not report["diagnostics"]
    report["status"] = ("mismatched" if any(c["status"] == "mismatched" for c in report["checks"])
                        else "matched" if report["complete"] else "partial")


def match_discrete(uv, ir, embedding, *, structure=None, gauge_map=None):
    """Match the anomaly of an explicitly embedded residual cyclic subgroup.

    A matched nonzero phase is a valid equality of the two supplied fermion
    contributions. No dynamical breaking or decoupling assertion follows.
    """
    a, ta, ga = _inputs(uv)
    b, tb, gb = _inputs(ir)
    options = {}
    if isinstance(embedding, dict):
        embedding = deepcopy(embedding)
        for k in ("structure", "gauge_map"):
            if k in embedding:
                options[k] = embedding.pop(k)
    for name, value in (("structure", structure), ("gauge_map", gauge_map)):
        if value is not None:
            if name in options:
                raise ValueError(f"Duplicate matching option {name}.")
            options[name] = deepcopy(value)
    image = CyclicEmbedding.from_document(a, b, embedding)
    key, generator, n = image.ir_factor, image.uv_generator, image.order
    mode = options.get("structure", "spin")
    if mode not in ("spin", "twisted"):
        raise ValueError("structure must be spin or twisted.")
    if mode == "twisted":
        if len(generator) != 1 or "gauge_map" in options:
            raise ValueError("Twisted matching compares one cyclic factor on each side with spectator backgrounds off.")
        uv_key, x = next(iter(generator.items()))
        base = ga[uv_key]["order"]
        _validate_parity(ta, uv_key, base)
        _validate_parity(tb, key, n)
        if (x*(n//2)) % base != base//2:
            raise ValueError("The embedding does not preserve fermion parity.")
    report = _base(a, "match", "Spin x Z_n" if mode == "spin" else "Spin x_{Z2} Z_(2m)")
    _mixed_ref(report)
    report.update(uv_model_id=a.model_id, ir_model_id=b.model_id, ir_source_model_sha256=b.source_model_sha256,
                  ir_structured_input=tb, embedding=image.to_report(), embedding_id=image.embedding_id,
                  configuration=options, configuration_sha256=source_digest(options), order=n, checks=[])
    report["scope"].update(
        comparison="UV restriction minus IR in R/Z for the specified generator. Nonzero anomalies can match.",
        uv_roles={k: ga[k]["role"] for k in generator}, ir_role=gb[key]["role"],
        uv_generator_order=n, spin_charge_identification=mode == "twisted",
        other_discrete_backgrounds="trivial",
        continuous=("matched continuous gauge factors on product backgrounds" if mode == "spin"
                    else "all spectators have trivial backgrounds"))
    report["scope"]["not_tested"].extend(["IR spectrum derivation", "Wess-Zumino and topological terms",
                                         "cancellation of a matched nonzero gauge anomaly"])
    notes = report["diagnostics"]
    mapping = _gauge_map(ga, gb, options, notes) if mode == "spin" else {}
    report["gauge_map"] = mapping
    report["uv_restricted"] = _restricted(ta, ga, image.charge, n, mode, key)
    report["ir"] = _restricted(tb, gb, lambda reps: reps[key], n, mode, key)
    for side in ("uv_restricted", "ir"):
        notes.extend(side+": "+note for note in report[side]["diagnostics"])
    _compare(report, mapping)
    return report
