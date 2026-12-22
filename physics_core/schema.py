# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Normalize group factors and covariant fields for Model Analysis."""

from __future__ import annotations

from fractions import Fraction
from functools import lru_cache
import re

from .finite import FiniteGroup, _reference_key


MODEL_METADATA = frozenset({"name", "description", "sources", "conventions", "metadata"})
FIELD_KEYS = frozenset({
    "id", "spin", "chirality", "lorentz", "statistics", "reality", "flavours",
    "flavors", "representations", "reps", "canonical_dimension", "kind",
    "dirac_pair", "origin_field", "metadata",
})


def check_keys(value, allowed, label):
    if not isinstance(value, dict):
        raise ValueError(f"{label} must be an object.")
    extra = value.keys() - allowed
    if extra:
        names = ", ".join(sorted(map(repr, extra)))
        raise ValueError(f"{label} contains unsupported input fields: {names}.")


def aliased(value, key, alias, label, default=None):
    if key in value and alias in value and value[key] != value[alias]:
        raise ValueError(f"{label} gives conflicting values for {key!r} and {alias!r}.")
    return value.get(key, value.get(alias, default))


def check_metadata(document):
    for name in ("name", "description"):
        if name in document and not isinstance(document[name], str):
            raise ValueError(f"Model {name} must be a string.")
    for name in ("sources", "conventions"):
        if name in document and (not isinstance(document[name], list)
                                 or any(not isinstance(item, str) for item in document[name])):
            raise ValueError(f"Model {name} must be a list of strings.")
    if "metadata" in document and not isinstance(document["metadata"], dict):
        raise ValueError("Model metadata must be an object.")


@lru_cache(maxsize=512)
def _reference_group(order, catalog_id, catalog_key):
    return FiniteGroup(order, catalog_id)


def _finite_group(order, catalog_id, data_file=None):
    if data_file is not None:
        return FiniteGroup(order, catalog_id, data_path=data_file)
    return _reference_group(order, catalog_id, _reference_key())


def rational(value, label="value"):
    if isinstance(value, bool) or isinstance(value, float):
        raise ValueError(f"{label} must be an exact integer or rational string.")
    try:
        return Fraction(value)
    except (TypeError, ValueError, ZeroDivisionError) as error:
        raise ValueError(f"{label} must be an exact integer or rational string.") from error


def cyclic_charge(value, order):
    """Return a Z_n charge from an integer or an exact phase in turns."""
    if type(order) is not int or order < 1:
        raise ValueError("A cyclic group requires a positive integer order.")
    if isinstance(value, dict):
        if set(value) == {"phase_turns"}:
            charge = order * rational(value["phase_turns"], "phase_turns")
            if charge.denominator != 1:
                raise ValueError(f"The supplied phase does not satisfy z^{order}=1.")
            return charge.numerator % order
        if set(value) == {"charge"}:
            value = value["charge"]
        else:
            raise ValueError("A cyclic representation accepts charge or phase_turns.")
    if type(value) is not int:
        raise ValueError("Use an integer cyclic charge or {'phase_turns': exact rational}.")
    return value % order


def _identifier(value, label):
    if not isinstance(value, str) or not re.fullmatch(r"[A-Za-z_][A-Za-z_0-9]*", value):
        raise ValueError(f"{label} needs a letter/underscore identifier.")
    return value


def _lie_labels(value, group):
    if isinstance(value, dict):
        if set(value) != {"dynkin"}:
            raise ValueError("A Lie representation accepts {'dynkin': [...]} or a label list.")
        value = value["dynkin"]
    if not isinstance(value, (list, tuple)) or len(value) != group["rank"]:
        raise ValueError(f"Factor {group['id']} requires {group['rank']} Dynkin labels.")
    if any(type(label) is not int or label < 0 for label in value):
        raise ValueError("Dynkin labels must be nonnegative integers.")
    return list(value)


def _groups(document):
    from .lie import LieGroup

    raw = document.get("groups")
    if isinstance(raw, dict):
        entries = []
        for key, value in raw.items():
            if not isinstance(value, dict):
                raise ValueError(f"Symmetry factor {key!r} must be an object.")
            if "id" in value and value["id"] != key:
                raise ValueError(f"Symmetry factor {key!r} has a conflicting id.")
            entries.append(dict(value, id=key))
        raw = entries
    if not isinstance(raw, list):
        raise ValueError("A model needs a groups list or a factor-ID mapping.")
    normalized = []
    identifiers = set()
    for entry in raw:
        if not isinstance(entry, dict):
            raise ValueError("Each symmetry factor must be an object.")
        group = dict(entry)
        group["id"] = _identifier(group.get("id"), "Group ID")
        if group["id"] in identifiers:
            raise ValueError(f"Duplicate symmetry factor {group['id']}.")
        identifiers.add(group["id"])
        kind = aliased(group, "kind", "type", f"Symmetry factor {group['id']}")
        if not isinstance(kind, str) or kind not in {"lie", "u1", "cyclic", "finite"}:
            raise ValueError("Factor kind must be lie, u1, cyclic, or finite.")
        properties = {
            "lie": {"family", "rank", "global_form", "center_quotient_order"},
            "u1": {"charge_unit"},
            "cyclic": {"order"},
            "finite": {"order", "catalog_id", "smallgroup_id", "data_file"},
        }
        check_keys(group, {"id", "kind", "type", "role"} | properties[kind],
                   f"Symmetry factor {group['id']}")
        group["kind"] = kind
        group.pop("type", None)
        group["role"] = group.get("role", "global" if kind in {"cyclic", "finite"} else "gauge")
        if group["role"] not in ("gauge", "global"):
            raise ValueError("A factor role must be gauge or global.")
        if kind == "lie":
            family, rank = group.get("family"), group.get("rank")
            group["family"] = LieGroup(family, rank).family
            family = group["family"]
            forms = {"simply_connected": "simply_connected"}
            if family == "A":
                forms.update({"SU": f"SU({rank+1})", f"SU({rank+1})": f"SU({rank+1})"})
                if rank == 1:
                    forms.update({"SO": "SO(3)", "SO(3)": "SO(3)"})
            elif family in {"B", "D"}:
                size = 2 * rank + int(family == "B")
                forms.update({"Spin": f"Spin({size})", f"Spin({size})": f"Spin({size})",
                              "SO": f"SO({size})", f"SO({size})": f"SO({size})"})
            elif family == "C":
                forms.update({"Sp": f"Sp({2*rank})", f"Sp({2*rank})": f"Sp({2*rank})"})
            if "global_form" in group:
                form = group["global_form"]
                if not isinstance(form, str) or form not in forms:
                    raise ValueError(f"Unsupported global_form for {family}{rank}; supported forms: {sorted(forms)}.")
                group["global_form"] = forms[form]
            if "center_quotient_order" in group:
                quotient = group["center_quotient_order"]
                if family != "A" or type(quotient) is not int or quotient < 1 or (rank + 1) % quotient:
                    raise ValueError("center_quotient_order must divide the SU(N) center order.")
        elif kind in {"cyclic", "finite"}:
            order = group.get("order")
            if type(order) is not int or order < 1:
                raise ValueError("Finite factor order must be a positive integer.")
            if kind == "finite":
                identifier = aliased(group, "catalog_id", "smallgroup_id", f"Symmetry factor {group['id']}")
                group["catalog_id"] = identifier
                group.pop("smallgroup_id", None)
                data_file = group.get("data_file")
                if "data_file" in group and (not isinstance(data_file, str) or not data_file.strip()):
                    raise ValueError("Finite-group data_file must be a nonempty path string.")
                _finite_group(order, identifier, data_file)
        elif "charge_unit" in group:
            lattice_unit = rational(group["charge_unit"], "U(1) charge_unit")
            if lattice_unit <= 0:
                raise ValueError("A U(1) charge unit must be positive.")
            group["charge_unit"] = str(lattice_unit)
        normalized.append(group)
    return normalized


def _lorentz(field):
    value = field.get("lorentz")
    spin = field.get("spin")
    aliases = {
        "scalar": (Fraction(0), Fraction(0)),
        "weyl": (Fraction(1, 2), Fraction(0)),
        "left_weyl": (Fraction(1, 2), Fraction(0)),
        "right_weyl": (Fraction(0), Fraction(1, 2)),
        "vector": (Fraction(1, 2), Fraction(1, 2)),
    }
    if "spin" in field and (not isinstance(spin, str) or spin not in aliases):
        raise ValueError("Field spin must be scalar, weyl, left_weyl, right_weyl or vector. Use explicit Lorentz labels for other spins.")
    expected = aliases.get(spin)
    if "chirality" in field:
        chirality = field["chirality"]
        if chirality not in ("left", "right"):
            raise ValueError("Weyl chirality must be left or right.")
        chirality_labels = aliases[f"{chirality}_weyl"]
        if spin not in (None, "weyl") and expected != chirality_labels:
            raise ValueError("Field spin conflicts with its Weyl chirality.")
        expected = chirality_labels
    if value is None:
        value = expected
    if isinstance(value, dict):
        if set(value) != {"twice_spins"}:
            raise ValueError("Four-dimensional Lorentz labels accept twice_spins.")
        doubled = value["twice_spins"]
        if not isinstance(doubled, (list, tuple)) or len(doubled) != 2 or any(type(x) is not int or x < 0 for x in doubled):
            raise ValueError("Lorentz twice_spins must contain two nonnegative integers.")
        value = tuple(Fraction(x, 2) for x in doubled)
    if not isinstance(value, (list, tuple)) or len(value) != 2:
        raise ValueError("Four-dimensional fields need Lorentz labels [j_left, j_right].")
    labels = tuple(rational(x, "Lorentz spin") for x in value)
    if any(x < 0 or (2*x).denominator != 1 for x in labels):
        raise ValueError("Lorentz spins must be nonnegative integer or half-integer values.")
    generic_weyl = spin == "weyl" and "chirality" not in field
    if generic_weyl and labels not in (aliases["left_weyl"], aliases["right_weyl"]):
        raise ValueError("Explicit Lorentz labels of a Weyl field must select one Weyl chirality.")
    if not generic_weyl and expected is not None and labels != expected:
        raise ValueError("Explicit Lorentz labels conflict with the field spin or Weyl chirality.")
    return labels


def _representation(value, group):
    kind = group["kind"]
    if kind == "lie":
        labels = _lie_labels(value, group)
        if group.get("global_form") == "SO(3)" and group["family"] == "A" and group["rank"] == 1 and labels[0] % 2:
            raise ValueError("An odd SU(2) Dynkin label does not descend to SO(3).")
        form = group.get("global_form")
        if form in {"SO", f"SO({2*group['rank']+1})"} and group["family"] == "B" and labels[-1] % 2:
            raise ValueError("This spinor representation does not descend to SO(2n+1).")
        if form in {"SO", f"SO({2*group['rank']})"} and group["family"] == "D" and (labels[-1] + labels[-2]) % 2:
            raise ValueError("This spinor representation does not descend to SO(2n).")
        quotient = group.get("center_quotient_order", 1)
        if quotient != 1:
            if group["family"] != "A" or type(quotient) is not int or quotient < 1 or (group["rank"] + 1) % quotient:
                raise ValueError("A cyclic center quotient is specified here by a divisor of the SU(N) center order.")
            if sum((index + 1) * label for index, label in enumerate(labels)) % quotient:
                raise ValueError("The representation does not descend to the specified SU(N) center quotient.")
        return labels
    if kind == "u1":
        if isinstance(value, dict):
            if set(value) != {"charge"}:
                raise ValueError("A U(1) representation accepts charge or an exact rational.")
            value = value["charge"]
        charge = rational(value, "U(1) charge")
        if "charge_unit" in group and (charge / Fraction(group["charge_unit"])).denominator != 1:
            raise ValueError(f"The charge does not lie in the specified U(1) lattice for {group['id']}.")
        return str(charge)
    if kind == "cyclic":
        return cyclic_charge(value, group["order"])
    if isinstance(value, dict):
        if set(value) != {"irrep"}:
            raise ValueError("A finite-group representation needs a character-table irrep index.")
        value = value["irrep"]
    return _finite_group(group["order"], group["catalog_id"], group.get("data_file")).validate_irrep(value)


def _trivial(group):
    if group["kind"] == "lie":
        return [0] * group["rank"]
    if group["kind"] == "u1":
        return "0"
    if group["kind"] == "cyclic":
        return 0
    return _finite_group(group["order"], group["catalog_id"], group.get("data_file")).trivial_irrep


def conjugate_representation(representation, group):
    from .lie import LieGroup

    kind = group["kind"]
    if kind == "lie":
        return list(LieGroup(group["family"], group["rank"]).conjugate(representation))
    if kind == "u1":
        return str(-Fraction(representation))
    if kind == "cyclic":
        return (-representation) % group["order"]
    return _finite_group(group["order"], group["catalog_id"], group.get("data_file")).conjugates[representation-1]


@lru_cache(maxsize=128)
def _twice_rho_coroot(family, rank):
    from .lie import LieGroup, _inverse

    inverse = _inverse(LieGroup(family, rank).cartan)
    return tuple(2 * sum(row) for row in inverse)


def _lie_reality_indicator(representation, group):
    from .lie import LieGroup

    if not any(representation):
        return 1
    algebra = LieGroup(group["family"], group["rank"])
    if list(algebra.conjugate(representation)) != list(representation):
        return 0
    pairing = sum(label * value for label, value in zip(
        representation, _twice_rho_coroot(algebra.family, algebra.rank)))
    if pairing.denominator != 1:
        raise ArithmeticError("The compact-representation reality test was not integral.")
    return (-1) ** pairing.numerator


def _normalize_field(entry, groups):
    if not isinstance(entry, dict):
        raise ValueError("Every field definition must be an object.")
    field = dict(entry)
    field["id"] = _identifier(field.get("id"), "Field ID")
    check_keys(field, FIELD_KEYS - {"kind"}, f"Field {field['id']}")
    if "metadata" in field and not isinstance(field["metadata"], dict):
        raise ValueError(f"Field {field['id']} metadata must be an object.")
    labels = _lorentz(field)
    expected = "fermion" if int(2*sum(labels)) % 2 else "boson"
    statistics = field.get("statistics", expected)
    if statistics != expected:
        raise ValueError(f"Field {field['id']} has incompatible Lorentz spin and statistics.")
    field["statistics"] = statistics
    field["lorentz"] = [str(x) for x in labels]
    field.pop("spin", None)
    field.pop("chirality", None)
    count = aliased(field, "flavours", "flavors", f"Field {field['id']}", 1)
    if type(count) is not int or count < 1:
        raise ValueError("Field flavour multiplicity must be a positive integer.")
    field["flavours"] = count
    field.pop("flavors", None)
    reality = field.get("reality", "complex")
    if reality not in ("complex", "real"):
        raise ValueError("Field reality must be complex or real.")
    field["reality"] = reality
    representations = aliased(field, "representations", "reps", f"Field {field['id']}", {})
    if not isinstance(representations, dict):
        raise ValueError("Field representations must be keyed by symmetry factor ID.")
    known = {group["id"] for group in groups}
    extra = set(representations) - known
    if extra:
        raise ValueError(f"Unknown symmetry factors in field {field['id']}: {sorted(map(str, extra))}.")
    field["representations"] = {
        group["id"]: _representation(representations.get(group["id"], _trivial(group)), group)
        for group in groups
    }
    field.pop("reps", None)
    dimension = field.get("canonical_dimension")
    if dimension is None:
        if labels == (0, 0) or labels == (Fraction(1, 2), Fraction(1, 2)):
            dimension = 1
        elif labels in {(Fraction(1, 2), 0), (0, Fraction(1, 2))}:
            dimension = "3/2"
        else:
            raise ValueError(f"Supply canonical_dimension for the higher-spin field {field['id']}.")
    dimension = rational(dimension, "canonical_dimension")
    if dimension <= 0:
        raise ValueError("Canonical field dimension must be positive.")
    field["canonical_dimension"] = str(dimension)
    if reality == "real":
        if labels[0] != labels[1]:
            raise ValueError("A real covariant field requires a self-conjugate Lorentz representation.")
        indicator = 1
        for group in groups:
            representation = field["representations"][group["id"]]
            if conjugate_representation(representation, group) != representation:
                raise ValueError(f"Real field {field['id']} has a complex representation under {group['id']}.")
            if group["kind"] == "lie":
                indicator *= _lie_reality_indicator(representation, group)
            elif group["kind"] == "finite":
                indicator *= _finite_group(group["order"], group["catalog_id"], group.get("data_file")).indicators[representation-1]
        if indicator != 1:
            raise ValueError(f"Real field {field['id']} requires a real combined internal representation.")
    return field


def _check_dirac_pairs(fields, groups):
    catalog = {field["id"]: field for field in fields}
    checked = set()
    for field in fields:
        if not {"dirac_pair", "origin_field"} & field.keys() or field["id"] in checked:
            continue
        origin = _identifier(field.get("origin_field"), "Dirac origin field ID")
        left_id, right_id = origin + "_L", origin + "_Rc"
        left, right = catalog.get(left_id), catalog.get(right_id)
        if origin in catalog or field["id"] not in {left_id, right_id} or not left or not right:
            raise ValueError(f"Invalid generated Dirac pair for field {field['id']}.")
        if (left.get("origin_field") != origin or right.get("origin_field") != origin
                or left.get("dirac_pair") != right_id or right.get("dirac_pair") != left_id
                or any(carrier["lorentz"] != ["1/2", "0"] or carrier["reality"] != "complex"
                       for carrier in (left, right))
                or left["flavours"] != right["flavours"]
                or left["canonical_dimension"] != right["canonical_dimension"]
                or any(conjugate_representation(left["representations"][group["id"]], group)
                       != right["representations"][group["id"]] for group in groups)):
            raise ValueError(f"Inconsistent metadata or representations for Dirac pair {origin}.")
        checked.update((left_id, right_id))


def _check_interactions(document):
    if "interactions" not in document:
        return
    if not isinstance(document["interactions"], list):
        raise ValueError("Model interactions must be a list of field monomials.")
    field_ids = {field["id"] for field in document["fields"]}
    for index, entry in enumerate(document["interactions"]):
        if isinstance(entry, dict):
            check_keys(entry, {"factors"}, f"Interaction {index}")
            entry = entry.get("factors")
        if not isinstance(entry, list) or not entry or any(not isinstance(name, str) for name in entry):
            raise ValueError(f"Interaction {index} needs a nonempty factors list of field IDs.")
        unknown = sorted({name.removeprefix("~") for name in entry} - field_ids)
        if unknown:
            raise ValueError(f"Interaction {index} names unknown fields: {', '.join(unknown)}.")


def validate_model(document, *, task="analyze"):
    """Return a normalized, exact schema-2 model specification."""
    if task not in ("analyze", "lagrangian"):
        raise ValueError(f"Unknown model validation task {task!r}.")
    check_keys(document, MODEL_METADATA | {"schema", "spacetime", "groups", "fields", "interactions"},
               f"Model input for {task}")
    check_metadata(document)
    if "schema" in document and (type(document["schema"]) is not int or document["schema"] != 2):
        raise ValueError("Explicit group factors require model schema 2.")
    result = dict(document)
    spacetime = document.get("spacetime", {})
    check_keys(spacetime, {"dimension", "signature"}, "Spacetime")
    dimension = spacetime.get("dimension", 4)
    if type(dimension) is not int or dimension != 4:
        raise ValueError("This release computes local Lorentz representations in four spacetime dimensions.")
    signature = spacetime.get("signature", [1, 3])
    if (not isinstance(signature, list) or any(type(value) is not int for value in signature)
            or signature not in ([1, 3], [3, 1])):
        raise ValueError("Four-dimensional Lorentz signature must be [1,3] or [3,1].")
    result["spacetime"] = {**spacetime, "dimension": 4, "signature": signature}
    groups = _groups(document)
    result["groups"] = groups
    raw_fields = document.get("fields")
    if not isinstance(raw_fields, list):
        raise ValueError("A model needs a fields list.")
    fields = []
    for raw in raw_fields:
        if isinstance(raw, dict) and raw.get("kind") == "dirac":
            check_keys(raw, FIELD_KEYS - {"spin", "lorentz", "chirality", "dirac_pair", "origin_field"},
                       f"Dirac field {raw.get('id')!r}")
            source = dict(raw)
            identifier = _identifier(source.get("id"), "Dirac field ID")
            if source.get("statistics", "fermion") != "fermion" or source.get("reality", "complex") != "complex":
                raise ValueError(f"Dirac field {identifier} must be a complex fermion.")
            source.pop("kind")
            source["lorentz"] = ["1/2", 0]
            source["statistics"] = "fermion"
            source["reality"] = "complex"
            source["id"] = identifier + "_L"
            left = _normalize_field(source, groups)
            right = dict(left)
            right["id"] = identifier + "_Rc"
            right["representations"] = {
                group["id"]: conjugate_representation(left["representations"][group["id"]], group)
                for group in groups
            }
            left["dirac_pair"] = right["id"]
            right["dirac_pair"] = left["id"]
            left["origin_field"] = right["origin_field"] = identifier
            fields.extend((left, right))
        else:
            fields.append(_normalize_field(raw, groups))
    ids = [field["id"] for field in fields]
    if len(ids) != len(set(ids)):
        raise ValueError("Field IDs must be unique after Dirac expansion.")
    _check_dirac_pairs(fields, groups)
    from math import gcd, lcm
    for group in groups:
        if group["kind"] == "u1" and "charge_unit" not in group:
            charges = [Fraction(field["representations"][group["id"]]) for field in fields]
            denominator = lcm(*(charge.denominator for charge in charges))
            numerator = gcd(*(abs(charge.numerator)*(denominator // charge.denominator) for charge in charges))
            group["charge_unit"] = str(Fraction(numerator or denominator, denominator))
    result["fields"] = fields
    result["schema"] = 2
    _check_interactions(result)
    return result


def field_dimension(field, groups):
    """Dimension of the Lorentz times internal representation (excluding flavor)."""
    from .lie import LieGroup

    j_left, j_right = map(Fraction, field["lorentz"])
    dimension = int((2*j_left+1)*(2*j_right+1))
    for group in groups:
        representation = field["representations"][group["id"]]
        if group["kind"] == "lie":
            dimension *= LieGroup(group["family"], group["rank"]).dimension(representation)
        elif group["kind"] == "finite":
            dimension *= _finite_group(group["order"], group["catalog_id"], group.get("data_file")).dimensions[representation-1]
    return dimension
