# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Four-dimensional chiral anomaly coefficients for the portable field schema.

Coefficients are rational, without universal factors of the gauge couplings,
pi, or the Riemann tensor normalization. Global factors are spectators.
The ordinary Witten test assumes a spin manifold. It does not classify
anomalies of a specified quotient, a discrete symmetry or a spin-G structure.
"""

from __future__ import annotations

from fractions import Fraction
from functools import lru_cache
from itertools import combinations_with_replacement
from math import gcd, lcm, prod

from . import __version__
from physics_core import finite_group, rational, smith_kernel
from physics_core.indices import quadratic_index as _quadratic
from physics_core.lie import LieGroup, ResourceLimit
from physics_core.model import Model


def _cubic(group, labels, max_weights):
    # Only A_{n>=2} among the supported simple algebras has a degree-3
    # invariant. Evaluate it on H = K0 + 2 K1 = diag(1,1,-2,0,...).
    # tr_fund H^3 = -6, fixing the sign as A(fund)=+1.
    if group.family != 'A' or group.rank < 2 or labels == labels[::-1]:
        return 0
    weights = group.weights(labels, max_weights=max_weights)
    trace = sum(count * (weight[0] + 2 * weight[1]) ** 3 for weight, count in weights.items())
    return Fraction(trace, -6)


def _channels(simple, abelian, mixed):
    for key, group in simple.items():
        if mixed:
            yield 'G2_X', [key]
        else:
            yield 'G3', [key]
            if (group.family, group.rank) == ('A', 1):
                yield 'SU2_Witten', [key]
            elif group.family == 'C' or (group.family, group.rank) == ('B', 2):
                # Ordinary Sp anomaly, including the Spin(5) isomorphism.
                yield 'Sp_Witten', [key]
            for u1 in abelian:
                yield 'G2_U1', [key, u1]
    if mixed:
        for pair in combinations_with_replacement(abelian, 2):
            yield 'U1_U1_X', list(pair)
        yield 'gravity2_X', []
    else:
        for triple in combinations_with_replacement(abelian, 3):
            yield 'U1_U1_U1', list(triple)
        for u1 in abelian:
            yield 'gravity2_U1', [u1]


def _fermions(model, charges):
    """Keep chirality sign separate from representation multiplicities."""
    fields = []
    algebras = {g['id']: LieGroup(g['family'], g['rank']) for g in model['groups'] if g['kind'] == 'lie'}
    signs = {('1/2', '0'): 1, ('0', '1/2'): -1}
    for field in model['fields']:
        if field['statistics'] != 'fermion':
            continue
        reps = field['representations']
        dimensions = {}
        for group in model['groups']:
            key = group['id']
            if group['kind'] == 'lie':
                dimensions[key] = algebras[key].dimension(reps[key])
            elif group['kind'] == 'finite':
                finite = finite_group(group['order'], group['catalog_id'], group.get('data_file'))
                dimensions[key] = finite.dimensions[reps[key]-1]
        fields.append({'id': field['id'], 'sign': signs.get(tuple(field['lorentz'])),
                       'dimensions': dimensions, 'copies': field['flavours'] * prod(dimensions.values()),
                       'reps': reps, 'X': charges.get(field['id'], 0)})
    return fields


def _analyze(document, charges, max_weights):
    if type(max_weights) is not int or max_weights < 1:
        raise ValueError('max_weights must be a positive integer.')
    snapshot = document if isinstance(document, Model) else Model.from_document(document)
    model = snapshot.to_document()
    mixed = charges is not None
    if mixed:
        fields = {field['id']: field for field in model['fields']}
        if not isinstance(charges, dict) or not set(charges) <= set(fields):
            raise ValueError('Rephasing charges must map known normalized field IDs to rational charges.')
        charges = {key: rational(value, 'Current charge') for key, value in charges.items()}
        if any(charge and fields[key]['reality'] == 'real' for key, charge in charges.items()):
            raise ValueError('Continuous phase charges of real fields must vanish.')
    fermions = _fermions(model, charges or {})
    gauged = [g for g in model['groups'] if g['role'] == 'gauge']
    simple = {g['id']: LieGroup(g['family'], g['rank']) for g in gauged if g['kind'] == 'lie'}
    abelian = [g['id'] for g in gauged if g['kind'] == 'u1']
    discrete = [g['id'] for g in gauged if g['kind'] in ('cyclic', 'finite')]
    checks, diagnostics = [], []
    if discrete:
        diagnostics.append('The continuous anomaly check excludes discrete gauge factors: '
                           + ', '.join(discrete) + '. Independent cyclic checks are separate '
                           '(discrete --factor ID or the discrete results in evidence).')
    for field in fermions:
        if field['sign'] is None:
            diagnostics.append(f"Field {field['id']} has unsupported non-Weyl Lorentz spin.")

    @lru_cache(maxsize=None)
    def quadratic(key, labels, dimension):
        return _quadratic(simple[key], labels, dimension)

    @lru_cache(maxsize=None)
    def cubic(key, labels):
        return _cubic(simple[key], labels, max_weights)

    def contribution(field, kind, factors):
        reps, copies, sign = field['reps'], field['copies'], field['sign']
        charge = field['X'] if mixed else 1
        if not charge:
            return 0
        if kind.startswith('G') or kind.endswith('_Witten'):
            key = factors[0]
            dim = field['dimensions'][key]
            labels = tuple(reps[key])
            if dim == 1:
                return 0
            spectators = copies // dim
            if kind == 'G3':
                factor = cubic(key, labels)
            else:
                index = quadratic(key, labels, dim)
                if kind.endswith('_Witten'):
                    parity = 2 * index * spectators
                    if parity.denominator != 1:
                        raise ArithmeticError('Nonintegral twice-Dynkin index for a Witten test.')
                    # Complex conjugation does not flip mod-two parity.
                    return parity.numerator % 2 if sign is not None else None
                factor = index * (charge if mixed else Fraction(reps[factors[1]]))
            value = spectators * factor
        else:
            value = copies * charge * prod(Fraction(reps[key]) for key in factors)
        if not value:
            return 0
        return value * sign if sign is not None else None

    for kind, factors in _channels(simple, abelian, mixed):
        terms, total, complete = [], 0, True
        for field in fermions:
            try:
                value = contribution(field, kind, factors)
            except ResourceLimit as error:
                diagnostics.append(f"{field['id']}, {kind} {factors}: {error}")
                value = None
            if value is None:
                complete = False
            else:
                total += value
            terms.append({'field': field['id'], 'value': str(value) if value is not None else None})
        if kind.endswith('_Witten'):
            total %= 2
        checks.append({'kind': kind, 'factors': factors, 'value': str(total) if complete else None,
                       'status': 'partial' if not complete else 'failed' if total else 'passed',
                       'contributions': terms})
    status = ('failed' if any(row['status'] == 'failed' for row in checks) else
              'partial' if diagnostics else 'passed')
    result = {'version': __version__, 'model_id': snapshot.model_id,
              'source_model_sha256': snapshot.source_model_sha256, 'task': 'mixed_rephasing_anomalies' if mixed else 'anomalies',
              'status': status, 'checks': checks, 'diagnostics': diagnostics,
              'complete': not diagnostics,
              'scope': {'dimension': 4, 'chirality': 'Left Weyl positive, right Weyl negative. '
                        'Each Dirac field is normalized to two left Weyl carriers.',
                        'normalization': 'T(SU fundamental)=1/2, long roots squared 2, '
                        'A(SU(N>=3) fundamental)=1. U(1) charges as entered. Witten coefficients modulo 2.',
                        'spectators': 'Flavours and all other internal dimensions including global and finite factors.',
                        'tested': ('One insertion of X with two continuous gauge currents or gravity. '
                                   'A nonzero coefficient indicates a mixed anomaly of X, not a gauge inconsistency. '
                                   'No check of classical invariance, X cubed or two X insertions is implied.'
                                   if mixed else 'Local continuous gauge and mixed gravitational anomalies. '
                                   'Ordinary SU(2) and Sp Witten parity on spin manifolds.'),
                        'discrete_anomalies': 'not_tested', 'global_group_topology': 'not_certified',
                        'non_spin_manifolds': 'not_tested'}}
    if mixed:
        result['charges'] = {key: str(value) for key, value in charges.items()}
    return result


def analyze_anomalies(document, *, max_weights=20000):
    """Check gauge anomalies of the supplied spectrum, without extra cancellation sectors."""
    return _analyze(document, None, max_weights)


def mixed_rephasing_anomalies(model, charges, *, max_weights=20000):
    """Test X-G-G, X-U(1)-U(1) and X-gravity-gravity. Missing X charges are zero."""
    if charges is None:
        raise ValueError('A mixed anomaly check requires a charge map.')
    return _analyze(model, charges, max_weights)


def _dot(left, right):
    return sum(x*y for x, y in zip(left, right, strict=True))


def _select(vectors, target, currents, max_operations):
    """Return (charge vector, exact coordinates) with the preferred cancellation.

    Inputs are matching rephasing vectors and the anomaly rows evaluated on
    each of them. Missing information must never be interpreted as cancellation.
    """
    if type(max_operations) is not int or max_operations < 1:
        raise ValueError('max_operations must be a positive integer.')
    if len(vectors) != len(currents) or any(len(v) != len(target) for v in vectors):
        raise ValueError("Each candidate requires a vector, a current report and a common field order.")
    active = next((i for i, v in enumerate(vectors) if _dot(target, v)), None)
    if active is None:
        return None
    fallback = tuple(vectors[active]), tuple(int(i == active) for i in range(len(vectors)))
    rows, gauge = [], []
    for channel in zip(*(current['checks'] for current in currents), strict=True):
        if any((c['kind'], c.get('factors')) != (channel[0]['kind'], channel[0].get('factors'))
               for c in channel):
            raise ValueError('Current reports have inconsistent anomaly channels.')
        if any(c['value'] is None for c in channel):
            return fallback
        values = [rational(c['value'], 'Anomaly coefficient') for c in channel]
        unit = lcm(*(x.denominator for x in values))
        row = [int(x*unit) for x in values]
        if any(row):
            rows.append(row)
            if channel[0]['kind'] != 'gravity2_X':
                gauge.append(row)
    for restrictions in (rows, gauge):
        diagonal, basis = smith_kernel(restrictions, len(vectors), max_operations)
        for coeff in basis[len(diagonal):]:
            raw = [_dot(coeff, column) for column in zip(*vectors, strict=True)]
            if not _dot(target, raw):
                continue
            unit = lcm(*(x.denominator for x in raw))
            values = [int(unit*x) for x in raw]
            divisor = gcd(*values)
            return (tuple(x//divisor for x in values),
                    tuple(Fraction(unit*value, divisor) for value in coeff))
    return fallback


def prefer_current(vectors, target, currents, max_operations=2_000_000):
    """Prefer cancellation of all tested channels, then of mixed gauge channels.

    Preserve the previous first-charged-direction fallback when necessary.
    The returned tuple alone makes no claim about quantum conservation.
    """
    vectors = [tuple(rational(x, 'Current charge') for x in v) for v in vectors]
    target = tuple(rational(x, 'Target multiplicity') for x in target)
    answer = _select(vectors, target, currents, max_operations)
    if answer is None:
        return None
    return tuple(int(x) if x.denominator == 1 else x for x in answer[0])
