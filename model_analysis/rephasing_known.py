# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Declared uniform field phases, including the centers of represented groups.

All angles are in turns.  A continuous row q means t*q for any t mod 1.
A finite pair (m, q) means q/m mod 1.  These are generators of the image
on the fields, not necessarily independent generators of an abstract group.
"""

from __future__ import annotations

from fractions import Fraction
from math import gcd

from physics_core.discrete_stabilizer import _smith_kernel
from physics_core.finite import Cyclotomic
from physics_core.lie import ResourceLimit, cartan
from physics_core.schema import _finite_group


def _finite_images(group, labels, budget):
    """Generate the scalar image, even for a nonfaithful set of irreps.

    In a finite unitary representation, chi(g) / dim is a root of unity
    exactly when every eigenvalue is that same phase. Each conjugacy class
    therefore requires only its exact character values, not matrix data.
    """
    finite = _finite_group(group['order'], group['catalog_id'], group.get('data_file'))
    exponent = finite.exponent
    if exponent**2 + finite.order * len(labels) > budget:
        raise ResourceLimit('Finite scalar-image search exceeds max_operations.')
    roots = {Cyclotomic.root(exponent, k).coefficients: k for k in range(exponent)}
    zero = (0,) * len(labels)
    generated = {zero}
    for cls, order in enumerate(finite.class_orders):
        vector = []
        for label in labels:
            dim = finite.dimensions[label-1]
            value = finite.characters[label-1][cls] / dim
            power = roots.get(value.coefficients)
            if power is None:
                break
            if power*order % exponent:
                raise ArithmeticError('A finite scalar image has incompatible element order.')
            vector.append(power)
        else:
            key = tuple(vector)
            if key in generated:
                continue
            # Keep a generating set, not one redundant column per class.
            old = tuple(generated)
            for k in range(1, order+1):
                if tuple(k*x % exponent for x in vector) in generated:
                    break
                generated.update(tuple((x+k*y) % exponent for x, y in zip(prev, vector))
                                 for prev in old)
                if len(generated) > finite.order:
                    raise ArithmeticError('Finite scalar image exceeds the group order.')
            yield exponent, vector, cls


def _simple_center(group, labels, budget):
    # Each row of Cartan gives a simple root in Dynkin coordinates. Hence
    # Cartan * x = 0 mod 1 is exactly the condition for all roots to act
    # trivially. Pair this x with each highest weight to get its scalar
    # phase. Quotients allowed by the schema act trivially on every field
    # in their kernel, so this computes the same represented image.
    rank = group['rank']
    if 2*rank**2 > budget:
        raise ResourceLimit('Cartan lattice exceeds max_operations.')
    matrix = cartan(group['family'], rank)
    diagonal, basis = _smith_kernel(matrix, rank, budget)
    if len(diagonal) != rank:
        raise ArithmeticError('Simple Cartan matrix unexpectedly has a kernel.')
    for order, vector in zip(diagonal, basis):
        if order > 1:
            if any(sum(a*b for a, b in zip(row, vector)) % order for row in matrix):
                raise ArithmeticError('A proposed center action is nontrivial on a root.')
            yield order, [sum(a*b for a, b in zip(rep, vector)) for rep in labels]


def _phase(order, charges):
    """Reduce an integer phase vector to its actual image order."""
    divisor = gcd(order, *charges)
    order //= divisor
    return order, [(x//divisor) % order for x in charges]


def _intersect(sources, fields, active, budget):
    """Take the intersection in the common parameter torus, then project."""
    width = len(sources)
    if width * (2*width + len(active) + len(fields)) > budget:
        raise ResourceLimit('Known rephasing constraints exceed max_operations.')
    constraints = [[source['order']*int(i == j) for j in range(width)]
                   for i, source in enumerate(sources) if source['order']]
    projection = [[s['charges'][i] for s in sources] for i in range(len(fields))]
    constraints.extend(projection[i] for i in active)
    diagonal, basis = _smith_kernel(constraints, width, budget)
    continuous, finite = [], []
    real = [i for i, row in enumerate(fields) if row['reality'] == 'real']
    for j, vector in enumerate(basis):
        order = diagonal[j] if j < len(diagonal) else 0
        if order == 1:
            continue
        charges = [sum(a*b for a, b in zip(row, vector)) for row in projection]
        if order:
            order, charges = _phase(order, charges)
            if order == 1:
                continue
            if any(2*charges[i] % order for i in real):
                raise ArithmeticError('A declared transformation violates field reality.')
            if (order, charges) not in finite:
                finite.append((order, charges))
        elif any(charges):
            divisor = gcd(*charges)
            charges = [x//divisor for x in charges]
            if any(charges[i] for i in real):
                raise ArithmeticError('A continuous phase rotates a real field.')
            if charges not in continuous:
                continuous.append(charges)
        if any(charges[i] for i in active):
            raise ArithmeticError('A proposed known phase changes an active background.')
    return continuous, finite


def known_rephasings(model, vev_fields=(), *, max_operations=2_000_000):
    """Return declared rephasings fixing each VEV field, in normalized order.

    The input model must already be normalized. The calculation retains a
    single phase per field multiplet, common to all copies. It does not
    represent transformations that rotate or mix the individual components.
    """
    if type(max_operations) is not int or max_operations < 1:
        raise ValueError('max_operations must be a positive integer.')
    fields = model['fields']
    ids = [row['id'] for row in fields]
    if (not isinstance(vev_fields, (list, tuple, set, frozenset))
            or any(not isinstance(x, str) for x in vev_fields)
            or len(set(vev_fields)) != len(vev_fields)):
        raise ValueError('vev_fields must list distinct scalar IDs.')
    scalars = {f['id'] for f in fields if f['lorentz'] == ['0', '0']}
    if set(vev_fields) - scalars:
        raise ValueError('Only declared Lorentz scalars may carry VEVs.')
    active = [i for i, name in enumerate(ids) if name in vev_fields]
    sources = []

    def add(group, kind, order, charges, **extra):
        if order:
            order, charges = _phase(order, charges)
        if any(charges):
            sources.append({'factor': group['id'] if group else None,
                            'role': group['role'] if group else 'universal',
                            'kind': kind, 'order': order, 'charges': charges, **extra})

    for group in model['groups']:
        labels = [field['representations'][group['id']] for field in fields]
        kind = group['kind']
        if kind == 'u1':
            unit = Fraction(group['charge_unit'])
            charges = [Fraction(x)/unit for x in labels]
            if any(x.denominator != 1 for x in charges):
                raise ValueError('U(1) charge lies outside its declared lattice.')
            add(group, kind, 0, [x.numerator for x in charges])
        elif kind == 'cyclic':
            add(group, kind, group['order'], labels)
        elif kind == 'lie':
            for order, charges in _simple_center(group, labels, max_operations):
                add(group, 'lie_center', order, charges)
        elif kind == 'finite':
            for order, charges, cls in _finite_images(group, labels, max_operations):
                add(group, 'finite_scalar_image', order, charges, class_index=cls)
        else:
            raise ValueError(f'Unknown normalized symmetry kind {kind!r}.')
    add(None, 'fermion_parity', 2, [int(f['statistics'] == 'fermion') for f in fields])
    continuous, finite = _intersect(sources, fields, active, max_operations)
    return {'status': 'complete', 'field_order': ids, 'sources': sources,
            'continuous': continuous, 'finite': finite, 'diagnostics': [],
            'scope': 'Sources precede the VEV restriction. Known phases generate the represented '
                     'scalar actions of declared gauge/global factors and fermion parity that fix '
                     'each active field. Non-scalar actions on individual components are outside this calculation.'}
