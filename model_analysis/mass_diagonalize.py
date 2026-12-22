# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Verified canonical mass bases, with no assumption that a background is a vacuum.

Columns of every returned rotation express the old fields in terms of the new
fields. Bosons obey R.T K R = I and R.T H R = diag(m**2). Left Weyl fermions
obey U.H K U = I and U.T M U = diag(m). The latter is a Takagi congruence,
including degenerate and zero singular values, not just an eigendecomposition
of M.H M. Only the optional exact validation path requires SymPy.
"""

from __future__ import annotations

from collections.abc import Mapping
import math

import numpy as np

from physics_core.lie import ResourceLimit


def _maxabs(value):
    return float(np.max(np.abs(value), initial=0.0))


def _serialize(value):
    if isinstance(value, np.ndarray):
        return _serialize(value.tolist())
    if isinstance(value, (complex, np.complexfloating)):
        return float(value.real) if value.imag == 0 else {'re': float(value.real), 'im': float(value.imag)}
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, (tuple, list)):
        return [_serialize(item) for item in value]
    if isinstance(value, dict):
        return {key: _serialize(item) for key, item in value.items()}
    return value


def _options(tolerance, max_dimension, max_condition):
    if (isinstance(tolerance, bool) or not isinstance(tolerance, (int, float)) or
            not math.isfinite(tolerance) or not 0 < tolerance < 0.01):
        raise ValueError('tolerance must be finite, positive and below 0.01.')
    if type(max_dimension) is not int or max_dimension < 1:
        raise ValueError('max_dimension must be a positive integer.')
    if (isinstance(max_condition, bool) or not isinstance(max_condition, (int, float)) or
            not math.isfinite(max_condition) or max_condition < 1):
        raise ValueError('max_condition must be finite and at least one.')


def _numeric_square(value, name, max_dimension):
    try:
        result = np.asarray(value, dtype=complex)
    except (ValueError, TypeError, OverflowError) as error:
        raise ValueError(f'{name} must contain finite numeric values.') from error
    if result.size == 0 and result.shape in ((0,), (0, 0)):
        result = np.empty((0, 0), dtype=complex)
    if result.ndim != 2 or result.shape[0] != result.shape[1]:
        raise ValueError(f'{name} must be a square matrix.')
    if result.shape[0] > max_dimension:
        raise ResourceLimit(f'{name} dimension {len(result)} exceeds max_dimension={max_dimension}.')
    if not np.all(np.isfinite(result)):
        raise ValueError(f'{name} contains a nonfinite entry.')
    return result


def _symmetry(matrix, kind, name, tolerance):
    scale = _maxabs(matrix) or 1.0
    if not math.isfinite(scale):
        raise ValueError(f'{name} has entries beyond finite numeric magnitude; rescale input units.')
    partner = matrix.conj().T if kind == 'hermitian' else matrix.T
    if _maxabs(matrix - partner) > tolerance * scale:
        raise ValueError(f'{name} must be {kind}.')
    return matrix * 0.5 + partner * 0.5


def _real(matrix, name, tolerance):
    if _maxabs(matrix.imag) > tolerance * (_maxabs(matrix) or 1.0):
        raise ValueError(f'{name} must be real in real boson coordinates.')
    return matrix.real


def _whiten(kinetic, tolerance, max_condition):
    if not len(kinetic):
        return kinetic.copy(), np.array([]), 1.0
    values, vectors = np.linalg.eigh(kinetic)
    if values[0] <= 0:
        raise ValueError('The kinetic matrix must be positive definite; zero and negative kinetic modes are invalid.')
    condition = float(values[-1] / values[0])
    if not math.isfinite(condition) or condition > max_condition:
        raise ValueError(f'The kinetic matrix is numerically ill-conditioned (condition={condition:.6g}, '
                         f'limit={max_condition:.6g}); rescale the original coordinates or use an exact basis.')
    rotation = vectors / np.sqrt(values)
    residual = _maxabs(rotation.conj().T @ kinetic @ rotation - np.eye(len(kinetic)))
    if residual > tolerance:
        raise ArithmeticError(f'Kinetic whitening failed its reconstruction check (residual={residual:.6g}).')
    return rotation, values, condition


def _verify(matrix, kinetic, rotation, diagonal, tolerance, *, fermion):
    if not np.all(np.isfinite(rotation)) or not np.all(np.isfinite(diagonal)):
        raise ArithmeticError('The mass basis exceeds finite floating-point range; rescale input units.')
    with np.errstate(over='ignore', invalid='ignore'):
        transformed_kinetic = rotation.conj().T @ kinetic @ rotation
        transformed = rotation.T @ matrix @ rotation
    if not np.all(np.isfinite(transformed_kinetic)) or not np.all(np.isfinite(transformed)):
        raise ArithmeticError('Mass-basis reconstruction overflowed; rescale input units or coordinates.')
    kinetic_residual = _maxabs(transformed_kinetic - np.eye(len(kinetic)))
    scale = max(_maxabs(transformed), _maxabs(diagonal)) or 1.0
    absolute_mass_residual = _maxabs(transformed - np.diag(diagonal))
    mass_residual = absolute_mass_residual / scale
    if kinetic_residual > tolerance or mass_residual > tolerance:
        raise ArithmeticError('Mass basis failed reconstruction: '
                              f'kinetic residual={kinetic_residual:.6g}, relative mass residual={mass_residual:.6g}.')
    return {'canonical_kinetic_max_abs': kinetic_residual,
            'mass_diagonal_max_abs': absolute_mass_residual,
            'mass_diagonal_relative': mass_residual,
            'tolerance': tolerance,
            'congruence': 'U.T M U = diag(m)' if fermion else 'R.T H R = diag(m_squared)'}


def numerical_boson_arrays(matrix, kinetic=None, *, tolerance=1e-9, max_dimension=512,
                           max_condition=1e12):
    """Canonical real scalar/vector basis; return NumPy arrays for further work.

    Negative eigenvalues are retained and receive ``None`` for their mass. Zero
    eigenvalues are not identified as Goldstones: that needs the gauge tangent
    and stationarity test, neither of which is determined by H and K alone.
    """
    _options(tolerance, max_dimension, max_condition)
    hessian = _numeric_square(matrix, 'Boson mass matrix', max_dimension)
    n = len(hessian)
    metric = np.eye(n) if kinetic is None else _numeric_square(kinetic, 'Kinetic matrix', max_dimension)
    if metric.shape != hessian.shape:
        raise ValueError('Mass and kinetic matrices must have the same shape.')
    hessian = _real(_symmetry(hessian, 'symmetric', 'Boson mass matrix', tolerance),
                    'Boson mass matrix', tolerance)
    metric = _real(_symmetry(metric, 'symmetric', 'Kinetic matrix', tolerance), 'Kinetic matrix', tolerance)
    whitening, metric_values, condition = _whiten(metric, tolerance, max_condition)
    with np.errstate(over='ignore', invalid='ignore'):
        canonical = whitening.T @ hessian @ whitening
    if not np.all(np.isfinite(canonical)):
        raise ArithmeticError('The canonical boson mass matrix overflowed; rescale input units or coordinates.')
    if n:
        values, columns = np.linalg.eigh(canonical * 0.5 + canonical.T * 0.5)
    else:
        values, columns = np.array([]), np.empty((0, 0))
    rotation = whitening @ columns
    scale = _maxabs(values) or 1.0
    zero_threshold = 64 * np.finfo(float).eps * max(1, n) * scale
    values[np.abs(values) <= zero_threshold] = 0.0
    checks = _verify(hessian, metric, rotation, values, tolerance, fermion=False)
    masses = [math.sqrt(float(value)) if value >= 0 else None for value in values]
    curvature = ('empty' if not n else 'negative_directions' if np.any(values < 0) else
                 'positive_definite' if np.all(values > 0) else 'positive_semidefinite')
    return {'status': 'complete', 'kind': 'boson', 'method': 'real generalized symmetric eigensystem',
            'rotation': rotation, 'mass_squared': values, 'masses': masses,
            'kinetic_eigenvalues': metric_values, 'kinetic_condition': condition,
            'zero_threshold': zero_threshold, 'curvature': curvature,
            'vacuum_stability': 'requires_stationarity_and_gauge_orbit_checks',
            'convention': 'old real boson coordinates = rotation @ new real boson coordinates',
            'verification': checks}


def _takagi(matrix, tolerance):
    """Use the real symmetric antilinear eigenproblem M u = m conjugate(u)."""
    n = len(matrix)
    if not n:
        return np.array([]), np.empty((0, 0), dtype=complex), 0.0
    scale = _maxabs(matrix)
    if not scale:
        return np.zeros(n), np.eye(n, dtype=complex), 0.0
    # Scaling the realification avoids overflow in LAPACK for large entries.
    normalized = matrix / scale
    real_form = np.block([[normalized.real, -normalized.imag],
                          [-normalized.imag, -normalized.real]])
    values, vectors = np.linalg.eigh(real_form)
    threshold = 64 * np.finfo(float).eps * max(1, n) * (_maxabs(values) or 1.0)
    positive = values > threshold
    rank = int(np.count_nonzero(positive))
    if rank > n:
        raise ArithmeticError('The numerical Takagi realification has inconsistent positive inertia.')
    rotation = vectors[:n, positive] + 1j * vectors[n:, positive]
    masses = values[positive] * scale
    if rank < n:
        # A real null eigenspace has twice the desired dimension. A complex SVD
        # gives precisely n-rank independent complex null columns instead.
        _, _, vh = np.linalg.svd(normalized, full_matrices=True)
        null = vh.conj().T[:, rank:]
        if rank:
            null = null - rotation @ (rotation.conj().T @ null)
        null, _ = np.linalg.qr(null, mode='reduced')
        rotation = np.column_stack((null, rotation))
        masses = np.concatenate((np.zeros(n - rank), masses))
    # No per-column phase correction may spoil a degenerate Takagi block. The
    # realification already fixes phases; the full congruence is verified below.
    _verify(matrix, np.eye(n), rotation, masses, tolerance, fermion=True)
    return masses, rotation, threshold * scale


def numerical_fermion_arrays(matrix, kinetic=None, *, tolerance=1e-9, max_dimension=512,
                             max_condition=1e12):
    """Canonical left-Weyl Takagi basis, including arbitrary complex degeneracy."""
    _options(tolerance, max_dimension, max_condition)
    mass = _numeric_square(matrix, 'Weyl mass matrix', max_dimension)
    n = len(mass)
    metric = np.eye(n) if kinetic is None else _numeric_square(kinetic, 'Kinetic matrix', max_dimension)
    if metric.shape != mass.shape:
        raise ValueError('Mass and kinetic matrices must have the same shape.')
    mass = _symmetry(mass, 'symmetric', 'Weyl mass matrix', tolerance)
    metric = _symmetry(metric, 'hermitian', 'Kinetic matrix', tolerance)
    whitening, metric_values, condition = _whiten(metric, tolerance, max_condition)
    with np.errstate(over='ignore', invalid='ignore'):
        canonical = whitening.T @ mass @ whitening
    if not np.all(np.isfinite(canonical)):
        raise ArithmeticError('The canonical Weyl mass matrix overflowed; rescale input units or coordinates.')
    canonical = canonical * 0.5 + canonical.T * 0.5
    masses, columns, threshold = _takagi(canonical, tolerance)
    rotation = whitening @ columns
    checks = _verify(mass, metric, rotation, masses, tolerance, fermion=True)
    with np.errstate(over='ignore', invalid='ignore'):
        squared = masses * masses
    if not np.all(np.isfinite(squared)):
        raise ArithmeticError('Fermion squared masses overflowed; rescale input units.')
    return {'status': 'complete', 'kind': 'fermion', 'method': 'complex symmetric Takagi congruence',
            'rotation': rotation, 'masses': masses, 'mass_squared': squared,
            'kinetic_eigenvalues': metric_values, 'kinetic_condition': condition,
            'zero_threshold': threshold,
            'convention': 'old left Weyl fields = rotation @ new left Weyl fields',
            'verification': checks}


def _symbolic_substitution(matrix, substitutions):
    """Evaluate existing expression objects, never parse user strings as code."""
    entries = np.asarray(matrix, dtype=object)
    if entries.size == 0 and entries.shape in ((0,), (0, 0)):
        entries = np.empty((0, 0), dtype=object)
    unresolved = set()
    replacements = {} if substitutions is None else substitutions
    if not isinstance(replacements, Mapping):
        raise ValueError('substitutions must map parameter names or symbols to numeric values.')
    if any(isinstance(value, str) for value in replacements.values()):
        raise ValueError('Substitution values must be parsed numbers or symbolic expressions, not expression strings.')
    result = np.empty(entries.shape, dtype=object)
    for index in np.ndindex(entries.shape):
        value = entries[index]
        free = getattr(value, 'free_symbols', set())
        if free:
            found = {symbol: replacements[symbol] if symbol in replacements else replacements[str(symbol)]
                     for symbol in free if symbol in replacements or str(symbol) in replacements}
            value = value.subs(found, simultaneous=True)
        unresolved.update(str(symbol) for symbol in getattr(value, 'free_symbols', set()))
        result[index] = value
    return result, unresolved


def _diagonalize(call, matrix, kinetic, substitutions, options):
    _options(options['tolerance'], options['max_dimension'], options['max_condition'])
    mass, missing = _symbolic_substitution(matrix, substitutions)
    metric = None
    if kinetic is not None:
        metric, additional = _symbolic_substitution(kinetic, substitutions)
        missing.update(additional)
    for name, value in (('Mass', mass), ('Kinetic', metric)):
        if value is None:
            continue
        if value.ndim != 2 or value.shape[0] != value.shape[1]:
            raise ValueError(f'{name} must be a square matrix.')
        if value.shape[0] > options['max_dimension']:
            raise ResourceLimit(f"{name} dimension exceeds max_dimension={options['max_dimension']}.")
    if metric is not None and metric.shape != mass.shape:
        raise ValueError('Mass and kinetic matrices must have the same shape.')
    if missing:
        return {'status': 'requires_parameters', 'missing_parameters': sorted(missing)}
    return _serialize(call(mass, metric, **options))


def diagonalize_bosons(matrix, kinetic=None, *, substitutions=None, tolerance=1e-9,
                       max_dimension=512, max_condition=1e12):
    """Return a JSON-ready boson basis, or the parameters needed for one."""
    return _diagonalize(numerical_boson_arrays, matrix, kinetic, substitutions,
                        dict(tolerance=tolerance, max_dimension=max_dimension, max_condition=max_condition))


def diagonalize_fermions(matrix, kinetic=None, *, substitutions=None, tolerance=1e-9,
                         max_dimension=512, max_condition=1e12):
    """Return a JSON-ready Weyl basis, or the parameters needed for one."""
    return _diagonalize(numerical_fermion_arrays, matrix, kinetic, substitutions,
                        dict(tolerance=tolerance, max_dimension=max_dimension, max_condition=max_condition))


def validate_exact_basis(matrix, kinetic, rotation, *, kind='boson', substitutions=None,
                         max_dimension=128):
    """Prove a supplied symbolic canonical basis by exact substitution.

    An unproved equality is rejected. For fermions, undetermined signs of real
    diagonal masses are returned as explicit conditions; a known negative
    diagonal mass is rejected. The caller must apply the same verified rotation
    to every interaction and derivative term.
    """
    import sympy as sp

    if kind not in {'boson', 'fermion'}:
        raise ValueError("kind must be 'boson' or 'fermion'.")
    if type(max_dimension) is not int or max_dimension < 1:
        raise ValueError('max_dimension must be a positive integer.')
    matrices = []
    for name, source in (('Mass', matrix), ('Kinetic', kinetic), ('Rotation', rotation)):
        evaluated, missing = _symbolic_substitution(source, substitutions)
        if evaluated.ndim != 2 or evaluated.shape[0] != evaluated.shape[1]:
            raise ValueError(f'{name} must be a square matrix.')
        if evaluated.shape[0] > max_dimension:
            raise ResourceLimit(f'{name} dimension exceeds max_dimension={max_dimension}.')
        if any(isinstance(entry, str) for entry in evaluated.flat):
            raise ValueError('Exact matrices must contain parsed numbers or symbolic expressions, not expression strings.')
        value = sp.Matrix(evaluated.tolist()) if evaluated.size else sp.zeros(0)
        if any(entry.has(sp.nan, sp.oo, -sp.oo, sp.zoo) for entry in value):
            raise ValueError(f'{name} contains a nonfinite entry.')
        matrices.append(value)
    mass, metric, columns = matrices
    if mass.shape != metric.shape or mass.shape != columns.shape:
        raise ValueError('Mass, kinetic and rotation matrices must have the same shape.')

    def zero(value):
        return all(sp.simplify(entry) == 0 for entry in value)

    if not zero(mass - mass.T):
        raise ValueError('The mass matrix must be symmetric.')
    if not zero(metric - metric.H):
        raise ValueError('The kinetic matrix must be Hermitian.')
    if kind == 'boson' and (not zero(mass - mass.conjugate()) or
                            not zero(metric - metric.conjugate()) or
                            not zero(columns - columns.conjugate())):
        raise ValueError('Boson matrices and rotations must be provably real.')
    if not zero(columns.H * metric * columns - sp.eye(mass.rows)):
        raise ValueError('The supplied rotation does not provably canonically normalize the kinetic matrix.')
    transformed = (columns.T * mass * columns).applyfunc(sp.simplify)
    diagonal = [transformed[i, i] for i in range(mass.rows)]
    if not zero(transformed - sp.diag(*diagonal)):
        raise ValueError('The supplied rotation does not provably diagonalize the mass matrix.')
    conditions = []
    domains = set()
    for value in matrices:
        for entry in value:
            denominator = sp.denom(sp.together(entry))
            if denominator.free_symbols and denominator.is_zero is not False:
                domains.add(str(sp.Ne(denominator, 0)))
    if kind == 'fermion':
        for entry in diagonal:
            if sp.simplify(entry - sp.conjugate(entry)) != 0:
                raise ValueError('A Takagi mass must be provably real.')
            if entry.is_negative is True:
                raise ValueError('A Takagi mass must be nonnegative; adjust the corresponding field phase.')
            if entry.is_nonnegative is not True:
                conditions.append(str(sp.Ge(entry, 0)))
    names = 'mass_squared' if kind == 'boson' else 'masses'
    return {'status': 'conditional' if conditions or domains else 'complete', 'kind': kind,
            'method': 'exact supplied canonical congruence',
            'rotation': [[str(entry) for entry in row] for row in columns.tolist()],
            names: [str(entry) for entry in diagonal],
            'nonnegative_conditions': sorted(set(conditions)),
            'domain_conditions': sorted(domains),
            'verification': {'canonical_kinetic': True, 'diagonal_mass': True, 'arithmetic': 'exact'},
            'convention': 'old coordinates = rotation @ new coordinates'}
