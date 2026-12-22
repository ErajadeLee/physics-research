# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Exact selection rules for a finite list of interaction blocks."""

from functools import lru_cache
from itertools import combinations

from .anomalies import unchecked
from physics_core.rephasing_lattice import solve_rephasings


def _dot(a, b):
    return sum(x*y for x, y in zip(a, b))


class SelectionRules:
    """Use the full symmetry group for a character test, including declared phases.

    A single generator with a nontrivial character proves the selection rule.
    Testing the complete generating set also handles arbitrary products.
    """

    def __init__(self, model, blocks, reality, vacuum, max_weights, max_operations, *,
                 provider=None, quantum="off", snapshot=None):
        self.provider = provider
        self.quantum = quantum
        self.snapshot = snapshot if snapshot is not None else model
        self.model = model
        self.fields = [field['id'] for field in model['fields']]
        self.blocks = blocks
        self.reality = reality
        self.vacuum = vacuum
        self.max_weights = max_weights
        self.limit = max_operations
        # Bound caches per analysis, without retaining models in a global cache.
        self.group = lru_cache(maxsize=256)(self._group)
        self.current = lru_cache(maxsize=128)(self._current)

    def _group(self, removed, background):
        fixed = self.reality + (self.vacuum if background else [])
        constraints = fixed + [b['row'] for b in self.blocks if b['id'] not in removed]
        group = solve_rephasings(constraints, len(self.fields), max_operations=self.limit)
        return group, constraints

    def _current(self, charges):
        if self.provider is None:
            return unchecked(self.quantum)
        result = self.provider.mixed_rephasing_anomalies(
            self.snapshot, dict(zip(self.fields, charges)), max_weights=self.max_weights)
        return {'status': result['status'], 'checks': [
            {k: v for k, v in entry.items() if k != 'contributions'} for entry in result['checks']],
            'diagnostics': result['diagnostics']}

    def _continuous_witness(self, vectors, target):
        active = next((tuple(v) for v in vectors if _dot(target, v)), None)
        if active is None or self.provider is None:
            return active
        # Let the quantum provider optimize over the full classical span.
        currents = [self.current(tuple(v)) for v in vectors]
        return self.provider.prefer_current(vectors, target, currents, self.limit)

    def witness(self, target, removed, background=True):
        group, constraints = self.group(tuple(sorted(removed)), background and bool(self.vacuum))
        q = self._continuous_witness(group['continuous'], target)
        if q is not None:
            if _dot(target, q) < 0:
                q = tuple(-c for c in q)
            if any(_dot(row, q) for row in constraints):
                raise ArithmeticError('Invalid continuous selection-rule witness.')
            return {'type': 'continuous', 'charges': dict(zip(self.fields, q)), 'denominator': 1,
                    'target_charge': _dot(target, q), 'mixed_anomalies': self.current(q)}
        for gen in group['finite']:
            d, q = gen['denominator'], gen['charges']
            residue = _dot(target, q) % d
            if residue:
                if any(_dot(row, q) % d for row in constraints):
                    raise ArithmeticError('Invalid finite selection-rule witness.')
                return {'type': 'finite', 'charges': dict(zip(self.fields, q)), 'denominator': d,
                        'target_charge': residue, 'order': gen['order'],
                        'discrete_anomalies': 'not_tested'}
        return None

    def probe(self, block):
        name, row = block['id'], block['row']
        action = self.witness(row, (name,), background=False)
        vacuum = self.witness(row, (name,)) if action else None
        return {'id': name, 'factors': block['factors'], 'invariant_count': block['invariant_count'],
                'status': 'enhanced' if action else 'no_enhancement',
                # Other active contractions of the same field product impose
                # precisely the same phase constraint.
                'single_coefficient_status': ('enhanced' if action and block['invariant_count'] == 1
                                              else 'no_enhancement'),
                'witness': action, 'vacuum_witness': vacuum,
                'survives_vevs': bool(vacuum), 'radiative_stability': 'not_calculated'}

    def search(self, target, pool, max_removed, max_trials):
        """Enumerate by cardinality. Never report a minimum from an incomplete smaller layer."""
        visited, solutions, truncated = 0, [], False
        maximum = min(max_removed, len(pool))
        for size in range(maximum+1):
            for selected in combinations(pool, size):
                if visited >= max_trials:
                    truncated = True
                    break
                visited += 1
                witness = self.witness(target['row'], selected)
                if witness:
                    solutions.append({'set_to_zero': list(selected), 'witness': witness})
            if solutions or truncated:
                break
        minimum = len(solutions[0]['set_to_zero']) if solutions else None
        return {**target, 'status': ('already_forbidden' if minimum == 0 else 'minimal_found'
                                      if solutions else 'inconclusive' if truncated else 'not_established'),
                'minimum_size': minimum, 'solutions': solutions, 'trials': visited,
                'minimum_layer_complete': bool(solutions) and not truncated,
                'trial_limit_reached': truncated, 'candidate_blocks': pool,
                'size_limit_reached': not solutions and not truncated and maximum < len(pool),
                'exhausted_all_subsets': not solutions and not truncated and maximum == len(pool)}
