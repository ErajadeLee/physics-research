# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Per-model reuse of complete classical actions and shifted backgrounds."""
from __future__ import annotations

from collections import OrderedDict
from copy import deepcopy
from functools import partial
from threading import RLock

from physics_core import native
from physics_core.model import Model, source_digest


# Session-wide defaults make all clients use the same compilation budget.
_COMPILE_LIMITS = dict(max_weights=20000, max_monomials=20000, max_components=4096,
                       max_entries=2_000_000, max_rep_dimension=128, max_gauge_generators=128)
_BREAK_LIMITS = dict(_COMPILE_LIMITS, max_discrete_elements=4096,
                     max_expansion_entries=2_000_000, max_candidates=32)


def _limits(defaults, options):
    for key, value in options.items():
        if key not in defaults:
            raise TypeError(f"Unknown analysis option {key!r}.")
        if type(value) is not int or value < 1:
            raise ValueError(f"{key} must be a positive integer.")
    return dict(defaults, **options)


def _resolve(document):
    """Bind a compiler to exactly the model used by a downstream analysis."""
    if isinstance(document, AnalysisSession):
        return document.model, document.lagrangian
    from .lagrangian import compile_lagrangian
    model = Model.from_document(document)
    return model, partial(compile_lagrangian, model)


class AnalysisSession:
    """Reuse expensive intermediate reports for one immutable Physics Core model.

    Each stage stores at most capacity complete reports, evicting the least
    recently used first. Returned reports are private copies. Parameter points,
    flavour symmetries, spectra and chain searches are evaluated on every call.
    """

    def __init__(self, document, *, capacity=4):
        if type(capacity) is not int or capacity < 1:
            raise ValueError("capacity must be a positive integer.")
        self._model = Model.from_document(document)
        self._capacity = capacity
        self._lock = RLock()
        self.clear_cache()

    @property
    def model(self):
        self._model.assert_current()
        return self._model

    def clear_cache(self):
        """Discard both stages and reset their counters."""
        with self._lock:
            self._cache = {name: OrderedDict() for name in ("lagrangian", "breaking")}
            self._hits = dict.fromkeys(self._cache, 0)
            self._misses = dict.fromkeys(self._cache, 0)

    def cache_info(self):
        with self._lock:
            return {name: dict(hits=self._hits[name], misses=self._misses[name], entries=len(cache))
                    for name, cache in self._cache.items()}

    def _reuse(self, stage, limits, compute, background=None):
        # The breaking stage may request an action while holding this lock.
        with self._lock:
            model = self.model
            digest = source_digest(background) if background is not None else None
            key = (model.model_id, native.backend_status()["mode"], tuple(limits.items()), digest)
            cache = self._cache[stage]
            # A tuple and a list have the same JSON digest. Do not let an
            # invalid Python background bypass the ordinary input validator.
            if key in cache and cache[key].get("breaking_input") == background:
                cache.move_to_end(key)
                self._hits[stage] += 1
                return deepcopy(cache[key])
            self._misses[stage] += 1
            report = compute()
            model.assert_current()
            if report["status"] == "complete":
                cache[key] = deepcopy(report)
                if len(cache) > self._capacity:
                    cache.popitem(last=False)
            return report

    def lagrangian(self, **options):
        from .lagrangian import compile_lagrangian
        limits = _limits(_COMPILE_LIMITS, options)
        return self._reuse("lagrangian", limits, partial(compile_lagrangian, self._model, **limits))

    def flavour(self, configuration=None, **options):
        from .flavour import analyze_flavour
        return analyze_flavour(self, deepcopy(configuration), **options)

    def strata(self, configuration=None, **options):
        from .strata import analyze_strata
        return analyze_strata(self, deepcopy(configuration), **options)

    def cp(self, configuration=None, **options):
        from .generalized_cp import analyze_cp
        return analyze_cp(self, deepcopy(configuration), **options)

    def equivalence(self, right, configuration=None, **options):
        from .equivalence import compare_models
        return compare_models(self, right, deepcopy(configuration), **options)

    def classify_cp(self, configuration):
        from .cp_classification import classify_cp
        return classify_cp(self, configuration)

    def vacuum_stability(self, configuration):
        from .vacuum_stability import analyze_vacuum_stability
        return analyze_vacuum_stability(self, configuration)

    def export_rge(self, configuration=None):
        from .export_rge import export_rge
        return export_rge(self, configuration)

    def protection(self, configuration, **options):
        from .protection import analyze_protection
        return analyze_protection(self, configuration, **options)

    def parameter_count(self, configuration=None, **options):
        from .parameter_count import analyze_parameter_count
        return analyze_parameter_count(self, configuration, **options)

    def spurions(self, configuration, **options):
        from .spurions import analyze_spurions
        return analyze_spurions(self.model, configuration, **options)

    def multistrata(self, configuration=None, **options):
        from .multistrata import analyze_multistrata
        return analyze_multistrata(self, deepcopy(configuration), **options)

    def search_cp(self, configuration=None, **options):
        from .basis_search import search_cp
        return search_cp(self, deepcopy(configuration), **options)

    def search_equivalence(self, right, configuration=None, **options):
        from .basis_search import search_equivalence
        return search_equivalence(self, right, deepcopy(configuration), **options)

    def break_model(self, breaking, **options):
        from .breaking import break_model
        limits = _limits(_BREAK_LIMITS, options)
        background = deepcopy(breaking)
        return self._reuse("breaking", limits, partial(break_model, self, background, **limits), background)

    def spectrum(self, breaking, configuration=None, *, max_coordinates=512,
                 max_expansion_entries=2_000_000, **options):
        from .spectrum import analyze_spectrum
        broken = self.break_model(breaking, max_expansion_entries=max_expansion_entries, **options)
        return analyze_spectrum(broken, deepcopy(configuration), max_coordinates=max_coordinates,
                                max_expansion_entries=max_expansion_entries)

    def chains(self, ir_document, configuration=None, **options):
        from .chains import find_breaking_chains
        return find_breaking_chains(self, ir_document, deepcopy(configuration), **options)
