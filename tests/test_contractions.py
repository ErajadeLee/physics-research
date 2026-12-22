# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Sparse exact contractions and dummy-index normalization."""
from copy import deepcopy
from fractions import Fraction
from importlib.resources import files
from itertools import product
import json
import random
import subprocess
import sys
import unittest

import sympy as sp

from physics_core.contractions import analyze_contraction, canonicalize_indices, contract
from physics_core.lie import ResourceLimit


def example(name):
    p = files("physics_core").joinpath("examples", "contract_"+name+".json")
    return json.loads(p.read_text(encoding="utf8"))


def dense(expression, arrays, sizes):
    """Independent explicit sum over *all* indices, for small data only."""
    text, output = expression.split("->")
    inputs = text.split(",")
    result = {}
    for state in product(*(range(n) for n in sizes.values())):
        position = dict(zip(sizes, state))
        value = 1
        for labels, table in zip(inputs, arrays):
            value *= table.get(tuple(position[k] for k in labels), 0)
        key = tuple(position[k] for k in output)
        result[key] = result.get(key, 0) + value
    return {k: v for k, v in result.items() if v}


class ContractionTests(unittest.TestCase):
    def test_portable_examples(self):
        quartic = example("quartic")
        original = deepcopy(quartic)
        r = analyze_contraction(quartic)
        self.assertEqual(quartic, original)
        self.assertEqual(r["status"], "complete")
        self.assertEqual(r["shape"], [2, 2, 2, 2])
        self.assertEqual(r["result"], [[[0, 0, 0, 0], "lam**2"], [[1, 1, 1, 1], "lam**2"]])
        self.assertEqual(r["products"], 2)
        trace = analyze_contraction(example("trace"))
        self.assertEqual(trace["canonical_expression"], "aa->")
        self.assertEqual(trace["result"], [[[], "1/2"]])
        json.dumps([r, trace], allow_nan=False)

    def test_free_indices_unchanged(self):
        for expression in ("ij,jk->ki", " iA , Ak -> ki ", "ib,bk->ki"):
            self.assertEqual(canonicalize_indices(expression), "ia,ak->ki")
        self.assertEqual(canonicalize_indices("ba,ac,cd->db"), "ba,ac,cd->db")
        self.assertEqual(canonicalize_indices("aa,bb,->"), "aa,bb,->")
        self.assertEqual(canonicalize_indices("abef,efcd->abcd"), "abef,efcd->abcd")
        c = analyze_contraction(dict(expression="iz,zj->ji", dimensions={"i":2,"z":5,"j":7},
                                   operands=[[[[1,4],2]], [[[4,0],3]]]))
        self.assertEqual(c["index_map"], {"z":"a"})
        self.assertEqual(c["canonical_dimensions"], {"i":2, "j":7, "a":5})
        self.assertEqual(c["result"], [[[0,1],"6"]])

    def test_randomized_against_explicit_sums(self):
        rng = random.Random(1705)
        for expr in ("abef,efcd->abcd", "ij,jk,kl->li", "ab,bc,cd,da->",
                     "iik,kj->j", "a,b,cd,de->cbae", ",ij,ji->", "xy->yx", "->"):
            for trial in range(8):
                with self.subTest(expr=expr, trial=trial):
                    dims = {k: rng.randrange(1,4) for k in sorted(set(expr) - set(",->"))}
                    data = []
                    for part in expr.split("->")[0].split(","):
                        entries = {k: Fraction(rng.randint(-3,3), rng.randrange(1,5))
                                   for k in product(*(range(dims[i]) for i in part)) if rng.randrange(4)}
                        data.append(entries)
                    original = deepcopy(data)
                    self.assertEqual(contract(expr, data, dimensions=dims), dense(expr, data, dims))
                    self.assertEqual(data, original)

    def test_repeated_labels_opt_in(self):
        dims = dict(i=2, j=2)
        matrix = {(0, 0): 5, (1, 0): 9, (1, 1): -2}
        vector = {(0,): 2, (1,): 3}
        for expr, data in [("ii->i", [matrix]), ("ij->i",[matrix]), ("i,i,i->", [vector]*3),
                           ("ij,i,j->i", [matrix, vector, vector]),
                           ("ij,ij,ji->ji", [matrix, matrix, matrix])]:
            cells = {k: v for k, v in dims.items() if k in expr}
            with self.subTest(expr=expr):
                with self.assertRaises(ValueError):
                    contract(expr, data, dimensions=cells)
                self.assertEqual(contract(expr, data, dimensions=cells, strict=False),
                                 dense(expr, data, cells))

    def test_sparse_join_does_not_expand_dimensions(self):
        n = 10**9
        x = {(i, i): i + 1 for i in range(40)}
        r = contract("ij,jk->ik", [x, x], dimensions=dict(i=n, j=n, k=n), max_operations=1000)
        self.assertEqual(r, {(i, i): (i+1)**2 for i in range(40)})
        out = contract("a,b,ab->", [{(i,):1 for i in range(40)}]*2+[x],
                       dimensions=dict(a=n,b=n), max_entries=40)
        self.assertEqual(out, {():sum(range(1,41))})

    def test_sympy_mixed_terms_and_cancellation(self):
        x = sp.Symbol("x")
        a = {(0,):sp.I*x, (1,):sp.Rational(1, 3)}
        self.assertEqual(contract("i,i->", [a, a], dimensions={"i":2}),
                         {():sp.Rational(1, 9)-x**2})
        b = {(0,):1, (1,):-3*sp.I*x}
        self.assertEqual(contract("i,i->", [a, b], dimensions={"i":2}), {})
        f = dict(expression="i,i->", dimensions={"i":2}, real_symbols=["a","b"], operands=[
            [[[0],"a+b"],[[1],"a**2-b**2"]], [[[0],"a-b"],[[1],-1]]])
        self.assertEqual(analyze_contraction(f)["result"], [])
        f["operands"][1][1][1] = 1
        self.assertEqual(analyze_contraction(f)["result"], [[[], "2*a**2 - 2*b**2"]])

    def test_invalid_layout_or_expression(self):
        for expr in (None, "ii", "i->x", "ii->ii", "i,j->i", "ij,jk,jl->ikl",
                     "i...i->", "i->->", "i,$->i", "ii->i"):
            with self.subTest(expr=expr), self.assertRaises(ValueError):
                canonicalize_indices(expr)
        for dims, entries in [({}, [{}]), (dict(i=2), []), (dict(i=0),[{}]),
                              (dict(i=True),[{}]), (dict(i=2,j=3),[{}]),
                              (dict(i=2), [{(2,):1}]), (dict(i=2), [{(True,):1}]),
                              (dict(i=2), [{(-1,):1}]), (dict(i=2), [{():1}])]:
            with self.subTest(entries=entries), self.assertRaises(ValueError):
                contract("i->i",entries,dimensions=dims)
        for val in (False, "1", 1.1, 1j, sp.Symbol("p", commutative=False),
                    sp.oo, sp.Float("1.2"), sp.Symbol("x")+sp.Float(0.4)):
            with self.subTest(val=val), self.assertRaises(ValueError):
                contract("i->i", [{(0,):val}], dimensions={"i":1})

    def test_portable_input_is_strict(self):
        for changes in (dict(real_symbols=["x","x"]),dict(extra=1),dict(operands=["x","y"]),
                        dict(operands=[[],[]]),dict(strict=1),dict(max_entries=False)):
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                analyze_contraction({**example("quartic"), **changes})
        config = example("quartic")
        config["dimensions"]["a"] = 4
        with self.assertRaises(ValueError):
            analyze_contraction(config)
        for value in [True, 1.0, "1.3", "1/0", "10**9999", "bogus"]:
            c = example("trace")
            c["operands"][0][0][1] = value
            with self.subTest(value=value), self.assertRaises(ValueError):
                analyze_contraction(c)
        for value in ["undeclared", "open('x')", "1/lam", "lam**0.5"]:
            c = example("quartic")
            c["tensors"]["quartic"][0][1] = value
            with self.subTest(value=value), self.assertRaises(ValueError):
                analyze_contraction(c)
        c = example("trace")
        c["operands"][0].append([[0,0], 0])
        with self.assertRaises(ValueError):
            analyze_contraction(c)

    def test_operation_support_and_degree_limits(self):
        for kwargs in (dict(max_entries=1),dict(max_operations=2),dict(max_degree=1)):
            report = analyze_contraction({**example("quartic"), **kwargs})
            self.assertEqual(report["status"], "partial")
            self.assertIsNone(report["result"])
            self.assertTrue(report["diagnostics"])
        with self.assertRaises(ResourceLimit):
            contract("i,j->ij", [{(0,):1,(1,):1}]*2, dimensions=dict(i=2,j=2), max_entries=3)
        with self.assertRaises(ResourceLimit):
            contract("i->i", [{(0,):1 << 8193}], dimensions={"i":1})
        with self.assertRaises(ResourceLimit):
            contract("i->i", [{(0,):1}], dimensions={"i":1}, max_operations=1)

    def test_standard_library_mode(self):
        code = """import sys
from physics_core.contractions import analyze_contraction
assert analyze_contraction(dict(expression='i,i->',dimensions={'i':1},
   operands=[[[[0],2]],[[[0],'1/3']]]))['result'] == [[[], '2/3']]
assert 'sympy' not in sys.modules"""
        subprocess.run([sys.executable, "-S", "-B", "-c", code], check=True,
                       cwd=files("physics_core").parent, capture_output=True, text=True)


if __name__ == "__main__":
    unittest.main()
