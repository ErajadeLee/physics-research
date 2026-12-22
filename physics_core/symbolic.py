# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Optional SymPy extension. Shared exact input language and block transformations."""
from __future__ import annotations

import ast
import keyword
import re
from fractions import Fraction
from functools import lru_cache

try:
    import sympy as sp
except ImportError as exc:
    raise ImportError("Exact basis transformations require SymPy 1.13 or 1.14.") from exc

from .finite import Cyclotomic
from .schema import check_keys
from .tensors import decode_exact


@lru_cache(maxsize=8192)
def _convert(value):
    if isinstance(value, Fraction):
        return sp.Rational(value.numerator, value.denominator)
    if isinstance(value, Cyclotomic):
        angle = 2 * sp.pi / value.order
        return sp.expand(sum(_convert(c) * (sp.cos(k*angle) + sp.I*sp.sin(k*angle))
                             for k, c in enumerate(value.coefficients) if c))
    return sp.Integer(value)


def exact(value):
    """Convert the compiler's rational/cyclotomic numbers without float rounding."""
    return _convert(decode_exact(value))


def parse_expression(value, symbols=None):
    """Read arithmetic only: never evaluate Python or use sympify on input text."""
    if isinstance(value, sp.Basic):
        return value
    if type(value) in (int, float):
        result = sp.Integer(value) if type(value) is int else sp.Float(value)
    elif isinstance(value, (dict, Fraction, Cyclotomic)):
        result = exact(value)
    elif isinstance(value, str):
        if len(value) > 4096:
            raise ValueError('A spectrum expression may contain at most 4096 characters.')
        names = {'I': sp.I, 'pi': sp.pi, **(symbols or {})}
        functions = {'sqrt': sp.sqrt, 'conjugate': sp.conjugate, 're': sp.re, 'im': sp.im,
                     'sin': sp.sin, 'cos': sp.cos}
        count = 0

        def read(node):
            nonlocal count
            count += 1
            if count > 512:
                raise ValueError('Spectrum expression is too complex.')
            if isinstance(node, ast.Constant) and type(node.value) in (int, float):
                return parse_expression(node.value)
            if isinstance(node, ast.Name) and node.id in names:
                return names[node.id]
            if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
                return read(node.operand) * (-1 if isinstance(node.op, ast.USub) else 1)
            if isinstance(node, ast.BinOp):
                left, right = read(node.left), read(node.right)
                if isinstance(left, sp.Rational) and isinstance(right, sp.Rational):
                    bits = max(abs(int(left.p)).bit_length(), int(left.q).bit_length(),
                               abs(int(right.p)).bit_length(), int(right.q).bit_length())
                    projected = bits * (float(abs(right)) if isinstance(node.op, ast.Pow) else 2)
                    if projected > 16384:
                        raise ValueError('A spectrum expression exceeds the exact-number size limit.')
                if isinstance(node.op, ast.Add): return left + right
                if isinstance(node.op, ast.Sub): return left - right
                if isinstance(node.op, ast.Mult): return left * right
                if isinstance(node.op, ast.Div): return left / right
                if isinstance(node.op, ast.Pow) and right.is_number and abs(right) <= 64:
                    return left ** right
            if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
                    and node.func.id in functions and len(node.args) == 1 and not node.keywords):
                return functions[node.func.id](read(node.args[0]))
            raise ValueError('Use known parameter names and arithmetic (+,-,*,/,**,sqrt,I,conjugate,re,im).')

        try:
            result = read(ast.parse(value, mode='eval').body)
        except (SyntaxError, RecursionError) as error:
            raise ValueError('Invalid spectrum arithmetic expression.') from error
    else:
        raise ValueError('A spectrum value must be a number or an arithmetic expression.')
    if result.has(sp.zoo, sp.nan, sp.oo, -sp.oo):
        raise ValueError('Spectrum expressions must be finite.')
    return result


def zero(value):
    return value == 0 or sp.simplify(sp.expand_complex(value)) == 0


def exact_scalar(value, symbols=None):
    """Strict arithmetic subset for exact algebraic scalars and linear relations."""
    if type(value) is int and value.bit_length() <= 4096:
        return sp.Integer(value)
    if not isinstance(value, str) or len(value) > 1024 or not value.strip():
        raise ValueError("Use exact integers, fractions, I and square roots. Floats are not accepted.")
    symbols = symbols or {}
    try:
        tree = ast.parse(value.strip(), mode="eval")
    except (SyntaxError, RecursionError) as exc:
        raise ValueError("Invalid exact flavour expression.") from exc
    if len(list(ast.walk(tree))) > 128:
        raise ValueError("Flavour expression is too large.")
    # Keep expressions affine in real parameters. Disallow powers with
    # parameter-dependent exponents and large intermediate integer growth.
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and type(node.value) is not int:
            raise ValueError("Floating-point values are not exact. Use p/q or I.")
        if isinstance(node, ast.Name) and node.id not in {"I", "sqrt", "conjugate"} | symbols.keys():
            raise ValueError(f"Unknown flavour symbol {node.id!r}.")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            e = node.right
            simple = isinstance(e, ast.Constant) and type(e.value) is int and e.value in (0, 1, 2)
            # SymPy prints nested square roots as, e.g., 2**(3/4).
            root = (isinstance(e, ast.BinOp) and isinstance(e.op, ast.Div)
                    and isinstance(e.left, ast.Constant) and isinstance(e.right, ast.Constant)
                    and type(e.left.value) is int and type(e.right.value) is int
                    and e.right.value in (2, 4, 8, 16, 32, 64) and 0 < e.left.value <= 2*e.right.value)
            if not (simple or root):
                raise ValueError("Use small integer powers or bounded powers of square roots.")
            if any(isinstance(item, ast.Pow) for item in ast.walk(node.left)):
                raise ValueError("Nested powers are unsupported.")
        if isinstance(node, ast.Call) and (not isinstance(node.func, ast.Name)
                or node.func.id not in ("sqrt", "conjugate") or node.keywords):
            raise ValueError("Only sqrt and conjugate are supported in flavour arithmetic.")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div):
            if any(isinstance(x, ast.Name) and x.id in symbols for x in ast.walk(node.right)):
                raise ValueError("Parameter-dependent denominators are unsupported.")
    result = parse_expression(value.strip(), symbols).expand()
    if result.has(sp.Float) or result.is_finite is False:
        raise ValueError("Expected finite exact flavour values.")
    if result.free_symbols:
        try:
            affine = sp.Poly(result, *sorted(result.free_symbols, key=str))
        except sp.PolynomialError as exc:
            raise ValueError("Use affine relations in real symbols.") from exc
        if affine.total_degree() > 1:
            raise ValueError("Use affine relations in real symbols.")
    return result


def flavour_symbols(names):
    if not isinstance(names, list) or any(not isinstance(name, str)
            or not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]{0,63}", name)
            or name in {"I", "sqrt", "conjugate", "pi", "re", "im", "sin", "cos"}
            or keyword.iskeyword(name) or name.startswith("c_") for name in names):
        raise ValueError("real_symbols requires plain non-reserved names, without a c_ prefix.")
    if len(set(names)) != len(names):
        raise ValueError("Duplicate real_symbols entry.")
    return {name: sp.Symbol(name, real=True) for name in names}


def rotation_matrix(blocks, rotations):
    check_keys(rotations, {b["id"] for b in blocks}, "Rotations by block ID")
    pieces = []
    for block in blocks:
        n, key = block["size"], block["id"]
        if key not in rotations:
            pieces.append(sp.eye(n))
            continue
        rows = rotations[key]
        if not isinstance(rows, list) or len(rows) != n or any(
                not isinstance(row, list) or len(row) != n for row in rows):
            raise ValueError(f"Rotation of {key} requires a {n} by {n} matrix.")
        mat = sp.Matrix([[exact_scalar(x) for x in row] for row in rows])
        if block["reality"] == "real" and any(not zero(sp.im(x)) for x in mat):
            raise ValueError(f"Real block {key} requires a real orthogonal rotation.")
        if any(not zero(x) for x in mat.H*mat - sp.eye(n)):
            raise ValueError(f"Rotation of {key} must be unitary.")
        pieces.append(mat)
    return sp.diag(*pieces)


class BasisTransform:
    """Exact blockwise change of coordinates, with old fields = U new fields."""
    __slots__ = ("_basis", "_matrix", "_id")

    def __init__(self, basis, rotations):
        self._bind(basis, rotation_matrix(basis.blocks, rotations))

    def _bind(self, basis, matrix):
        from .model import source_digest
        self._basis = basis
        self._matrix = sp.ImmutableMatrix(matrix)
        self._id = source_digest({"schema": "physics_core.transform.v1", "basis_id": basis.basis_id,
                                  "matrix": [[str(v) for v in row] for row in self._matrix.tolist()]})

    @property
    def matrix(self):
        self._basis.model.assert_current()
        return self._matrix

    @property
    def transform_id(self):
        return self._id

    @property
    def basis_id(self):
        return self._basis.basis_id

    def _shape(self, data, cols):
        n = self.matrix.rows
        if isinstance(data, sp.MatrixBase):
            if data.shape != (n, cols) or any(v.has(sp.Float, sp.zoo, sp.oo, -sp.oo, sp.nan) for v in data):
                raise ValueError(f"Expected a finite exact {n} by {cols} matrix.")
            return data
        if (cols == 1 and isinstance(data, (tuple, list)) and len(data) == n
                and all(not isinstance(v, (list, tuple)) for v in data)):
            return sp.Matrix(n, 1, [exact_scalar(v) for v in data])
        if not isinstance(data, (list, tuple)) or len(data) != n or any(
                not isinstance(row, (list, tuple)) or len(row) != cols for row in data):
            raise ValueError(f"Expected an exact {n} by {cols} matrix.")
        return sp.Matrix(n, cols, [exact_scalar(v) for row in data for v in row])

    def vector(self, values):
        """Convert old components (e.g. one internal component of a VEV) to new coordinates."""
        return (self.matrix.H * self._shape(values, 1)).applyfunc(sp.simplify)

    def bilinear(self, matrix, *, conjugated=True):
        """Transform coefficients of phi^dagger M phi or phi^T M phi."""
        if type(conjugated) is not bool:
            raise ValueError("conjugated must be a boolean.")
        u = self.matrix
        m = self._shape(matrix, u.rows)
        return ((u.H if conjugated else u.T) * m * u).applyfunc(sp.simplify)

    def _with_matrix(self, matrix):
        # Products and inverses of previously validated matrices stay in their blocks.
        result = object.__new__(type(self))
        result._bind(self._basis, matrix.applyfunc(sp.simplify))
        return result

    def inverse(self):
        return self._with_matrix(self.matrix.H)

    def then(self, other):
        if not isinstance(other, BasisTransform) or other.basis_id != self.basis_id:
            raise ValueError("Composition requires the same canonical basis.")
        return self._with_matrix(self.matrix * other.matrix)
