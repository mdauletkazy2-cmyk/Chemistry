#!/usr/bin/env python3
"""Chemistry solver CLI.

Supports:
- Molar mass calculation from a chemical formula.
- Balancing chemical equations via linear algebra.
"""

from __future__ import annotations

import argparse
import math
import re
from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction
from typing import Dict, List, Tuple

# Basic atomic weights (g/mol). Extend as needed.
ATOMIC_WEIGHTS: Dict[str, float] = {
    "H": 1.008,
    "He": 4.0026,
    "Li": 6.94,
    "Be": 9.0122,
    "B": 10.81,
    "C": 12.011,
    "N": 14.007,
    "O": 15.999,
    "F": 18.998,
    "Ne": 20.180,
    "Na": 22.990,
    "Mg": 24.305,
    "Al": 26.982,
    "Si": 28.085,
    "P": 30.974,
    "S": 32.06,
    "Cl": 35.45,
    "Ar": 39.948,
    "K": 39.098,
    "Ca": 40.078,
    "Fe": 55.845,
    "Cu": 63.546,
    "Zn": 65.38,
    "Br": 79.904,
    "Ag": 107.8682,
    "I": 126.90447,
    "Ba": 137.327,
    "Hg": 200.592,
    "Pb": 207.2,
}

TOKEN_RE = re.compile(r"([A-Z][a-z]?|\(|\)|\d+)")


class FormulaError(ValueError):
    """Raised for invalid chemical formulas."""


@dataclass
class ParsedFormula:
    elements: Dict[str, int]


def tokenize(formula: str) -> List[str]:
    tokens = TOKEN_RE.findall(formula)
    if "".join(tokens) != formula:
        raise FormulaError(f"Invalid formula: {formula}")
    return tokens


def parse_formula(formula: str) -> ParsedFormula:
    tokens = tokenize(formula)
    stack: List[Dict[str, int]] = [defaultdict(int)]
    idx = 0

    while idx < len(tokens):
        token = tokens[idx]
        if token == "(":
            stack.append(defaultdict(int))
            idx += 1
        elif token == ")":
            if len(stack) == 1:
                raise FormulaError(f"Mismatched parentheses in {formula}")
            group = stack.pop()
            idx += 1
            multiplier = 1
            if idx < len(tokens) and tokens[idx].isdigit():
                multiplier = int(tokens[idx])
                idx += 1
            for element, count in group.items():
                stack[-1][element] += count * multiplier
        elif token.isdigit():
            raise FormulaError(f"Unexpected number at position {idx} in {formula}")
        else:
            element = token
            idx += 1
            count = 1
            if idx < len(tokens) and tokens[idx].isdigit():
                count = int(tokens[idx])
                idx += 1
            stack[-1][element] += count

    if len(stack) != 1:
        raise FormulaError(f"Mismatched parentheses in {formula}")

    return ParsedFormula(elements=dict(stack[0]))


def molar_mass(formula: str) -> float:
    parsed = parse_formula(formula)
    mass = 0.0
    for element, count in parsed.elements.items():
        if element not in ATOMIC_WEIGHTS:
            raise FormulaError(f"Unknown element: {element}")
        mass += ATOMIC_WEIGHTS[element] * count
    return mass


def parse_equation(equation: str) -> Tuple[List[str], List[str]]:
    if "->" in equation:
        left, right = equation.split("->", 1)
    elif "=" in equation:
        left, right = equation.split("=", 1)
    else:
        raise FormulaError("Equation must contain '->' or '='")

    reactants = [part.strip() for part in left.split("+") if part.strip()]
    products = [part.strip() for part in right.split("+") if part.strip()]

    if not reactants or not products:
        raise FormulaError("Equation must have reactants and products")

    return reactants, products


def build_matrix(reactants: List[str], products: List[str]) -> Tuple[List[str], List[List[Fraction]]]:
    species = reactants + products
    element_set = set()
    parsed = []
    for specie in species:
        formula = parse_formula(specie)
        parsed.append(formula)
        element_set.update(formula.elements.keys())

    elements = sorted(element_set)
    matrix: List[List[Fraction]] = []

    for element in elements:
        row: List[Fraction] = []
        for i, specie in enumerate(species):
            count = parsed[i].elements.get(element, 0)
            if i >= len(reactants):
                count *= -1
            row.append(Fraction(count))
        matrix.append(row)

    return elements, matrix


def gaussian_elimination(matrix: List[List[Fraction]]) -> List[List[Fraction]]:
    rows = len(matrix)
    cols = len(matrix[0]) if rows else 0
    mat = [row[:] for row in matrix]
    r = 0

    for c in range(cols):
        pivot = None
        for i in range(r, rows):
            if mat[i][c] != 0:
                pivot = i
                break
        if pivot is None:
            continue
        mat[r], mat[pivot] = mat[pivot], mat[r]
        pivot_val = mat[r][c]
        mat[r] = [value / pivot_val for value in mat[r]]
        for i in range(rows):
            if i != r and mat[i][c] != 0:
                factor = mat[i][c]
                mat[i] = [
                    mat[i][j] - factor * mat[r][j]
                    for j in range(cols)
                ]
        r += 1
        if r == rows:
            break

    return mat


def find_nullspace_vector(matrix: List[List[Fraction]]) -> List[int]:
    if not matrix:
        return [1]

    rows = len(matrix)
    cols = len(matrix[0])
    rref = gaussian_elimination(matrix)

    pivot_cols = set()
    for i in range(rows):
        row = rref[i]
        for j, val in enumerate(row):
            if val == 1:
                if all(rref[i][k] == 0 for k in range(j)):
                    pivot_cols.add(j)
                    break

    free_cols = [c for c in range(cols) if c not in pivot_cols]
    if not free_cols:
        raise FormulaError("Equation appears to be already balanced or invalid")

    free_col = free_cols[-1]
    solution = [Fraction(0) for _ in range(cols)]
    solution[free_col] = Fraction(1)

    for i in range(rows - 1, -1, -1):
        row = rref[i]
        pivot_col = None
        for j, val in enumerate(row):
            if val == 1 and all(row[k] == 0 for k in range(j)):
                pivot_col = j
                break
        if pivot_col is None:
            continue
        total = Fraction(0)
        for j in range(pivot_col + 1, cols):
            total += row[j] * solution[j]
        solution[pivot_col] = -total

    denominators = [value.denominator for value in solution if value != 0]
    lcm = 1
    for d in denominators:
        lcm = lcm * d // math.gcd(lcm, d)
    scaled = [int(value * lcm) for value in solution]

    gcd_all = 0
    for value in scaled:
        gcd_all = math.gcd(gcd_all, abs(value))
    if gcd_all == 0:
        gcd_all = 1

    return [value // gcd_all for value in scaled]


def format_balanced(reactants: List[str], products: List[str], coeffs: List[int]) -> str:
    left_coeffs = coeffs[: len(reactants)]
    right_coeffs = coeffs[len(reactants) :]

    def format_side(parts: List[str], values: List[int]) -> str:
        formatted = []
        for coeff, specie in zip(values, parts):
            if coeff == 1:
                formatted.append(specie)
            else:
                formatted.append(f"{coeff}{specie}")
        return " + ".join(formatted)

    return f"{format_side(reactants, left_coeffs)} -> {format_side(products, right_coeffs)}"


def balance_equation(equation: str) -> str:
    reactants, products = parse_equation(equation)
    _, matrix = build_matrix(reactants, products)
    coeffs = find_nullspace_vector(matrix)
    return format_balanced(reactants, products, coeffs)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="CLI program for solving complex chemistry tasks.",
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    mass_parser = subparsers.add_parser("molar-mass", help="Calculate molar mass")
    mass_parser.add_argument("formula", help="Chemical formula, e.g., H2SO4")

    balance_parser = subparsers.add_parser("balance", help="Balance a chemical equation")
    balance_parser.add_argument("equation", help="Equation, e.g., H2 + O2 -> H2O")

    return parser


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()

    if args.command == "molar-mass":
        mass = molar_mass(args.formula)
        print(f"{args.formula}: {mass:.3f} g/mol")
    elif args.command == "balance":
        balanced = balance_equation(args.equation)
        print(balanced)


if __name__ == "__main__":
    main()
