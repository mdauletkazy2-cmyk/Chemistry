# Chemistry Solver

A small CLI program for solving complex chemistry tasks such as molar mass calculation and balancing chemical equations.

## Features
- **Molar mass calculation** from chemical formulas.
- **Equation balancing** using linear algebra.

## Usage

```bash
python3 chem_solver.py molar-mass H2SO4
python3 chem_solver.py balance "H2 + O2 -> H2O"
```

## Notes
- The atomic weight table includes common elements. Extend `ATOMIC_WEIGHTS` in `chem_solver.py` as needed.
- Parentheses are supported in formulas, e.g., `Ca(OH)2`.
