# Potential Flow

Two-dimensional potential flow by superposition of uniform flow, sources, sinks, vortices and doublets. The examples include a Rankine oval, a spiral sink, flow around a cylinder with and without circulation, and a Joukowski airfoil.

- [MATLAB](matlab/) — Revised versions of my potential flow exercises.
- [Python](python/) — NumPy implementations and tests.
- [Notes](notes/potential_flow.md) — Equations and sign conventions.
- [Notebook](notebooks/potential_flow.ipynb) — Mix flows and integrate the pressure on a cylinder.

| Calculation | MATLAB | Python |
|---|---|---|
| Superposition | [flowfield](matlab/flowfield.m) | [flowfield](python/potential_flow/flow.py) |
| Circular cylinder | [cylinder_flow](matlab/cylinder_flow.m) | [cylinder](python/potential_flow/flow.py) |
| Joukowski transformation | [joukowski](matlab/joukowski.m) | [joukowski](python/potential_flow/joukowski.py) |

Angles are in degrees. Positive circulation is clockwise. A negative source strength gives a sink.

## MATLAB

From the `matlab` folder, run `examples` for the plots and `check_flow` for the numerical checks.

## Python 3.10+

```sh
python -m pip install -e ".[plot]"
python -m potential_flow
python -m unittest discover -s python/tests
```

For Jupyter, install `".[notebook]"` in place of `".[plot]"` and run `jupyter lab notebooks/potential_flow.ipynb`.

## Use and attribution

These examples are intended for education and numerical experimentation. The [MIT License](LICENSE) covers the original code, including notebook code cells. Original notes, notebook text and illustrations by Abhiyan Paudel are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Third-party material retains its original terms.
