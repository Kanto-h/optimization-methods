# Optimization Methods

Course labs on numerical optimization.

## 01-one-dimensional

Minimization of `G(x) = |3x² + 5x − 4| + 3` on `[0, 1]`:

- analytical solution with SymPy (minimum at x = 0.59067);
- brute force;
- Davies–Swann–Campey method for bracketing the minimum;
- dichotomy and golden section search.

The number of function evaluations and the running time are compared for each method.

## 02-ackley-function

Minimization of the two-dimensional Ackley function, a classic multimodal test function:

- 3D surface and contour plots;
- analytical gradient with SymPy;
- Hooke–Jeeves pattern search, gradient descent and the Cauchy method (steepest descent);
- comparison over several start points, tolerances and step sizes, with optimization paths on the contour map.

With a large step gradient descent often hits the 2000-iteration limit, while Hooke–Jeeves and the Cauchy method stop in 2–20 iterations.

## Run

```
pip install -r requirements.txt
python 01-one-dimensional/main.py
jupyter notebook 02-ackley-function/ackley.ipynb
```
