# MATLAB Optimization Runner (Unconstrained Quasi-Newton)

This software solves **unconstrained optimization** problems of the form:

\[
\min_{x \in \mathbb{R}^n} f(x)
\]

using quasi-Newton methods with **Strong Wolfe line search**.

---

## 1) Requirements
- MATLAB 
- Your problem must provide:
  - objective function `f_x(x)`
  - gradient function `g_x(x)`

---

## 2) Problem Definition (Required Files)

Create a folder that contains **exactly these two MATLAB files**:

### `f_x.m` (objective)
```matlab
function fval = f_x(x)
    fval = x(1)^2 + x(2)^2;
end
```

### `g_x.m` (gradient)
```matlab
function g = g_x(x)
    g = [2*x(1); 2*x(2)];
end
```

✅ Save both files in the **same folder**.

---

## 3) How to Run
Run the main script (or function) and follow the prompts. The program will ask for:

1. Full folder path containing `f_x.m` and `g_x.m`
2. Problem dimension `n`
3. Initial point `x0` (press Enter to use zeros)
4. `max_iter` (default: 500)
5. `gradient_tolerance` (default: 1e-6)
6. `alpha0` initial step size (default: 1.0)
7. Strong Wolfe parameters:
   - `c1` (default: 1e-4)
   - `c2` (default: 0.9)
   - `max_ls_iter` (default: 20)
8. Show iteration history? (0/1)
9. Choose method:
   - BFGS
   - DFP
   - SR1
   - Broyden (fixed φ) → you will also enter `phi` (default: 0.5)

> **Note:** In the console menu, Broyden may appear as “Broyden (fixed phi)”. The symbol `φ` refers to the same `phi` parameter.

---

## 4) Example Run (Console)
```text
=== MATLAB Optimization Runner (Custom f_x / g_x) ===
Enter full folder path containing f_x.m and g_x.m:
> C:\Users\ostad\Desktop\my_problem

Enter dimension n:
> 2

Enter initial point x0 as a vector (press Enter for zeros):
> [0.1, 1.2]

Maximum iterations [500]: 450
Gradient tolerance [1e-6]: 1e-7
Initial step alpha0 [1.0]: 1.1

Wolfe line-search parameters (current):
  c1       = 1.0e-04
  c2       = 0.90
  max_ls   = 20
Change Wolfe parameters? (1 = yes, 0 = no) [0]: 1

Enter custom Wolfe parameters:
  Armijo parameter c1 [1e-4]: 1e-3
  Curvature parameter c2 [0.9]: 0.92
  Max line-search iterations [20]: 25

Show history? (0 = no, 1 = yes) [0]: 1

  1) BFGS
  2) DFP
  3) SR1
  4) Broyden (fixed phi)

Choose method:
Enter number [1-4]: 4
phi [0.5]: 0.4
```

---

## 5) Output

### If History = ON
You will see per-iteration logs such as:
```text
[Broyden phi=0.40] k=1 f=1.450e-02 ||g||=2.408e-01 alpha=5.50e-01
x = [ 0.1000000 1.2000000 ]
...
```

### Final Summary (Always)
```text
===== Result =====
Method           : Broyden
Status           : tol_grad
Iterations       : 8
f(x*)            : 1.45e-16
||grad f(x*)||   : 2.41e-08
Time (sec)       : 4.186
x*               : [1.0e-9, 1.2e-8]
```

#### Status values
- `tol_grad` → converged: `||grad|| <= gradient_tolerance`
- `max_iter` → stopped: reached maximum iterations
- `ls_fail`  → stopped: line search failed to find an acceptable step

---

## 6) Notes / Tips
- Make sure gradients are correct; incorrect gradients can prevent convergence.
- For nonconvex problems, SR1/Broyden may behave differently than BFGS.
- If line search fails, try:
  - smaller `alpha0`
  - larger `max_ls_iter`
  - adjusting Wolfe parameters (typical: `c1=1e-4`, `c2=0.9`)

---

## 7) Supported Methods
- **BFGS** 
- **DFP**
- **SR1** (may skip updates if a denominator becomes too small)
- **Broyden class (fixed phi)**

---
