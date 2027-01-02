# Equilibria of the FitzHugh-Nagumo equations with radii polynomials

The FitzHugh-Nagumo equations are a simple model of the electrical activity of a neuron. This repository proves the existence of their equilibria with the help of the computer, and follows one equilibrium while a parameter changes.

## The equations

```math
\dot x=x\,(x-a)(1-x)-y,\qquad \dot y=\varepsilon\,(x-g\,y),\qquad a=5,\quad \varepsilon=1 .
```

The point $(0,0)$ is always an equilibrium. For $g>1/4$ there are two more, with

```math
x=3\pm\sqrt{4-\tfrac1g},\qquad y=\frac xg .
```

They appear together at $g=1/4$. The exact formula makes it possible to check the method.

## The method

Newton's method gives an approximate equilibrium $\bar u$. Let $A$ be an approximate inverse of the matrix $Df(\bar u)$. The first equation is a polynomial of degree 3, so the radii polynomials also have degree 3:

```math
p_i(\rho)=Z_{3,i}\,\rho^3+Z_{2,i}\,\rho^2+(Z_{1,i}-1)\,\rho+Y_i ,\qquad i=1,2 .
```

$Y$ measures how well $\bar u$ solves the equations, $Z_1$ how good the inverse $A$ is, and $Z_2$, $Z_3$ bound the second and third derivatives.

**Theorem.** If $p_1(\rho)<0$ and $p_2(\rho)<0$, there is exactly one equilibrium at a distance less than $\rho$ from $\bar u$, in the maximum norm.

The coefficients are computed with interval arithmetic, which makes the conclusion a proof.

## Results

<p align="center"><img src="figure.png" width="720" alt="Phase plane, and the equilibria for all g with their stability"></p>

(a) The phase plane for $g=2$. The three equilibria are the points where the blue and the orange curves cross. The separatrix consists of the two paths that end in the saddle. It divides the plane into the points that go to one stable equilibrium and those that go to the other. (b) The coordinate $x$ of all equilibria against $g$. Two of them appear at the fold, $g=1/4$. The upper one is unstable at first and becomes stable in a Hopf bifurcation at $g=0.2665$, where the trace of the matrix of derivatives is zero.

The program starts at $g=2$ and decreases $g$ by 0.05. It proves the 35 equilibria down to $g=0.3$. Some of them:

| $g$ | $x$ | $y$ | Smallest radius | Largest radius |
|---:|---:|---:|---:|---:|
| 2 | 1.129171306613029 | 0.564585653306515 | 2.9e-17 | 0.595 |
| 1.5 | 1.174258141649446 | 0.782838761099631 | 9.4e-17 | 0.621 |
| 1 | 1.267949192431123 | 1.267949192431123 | 1.0e-16 | 0.675 |
| 0.5 | 1.585786437626905 | 3.171572875253810 | 2.5e-16 | 0.539 |
| 0.3 | 2.183503419072274 | 7.278344730240913 | 9.8e-16 | 0.437 |

The smallest radius is a proved bound for the error. There is no other equilibrium inside the largest one.

## Files

| File | Contents |
|:---|:---|
| `fhn_equilibria.py` | the proof in Python, with ball arithmetic (Arb, through python-flint) |
| `figure.py` | draws `figure.png` |
| `plotstyle.py` | the look of the figure |
| `newton.m`<br>`myfunction.m`<br>`function_df.m` | Newton's method in MATLAB |
| `int_Radii.m`<br>`int_myfunction.m`<br>`int_function_df.m` | the proof in MATLAB, with INTLAB |
| `int_Radii_bis.m` | repeats the proof while $g$ decreases by 0.05 |
| `FitzHugh_Nagumo.zip` | the MATLAB files together |

## How to run

In Python:

```
pip install numpy matplotlib python-flint
python fhn_equilibria.py
python figure.py
```

In MATLAB with [INTLAB](https://www.tuhh.de/ti3/rump/intlab/):

```
x = newton([1; 0], 20, 2);
I = int_Radii(x, 2)
int_Radii_bis([1; 0], 20, 2)
```

## References

1. R. FitzHugh, *Impulses and physiological states in theoretical models of nerve membrane*, Biophysical Journal 1 (1961), 445-466.
2. J. Nagumo, S. Arimoto and S. Yoshizawa, *An active pulse transmission line simulating nerve axon*, Proceedings of the IRE 50 (1962), 2061-2070.
3. S. Day, J.-P. Lessard and K. Mischaikow, *Validated continuation for equilibria of PDEs*, SIAM Journal on Numerical Analysis 45 (2007), 1398-1424.

## See also

[Lorenz-Equilibria-Radii-Polynomials](https://github.com/Abdoulaye2210/Lorenz-Equilibria-Radii-Polynomials): the same method for the Lorenz equations, where the polynomials have degree 2.

## License

© 2026 Abdoulaye Thiam. The programs, the data, the tables and the figures of this repository are under the [Creative Commons Attribution 4.0 International license](https://creativecommons.org/licenses/by/4.0/) (CC BY 4.0), see the file `LICENSE`. Everybody may use, change and share them, on the condition that the author is named.

## Author

Abdoulaye Thiam, Department of Mathematics, Allen University, Columbia, South Carolina, USA. [ORCID 0009-0009-0731-0718](https://orcid.org/0009-0009-0731-0718)
