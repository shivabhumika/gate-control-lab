# GATE Control Lab — Nyquist · Bode · Stability

An interactive desktop app for GATE (EE / EC / IN) control-systems preparation.
Type any open-loop transfer function and the app draws the **complete** Nyquist plot (including the
infinite-radius arcs), counts encirclements of −1 + j0, applies **Z = P + N**, and writes a step-by-step
solution in the same style as a GATE answer.

## Run it
* Double-click **Run_GATE_Control_Lab.bat**, or
* `python gate_control_lab.py`

Needs Python 3.8+ with `numpy` and `matplotlib` (`pip install numpy matplotlib`). Tkinter ships with Python.

## The six tabs
| Tab | What you practise |
|---|---|
| ① Nyquist & Stability | Full Nyquist contour, P, N, Z, real/imag-axis crossings, GM, PM, ω-cursor linked to a mini Bode plot, "Animate ω" |
| ② Bode & Margins | Exact vs straight-line asymptotes, corner-frequency table, GM/PM arrows, Nyquist ↔ Bode dictionary |
| ③ Stability vs K | Z(K) curve, stable range of K, the "slide −1/K" picture, critical gains |
| ④ Principle of Argument | Move a contour over poles/zeros of F(s), animate it, verify N = Z − P; "Use 1 + G(s)H(s)" |
| ⑤ GATE Practice | Endless PYQ-style questions in 7 topics with worked solutions and a score |
| ⑥ Notes & Roadmap | Formula sheet, classic results, traps, and a 7-day plan mapped to NPTEL / Neso / Nise / Ogata / PYQs |

## Typing transfer functions
```
K/(s*(s+1)*(s+2))            10(s+2)/(s(s+1)(s^2+4s+8))        K*(s+1)/(s*(s-1))
```
* `^` or `**` for powers, implicit multiplication is fine (`2s`, `(s+1)(s+2)`).
* `K` is the gain slider. If `K` is not in the expression, it multiplies the whole G(s)H(s).
* Time delay e^(−sT): use the **Delay T** box.
* The "GATE classics" drop-down has 12 ready-made examples (Type 0/1/2, open-loop unstable,
  conditionally stable, delay, jω-axis poles, non-minimum phase, all-pass).

## How the plot shows "infinity"
Inside the dashed circle the plot is true to scale. Outside it, the radius is squeezed so that
|L| = ∞ becomes the dotted outer circle. The squeeze only changes the radius, never the direction,
so the number of encirclements of −1 is exactly preserved. Untick "log-compress far field" to see
the raw plot, or use "Zoom near −1".

## Self-test
`python gate_control_lab.py --selftest out_folder` renders every tab and every quiz type to PNGs.
