# GATE Control Lab

**Live site: https://shivabhumika.github.io/gate-control-lab/**

A free, open-source study tool for the **frequency-response** part of GATE Control Systems:
Nyquist stability criterion, Bode plots, gain and phase margins, range of K and the principle of the argument.
Type any open-loop transfer function and get the plot **and** the full worked solution, step by step, the way you would write it in the exam.

It runs entirely in the browser — phone, tablet or laptop. No installation, no sign-in, no internet needed once the page is open.

## What's inside

| Tab | What you can do |
|---|---|
| **Nyquist** | Complete Nyquist plot including the mirror half and the ∞-radius arcs from jω-axis poles. Counts encirclements of −1 and applies **Z = P + N**, then cross-checks with the closed-loop poles. Drag the ω cursor to see L(jω) and the vector 1 + L(jω). |
| **Bode & margins** | Exact and straight-line (asymptotic) magnitude, phase with −180° lines, corner frequencies, and GM/PM marked on the plot. |
| **Range of K** | Z(K) for every K in a range, the stable intervals, critical gains, and the "slide −1/K along the real axis" picture. Works with transport delay too. |
| **Principle of argument** | Draw any F(s), choose a circle or the Nyquist D-contour, and watch N = Z − P happen. One click turns F into 1 + G(s)H(s). |
| **GATE practice** | Unlimited auto-generated PYQ-style questions (encirclements, plot identification, GM, PM, range of K, system type) with explanations. |
| **Notes & roadmap** | Formula sheet and a study roadmap matched to NPTEL, Nise and Ogata. |

### Typing transfer functions

```
K/(s(s+1)(s+2))          implicit multiplication works
10(s+2)/(s(s+1)(s^2+4s+8))
K*(1-s)/(1+s)            non-minimum phase
K/(s^2(s+1))             ^ or ** for powers
```

If `K` does not appear, it multiplies the whole G(s)H(s). Use the **Delay T** box for e^(−sT).

## Run it on your own computer

1. Click **Code → Download ZIP** on this page and unzip it.
2. Double-click `index.html`. That's it.

A Python desktop version with the same engine is in [`python/`](python/) (needs Python with numpy and matplotlib).

## Project layout

```
index.html          page layout and styles
engine.js           the maths: parser, root finder, Nyquist contour, margins, K-sweep, quiz generator
ui.js               plots (plain <canvas>, no libraries) and all interaction
tests/              engine checks against textbook answers:  node tests/test_engine.js
python/             desktop app (Tkinter + matplotlib)
```

No frameworks, no build step, no dependencies — open the files and read them.

## Contributing

Ideas that would help other aspirants:

- Root locus tab
- Routh–Hurwitz table generator
- Nichols chart
- Lead/lag compensator design
- Time response (overshoot, settling time) from the closed loop
- More question types and a timed mock mode
- Hindi and other language labels

Open an issue to discuss, or send a pull request. Please run `node tests/test_engine.js` before submitting changes to `engine.js`.

## Disclaimer

Results are computed numerically. Always solve on paper first and use this tool to check your work.

## Licence

[MIT](LICENSE) — free to use, copy, modify and share. Please keep the copyright notice.
