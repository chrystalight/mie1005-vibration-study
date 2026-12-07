# Theory of Vibration — Interactive Study Site

A small, no-build static website for the **second half of MIE1005 (Theory of Vibration)**: continuous systems and the dynamic finite-element method. Seven interactive lessons, each with live canvas animations, a Khan-Academy-style quiz with instant feedback, and a step-by-step worked problem.

**Open `index.html`** (double-click, or via the GitHub Pages URL). No build step, no frameworks — plain HTML/CSS/JS. Google Fonts and [KaTeX](https://katex.org/) (for the maths) load from a CDN, so an internet connection is needed for fonts and equation rendering.

## Blocks
1. **Strings & the wave equation** — separation of variables, boundary conditions, mode mixing (Inman §6.1–6.2)
2. **Bars & shafts** — same wave equation, new `c`; fixed/free/end-inertia BCs (§6.3–6.4)
3. **Euler–Bernoulli beams** — a BC picker that builds the characteristic equation and mode shapes live (§6.5)
4. **Damping & forced response** — modes as SDOF oscillators, modal damping, Duhamel (§6.7–6.8)
5. **FEM for bars** — shape functions, assembly, consistent vs lumped mass, live convergence (§8.1–8.2, 8.4)
6. **FEM for beams** — Hermite cubics, 4×4 element matrices, convergence to exact (§8.3)
7. **Membranes & Timoshenko** — rectangular & circular (Bessel) membranes, thick-beam corrections (§6.6)

## Notes
- Every number shown (roots, natural frequencies, FE convergence) is **computed in the browser** — a bisection root-finder plus a small generalized symmetric eigensolver (Cholesky + Jacobi) in `shared.js`. Nothing is hard-coded.
- Quiz progress is saved per-device in `localStorage`.
- Works at phone width and in dark mode; animations are pausable and start paused under `prefers-reduced-motion`.
- Reference textbook: Inman, *Engineering Vibration*, 4th ed. See `NOTES.md` for build decisions.

Built as a study aid with [Claude Code](https://claude.com/claude-code).
