# Build notes — MIE1005 study site

Decisions and clarifications made while building `explainer/` from `CLAUDE_CODE_BRIEF.md`, per the brief's instruction to make sensible calls and keep going.

## Update 2 — KaTeX + worked problems (from NOTE_FOR_CLAUDE_CODE.md)

- **Missing attachment:** the note said "use the attached updated `index.html`" (with KaTeX + a worked problem), but that file never arrived in `claude-study/` — only the note did. `claude-study/Explainer-6.1.html` is still the original (no KaTeX). I built the KaTeX setup and the `.prob / .wstep / .work / .final` classes to the note's spec and matched the house style. If you drop the real file in later, I can reconcile styling.
- **KaTeX:** loaded from cdnjs 0.16.9 + the auto-render extension on every page (over the brief's earlier "Google Fonts only" rule, which this note supersedes). `shared.js` auto-renders `$$…$$`, `\[…\]`, `\(…\)` on load and re-renders dynamic quiz feedback; JS-updated readouts use a `VIB.tex()` helper with a plain-text fallback, flushed via a `VIB.ready()` queue after KaTeX loads. **I omitted SRI integrity hashes on purpose** — a wrong hash would silently disable all math; the CDN URLs are plain. The site now needs a network connection for math to typeset (graceful-ish degradation to raw `$$` text otherwise).
- **Validation:** installed `katex` locally only to validate — every `$$…$$` and `\(…\)` in all 8 pages was run through `katex.renderToString` (574 expressions, 0 errors); the local install was removed afterward (site uses the CDN).
- **Practice-problem policy reversed:** per the note, hidden guards are replaced by **guided worked solutions** (problem card → numbered steps, each with a "Show this step" reveal → green final-answer card), one per block, with explicit calculus sub-steps. Consequently the old reveal-guards were removed and the Block 3 clamped–free case, Block 5 one-element bar, and Block 6 one-element SS beam are now taught in full; convergence charts (B5, B6) now start at 1 element.
- **Worked problems chosen:** B1 centred triangular pluck (\(d_n\)); B2 shaft with end disk (A2 Q2); B3 cantilever characteristic equation; B4 damped bar (Prob 6.56); B5 one-element FE bar; B6 one-element SS beam (Ex 8.3.1); B7 membrane with a free edge (Prob 6.50).
- **Corrected flagged study-pack constants (derived, not copied):** the damped-bar phase angle is \(\phi=\arctan(\sqrt{1-\zeta^2}/\zeta)=1.561\approx\pi/2\) for \(\zeta=0.01\) (the notes' "1.47" is wrong), and its coefficient is \(4(-1)^{n+1}/(L^2\sigma_n^2)\) from \(w_0=2x/L\) (notes showed a factor consistent with \(x/L\)). Every worked-problem result was recomputed and cross-checked numerically (e.g. shaft roots 3018.5/9056/15093 rad/s; cantilever \(\beta_1\ell=1.875\); SS-beam \(\omega_1=\sqrt{120}=10.95\)).
- **One judgment call retained:** quizzes come before the worked problem (learn → quiz → worked → summary), per the note.

## Paths (brief vs reality)
- The brief refers to `study-pack/` — the actual folder is **`claude-study/`** (sibling of `explainer/`). I read from it at build time only; the site is self-contained and needs no runtime access to it.
- The brief calls the reference lesson `index.html` ("Vibrating String Explainer"); the actual file is **`claude-study/Explainer-6.1.html`**. I used it as the design/interaction reference and reproduced it as `block1.html` (now with a quiz + shared nav).
- `explainer/` was created at the **course root** (sibling to `claude-study/` and `viewer/`). Open `explainer/index.html` to start.
- Nothing in `claude-study/` was edited.

## Textbook
- Treated the course as **Inman, *Engineering Vibration*, 4th ed.** The study pack says "Rao" in places; the brief says treat that as Inman, so all section references and the "Inman §…" labels use Inman numbering.

## Scope
- **Included:** Ch 6 (strings, bars, shafts, Euler–Bernoulli beams, Timoshenko conceptually, membranes, modal damping, forced response) and Ch 8 dynamic FEM (bar element, assembly, beam element, consistent vs lumped mass).
- **Excluded:** Trusses / §8.5 (prof said off-exam), model reduction, and all pre-Ch 6 material. No topics were added beyond the study pack.

## Accuracy — everything numeric is computed live
- `shared.js` carries the numerics: `bisection`, `findRoots` (with a pole guard so `tan` asymptotes aren't mistaken for roots), a Jacobi symmetric eigensolver, and `geneig` (generalized symmetric eigenproblem via Cholesky). No frequency/root/convergence number is hard-coded.
- Validated with a node test harness (since no headless browser is available here). Checks that passed:
  - Beam characteristic roots: clamped–clamped **4.730**, clamped–pinned **3.927**, pinned–pinned **π**, clamped–free **1.875**.
  - FE **bar** 1-element clamped–free ω₁ = **√3 = 1.732**, converging from above to π/2.
  - FE **beam** cross-checked against the study pack's own answers: 1-element simply-supported ω₁ = **10.9545**, ω₂ = **50.1996**; 2-element clamped–clamped ω₁ = **22.7359** — exact matches.
  - Bessel zeros: `besselJ` returns ~0 at the tabulated αₙₘ (2.405, 3.832, 5.136, …).
- **Timoshenko:** used **π⁴** in the Euler–Bernoulli limit (the slide's π² is a typo, per the brief). E/(κG) ≈ 3 assumed for the slenderness demo; noted on the page.

## Practice-problem guards (don't spoil hand-work)
Implemented as the brief requested:
- **Block 1** pluck slider restricted to off-centre points (0.08–0.42), so the centred triangular pluck is never shown.
- **Block 3** (beams): the BC picker *allows* selecting clamped–free, but its **characteristic equation and roots are hidden behind a "Reveal — I've done it by hand" `<details>`**, and the root markers on the plot are suppressed. *Judgment call:* the clamped–free mode-shape animation itself still renders (it's a picture, not the equation or roots) with no numeric labels — the brief said to hide the equation and roots specifically.
- **Block 5** (FE bars): the main convergence chart is consistent-mass clamped–free starting at **2 elements**, so the 1-element value isn't shown. The **1-element consistent** value and the **2-element lumped** value (both named practice problems) are computed but sit behind a Reveal.
- **Block 6** (FE beams): convergence chart is pinned–pinned from 2 elements. The **1-element pinned–pinned** (Ex 8.3.1) and **2-element clamped–clamped** (Tutorial 7 FE Ex 1) results are behind a Reveal.
- Blocks 2 & 4 avoid the specific shaft-with-end-disk numbers (Block 2 uses a generic mass ratio β) and the truck-impact bar (Block 4 uses a generic fixed–fixed string for the hit-location demo).

## Verification done / not done
- **Done:** `node --check` on `shared.js` and on every page's extracted inline script (all pass); numeric unit tests above.
- **Not done:** no headless browser is installed in this environment, so pages were not auto-loaded. Recommend opening `explainer/index.html` once to eyeball rendering; the code follows the reference page's ResizeObserver-free `fit()` + single-rAF pattern and reads theme colours live, so resize/dark-mode should behave like the reference.

## Conventions kept
- Notation w, X(x), T(t), β/σ, c, ℓ, τ, E, ρ, A, I, G, J.
- One shared rAF loop; animations pausable; start paused under `prefers-reduced-motion`.
- Light/dark via `light-dark()` plus a manual theme toggle in the nav (auto → dark → light), stored in localStorage.
- Quiz scores and per-block completion stored under `localStorage` keys `mie1005:b<N>` (all writes wrapped in try/catch). "Reset my progress" on the home page clears them.
