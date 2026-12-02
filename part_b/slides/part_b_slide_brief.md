# Brief: build the Part B slides for our double-well presentation

## What I need from you

Add **5 slides, plus 1 optional backup slide,** to our group's PowerPoint deck `Double Well Potential (A).pptx`. They go directly after slide 8, the divider titled "Peter's slides begin here". Leave every other slide unchanged, and give me back the full deck as a .pptx.

I'm attaching:
- the deck;
- the figure and equation PNGs listed below (all from `results/slides/` in my repo).

**Don't change any number in this brief, and don't invent new ones.** Every number comes from our final run.

## Background (so the content makes sense)

This is a UCSD PHYS 142 final project on path-integral Monte Carlo for the double well V(x) = αx⁴ − 2x² + 1/α, with α = 0.4. My section is Problem B, tunneling in imaginary time:
- measure the correlation function C(τ) = ⟨x(0) x(τ)⟩;
- show that it takes a two-state cosh form;
- fit it to get the energy gap ΔE = E₁ − E₀ and the matrix element |⟨φ₀|x|φ₁⟩|, and compare with Assignment 2;
- test whether a "whole-path shift" Monte Carlo move (x_i → x_i + d for all i) helps the chain move between wells.

Settings: β = 16, δτ = 0.1 (160 slices), 20 independent seeds × 500,000 sweeps each.

## Style: match Anish's slides (11–14 in the deck)

- **Layout:** duplicate one of Anish's content slides (slide 14 is a good base) so the slide layout and size match. The canvas is 10" × 5.625".
- **Title:** Inter, 27 pt, bold, black, top-left, same position as Anish's titles. Titles must fit on one line.
- **Body text:** Inter, 13 pt, black, no bullet characters, left-aligned.
  - Short bold lead-in phrases in blue `#0B5394`, followed by plain text.
  - Section headers in bold orange `#E07B00`.
- **Captions:** Inter, 11 pt, grey `#666666`, directly under each figure.
- **Arrangement:** text and equation images on the left (about 5" wide); one figure on the right (about 4.2" wide).
- **Equations:** insert the `eq_*.png` images as pictures. They have transparent backgrounds. Scale them by width only (about 3–4.5") and keep the aspect ratio.
- **Speaker notes:** put them in the notes field, never on the slide, in Anish's style: short plain sentences, with an optional last line starting "(If time)".
- **No overflow:** nothing may overflow its box or run off the slide. If something doesn't fit, shorten the text; don't go below 11 pt.

## Files attached

| File | Used on |
|---|---|
| `paths.png` | Slide 1 |
| `eq_estimator.png`, `eq_trace.png` | Slide 1 |
| `eq_insert.png`, `eq_parity.png`, `eq_twostate.png`, `eq_cosh.png` | Slide 2 |
| `two_state.png` | Slide 2 |
| `fit.png`, `gap_seeds.png` | Slide 3 |
| `eq_shift.png`, `eq_symmetry.png`, `eq_segment.png` | Slides 4–5 |
| `centers.png`, `tau_int.png` | Slides 4–5 |
| `run_length.png`, `eq_neff.png` | Slide 6 (backup) |

---

## Slide 1: Problem B: tunneling in imaginary time

**Left, top to bottom:**
- **Goal:** extract the gap ΔE = E₁ − E₀ and |⟨φ₀|x|φ₁⟩| from sampled paths alone, and compare with Assignment 2.
- [image `eq_estimator.png`, ~3.9" wide]
- **On the lattice:** average every slice pair k slices apart, around the closed loop, over all sampled paths.
- [image `eq_trace.png`, ~3.7" wide]
- **As operators:** same Ĥ on both arcs, read right to left; the trace closes the loop.

**Right:** [image `paths.png`, ~4.2" wide]
Caption: Three sampled paths (α = 0.4, β = 16, δτ = 0.1). Jumps between ±a are tunneling kinks; they make C(τ) decay.

**Notes:**
Problem B: get the energy gap and the matrix element from sampled paths alone, then compare with Assignment 2.
On every sampled path, multiply each slice by the slice k steps later and average around the loop. That gives C at lag k·δτ. One FFT per path does all lags at once.
In operator language this is a thermal trace: propagate for τ, insert x, propagate for β − τ, insert x, close the loop.
The picture shows three sampled paths. The jumps between the wells at ±a are tunneling events in imaginary time, and they are what makes C(τ) decay.
(If time) Same sampler as Problem A: δτ = 0.1, β = 16, 160 slices, hit size 0.6.

---

## Slide 2: Inserting eigenstates gives the two-state form

**Left: three numbered steps.** Each is one line of text (the number in bold blue) with its equation image under it:
1. Insert ∑|n⟩⟨n| in the trace and between the two x's
   [image `eq_insert.png`, ~3.2" wide]
2. Long τ, β − τ: keep n, m = 0, 1; parity kills diagonals
   [image `eq_parity.png`, ~2.3" wide]
3. Cross terms survive; divide by e^(−βE₀)
   [image `eq_twostate.png`, ~3.2" wide]
   [image `eq_cosh.png`, ~3.3" wide; this is the final blue result]

**Right:** [image `two_state.png`, ~4.1" wide]
Caption: **Fit window τ ≥ 1** (bold orange): x couples φ₀ only to odd states, so the first correction is φ₃ (E₃ − E₀ ≈ 2.8, e^−2.8 ≈ 6% at τ = 1).

**Notes:**
Insert a complete set of energy eigenstates in the trace and another between the two x operators. Each term is a Boltzmann weight for each arc times the squared matrix element.
For long τ and β − τ, everything above φ₁ is exponentially suppressed, so keep n, m = 0, 1.
x is odd, so the diagonal elements vanish. Only the cross terms survive: the excited state sits on one arc or the other (the two curves in the plot).
Divide top and bottom by e^(−βE₀) to get the two-exponential form, which is the same as the cosh in the handout.
We fit τ ≥ 1; moving the cut from 0.5 to 3 changes ΔE by less than 0.002.
(If time) The code uses the exponential form because it is numerically stable.

---

## Slide 3: Result: both fit values match Assignment 2

**Left:** [image `fit.png`, ~4.75" wide]
Caption: Pooled C(τ) from the local + shift sampler; grey: excluded from the fit.

**Right, top (stat callouts, one per line):**
- **ΔE** (bold blue), then **0.1166 ± 0.0038** (17 pt bold black), then grey "vs 0.1124"
- grey, 12 pt: 1.1σ from Assignment 2: not significant
- **|x₀₁|** (bold blue), then **1.359** (17 pt bold black), then grey "[1.354, 1.365] vs 1.351"
- grey, 12 pt: Exact δτ = 0.1 lattice gives 1.356: the offset is discretization, not sampling

**Right, bottom:** [image `gap_seeds.png`, ~4.4" wide]

**Notes:**
Two-state fit on τ ≥ 1; 20 independent seeds × 500,000 sweeps each.
Gap 0.1166 ± 0.0038 vs 0.1124 from Assignment 2: 1.1 sigma, not significant. Agreement at about the 3% level.
The error is the spread between the 20 seeds (the dots); a block bootstrap gives the same size.
Matrix element 1.359 vs 1.351. The same fit applied to the exact δτ = 0.1 lattice correlator (transfer matrix, as in Anish's validation) gives 1.356, so the small offset is time-step discretization plus fit window, not a sampling error.
Both samplers give the same answer; the one with the shift has half the seed-to-seed error.
(If time) The same lattice check gives 0.1128 for the gap, 10 times below our error bar.

---

## Slide 4: Does a whole-path shift help?

**Left:**
- [image `eq_shift.png`, ~4.6" wide]
- **D = 2/√α** (bold orange) is the well separation: a flat path at +a shifted by −2a lands in the other well for free; shifted by −a it sits on the barrier, ΔS = β/α = 40.
- **Center switches wells: yes** (bold orange header), then three plain lines:
  - 0.012 → 17 switches per 1000 sweeps
  - center τ_int 32,019 → 125 sweeps
  - only 7% of shifts accepted; slice acceptance 53% in both

**Right:** [image `centers.png`, ~4.35" wide]
Caption: Path center x̄ for the same seed; shaded: inside a well.

**Notes:**
The handout asks whether shifting the whole path, as in the Assignment 3 bonus, helps.
Shifting every slice by the same d leaves every neighbour difference unchanged, so the kinetic term cancels and only the potential changes. The proposal is symmetric, so plain Metropolis: accept with min(1, e^(−ΔS)).
A flat path at +a shifted by −2a lands in the other well for free; shifted by −a it sits on the barrier and costs 40, so it is never accepted. That is why the shift range is the well separation.
For the path center the answer is yes: local sweeps alone switch about once per 100,000 sweeps; with the shift, about 17 times per 1000 sweeps, even though only 7% of shifts are accepted.

---

## Slide 5: Why the shift barely helps C(τ)

**Left:**
- [image `eq_symmetry.png`, ~4.4" wide]
- **C(τ) ignores which well** the whole path is in, and a rigid shift cannot create or remove the **tunneling kinks** that make C decay. (Both bold phrases in blue.)
- **What would help** (bold orange header)
- [image `eq_segment.png`, ~4.6" wide]
- **Segment reflection:** adds or removes a kink pair; V is even, so only the two end links change.
- **Longer runs:** what we did; cost grows as 1/error².
- **Not** Gaussian path proposals: rejected once paths tunnel.

**Right:** [image `tau_int.png`, ~4.3" wide]
Caption: Median τ_int over 20 seeds: the shift speeds up the center ~250×, the correlator only ~1.3×.

**Notes:**
The catch: the correlator barely improves. Its autocorrelation time only drops from about 6,200 to 4,900 sweeps, while the center's drops by about 250×.
Reason 1: C is unchanged if you flip the whole path, so it does not care which well the path is in.
Reason 2: C is set by the tunneling kinks inside a path. A rigid shift cannot create or remove a kink; only local moves do that, slowly.
You can see it on the previous slide: the long stretches at x̄ ≈ 0 are paths with a kink pair, half in each well, and the shift cannot move them into either well.
Fix: reflect a segment of the path. That creates or removes a pair of kinks directly. V is even, so no potential term changes, only the two end links. Applying it twice gives back the original path, so plain Metropolis. This is the handout's suggested extension.
The Gaussian whole-path proposals from Anish's section don't help here: they are almost never accepted once paths tunnel.

---

## Slide 6 (optional backup): Backup: error bars need long runs

**Left:** [image `run_length.png`, ~4.9" wide]
Caption: Each seed refit on the first 5–100% of its chain.

**Right:**
- [image `eq_neff.png`, ~2" wide]
- **τ_int of C(β/2) ≈ 5,000 sweeps** (bold blue)
- → ~50 independent samples per 500k-sweep seed, ~1,000 over 20 seeds
- **Pilot, 3 × 20k sweeps** (bold grey)
- ΔE = 0.102, 95% [0.051, 0.148]
- **Production, 20 × 500k sweeps** (bold orange)
- ΔE = 0.1166, 95% [0.108, 0.127]

**Notes:**
The correlator's autocorrelation time is about 5,000 sweeps, so each 500,000-sweep seed holds about 50 independent samples; 20 seeds give about 1,000.
Our first pilot (3 seeds × 20,000 sweeps) had only a handful and gave 0.102 with a very wide interval.
Short chains are also biased high, because the fit is nonlinear. Refitting each seed with only the first part of its chain shows the estimate settling as the run grows.
The interval narrowed about 5× from pilot to production.

---

## If I ask for only 4 slides

- Drop slide 1. Move its **Goal** line and `eq_estimator.png` to the top of slide 2 (shrink the step equations slightly to make room).
- Merge slides 4 and 5 into one slide titled "Does a whole-path shift help?":
  - Left: `eq_shift.png`, then **Center: yes** with the three numbers, then **C(τ): barely** with `eq_symmetry.png` and the kink sentence, then the three "what would help" lines.
  - Right: `centers.png` on top and `tau_int.png` below, each ~3.9" wide.
- Keep slides 2, 3 and the backup.

## Also fill in the Conclusions slide (line "B")

ΔE and |x₀₁| match Assignment 2 within 1σ. A whole-path shift speeds up well switching but barely helps the correlator, because C(τ) is set by kinks within a path.

## Before handing it back, check

- Every title fits on one line, and no text box overflows.
- Every equation image keeps its aspect ratio.
- All numbers match this brief exactly.
- Speaker notes are in the notes field.
- The other slides in the deck are unchanged.
