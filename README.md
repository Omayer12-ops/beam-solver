# Beam Solver

An interactive Euler–Bernoulli beam solver for learning beam behaviour: pick a
preset (simply supported, cantilever, propped cantilever, overhang, fixed–fixed)
and change the length, stiffness, point load or uniform load — the reactions,
shear diagram, bending-moment diagram and deflected shape update live.

Static site, no build step. `index.html` + `engine.js`.

## Sign conventions

- `w` positive up, `theta = dw/dx`
- `M` positive sagging (tension on the underside)
- `V` positive up on the left face of a cut
- units: kN, m, EI in kN·m²

## Run locally

Open `index.html`, or serve the folder:

```
npx serve .
```
